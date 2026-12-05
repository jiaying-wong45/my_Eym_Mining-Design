"""Freeze independent UniProt retrieval plans, then evaluate historical roster coverage."""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime
from pathlib import Path
from urllib.parse import urlencode

from .benchmarks import fingerprint
from .compatibility.inputs import pull
from .long_sequence import valid_protein_sequence
from .sources import ROOT, UNIPROT, digest, write_json
from .uniprot_paging import collect_pages


WORK = ROOT / "results" / "ismb2027_screening"
COMPLETE_SNAPSHOT = WORK / "uniprot_retrieval_complete.json"
PAGE_SIZE = 500
FIELDS = "accession,reviewed,organism_id,xref_pfam,sequence,cc_catalytic_activity,xref_refseq,xref_embl,fragment,ec,rhea"
TSV_FIELDS = ("Entry", "Reviewed", "Organism (ID)", "Pfam", "Sequence", "Catalytic activity",
              "RefSeq", "EMBL", "Fragment", "EC number", "Rhea ID")
LEGACY_ROUTES = {
    "cellobiose": (
        ("reaction", "(rhea:30679 OR rhea:30680 OR rhea:30682)"),
        ("ec", "ec:3.2.1.21"),
    ),
    "cellobiose_source_strain": (
        ("reaction", "(rhea:30679 OR rhea:30680 OR rhea:30682) AND organism_id:590998"),
        ("ec", "ec:3.2.1.21 AND organism_id:590998"),
        ("domain", "(xref:pfam-PF00232 OR xref:pfam-PF00933) AND organism_id:590998"),
    ),
    "ethyl_acetate": (
        ("reaction", "(rhea:58148 OR rhea:58149 OR rhea:58151)"),
        ("ec", "ec:3.1.1.113"),
        ("related_ec", "(ec:3.1.1.1 OR ec:3.1.1.3) AND reviewed:true"),
    ),
}
ROUTES = {case: tuple((label, query.removesuffix(" AND reviewed:true")) for label, query in channels)
          for case, channels in LEGACY_ROUTES.items()}
TARGETS = {"cellobiose": ("gao2014", "cellobiose_hydrolysis", "25225266"),
           "cellobiose_source_strain": ("gao2014", "cellobiose_hydrolysis", "25225266"),
           "ethyl_acetate": ("esterase2018", "ethyl_acetate_hydrolysis", "29182315")}
ARCHIVE_CUTOFF = date(2014, 1, 1)


def tsv_records(body):
    reader = csv.DictReader(body.decode("utf-8-sig").splitlines(), delimiter="\t")
    if tuple(reader.fieldnames or ()) != TSV_FIELDS:
        raise ValueError(f"Unexpected UniProt columns: {reader.fieldnames}")
    rows = list(reader)
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError("Unexpected UniProt row width")
    return rows


def fetch_channel(expression, cache=WORK / "uniprot_pages", *, refresh=False, online=True):
    query = f"({expression}) AND NOT taxonomy_id:10239"
    url = UNIPROT + "/search?" + urlencode({"query": query, "fields": FIELDS, "format": "tsv", "size": PAGE_SIZE})
    return {"query": query, **collect_pages(url, cache, "text/tab-separated-values", tsv_records,
                                          lambda row: row["Entry"], refresh=refresh, online=online)}


def freeze(path, *, refresh=False):
    # The retrieval worker receives query expressions only. Assay labels are loaded by audit().
    queries = dict.fromkeys(expression for channels in ROUTES.values() for _, expression in channels)
    with ThreadPoolExecutor(max_workers=4) as pool:
        snapshots = dict(zip(queries, pool.map(lambda q: fetch_channel(q, refresh=refresh), queries), strict=True))
    releases = {stage["release"] for stage in snapshots.values() if stage["release"]}
    complete = len(releases) == 1 and all(stage["complete"] for stage in snapshots.values())
    write_json(path, {"release": next(iter(releases)) if len(releases) == 1 else None,
                      "complete": complete, "page_size": PAGE_SIZE,
                      "routes": {case: [[name, expression] for name, expression in stages]
                                 for case, stages in ROUTES.items()}, "snapshots": snapshots})
    return complete


def exclusion_reason(row, *, historical_quality_policy=False):
    if historical_quality_policy and row.get("Fragment"):
        return "fragment_annotated"
    if not row["Sequence"]:
        return "sequence_unavailable"
    if not valid_protein_sequence(row["Sequence"]):
        return "sequence_quality"
    if historical_quality_policy:
        from .pipeline import measurement_sequence_ok

        if not measurement_sequence_ok(row["Sequence"], max_length=5000):
            return "sequence_quality"
    return None


def merge_stage(pool, records, channel, *, historical_quality_policy=False):
    accepted = [row for row in records if exclusion_reason(row, historical_quality_policy=historical_quality_policy) is None]
    accepted.sort(key=lambda row: (row["Reviewed"] != "reviewed", row["Entry"]))
    for row in accepted:
        key = fingerprint(row["Sequence"])
        hit = pool.setdefault(key, {"accession": row["Entry"], "channels": [], "records": {}})
        if channel not in hit["channels"]:
            hit["channels"].append(channel)
        hit["records"][row["Entry"]] = row
    return len(accepted)


def recall_view(keys, pool, reference, observations, pmid):
    matches = []
    for key in keys:
        if key not in reference:
            continue
        accession, family = reference[key]
        found = pool[key]
        annotation_mentions_assay = any(re.search(rf"PubMed\s*:\s*{pmid}\b", row["Catalytic activity"], re.I)
                                       for row in found["records"].values())
        matches.append({"assay_candidate": accession, "family": family, "database_accessions": sorted(found["records"]),
                        "channels": found["channels"].copy(), "label": observations[accession],
                        "catalogue_comment_mentions_assay_pmid": annotation_mentions_assay})
    active = sum(row["label"] == "detected" for row in matches)
    known_actives = sum(label == "detected" for label in observations.values())
    assessed = sum(row["label"] in {"detected", "not_detected"} for row in matches)
    family_positives = Counter(family for accession, family in reference.values()
                               if observations[accession] == "detected")
    family_recovered = Counter(row["family"] for row in matches if row["label"] == "detected")
    return {"candidates": len(keys), "roster_matches": matches, "assay_status_counts": dict(Counter(
                row["label"] for row in matches)), "known_actives": known_actives, "retrieved_known_actives": active,
            "known_active_recall": active / known_actives if known_actives else None,
            "positive_families": len(family_positives), "recovered_positive_families": len(family_recovered),
            "by_positive_family": {key: {"known_positive": value, "recovered": family_recovered[key]}
                                   for key, value in sorted(family_positives.items())},
            "without_resolved_assay_label": len(keys) - assessed}


def archive_entry(accession, sequence_hash):
    if not re.fullmatch(r"[A-Z0-9]{6,10}", accession):
        raise ValueError("Unexpected UniSave accession")
    base = f"https://rest.uniprot.org/unisave/{accession}"
    raw_history, _ = pull(base + "?format=json", "application/json")
    history = json.loads(raw_history)
    if isinstance(history, dict):
        history = history["results"]
    by_date = [(datetime.strptime(row["firstReleaseDate"], "%d-%b-%Y").date(), row) for row in history]
    eligible = [(release, row) for release, row in by_date if release <= ARCHIVE_CUTOFF]
    if not eligible:
        return {"accession": accession, "status": "no_archived_version_before_cutoff"}
    release, version = max(eligible, key=lambda item: (item[0], item[1]["entryVersion"]))
    url = base + "?" + urlencode({"format": "txt", "versions": version["entryVersion"]})
    raw, _ = pull(url, "text/plain")
    document = raw.decode("utf-8")
    annotation, marker, sequence = document.partition("\nSQ ")
    if not marker:
        raise ValueError("UniSave record did not contain a sequence")
    sequence = "".join(re.findall(r"[A-Z]+", sequence.split("\n", 1)[1].partition("//")[0]))
    return {"accession": accession, "status": "checked", "entry_version": version["entryVersion"],
            "release_date": release.isoformat(), "url": url, "sha256": hashlib.sha256(raw).hexdigest(),
            "same_sequence": fingerprint(sequence) == sequence_hash,
            "ec_3_2_1_21_in_protein_name": any(re.search(r"\bEC=3\.2\.1\.21\b", line)
                                               for line in annotation.splitlines() if line.startswith("DE ")),
            "domains": sorted(set(re.findall(r"DR +Pfam; +(PF00232|PF00933)\b", annotation)))}


def archive_strain_matches(frozen, report):
    case = "cellobiose_source_strain"
    catalogue = {}
    for _, query in frozen["routes"][case]:
        for row in frozen["snapshots"][query]["records"]:
            catalogue[row["Entry"]] = fingerprint(row["Sequence"])
    accessions = sorted({accession for item in report["by_stage"]["domain"]["pool"]["roster_matches"]
                         for accession in item["database_accessions"]})

    def check(accession):
        try:
            return archive_entry(accession, catalogue[accession])
        except (OSError, ValueError, KeyError, IndexError) as error:
            return {"accession": accession, "status": "archive_unavailable", "reason": str(error)}

    with ThreadPoolExecutor(max_workers=3) as pool:
        entries = list(pool.map(check, accessions))
    return {"scope": "Pre-publication entry versions for matches in the modern strain-scoped pool.",
            "cutoff": ARCHIVE_CUTOFF.isoformat(), "entries": entries}


def read_snapshot(path):
    frozen = json.loads(path.read_text(encoding="utf-8"))
    if not any(frozen["routes"] == {case: [list(stage) for stage in stages] for case, stages in routes.items()}
               for routes in (ROUTES, LEGACY_ROUTES)):
        raise ValueError("Snapshot plan changed. Freeze a new snapshot or use the original code revision.")
    return frozen


def audit(path, top, *, check_archive=False, frozen=None):
    from .screening import read_panel
    from .screening_panels import PANELS

    frozen = read_snapshot(path) if frozen is None else frozen
    cases = {}
    for case, channels in frozen["routes"].items():
        name, query_id, pmid = TARGETS[case]
        panel, proteins = read_panel(name)
        observations = next(row["observations"] for row in panel["queries"] if row["id"] == query_id)
        reference = {fingerprint(row["sequence"]): (accession, row["family"])
                     for accession, row in proteins.items()}
        pool, stages, downloaded_ids = {}, {}, set()
        completed = True
        for channel, query in channels:
            snap = frozen["snapshots"][query]
            accepted = merge_stage(pool, snap["records"], channel)
            channel_complete = snap.get("complete", not snap.get("capped", True))
            completed &= channel_complete
            downloaded_ids.update(row["Entry"] for row in snap["records"])
            exclusions = [{"accession": row["Entry"], "reason": reason} for row in snap["records"]
                          if (reason := exclusion_reason(row))]
            keys = list(pool)
            stages[channel] = {"source_hits": snap["total"], "downloaded": len(snap["records"]),
                               "complete": channel_complete, "page_count": len(snap["pages"]),
                               "reviewed": sum(row["Reviewed"] == "reviewed" for row in snap["records"]),
                               "unreviewed": sum(row["Reviewed"] == "unreviewed" for row in snap["records"]),
                               "download_error": snap.get("error"), "excluded_records": exclusions,
                               "usable_entries": accepted, "pool": recall_view(keys, pool, reference, observations, pmid),
                               "top_k": recall_view(keys[:top], pool, reference, observations, pmid)}
        cases[case] = {"panel": name, "panel_sha256": digest(PANELS[name]), "query": query_id,
                       "assay_publication_pmid_to_check": pmid, "scope": "specified_source_strain" if case.endswith(
                           "_source_strain") else "global_catalogue", "complete": completed,
                       "unique_downloaded_accessions": len(downloaded_ids), "by_stage": stages}
    report = {"scope": "retrospective_catalogue_coverage", "release": frozen["release"], "snapshot_sha256": digest(path),
              "complete": (frozen.get("complete", True) and all(case["complete"] for case in cases.values())),
            "top_k": top, "source": "https://www.uniprot.org/help/api_queries",
            "licence": "UniProt CC BY 4.0",
            "unmeasured_policy": "Catalogue candidates without a known assay result remain unlabeled.",
            "annotation_exposure": "Modern curation can include the target experiments. A missing PMID in a catalytic comment "
                                   "does not establish independence from those experiments.",
            "cases": cases}
    if check_archive:
        report["unisave"] = archive_strain_matches(frozen, cases["cellobiose_source_strain"])
    return report


def rank_catalogue_pool(path, top, case):
    """Rank a frozen database pool with the fixed property policy before joining outcomes."""
    from .screening import compare_certified, rank, read_panel

    frozen = read_snapshot(path)
    pool = {}
    for channel, query in frozen["routes"][case]:
        merge_stage(pool, frozen["snapshots"][query]["records"], channel)
    by_accession = {hit["accession"]: key for key, hit in pool.items()}
    proteins = {}
    for accession, key in by_accession.items():
        record = pool[key]["records"][accession]
        proteins[accession] = {"accession": accession, "sequence": record["Sequence"], "source_accession": accession,
                               "family": record["Pfam"].strip(";").replace(";", ", ")}
    if not 1 <= top <= len(proteins):
        raise ValueError(f"Top-K must be between 1 and {len(proteins)} for {case}")
    panel_name, assay_id, pmid = TARGETS[case]
    panel, assay_proteins = read_panel(panel_name)
    assay = next(query for query in panel["queries"] if query["id"] == assay_id)
    inputs = {key: assay[key] for key in ("reaction_smiles", "temperature_c", "ph")}
    baseline = rank("property_fusion", inputs, proteins, {}, top, 0)
    result = compare_certified(inputs, proteins, top, baseline)
    reference = {fingerprint(row["sequence"]): (accession, row["family"])
                 for accession, row in assay_proteins.items()}
    top_keys = [by_accession[row["accession"]] for row in result["top_k"]]
    for row in result["top_k"]:
        key = by_accession[row["accession"]]
        row["retrieval_channels"] = pool[key]["channels"]
        row["pfam_domains"] = proteins[row["accession"]]["family"].split(", ")
    pool_evaluation = recall_view(pool, pool, reference, assay["observations"], pmid)
    top_evaluation = recall_view(top_keys, pool, reference, assay["observations"], pmid)
    retrieved = pool_evaluation["retrieved_known_actives"]
    return {"scope": "retrospective_database_to_top_k", "case": case, "release": frozen["release"],
            "snapshot_sha256": digest(path), "candidates": len(proteins), "ranking": result,
            "retrieval": pool_evaluation, "evaluation": top_evaluation,
            "retrieved_known_positive_retention_at_k": top_evaluation["retrieved_known_actives"] / retrieved if retrieved else None}


def rank_strain_pool(path, top):
    result = rank_catalogue_pool(path, top, "cellobiose_source_strain")
    return {**result, "scope": "retrospective_strain_scoped_database_to_top_k"}


def freeze_candidate_pool(reaction, path, *, offline=False, predict=False):
    """Freeze the production candidate pool before reading any experimental labels."""
    from .ncbi_candidates import sync_ncbi
    from .pipeline import ec_retrieval_plan, load_directions, resolve, retrieve, run
    from .sources import candidate_catalogue_job, fetch

    resolved = resolve(reaction)
    key, (step,), _ = resolved
    step["ec_retrieval"] = ec_retrieval_plan(step, sync=not offline)
    if not offline:
        if job := candidate_catalogue_job(key, step):
            fetch(*job)
        sync_ncbi(key, step)
    if predict:
        result = run(reaction, 5, weights={"kcat": 1, "tm": 1, "solubility": 1}, exploratory_models=True,
                     resolved=resolved, expression_host="Escherichia coli")
        rows = result["candidate_pool"][step["id"]]
        coverage = result["steps"][0]["query_rows"]
        prediction = result["steps"][0]["performance_prediction"]
    else:
        rows, coverage = retrieve(key, step, load_directions(), "")
        prediction = None
    output = {"reaction": reaction, "resolved_step": step, "coverage": coverage, "candidates": rows,
              "prediction": prediction}
    write_json(path, output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("freeze", "audit", "rank", "pool"))
    parser.add_argument("--snapshot", type=Path, default=COMPLETE_SNAPSHOT)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--top", type=int)
    parser.add_argument("--check-archive", action="store_true", help="Retrieve pre-publication UniSave versions of scoped matches")
    parser.add_argument("--refresh", action="store_true", help="Request fresh pages during freeze")
    parser.add_argument("--reaction", help="Target reaction for the production candidate pool")
    parser.add_argument("--offline", action="store_true", help="Use verified cached inputs for pool")
    parser.add_argument("--predict", action="store_true", help="Run the existing three property models on the frozen pool")
    args = parser.parse_args()
    top = args.top if args.top is not None else (5 if args.phase == "rank" else 30)
    if top < 1:
        parser.error("--top must be positive")
    try:
        if args.phase == "pool":
            if not args.reaction or not args.out:
                parser.error("pool requires --reaction and --out")
            report = freeze_candidate_pool(args.reaction, args.out, offline=args.offline, predict=args.predict)
            print(f"Production candidate pool: {len(report['candidates'])} -> {args.out}")
            coverage = report["coverage"]
            if not coverage["retrieval_complete"] or coverage["ncbi_search_complete"] is not True:
                raise SystemExit(2)
        elif args.phase == "freeze":
            complete = freeze(args.snapshot, refresh=args.refresh)
            print(f"UniProt snapshot ({'complete' if complete else 'incomplete'}) -> {args.snapshot}")
            if not complete:
                raise SystemExit(2)
        elif args.phase == "audit":
            path = args.out or WORK / "retrieval_complete_audit.json"
            write_json(path, audit(args.snapshot, top, check_archive=args.check_archive))
            print(f"Historical roster coverage -> {path}")
        else:
            path = args.out or WORK / "cellobiose_strain_complete_top_k.json"
            write_json(path, rank_strain_pool(args.snapshot, top))
            print(f"Strain-scoped catalogue ranking -> {path}")
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
