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
from urllib.parse import urlencode, urlsplit

from .benchmarks import fingerprint
from .compatibility.inputs import pull
from .pipeline import seq_ok
from .sources import ROOT, UNIPROT, digest, write_json


WORK = ROOT / "results" / "ismb2027_screening"
PAGE_SIZE = 150
PAGE_LIMIT = 2
FIELDS = "accession,reviewed,organism_id,xref_pfam,sequence,cc_catalytic_activity"
TSV_FIELDS = ("Entry", "Reviewed", "Organism (ID)", "Pfam", "Sequence", "Catalytic activity")
NEXT = re.compile(r'<([^>]+)>;\s*rel="next"')
ROUTES = {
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
TARGETS = {"cellobiose": ("gao2014", "cellobiose_hydrolysis", "25225266"),
           "cellobiose_source_strain": ("gao2014", "cellobiose_hydrolysis", "25225266"),
           "ethyl_acetate": ("esterase2018", "ethyl_acetate_hydrolysis", "29182315")}
ARCHIVE_CUTOFF = date(2014, 1, 1)


def fetch_channel(expression):
    query = f"({expression}) AND fragment:false AND NOT taxonomy_id:10239"
    url = UNIPROT + "/search?" + urlencode({"query": query, "fields": FIELDS, "format": "tsv", "size": PAGE_SIZE})
    release = None
    total = None
    pages, records = [], []
    for _ in range(PAGE_LIMIT):
        body, headers = pull(url, "text/tab-separated-values")
        page_release = headers.get("x-uniprot-release")
        raw_total = headers.get("x-total-results")
        if not page_release or raw_total is None:
            raise ValueError("Missing UniProt release or result count")
        page_total = int(raw_total)
        if pages and (page_release != release or page_total != total):
            raise ValueError("UniProt release or result count changed during pagination")
        release, total = page_release, page_total
        reader = csv.DictReader(body.decode("utf-8-sig").splitlines(), delimiter="\t")
        if tuple(reader.fieldnames or ()) != TSV_FIELDS:
            raise ValueError(f"Unexpected UniProt columns: {reader.fieldnames}")
        rows = list(reader)
        if any(None in row or any(value is None for value in row.values()) for row in rows):
            raise ValueError("Unexpected UniProt row width")
        records.extend(rows)
        pages.append(url)
        match = NEXT.search(headers.get("Link", ""))
        if not match:
            break
        url = match[1]
        url_parts = urlsplit(url)
        if url_parts.scheme != "https" or url_parts.netloc != "rest.uniprot.org" or url_parts.path != "/uniprotkb/search":
            raise ValueError("Unexpected UniProt pagination URL")
    if len(records) != len({row["Entry"] for row in records}) or len(records) > total:
        raise ValueError("Invalid UniProt page coverage")
    if len(records) != total and len(pages) < PAGE_LIMIT:
        raise ValueError("UniProt pagination ended before the reported total")
    return {"query": query, "release": release, "total": total, "capped": len(records) < total,
            "pages": pages, "records": records}


def freeze(path):
    # The retrieval worker receives query expressions only. Assay labels are loaded by audit().
    queries = dict.fromkeys(expression for channels in ROUTES.values() for _, expression in channels)
    with ThreadPoolExecutor(max_workers=4) as pool:
        snapshots = dict(zip(queries, pool.map(fetch_channel, queries), strict=True))
    releases = {stage["release"] for stage in snapshots.values()}
    if len(releases) != 1:
        raise ValueError("Retrieval channels use different database releases")
    write_json(path, {"release": releases.pop(), "page_budget": [PAGE_SIZE, PAGE_LIMIT],
                      "routes": {case: [[name, expression] for name, expression in stages]
                                 for case, stages in ROUTES.items()}, "snapshots": snapshots})


def merge_stage(pool, records, channel):
    accepted = [row for row in records if seq_ok(row["Sequence"])]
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
    for _, query in ROUTES[case]:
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
    if frozen["routes"] != {case: [list(stage) for stage in stages] for case, stages in ROUTES.items()}:
        raise ValueError("Snapshot plan changed. Freeze a new snapshot or use the original code revision.")
    return frozen


def audit(path, top, *, check_archive=False):
    from .screening import read_panel
    from .screening_panels import PANELS

    frozen = read_snapshot(path)
    cases = {}
    for case, channels in ROUTES.items():
        name, query_id, pmid = TARGETS[case]
        panel, proteins = read_panel(name)
        observations = next(row["observations"] for row in panel["queries"] if row["id"] == query_id)
        reference = {fingerprint(row["sequence"]): (accession, row["family"])
                     for accession, row in proteins.items()}
        pool, stages = {}, {}
        for channel, query in channels:
            snap = frozen["snapshots"][query]
            accepted = merge_stage(pool, snap["records"], channel)
            keys = list(pool)
            stages[channel] = {"source_hits": snap["total"], "downloaded": len(snap["records"]), "capped": snap["capped"],
                               "usable_entries": accepted, "pool": recall_view(keys, pool, reference, observations, pmid),
                               "top_k": recall_view(keys[:top], pool, reference, observations, pmid)}
        cases[case] = {"panel": name, "panel_sha256": digest(PANELS[name]), "query": query_id,
                       "assay_publication_pmid_to_check": pmid, "scope": "specified_source_strain" if case.endswith(
                           "_source_strain") else "global_catalogue", "by_stage": stages}
    report = {"scope": "retrospective_catalogue_coverage", "release": frozen["release"], "snapshot_sha256": digest(path),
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
    for channel, query in ROUTES[case]:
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("freeze", "audit", "rank"))
    parser.add_argument("--snapshot", type=Path, default=WORK / "uniprot_retrieval_snapshot.json")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--top", type=int)
    parser.add_argument("--check-archive", action="store_true", help="Retrieve pre-publication UniSave versions of scoped matches")
    args = parser.parse_args()
    top = args.top if args.top is not None else (5 if args.phase == "rank" else 30)
    if top < 1:
        parser.error("--top must be positive")
    try:
        if args.phase == "freeze":
            freeze(args.snapshot)
            print(f"Frozen UniProt snapshot -> {args.snapshot}")
        elif args.phase == "audit":
            path = args.out or WORK / "retrieval_expansion_audit.json"
            write_json(path, audit(args.snapshot, top, check_archive=args.check_archive))
            print(f"Historical roster coverage -> {path}")
        else:
            path = args.out or WORK / "cellobiose_strain_top_k.json"
            write_json(path, rank_strain_pool(args.snapshot, top))
            print(f"Strain-scoped catalogue ranking -> {path}")
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
