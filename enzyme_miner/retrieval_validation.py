"""Compare fixed historical retrieval plans and independently trace known positives."""

import argparse
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode

from .benchmarks import fingerprint
from .ncbi_candidates import EUTILS, ncbi_request
from .screening import read_panel
from .screening_retrieval import COMPLETE_SNAPSHOT, TARGETS, WORK, audit, exclusion_reason, read_snapshot
from .seeds import UNIPROT_ID, accession_job
from .sources import RAW, UNIPROT, digest, fetch, ncbi_protein_references, uniprot_search, write_json
from .uniprot_paging import collect_pages, json_records, request_page


def get(url, cache):
    path = cache / (hashlib.sha256(url.encode()).hexdigest() + ".json")
    if path.exists():
        result = json.loads(path.read_bytes())
        return result["status"], result["body"], result.get("release")
    try:
        raw, headers = request_page(url, "*/*")
        status, body = 200, raw.decode("utf-8")
    except HTTPError as error:
        if error.code not in {404, 410}:
            return error.code, "", None
        status, body, headers = error.code, "", error.headers
        error.close()
    except (OSError, ValueError):
        return None, "", None
    release = headers.get("x-uniprot-release")
    write_json(path, {"status": status, "body": body, "release": release})
    return status, body, release


def ncbi_evidence(accession, sequence, cache):
    if UNIPROT_ID.fullmatch(accession):
        return []
    base = "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?"
    url = base + urlencode({"db": "nuccore", "id": accession, "report": "genbank", "retmode": "text"})
    status, record, _ = get(url, cache)
    evidence = [{"database": "NCBI Nucleotide", "accession": accession, "url": url, "http_status": status}]
    protein_ids = sorted(set(re.findall(r'/protein_id="([^"]+)"', record)))
    if not protein_ids:
        protein_ids = [accession]
    for identifier in protein_ids:
        url = base + urlencode({"db": "protein", "id": identifier, "report": "fasta", "retmode": "text"})
        status, fasta, _ = get(url, cache)
        lines = fasta.splitlines()
        returned = lines[0].split(maxsplit=1)[0][1:] if lines and lines[0].startswith(">") else None
        value = "".join(lines[1:]).removesuffix("*") if returned else ""
        evidence.append({"database": "NCBI Protein", "accession": identifier, "returned_identifier": returned,
                         "url": url, "http_status": status, "same_sequence": value == sequence,
                         "returned_length": len(value) if returned else None})
    return evidence


def mapping_evidence(protein, cache):
    sequence, identifier = protein["sequence"], protein["source_accession"].strip()
    checksum = hashlib.md5(sequence.encode("ascii"), usedforsecurity=False).hexdigest().upper()
    url = "https://rest.uniprot.org/uniparc/search?" + urlencode(
        {"query": f"checksum:{checksum}", "format": "json", "size": 500})
    status, body, release = get(url, cache)
    records = [row for row in json.loads(body)["results"] if row.get("sequence", {}).get("value") == sequence] if status == 200 else []
    archived_accessions = {value for row in records for value in row.get("uniProtKBAccessions", ())}
    identifiers = {value.partition(".")[0] for value in archived_accessions}
    if UNIPROT_ID.fullmatch(identifier):
        identifiers.add(identifier)
    uniprot = []
    for accession in sorted(identifiers):
        entry_url = f"{UNIPROT}/{accession}.json"
        entry_status, entry_body, entry_release = get(entry_url, cache)
        record = json.loads(entry_body) if entry_status == 200 else {}
        description = record.get("proteinDescription", {})
        names = [description.get("recommendedName", {}), *description.get("alternativeNames", ()),
                 *description.get("submissionNames", ())]
        ecs = {ec["value"] for name in names for ec in name.get("ecNumbers", ())}
        reactions = [comment.get("reaction", {}) for comment in record.get("comments", ())
                     if comment.get("commentType") == "CATALYTIC ACTIVITY"]
        ecs.update(row["ecNumber"] for row in reactions if row.get("ecNumber"))
        rheas = {ref["id"] for row in reactions for ref in row.get("reactionCrossReferences", ())
                 if ref["database"] == "Rhea"}
        uniprot.append({"requested": accession, "accession": record.get("primaryAccession"), "url": entry_url,
                        "http_status": entry_status, "release": entry_release,
                        "same_sequence": record.get("sequence", {}).get("value") == sequence,
                        "current_sequence_length": record.get("sequence", {}).get("length"),
                        "inactive_reason": record.get("inactiveReason"),
                        "secondary_accessions": record.get("secondaryAccessions", []),
                        "ncbi_proteins": ncbi_protein_references(record), "entry_type": record.get("entryType"),
                        "ec": sorted(ecs), "rhea": sorted(rheas)})
    return {"uniparc": {"url": url, "release": release, "http_status": status,
                        "exact_sequence_records": [row["uniParcId"] for row in records],
                        "linked_uniprot_accessions": sorted(archived_accessions)},
            "uniprot": uniprot, "ncbi": ncbi_evidence(identifier, sequence, cache)}


def sequence_hits(snapshot, case, sequences):
    hits = {sequence: [] for sequence in sequences}
    for channel, expression in snapshot["routes"][case]:
        for row in snapshot["snapshots"][expression]["records"]:
            sequence = row["Sequence"]
            if sequence in hits:
                hits[sequence].append({"accession": row["Entry"], "channel": channel, "reviewed": row["Reviewed"],
                                       "excluded": exclusion_reason(row)})
    return hits


def miss_reason(old, current, before, after, mapping, releases_match):
    old_pass = [hit for hit in old if not hit["excluded"]]
    new_pass = [hit for hit in current if not hit["excluded"]]
    if old_pass:
        if new_pass:
            return "recovered_in_both"
        return "no_longer_recovered" if after["complete"] else "current_download_incomplete"
    if new_pass:
        if old:
            return "old_post_download_filter"
        if releases_match and any(
            not before["by_stage"][hit["channel"]]["complete"]
            and (hit["channel"] != "related_ec" or hit["reviewed"] == "reviewed") for hit in new_pass
        ):
            return "old_pagination_truncation"
        if all(hit["channel"] == "related_ec" and hit["reviewed"] != "reviewed" for hit in new_pass):
            return "old_reviewed_only_filter"
        return "recovered_after_query_or_coverage_change"
    if current:
        return "current_post_download_filter"
    if not after["complete"]:
        return "current_download_incomplete"
    if any(entry["same_sequence"] for entry in mapping["uniprot"]):
        return "exact_uniprot_entry_outside_query_scope"
    if mapping["uniparc"]["http_status"] != 200 or any(
        item["http_status"] not in {200, 404, 410} for item in mapping["uniprot"]
    ):
        return "identifier_mapping_not_resolved"
    if any(entry["http_status"] == 200 and entry["entry_type"] == "Inactive" for entry in mapping["uniprot"]):
        return "historical_uniprotkb_accession_inactive"
    if any(entry["http_status"] == 200 and entry["current_sequence_length"] for entry in mapping["uniprot"]):
        return "linked_current_uniprotkb_sequence_differs"
    if mapping["uniparc"]["exact_sequence_records"] or any(item.get("same_sequence") for item in mapping["ncbi"]):
        return "sequence_confirmed_outside_current_uniprotkb"
    if any(item["database"] == "NCBI Protein" and item["http_status"] == 200 for item in mapping["ncbi"]):
        return "reported_ncbi_protein_sequence_differs"
    return "no_exact_sequence_confirmed"


def summarize(result):
    stages = result["by_stage"]
    final = list(stages.values())[-1]["pool"]
    return {
        "complete": result["complete"], "unique_downloaded_accessions": result["unique_downloaded_accessions"],
        "unique_sequences": final["candidates"], "known_positives": final["known_actives"],
        "recovered_positives": final["retrieved_known_actives"], "known_positive_recall": final["known_active_recall"],
        "recall_is_lower_bound": not result["complete"],
        "channels": {channel: {name: stage[name] for name in ("source_hits", "downloaded", "complete", "page_count",
                                                           "reviewed", "unreviewed", "usable_entries", "download_error")}
                     for channel, stage in stages.items()},
        "exclusions": {channel: stage["excluded_records"] for channel, stage in stages.items()},
    }


def compare(before_path, after_path, cache):
    before, after = map(read_snapshot, (before_path, after_path))
    before_report = audit(before_path, 5, frozen=before)["cases"]
    after_report = audit(after_path, 5, frozen=after)["cases"]
    releases_match = bool(before["release"] and before["release"] == after["release"])
    mappings = {}
    cases = {}
    for case, (name, query, _) in TARGETS.items():
        panel, proteins = read_panel(name)
        observations = next(item["observations"] for item in panel["queries"] if item["id"] == query)
        positive = {accession: proteins[accession] for accession, label in observations.items() if label == "detected"}
        sequences = {row["sequence"] for row in positive.values()}
        old_hits, current_hits = (sequence_hits(snapshot, case, sequences) for snapshot in (before, after))
        unresolved = {fingerprint(row["sequence"]): row for row in positive.values()
                      if fingerprint(row["sequence"]) not in mappings}
        with ThreadPoolExecutor(max_workers=2) as pool:
            mappings.update(zip(unresolved, pool.map(lambda row: mapping_evidence(row, cache), unresolved.values()), strict=True))
        checks = []
        for accession, protein in positive.items():
            sequence = protein["sequence"]
            old, current = old_hits[sequence], current_hits[sequence]
            mapping = mappings[fingerprint(sequence)]
            checks.append({"assay_accession": accession, "reported_source_accession": protein["source_accession"],
                           "family": protein["family"], "sequence_sha256": fingerprint(sequence),
                           "before_matches": old, "after_matches": current, "identifier_evidence": mapping,
                           "finding": miss_reason(old, current, before_report[case], after_report[case], mapping, releases_match)})
        cases[case] = {"scope": after_report[case]["scope"], "before": summarize(before_report[case]),
                       "after": summarize(after_report[case]), "known_positive_checks": checks}
    return {"before_snapshot_sha256": digest(before_path), "after_snapshot_sha256": digest(after_path),
            "before_release": before["release"], "after_release": after["release"],
            "same_catalogue_release": releases_match, "complete": after["complete"],
            "protocol": "Queries fixed before outcome matching. Checksum and accession lookups are only used for diagnostics.",
            "cases": cases}


def name_search_audit():
    from .pipeline import read_candidate, verified_snapshot

    name = "ethyl acetate hydrolase"
    seed_path, job = accession_job(name)
    receipt = fetch(*job)
    if not receipt["complete"]:
        raise ValueError("Expanded name query did not complete")
    expanded = verified_snapshot(seed_path)["results"]
    old_url = uniprot_search(f'reviewed:true AND protein_name:"{name}"', 6)
    legacy = collect_pages(old_url, RAW / "uniprot_pages", "application/json", json_records,
                           lambda row: row["primaryAccession"])
    if not legacy["complete"] or legacy["release"] != receipt["release"]:
        raise ValueError("Name-query baseline is incomplete or at a different release")

    def describe(records):
        accepted = [row for entry in records if (row := read_candidate(entry, {"rhea": []}, {}, "name_query"))]
        reviewed = sum("Swiss-Prot" in row.get("entryType", "") for row in records)
        return {"downloaded": len(records), "reviewed": reviewed, "unreviewed": len(records) - reviewed,
                "retained_accessions": len(accepted), "retained_sequences": len({row["sequence"] for row in accepted}),
                "retained_different_primary_name": sum(row["name"].casefold() != name for row in accepted)}

    return {"before": {"query_url": old_url, "database_matches": legacy["total"], **describe(legacy["records"][:6])},
            "after": {"query_url": receipt["requested_url"], **describe(expanded)}, "release": receipt["release"]}


def cds_disagreement(protein, mapping, cache):
    nucleotide = next((item for item in mapping["ncbi"] if item["database"] == "NCBI Nucleotide"), None)
    protein_record = next((item for item in mapping["ncbi"] if item["database"] == "NCBI Protein" and item["http_status"] == 200), None)
    if not nucleotide or not protein_record or any(item.get("same_sequence") for item in mapping["ncbi"]):
        return None
    _, genbank, _ = get(nucleotide["url"], cache)
    _, fasta, _ = get(protein_record["url"], cache)
    reference = "".join(fasta.splitlines()[1:]).removesuffix("*")
    lab = protein["sequence"]
    translation = re.search(r'/translation="([^"]+)"', genbank)
    translated = "".join(translation[1].split()) if translation else None
    variants = ([{"position": offset, "assay": a, "ncbi": b} for offset, (a, b) in
                 enumerate(zip(lab, reference, strict=True), 1) if a != b] if len(lab) == len(reference) else None)
    return {"assay_length": len(lab), "ncbi_length": len(reference), "substitutions": variants,
            "cds_translation_equals_ncbi_protein": translated == reference if translated else None,
            "nucleotide": nucleotide["accession"], "protein": protein_record["accession"],
            "nucleotide_url": nucleotide["url"], "protein_url": protein_record["url"]}


def ncbi_index_audit(checks, channels):
    accessions = sorted({row["accession"] for check in checks for row in check["identifier_evidence"]["ncbi"]
                         if row["database"] == "NCBI Protein" and (row.get("same_sequence") or check["cds_disagreement"])})
    selector = " OR ".join(f'"{accession}"[Accession]' for accession in accessions)
    conditions = {"ncbi_index": f"({selector})"}
    conditions.update({name: f'({record["query"]}) AND ({selector})' for name, record in channels.items()})
    results = {}
    for name, condition in conditions.items():
        url = EUTILS + "esearch.fcgi?" + urlencode(
            {"db": "protein", "term": condition, "retmode": "json", "idtype": "acc", "retmax": len(accessions) + 10,
             "tool": "enzyme_miner"})
        try:
            raw = json.loads(ncbi_request(url, "application/json"))["esearchresult"]
            results[name] = {"query": condition, "records": raw["idlist"], "matches": int(raw["count"]),
                             "complete": len(raw["idlist"]) == int(raw["count"])}
        except (OSError, ValueError, KeyError) as error:
            results[name] = {"query": condition, "complete": False, "error": str(error)}
    return results


def mixed_pool_audit(path, cache, *, verify_workbook=False):
    from .pipeline import verified_snapshot

    pool = json.loads(path.read_bytes())
    if pool["reaction"].casefold() not in {"rhea:58149", "rhea:58148"}:
        raise ValueError("This historical audit expects the ethyl acetate hydrolysis reaction")
    coverage = pool["coverage"]
    if coverage["ncbi_search_complete"] is not True or not coverage["retrieval_complete"]:
        raise ValueError("Publish a complete catalogue comparison only after both sources complete")
    doc = verified_snapshot(RAW / coverage["ncbi_evidence_file"])
    archive_records = doc.get("sequence_archive_records", {})
    panel_name, query_id, _ = TARGETS["ethyl_acetate"]
    panel, proteins = read_panel(panel_name)
    if verify_workbook:
        from .screening_panels import PANELS, WORKBOOK, build_esterase_panel

        if build_esterase_panel(WORKBOOK) != json.loads(PANELS[panel_name].read_bytes()):
            raise ValueError("Original supporting workbook did not rebuild the frozen panel")
    query = next(row for row in panel["queries"] if row["id"] == query_id)
    candidates = {row["sequence"]: row for row in pool["candidates"]}
    if len(candidates) != len(pool["candidates"]):
        raise ValueError("Candidate pool contains duplicate sequences")
    positive_checks = []
    versioned_candidates = {accession: row for row in pool["candidates"] for accession in row["ncbi_exact_sequence"]}
    for accession, label in query["observations"].items():
        if label != "detected":
            continue
        protein = proteins[accession]
        mapping = mapping_evidence(protein, cache)
        match = candidates.get(protein["sequence"])
        comparison = cds_disagreement(protein, mapping, cache)
        if comparison and (variant := versioned_candidates.get(comparison["protein"])):
            comparison.update(retrieved_assay_disagreeing_variant=variant["accession"],
                              predicted_properties=sorted(variant["performance"]))
        positive_checks.append({"assay_accession": accession, "reported_source_accession": protein["source_accession"],
                                "assay_sequence_sha256": fingerprint(protein["sequence"]),
                                "identifier_evidence": mapping,
                                "retrieved_candidate": match["accession"] if match else None,
                                "retrieved_evidence": match["retrieval_evidence"] if match else [],
                                "retrieved_archive": [archive_records[identifier] for identifier in sorted({
                                    item["uniparc_id"] for item in match["retrieval_evidence"]
                                    if item.get("uniparc_id") in archive_records})] if match else [],
                                "predicted_properties": sorted(match["performance"]) if match else [],
                                "cds_disagreement": comparison})
    ncbi_candidates = [row for row in candidates.values() if row["source"].startswith("https://www.ncbi.nlm.nih.gov/protein/")]
    channels = {}
    for name, status in coverage["ncbi_independent_channels"].items():
        retrieved = [row for row in candidates.values()
                     if any(name in item.get("channels", ()) for item in row["retrieval_evidence"])]
        channels[name] = {**status, "retained_unique_sequences": len(retrieved),
                          "ncbi_unique_sequences": sum(row["source"].startswith("https://www.ncbi.nlm.nih.gov/protein/")
                                                       for row in retrieved)}
    statuses = coverage["ncbi_mapping_statuses"]
    resolved = sum(statuses.get(key, 0) for key in ("same_sequence", "different_sequence", "uniprot_sequence_missing"))
    different = [item for item in doc["mappings"] if item["status"] == "different_sequence"]
    recovered = sum(row["retrieved_candidate"] is not None for row in positive_checks)
    step = pool["resolved_step"]
    baseline_terms = [*(f"ec:{ec}" for ec in dict.fromkeys([*step["lookup"], *step["ec"]])),
                      *(f"rhea:{identifier}" for identifier in step["rhea"])]
    before_url = uniprot_search(f"({' OR '.join(baseline_terms)}) AND NOT taxonomy_id:10239", 500)
    before = collect_pages(before_url, RAW / "uniprot_pages", "application/json", json_records,
                           lambda row: row["primaryAccession"])
    if not before["complete"] or before["release"] != coverage["uniprot_release"]:
        raise ValueError("Rhea and EC baseline is incomplete or uses a different release")
    before_reviewed = sum("Swiss-Prot" in row.get("entryType", "") for row in before["records"])
    return {"validation_type": "real_api_and_local_model_inference", "blind_pool_sha256": digest(path),
            "target": pool["reaction"], "historical_assay_doi": panel["source"]["doi"],
            "historical_assay_workbook_sha256": panel["source"]["workbook_mirror_sha256"],
            "historical_panel_rebuilt_from_original_workbook": verify_workbook,
            "uniprot_release": coverage["uniprot_release"], "uniprot_query_url": coverage["query_url"],
            "old_production_uniprot": {"query_url": before_url, "reviewed": before_reviewed,
                                       "unreviewed": before["total"] - before_reviewed, "downloaded": before["total"]},
            "reviewed": coverage["reviewed"], "unreviewed": coverage["unreviewed"],
            "uniprot_downloaded": coverage["downloaded"], "name_search": name_search_audit(),
            "candidate_count": len(candidates), "ncbi_unique_sequences_added": coverage["ncbi_unique_sequences_added"],
            "ncbi_archive_lookup": coverage["ncbi_sequence_archive_lookup"], "ncbi_channels": channels,
            "post_freeze_ncbi_index_checks": ncbi_index_audit(positive_checks, channels),
            "mapping": {"links": len(doc["mappings"]), "resolved": resolved, "status_counts": statuses,
                        "different_sequence_records": different,
                        "unresolved_records": [item for item in doc["mappings"] if not item["protein"]]},
            "prediction": pool["prediction"], "ncbi_candidate_predictions": {
                metric: sum(metric in row["performance"] for row in ncbi_candidates)
                for metric in ("kcat", "tm", "solubility")},
            "known_positives": len(positive_checks), "recovered_positives": recovered,
            "recall": recovered / len(positive_checks), "known_positive_checks": positive_checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, default=WORK / "uniprot_retrieval_snapshot.json")
    parser.add_argument("--after", type=Path, default=COMPLETE_SNAPSHOT)
    parser.add_argument("--cache", type=Path, default=WORK / "positive_mapping_cache")
    parser.add_argument("--pool", type=Path, help="Audit a mixed production candidate pool frozen before viewing labels")
    parser.add_argument("--verify-workbook", action="store_true", help="Rebuild the esterase panel from the primary supplement")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    report = (mixed_pool_audit(args.pool, args.cache, verify_workbook=args.verify_workbook)
              if args.pool else compare(args.before, args.after, args.cache))
    path = args.out or WORK / ("ncbi_retrieval_validation.json" if args.pool else "uniprot_retrieval_comparison.json")
    write_json(path, report)


if __name__ == "__main__":
    main()
