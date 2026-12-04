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
from .screening import read_panel
from .screening_retrieval import COMPLETE_SNAPSHOT, TARGETS, WORK, audit, exclusion_reason, read_snapshot
from .seeds import UNIPROT_ID
from .sources import UNIPROT, digest, ncbi_protein_references, write_json
from .uniprot_paging import request_page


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
    if any(entry["http_status"] == 200 for entry in mapping["uniprot"]):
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, default=WORK / "uniprot_retrieval_snapshot.json")
    parser.add_argument("--after", type=Path, default=COMPLETE_SNAPSHOT)
    parser.add_argument("--cache", type=Path, default=WORK / "positive_mapping_cache")
    parser.add_argument("--out", type=Path, default=WORK / "uniprot_retrieval_comparison.json")
    args = parser.parse_args()
    write_json(args.out, compare(args.before, args.after, args.cache))


if __name__ == "__main__":
    main()
