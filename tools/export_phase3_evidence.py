"""Export audited industrial reaction evidence and the unified D-lyxose candidate set."""

import argparse
import gzip
import json
from pathlib import Path

from enzyme_miner.benchmarks import fingerprint
from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.sources import ROOT, digest, write_json


def links(output, identifier):
    annotation = output / "annotation" / identifier / "candidates.json"
    homology = output / "homology" / identifier / "status.json"
    rows = read_json(annotation)
    candidate_links = []
    for row in rows:
        if not row.get("exact_reaction_annotation") or row.get("opposite_direction_only"):
            continue
        source = row.get("source") or ""
        pubmed = [str(number) for number in row.get("pubmed", ()) if str(number).isdigit()]
        candidate_links.append({"accession": row["accession"], "sequence_sha256": row["sequence_id"],
                                "uniprot": row["accession"] if "uniprot.org/uniprotkb/" in source else None,
                                "ncbi_ids": sorted(set(row.get("ncbi", ()))), "ec": row.get("ec", []),
                                "source_url": source, "pubmed_entry_links": [f"https://pubmed.ncbi.nlm.nih.gov/{number}/"
                                                                             for number in pubmed],
                                "literature_evidence": "linked_from_protein_record", "annotation": row["retrieval_evidence"]})
    refs = [{key: entry[key] for key in ("accession", "publication", "reference_reaction", "catalytic_annotations")
             if key in entry} for entry in read_json(homology).get("seeds", {}).values()]
    return {"rhea": f"RHEA:{identifier}", "rhea_url": f"https://www.rhea-db.org/rhea/{identifier}",
            "annotation_source_sha256": digest(annotation), "reference_status_sha256": digest(homology),
            "exact_annotation_links": candidate_links, "independent_reference_literature": refs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", type=Path, required=True, help="Verified D-lyxose CLI result.json")
    parser.add_argument("--regression", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = read_json(args.result)["multichannel"]
    if not result["complete"] or result["reaction"]["rhea_direction"] != "14202" or result["channels"]["ezhit"]["prediction_reused"] != 14072:
        raise ValueError("The CLI receipt does not establish D-lyxose regression and reuse")
    args.output.mkdir(parents=True, exist_ok=True)
    union = result["union"]
    expected = set().union(*(set(row["sequence_id"] for row in channel["candidates"]) for channel in result["channels"].values()))
    if (expected != {item["sequence_id"] for item in union} or len(union) != len(expected) or
            any(item["sequence_id"] != fingerprint(item["sequence"]) or not item["source_records"] for item in union)):
        raise ValueError("The merged evidence and the original channel candidates do not agree")
    target = args.output / "lyxose_union.json.gz"
    with gzip.open(target, "wt", encoding="utf-8") as handle:
        json.dump(union, handle, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    evidence = [links(args.regression, key) for key in ("30680", "58149")]
    evidence.append(links(ROOT / result["artifact_directory"], "14202"))
    write_json(args.output / "industrial_reaction_evidence.json", evidence)
    write_json(args.output / "lyxose_union_receipt.json", {"complete": True, "union_candidates": len(union),
               "sha256": digest(target), "with_model_evidence": sum("ezhit" in row["channel_evidence"] for row in union),
               "with_uniprot_source": sum(bool(row["identifiers"]["UniProtKB"]) for row in union),
               "with_refseq_source": sum(bool(row["identifiers"]["RefSeq"]) for row in union),
               "nonevaluated_activity": True})
    print(f"Verified {len(union)} unified candidate records")


if __name__ == "__main__":
    main()
