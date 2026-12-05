"""Audit released retrieval runs separately from the original EzHit benchmark."""

import argparse
from pathlib import Path

from .benchmarks import fingerprint
from .compatibility.inputs import read_json
from .ezhit_full_worker import read_library
from .retrieval_acceptance import positives_for
from .sources import ROOT, digest, write_json


TOP_K = (10, 50, 100, 500)
ASSAYS = {"30680": "cellobiose", "58149": "ethyl_acetate"}
METHODS = {"R0-Fixed": "annotation", "R1": "reaction_similarity", "R2": "homology", "R3-cache-subset": "ezhit"}


def frozen_channel(work, channel, target):
    path = work / channel / target
    status = read_json(path / "status.json")
    candidate = path / "candidates.json"
    if digest(candidate) != status["candidate_sha256"]:
        raise ValueError(f"Changed candidate result for {channel} {target}")
    return status, {row["sequence_id"] for row in read_json(candidate)}


def fixed_ezhit_metrics(work, library_path, target, positives):
    library, checksum = read_library(library_path)
    proteins = library["proteins"]
    path = work / "ezhit" / target
    receipt = read_json(path / "status.json")
    scores_path = path / "scores.json"
    if digest(scores_path) != receipt["scores_sha256"]:
        raise ValueError("Changed EzHit score export")
    scores = read_json(scores_path)
    if not receipt["complete"] or scores.keys() != proteins.keys():
        raise ValueError("The fixed-panel score export does not cover the entire frozen single-strain library")
    missing = sorted(set(positives) - proteins.keys())
    report = {"run": "R3-full", "sequence_mode": receipt["sequence_mode"], "library_sha256": checksum,
              "library_sequences": len(proteins), "known_positives": len(positives), "positives_present": len(positives) - len(missing),
              "assay_accessions_absent_from_library": [positives[key] for key in missing],
              "predictions_executed_here": False, "threshold_applied": False}
    if missing or not positives:
        return {**report, "status": "not_evaluable_positive_absent", "recall_at_k": None, "mrr": None}
    ordered = sorted(scores, key=lambda key: (-scores[key]["probability"], key))
    ranks = [rank for rank, key in enumerate(ordered, 1) if key in positives]
    return {**report, "status": "evaluated_fixed_single_strain", "positive_ranks": ranks,
            "recall_at_k": {str(k): sum(rank <= k for rank in ranks) / len(positives) for k in TOP_K},
            "mrr": 1 / min(ranks) if ranks else 0}


def benchmark(multispecies, multispecies_library, baseline, baseline_library):
    library, library_hash = read_library(multispecies_library)
    universe = library["proteins"].keys()
    report = {"frozen_multispecies_sha256": library_hash, "frozen_multispecies_sequences": len(universe), "targets": {}}
    for target, assay in ASSAYS.items():
        outputs = {method: frozen_channel(multispecies, channel, target) for method, channel in METHODS.items()}
        positives = {fingerprint(row["sequence"]): accession for accession, row in positives_for(assay).items()}
        eligible = set(positives) & universe
        method_results, gathered = {}, {}
        for method, (status, hits) in outputs.items():
            inside = hits & universe
            gathered[method] = inside
            method_results[method] = {"status": status["status"], "provider_candidates": len(hits),
                                      "in_library_candidates": len(inside), "seconds": status.get("elapsed_seconds"),
                                      "known_positive_hits_in_library": sorted(positives[key] for key in inside & eligible)}
        for method, inside in gathered.items():
            others = set().union(*(hits for key, hits in gathered.items() if key != method))
            method_results[method]["unique_in_library_candidates"] = len(inside - others)
        union = set().union(*gathered.values())
        method_results["R6"] = {"status": "candidate_set_audit", "in_library_candidates": len(union),
                                "known_positive_hits_in_library": sorted(positives[key] for key in union & eligible)}
        for method in ("R0", "R3", "R4", "R5"):
            method_results[method] = {"status": "not_run_in_shared_scope"}
        report["targets"][target] = {
            "assay": assay, "known_positives": len(positives), "positives_naturally_present": len(eligible),
            "assay_accessions_absent_from_library": sorted(positives[key] for key in set(positives) - eligible),
            "open_retrieval": {"status": "engineering_audit_only", "methods": method_results,
                               "rank_metrics": None, "candidate_pool_unified_reranking": False},
            "fixed_rank": fixed_ezhit_metrics(baseline, baseline_library, target, positives),
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    base = ROOT / "results" / "phase3_integration"
    parser.add_argument("--multispecies", type=Path, default=base / "multispecies")
    parser.add_argument("--multispecies-library", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, default=base)
    parser.add_argument("--baseline-library", type=Path, default=ROOT / "experiments" / "ezhit_full_protein_library.json.gz")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    write_json(args.output, benchmark(args.multispecies, args.multispecies_library, args.baseline, args.baseline_library))


if __name__ == "__main__":
    main()
