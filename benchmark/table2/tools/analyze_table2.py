"""Audit benchmark coverage and compare retrieval channels on R7's exact pools."""

from collections import Counter, defaultdict
from hashlib import file_digest
from itertools import chain
from pathlib import Path
from statistics import mean

import numpy as np

from run_mmseqs_panels import rank_metrics
from run_r7_extensions import INPUT_FILES, shared_rows
from sync_cpu_results import EXCLUDED_DATASETS
from table2_files import read, write


ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "runs"
STAGE = RUNS / "gpu_preparation"
PUBLIC = ("D01", "D02", "D03", "D04")
MEASURES = ("recall_at_10", "recall_at_100", "reciprocal_rank")


def digest(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def matched_public(dataset):
    fusion = RUNS / "gpu_formal/R7" / dataset
    fusion_result = read(fusion / "summary.json")
    scope = STAGE / "R7" / dataset
    receipt = read(scope / "shared_scope_receipt.json")
    frozen = scope / receipt.get("file", "shared_scope.json.gz")
    model_inputs = STAGE / "R4" / dataset
    model_output = RUNS / "gpu_formal/R4" / dataset
    subset = fusion_result["ezhit_scope"] == "shared subset"
    if subset:
        model_inputs = STAGE / "R4/fusion_subsets" / dataset
        model_output = RUNS / "cpu_supplemental/R4_fusion_subsets" / dataset
    scores_path = model_output / "pair_scores.npy"
    checked = {"shared_scope": frozen, "ezhit_contract": model_output / "input_contract.json",
               "ezhit_scores": scores_path}
    assert all(digest(path) == fusion_result["fusion_inputs"][source] for source, path in checked.items()), dataset
    assert digest(fusion / "per_query.json") == fusion_result["per_query_sha256"], dataset
    contract = read(model_output / "input_contract.json")
    assert all(digest(model_inputs / name) == contract[name] for name in INPUT_FILES), dataset
    proteins, queries, pools, features = (read(model_inputs / name) for name in INPUT_FILES)
    scores = np.load(scores_path, mmap_mode="r", allow_pickle=False)
    by_query, offset = {}, 0
    for i, row in enumerate(queries):
        if row["reaction"] in features["row"]:
            pool = pools[row["pool"]]
            by_query[row["query_index"] if subset else i] = offset, row["pool"]
            offset += len(pool)
    assert offset == len(scores), dataset

    prepared_pools = {}
    for pool_id, pool in enumerate(pools):
        keys = [proteins[i][0] for i in pool]
        prepared_pools[pool_id] = keys, {key: i for i, key in enumerate(keys)}
    results = defaultdict(list)
    for shared, fused in zip(shared_rows(frozen), read(fusion / "per_query.json"), strict=True):
        assert (shared["split"], shared["query"]) == (fused["split"], fused["query"]), dataset
        start, pool_id = by_query[shared["query_index"]]
        keys, positions = prepared_pools[pool_id]
        positives = set(shared["positive_ids"])
        assert len(positives) == fused["known_positive"] > 0, dataset
        row = scores[start:start + len(keys)]
        if "candidate_ids" in shared:
            allowed = set(shared["candidate_ids"])
            assert positives <= allowed and len(allowed) == fused["candidate_pool"], dataset
            subset_scores = row[[positions[key] for key in allowed]]
        else:
            excluded = sorted(positions[key] for key in shared["references"] if key in positions)
            assert not positives.intersection(shared["references"]), dataset
            assert len(keys) - len(excluded) == fused["candidate_pool"], dataset
            subset_scores = np.delete(row, excluded) if excluded else row
        ordered = np.sort(subset_scores)
        positive_scores = row[[positions[key] for key in positives]]
        ranks = len(ordered) - np.searchsorted(ordered, positive_scores, side="left")
        results["R4"].append({"recall_at_10": float(np.mean(ranks <= 10)),
                              "recall_at_100": float(np.mean(ranks <= 100)),
                              "reciprocal_rank": 1 / int(ranks.min())})
        for method in ("R0", "R1", "R2", "R3"):
            results[method].append(rank_metrics(shared[method], positives, fused["candidate_pool"]))
        results["R7"].append(fused)
    assert len(results["R7"]) == fusion_result["queries"], dataset
    return {"queries": len(results["R7"]),
            "pairs": sum(row["candidate_pool"] for row in results["R7"]),
            "candidate_pool_le_100": sum(row["candidate_pool"] <= 100 for row in results["R7"]),
            "scores": {method: {metric: mean(row[metric] for row in rows) for metric in MEASURES}
                       for method, rows in sorted(results.items())}}


def coverage():
    counts = Counter()
    methods = {}
    for path in sorted(chain((RUNS / "cpu_formal").glob("R[0-3]/*/summary.json"),
                             (RUNS / "gpu_formal").glob("R[457]/*/summary.json"))):
        report = read(path)
        method, dataset = path.parent.parent.name, report["dataset"]
        if dataset in EXCLUDED_DATASETS:
            continue
        counts["evaluated_cells"] += 1
        if report.get("recall_at_100") is None:
            counts["continuous_cells"] += 1
            continue
        counts["recall_cells"] += 1
        if report["recall_at_100"] == 1:
            counts["perfect_recall_cells"] += 1
        rows = read(path.parent / "per_query.json")
        pool_sizes = [row.get("candidate_pool") for row in rows]
        small = sum(size is not None and size <= 100 for size in pool_sizes)
        if pool_sizes and small == len(pool_sizes):
            counts["all_queries_pool_le_100"] += 1
            if report["recall_at_100"] == 1:
                counts["perfect_recall_all_queries_pool_le_100"] += 1
        methods[f"{method}/{dataset}"] = {"queries": len(rows), "pool_sizes_reported": sum(s is not None for s in pool_sizes),
                                           "pool_le_100": small, "recall_at_100": report["recall_at_100"]}
    return {"counts": dict(counts), "cells": methods}


def main():
    matched = {}
    for dataset in PUBLIC:
        matched[dataset] = matched_public(dataset)
        print(dataset, matched[dataset], flush=True)
    counts = coverage()
    print("coverage", counts["counts"], flush=True)
    write(ROOT / "manifests/table2_result_analysis.json", {"matched_public": matched, "coverage": counts})


if __name__ == "__main__":
    main()
