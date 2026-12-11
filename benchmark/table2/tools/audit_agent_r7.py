"""Audit the agent ranker on Table 2 pools and replay coverage-first pilot selection."""

from collections import Counter
import argparse
from statistics import mean

import numpy as np
from rdkit import RDLogger

from ablate_retrieval_channels import OUT as ABLATION, frozen_evidence
from enzyme_miner.mining_ranking import rank_scores
from enzyme_miner.mining_selector import OPTIONS, selector_features
from explore_retrieval_routing import OUTPUT, frozen_queries
from sync_cpu_results import DATASETS
from table2_files import read, write


NAMES = ("recall_at_10", "reciprocal_rank", "recall_at_100")


def audit_ranker(dataset, heldout, adaptive=None):
    prepared = frozen_evidence(dataset)
    reference = {row["query_index"]: row for row in heldout}
    if dataset in {"D01", "D02", "D04"}:
        sample = set(np.linspace(0, len(heldout) - 1, 24, dtype=int))
        seen = set()
        for i, row in enumerate(heldout):
            if row["split"] not in seen:
                sample.add(i)
                seen.add(row["split"])
    else:
        sample = set(range(len(heldout)))

    checked = 0
    for i, (identity, evidence, _, keys, predictions, known) in enumerate(frozen_queries(prepared, dataset)):
        if i not in sample:
            continue
        expected = reference[identity["query_index"]]
        selected = (expected["held_out_selection"]["pilot_only"] if adaptive is None
                    else adaptive[identity["query_index"]]["selected"])
        pool = set(keys)
        scores = {name: {key: value for key, value in evidence[name].items() if key in pool}
                  for name in ("R0", "R1", "R2", "R3")}
        scores["R4"] = {key: float(score) for key, score in zip(keys, predictions, strict=True)}
        if adaptive is not None and not np.allclose(selector_features(scores), expected["features"], rtol=1e-12, atol=1e-14):
            raise ValueError(f"Runtime selector features disagree on {dataset}, {i}")
        original = rank_scores(scores)
        reranked = rank_scores(scores, OPTIONS[selected])
        assert {row["sequence_id"] for row in original["ranking"]} == {
            row["sequence_id"] for row in reranked["ranking"]}
        for key, result in (("R7", original), (selected, reranked)):
            positions = [row["rank"] for row in result["ranking"] if row["sequence_id"] in known]
            measured = [sum(rank <= 10 for rank in positions) / len(known),
                        1 / min(positions) if positions else None, len(positions) / len(known)]
            for actual, value in zip(measured, expected["strategies"][key], strict=True):
                assert value <= 0.01 if actual is None else abs(actual - value) < 1e-12, (dataset, i, key, measured)
        checked += 1
    assert checked == len(sample)
    return checked


def coverage_first(rows):
    options = tuple(rows[0]["strategies"])
    values = np.array([[row["strategies"][key] for key in options] for row in rows])
    reaction_groups = {row["reaction_group"] for row in rows}
    chosen = np.zeros(len(rows), dtype=int)
    if len(reaction_groups) >= 20:
        folds = np.array([int(row["reaction_group"][:16], 16) % 5 for row in rows])
        for fold in range(5):
            test, train = folds == fold, folds != fold
            if not test.any() or len({row["reaction_group"] for row, take in zip(rows, train) if take}) < 12:
                continue
            average = values[train].mean(axis=0)
            valid = (average[:, 2] - average[0, 2] >= 0.005) & (average[:, 0] >= average[0, 0] - 0.005)
            if valid.any():
                chosen[test] = int(np.argmax(np.where(valid, average[:, 2], -np.inf)))
    result = values[np.arange(len(rows)), chosen]
    return {"queries": len(rows), "strategies": dict(Counter(options[i] for i in chosen)),
            "scores": dict(zip(NAMES, result.mean(axis=0).tolist())),
            "baseline": dict(zip(NAMES, values[:, 0, :].mean(axis=0).tolist()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adaptive", action="store_true", help="Check runtime features and ranks for adaptive holdout selections")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    grouped = {key: [] for key in DATASETS}
    for row in read(OUTPUT / "shared_protected_held_out_queries.json.gz"):
        grouped[row["dataset"]].append(row)
    if args.adaptive:
        prediction = {key: {} for key in DATASETS}
        for row in read(OUTPUT / "adaptive_selector_queries.json.gz"):
            prediction[row["dataset"]][row["query_index"]] = row
        checked = {}
        for dataset in DATASETS:
            checked[dataset] = audit_ranker(dataset, grouped[dataset], prediction[dataset])
            print(dataset, checked[dataset], flush=True)
        write(OUTPUT / "adaptive_runtime_replay.json", {"total": sum(checked.values()), "datasets": checked})
        return
    summary = read(OUTPUT / "summary.json")["shared_protected"]["datasets"]
    result = {}
    for dataset in DATASETS:
        replay = audit_ranker(dataset, grouped[dataset])
        unrestricted = read(OUTPUT / dataset / "queries.json.gz")["shared"]
        coverage = coverage_first(unrestricted)
        single = read(ABLATION / dataset / "summary.json")["shared"]["scores"]
        result[dataset] = {"runtime_queries_replayed": replay,
                           "r7_original": summary[dataset]["fixed"]["R7"],
                           "r7_protected": summary[dataset]["policies"]["pilot_only"]["scores"],
                           "strongest_single": {metric: {"method": (method := max((f"R{i}" for i in range(5)),
                                                       key=lambda key: single[key][metric])), "value": single[method][metric]}
                                                for metric in NAMES}, "coverage_first": coverage}
        print(dataset, replay, coverage["strategies"], flush=True)
    macro = {field: {metric: mean(row[field][metric] for row in result.values()) for metric in NAMES}
             for field in ("r7_original", "r7_protected")}
    write(OUTPUT / "agent_table2.json", {"runtime_queries_replayed": sum(row["runtime_queries_replayed"] for row in result.values()),
                                        "macro": macro, "datasets": result})


if __name__ == "__main__":
    main()
