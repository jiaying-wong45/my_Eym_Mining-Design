"""Test sharper fusion and query-level evidence about conflicting first choices."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np

from sync_cpu_results import DATASETS
from table2_files import read, write


OUTPUT = Path(__file__).resolve().parents[1] / "runs" / "retrieval_routing"
ROOT = OUTPUT / "refinement"
CHANNELS = ("R0", "R1", "R2", "R3", "R4")
NEW = ("balanced_front", "sequence_front", "ezhit_front", "consensus_bonus", "confidence_weighted")
METRICS = ("recall_at_10", "reciprocal_rank", "recall_at_100")
SHARED = "shared_protected_held_out_queries.json.gz"


def first_margin(values):
    if len(values) < 2:
        return 0.0
    second, best = np.partition(values, len(values) - 2)[-2:]
    scale = max(abs(float(best)), 1e-8)
    return float((best - second) / scale)


def top_group(values):
    best = values.max()
    return set(np.flatnonzero(values == best)) if best > 0 else set()


def rank_at_offset(values, offset):
    out = np.zeros_like(values)
    valid = values > 0
    out[valid] = 1 / (offset + np.rint(1 / values[valid] - 60))
    return out


def new_evidence(channels, raw, baseline):
    gaps = [first_margin(raw[name]) for name in CHANNELS]
    heads = [top_group(channels[name]) for name in CHANNELS] + [top_group(baseline)]
    agreement = [len(a & b) / len(a | b) if a or b else 0.0 for a, b in combinations(heads, 2)]
    unique_winners = [len(group) == 1 for group in heads]
    a, b, c, d, e = (rank_at_offset(channels[name], 2) for name in CHANNELS)
    a10, b10, c10, d10, e10 = (rank_at_offset(channels[name], 10) for name in CHANNELS)
    homology10 = np.maximum(c10, d10)
    choices = {
        "balanced_front": 0.5 * a + 0.5 * b + np.maximum(c, d) + e,
        "sequence_front": 0.35 * a + 0.35 * b + np.maximum(2.25 * c, d) + e,
        "ezhit_front": 0.35 * a + 0.35 * b + np.maximum(c, d) + 2.25 * e,
        "consensus_bonus": a10 + b10 + homology10 + e10 + 2 * np.minimum(homology10, e10),
        "confidence_weighted": 0.5 * a10 + 0.75 * b10 + np.maximum((1 + 2 * gaps[2]) * c10, (1 + 2 * gaps[3]) * d10)
                               + (1 + 2 * gaps[4]) * e10,
    }
    return (*gaps, *agreement, *unique_winners), choices


def prepare(dataset, frozen):
    from ablate_retrieval_channels import contributions, frozen_evidence
    from explore_retrieval_routing import frozen_queries, preserve_top100

    queries = {row["query_index"]: row for row in frozen if row["dataset"] == dataset}
    result = []
    for identity, evidence, previous, keys, predictions, known in frozen_queries(frozen_evidence(dataset), dataset):
        frozen_row = queries.pop(identity["query_index"])
        channels, positions = contributions(keys, predictions, evidence)
        raw = {name: np.asarray([value for key, value in evidence[name].items() if key in positions], dtype=float)
               for name in CHANNELS[:-1]}
        raw["R4"] = predictions.astype(float, copy=False)
        a, b, c, d, e = (channels[name] for name in CHANNELS)
        baseline = a + b + np.maximum(c, d) + e
        features, new_scores = new_evidence(channels, raw, baseline)
        reference = [previous[name] for name in METRICS]
        protected = preserve_top100({"R7": baseline, **new_scores}, [positions[key] for key in known], reference)
        if not np.allclose(protected.pop("R7"), frozen_row["strategies"]["R7"], atol=1e-14):
            raise ValueError(f"Original R7 differs on {dataset}, {identity['query_index']}")
        result.append({**frozen_row, "additional_features": features, "strategies": {**frozen_row["strategies"], **protected}})
    if queries:
        raise ValueError(f"Frozen rows missing in {dataset}")
    write(ROOT / f"{dataset}.json.gz", result)
    print(dataset, len(result), flush=True)


def study_groups():
    old = read(OUTPUT / "summary.json")["shared_protected"]
    return {dataset: fold["study"] for fold in old["external_study_folds"] for dataset in fold["test_datasets"]}


def compare(data, evaluations):
    from sklearn.tree import DecisionTreeRegressor

    studies = study_groups()
    datasets = np.array([row["dataset"] for row in data])
    groups = np.array([studies[dataset] for dataset in datasets])
    reactions = np.array([row["reaction_group"] for row in data])
    features = np.array([row["features"] + row["additional_features"] for row in data])
    features[:, 0] = np.log1p(features[:, 0])
    options = list(data[0]["strategies"])
    indices = {name: i for i, name in enumerate(options)}
    matrix = np.array([[row["strategies"][name] for name in options] for row in data])
    if len(evaluations) != len(data):
        raise ValueError("Previous held-out choices are required")
    joined = {(row["dataset"], row["query_index"]): row for row in evaluations}
    previous = [joined[row["dataset"], row["query_index"]] for row in data]
    local = np.array([row["used_local_calibration"] for row in previous])
    base = np.array([indices[row["selected"]] for row in previous])
    target = matrix[:, :, :2] - matrix[:, :1, :2]
    policies = {"rich_depth2": (2, len(options) - len(NEW), False),
                "extended_depth2": (2, len(options), False),
                "extended_depth3": (3, len(options), False),
                "guarded_challenger": (2, len(options), True)}
    selected = {name: base.copy() for name in policies}
    for study in sorted(set(groups)):
        test = groups == study
        train = ~test & ~np.isin(reactions, reactions[test])
        counts = Counter(zip(datasets[train], reactions[train], strict=True))
        group_counts = Counter(dataset for dataset, _ in counts)
        weights = np.array([1 / (group_counts[dataset] ** 0.5 * counts[dataset, reaction])
                            for dataset, reaction in zip(datasets[train], reactions[train], strict=True)])
        change = test & ~local
        if not change.any():
            continue
        for name, (depth, count, relative_to_previous) in policies.items():
            model = DecisionTreeRegressor(max_depth=depth, min_samples_leaf=30, random_state=1)
            model.fit(features[train], target[train, :count].reshape(train.sum(), -1),
                      sample_weight=weights / weights.mean())
            predicted = model.predict(features[change]).reshape(-1, count, 2)
            fallback = base[change] if relative_to_previous else np.zeros(change.sum(), dtype=int)
            rows = np.arange(len(fallback))
            differences = predicted - predicted[rows, fallback, None, :]
            eligible = (differences[:, :, 0] >= -0.025) & (differences[:, :, 1] > 0.05)
            best = np.where(eligible, differences[:, :, 1], -np.inf).argmax(axis=1)
            selected[name][change] = np.where(eligible.any(axis=1), best, fallback)
    selected["previous"] = base
    for name in NEW:
        selected[f"fixed_{name}"] = np.full(len(data), indices[name], dtype=int)
    if any(not np.array_equal(matrix[np.arange(len(data)), ranking, 2], matrix[:, 0, 2])
           for ranking in selected.values()):
        raise ValueError("A refinement changed the protected candidate pool")
    single = read(OUTPUT / "agent_table2.json")["datasets"]
    output = {}
    for dataset in DATASETS:
        subset = np.flatnonzero(datasets == dataset)
        output[dataset] = {"queries": len(subset),
                           "best_single_mrr_same_pool": single[dataset]["strongest_single"]["reciprocal_rank"],
                           "protected_pool_mrr_ceiling": float((matrix[subset, 0, 2] > 0).mean()),
                           "strategies": {
            name: {"metrics": dict(zip(METRICS, matrix[subset, ranking[subset]].mean(axis=0).tolist(), strict=True)),
                   "choices": dict(Counter(options[i] for i in ranking[subset]))}
            for name, ranking in selected.items()
        }}
    macro = {name: {metric: mean(item["strategies"][name]["metrics"][metric] for item in output.values()) for metric in METRICS}
             for name in selected}
    for name, result in macro.items():
        print(name, result, flush=True)
    write(ROOT / "summary.json", {"query_count": len(data), "metrics": METRICS,
                                 "study_count": len(set(groups)), "reaction_groups": len(set(reactions)),
                                 "previous_policy_sha256": sha256((OUTPUT / "adaptive_selector_queries.json.gz").read_bytes()).hexdigest(),
                                 "macro": macro, "datasets": output})
    write(ROOT / "held_out_choices.json.gz", [
        {"dataset": row["dataset"], "query_index": row["query_index"], "study": str(groups[i]),
         "choices": {name: options[ranking[i]] for name, ranking in selected.items()},
         "metrics": {name: matrix[i, ranking[i]].tolist() for name, ranking in selected.items()}}
        for i, row in enumerate(data)
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*")
    parser.add_argument("--summarize", action="store_true")
    args = parser.parse_args()
    if not set(args.datasets) <= set(DATASETS):
        parser.error("Unknown Table 2 dataset")
    ROOT.mkdir(parents=True, exist_ok=True)
    if args.summarize:
        data = [row for dataset in DATASETS for row in read(ROOT / f"{dataset}.json.gz")]
        compare(data, read(OUTPUT / "adaptive_selector_queries.json.gz"))
    else:
        frozen = read(OUTPUT / SHARED)
        for dataset in args.datasets or DATASETS:
            prepare(dataset, frozen)


if __name__ == "__main__":
    main()
