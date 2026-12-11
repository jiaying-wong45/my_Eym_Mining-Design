"""Test candidate-level ordering inside the previous R7 shortlist."""

import argparse
from collections import Counter
from hashlib import sha256
from statistics import mean

import numpy as np

from refine_r7_selector import OUTPUT, ROOT, study_groups
from sync_cpu_results import DATASETS
from table2_files import read, write


PREFIX = ROOT / "prefix"


def worst_ranks(score, tie_break=None):
    if tie_break is None:
        return len(score) - np.searchsorted(np.sort(score), score, side="left")
    key = np.empty(len(score), dtype=[("primary", "f8"), ("secondary", "f8")])
    key["primary"], key["secondary"] = score, tie_break
    return len(score) - np.searchsorted(np.sort(key), key, side="left")


def prepare(dataset, previous):
    from ablate_retrieval_channels import contributions, frozen_evidence
    from explore_retrieval_routing import frozen_queries, strategies

    features, positives, positions = [], [], []
    groups = []
    n = 0
    for query, evidence, _, keys, predictions, known in frozen_queries(frozen_evidence(dataset), dataset):
        row = previous.pop(query["query_index"])
        channels, index = contributions(keys, predictions, evidence)
        fusion = strategies(channels, index, evidence)
        base = fusion["R7"]
        retained = np.flatnonzero((base > np.partition(base, len(base) - 101)[len(base) - 101])
                                  if len(base) > 100 else base > 0)
        base_rank = worst_ranks(base[retained])
        selected_rank = worst_ranks(fusion[row["selected"]][retained], base[retained])
        positive = np.isin(retained, [index[key] for key in known])
        top10 = np.count_nonzero(positive & (selected_rank <= 10)) / len(known)
        if abs(top10 - row["metrics"]["recall_at_10"]) > 1e-12:
            raise ValueError(f"Existing shortlist differs on {dataset}, {query['query_index']}")
        if positive.any() and abs(1 / selected_rank[positive].min() - row["metrics"]["reciprocal_rank"]) > 1e-12:
            raise ValueError(f"Existing first positive differs on {dataset}, {query['query_index']}")
        parts = [predictions[retained], predictions[retained] - float(np.median(predictions)),
                 predictions[retained] - predictions.max(), 1 / base_rank, base[retained]]
        channel_ranks = []
        for values in channels.values():
            present = values[retained] > 0
            fraction = np.zeros(len(retained))
            fraction[present] = 1 / np.rint(1 / values[retained][present] - 60)
            channel_ranks.append(fraction)
        parts.extend(channel_ranks)
        parts.append(np.count_nonzero(np.array(channel_ranks) >= 0.2, axis=0))
        parts.extend(np.full(len(retained), np.count_nonzero(values) / len(base)) for values in channels.values())
        parts.append(np.full(len(retained), np.log1p(len(base))))
        features.append(np.column_stack(parts).astype("float32"))
        positives.append(positive)
        positions.append(selected_rank)
        groups.append({**query, "start": n, "count": len(retained), "previous": row["metrics"]})
        n += len(retained)
    if previous:
        raise ValueError(f"Unmatched queries in {dataset}")
    np.savez_compressed(PREFIX / f"{dataset}.npz", features=np.concatenate(features),
                        positives=np.concatenate(positives), ranks=np.concatenate(positions))
    write(PREFIX / f"{dataset}.json.gz", groups)
    print(dataset, len(groups), n, flush=True)


def load():
    features, positives, ranks, queries = [], [], [], []
    offset = 0
    for dataset in DATASETS:
        with np.load(PREFIX / f"{dataset}.npz") as values:
            features.append(values["features"])
            positives.append(values["positives"])
            ranks.append(values["ranks"])
            for row in read(PREFIX / f"{dataset}.json.gz"):
                queries.append({**row, "start": row["start"] + offset})
            offset += len(features[-1])
    return np.concatenate(features), np.concatenate(positives), np.concatenate(ranks), queries


def move_prefix(row, probability, rank, positive, k, margin):
    selected = np.flatnonzero(rank <= k)
    previous = row["previous"]["reciprocal_rank"]
    if len(selected) < 2:
        return previous, False
    first = probability[selected[rank[selected] == rank.min()]].max()
    if probability[selected].max() <= first + margin:
        return previous, False
    new = rank.copy()
    new[selected] = worst_ranks(probability[selected], -rank[selected].astype(float))
    return (float(1 / new[positive].min()) if positive.any() else previous), True


def candidate_weights(queries, positives, train):
    counts = Counter((queries[i]["dataset"], queries[i]["reaction_group"]) for i in np.flatnonzero(train))
    dataset_counts = Counter(dataset for dataset, _ in counts)
    result = np.zeros(len(positives))
    for i in np.flatnonzero(train):
        row = queries[i]
        interval = slice(row["start"], row["start"] + row["count"])
        labels = positives[interval]
        n_pos = labels.sum()
        n_neg = len(labels) - n_pos
        if not n_pos or not n_neg:
            continue
        dataset = row["dataset"]
        weight = 1 / (dataset_counts[dataset] ** 0.5 * counts[dataset, row["reaction_group"]])
        result[interval] = np.where(labels, weight / n_pos, weight / n_neg)
    return result


def fit_logistic(training, known, weights):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler

    scaling = StandardScaler()
    model = LogisticRegression(max_iter=200, C=0.5, tol=1e-5)
    model.fit(scaling.fit_transform(training, sample_weight=weights), known, sample_weight=weights)
    if model.n_iter_[0] >= model.max_iter:
        raise ValueError("Candidate-level logistic fit did not converge")
    return model, scaling


def evaluate():
    from sklearn.ensemble import HistGradientBoostingClassifier

    features, positives, ranks, queries = load()
    studies = study_groups()
    datasets = np.array([row["dataset"] for row in queries])
    study = np.array([studies[dataset] for dataset in datasets])
    reactions = np.array([row["reaction_group"] for row in queries])
    copies = np.array([row["count"] for row in queries])
    baseline = np.array([row["previous"]["reciprocal_rank"] for row in queries])
    metrics = {"previous": baseline}
    actions = {"previous": np.zeros(len(queries), dtype=bool)}
    configuration = (
        ("logistic", None),
        ("shallow_boost", lambda: HistGradientBoostingClassifier(max_iter=24, max_leaf_nodes=7, min_samples_leaf=120,
                                                                 l2_regularization=2.0, random_state=1)),
    )
    prefix_variants = ((2, 0.02), (3, 0.05), (10, 0.05))
    for model_name, build in configuration:
        for k, margin in prefix_variants:
            key = f"{model_name}_top{k}"
            metrics[key] = baseline.copy()
            actions[key] = np.zeros(len(queries), dtype=bool)
        for group in sorted(set(study)):
            test = study == group
            train = ~test & ~np.isin(reactions, reactions[test])
            sample_weight = candidate_weights(queries, positives, train)
            mask = sample_weight > 0
            test_features = np.repeat(test, copies)
            training, held_out = features[mask], features[test_features]
            weights = sample_weight[mask] / sample_weight[mask].mean()
            if model_name == "logistic":
                model, scaling = fit_logistic(training, positives[mask], weights)
                held_out = scaling.transform(held_out)
            else:
                model = build()
                model.fit(training, positives[mask], sample_weight=weights)
            predicted = np.zeros(len(features))
            predicted[test_features] = model.predict_proba(held_out)[:, 1]
            for idx in np.flatnonzero(test):
                row = queries[idx]
                interval = slice(row["start"], row["start"] + row["count"])
                for k, margin in prefix_variants:
                    key = f"{model_name}_top{k}"
                    metrics[key][idx], actions[key][idx] = move_prefix(
                        row, predicted[interval], ranks[interval], positives[interval], k, margin
                    )
            print(model_name, group, int(test.sum()), flush=True)
    by_dataset = {}
    ceiling = np.array([1.0 if row["previous"]["recall_at_10"] > 0 else row["previous"]["reciprocal_rank"]
                        for row in queries])
    ceiling_by_dataset = {}
    for dataset in DATASETS:
        subset = datasets == dataset
        by_dataset[dataset] = {name: {"reciprocal_rank": float(values[subset].mean()),
                                     "queries_changed": int(actions[name][subset].sum())} for name, values in metrics.items()}
        ceiling_by_dataset[dataset] = float(ceiling[subset].mean())
    macro = {name: mean(row[name]["reciprocal_rank"] for row in by_dataset.values()) for name in metrics}
    print(macro, flush=True)
    write(PREFIX / "summary.json", {"query_count": len(queries), "candidate_rows": len(features), "macro_mrr": macro,
                                   "datasets": by_dataset, "prefix_mrr_ceiling": ceiling_by_dataset,
                                   "training": "leave-study-out, identical and reverse reactions excluded",
                                   "recall_at_10": "preserved per query by ordering within existing first ten"})
    write(PREFIX / "held_out_choices.json.gz", [
        {"dataset": row["dataset"], "query_index": row["query_index"], "study": str(study[i]),
         "reciprocal_rank": {name: float(values[i]) for name, values in metrics.items()},
         "changed": {name: bool(values[i]) for name, values in actions.items()}}
        for i, row in enumerate(queries)
    ])


def evaluate_consensus():
    features, positives, ranks, queries = load()
    variants = {"two_groups_top3": (2, 3), "three_groups_top10": (3, 10)}
    results = []
    for row in queries:
        interval = slice(row["start"], row["start"] + row["count"])
        rank = ranks[interval]
        positive = positives[interval]
        # Annotation and reaction similarity share a vote, as do the two homology methods.
        group_votes = np.column_stack((features[interval, 5:7].max(axis=1) == 1,
                                       features[interval, 7:9].max(axis=1) == 1, features[interval, 9] == 1))
        votes = group_votes.sum(axis=1)
        outcome = {"previous": row["previous"]["reciprocal_rank"]}
        for name, (required, budget) in variants.items():
            qualifying = np.flatnonzero((votes >= required) & (rank <= budget))
            candidate = qualifying[0] if len(qualifying) == 1 else None
            outcome[name] = outcome["previous"]
            if candidate is not None and votes[rank == rank.min()].max() < required:
                promote = np.zeros(len(rank))
                promote[candidate] = 1
                outcome[name], _ = move_prefix(row, promote, rank, positive, budget, 0)
        results.append({"dataset": row["dataset"], "query_index": row["query_index"], "mrr": outcome})
    by_dataset = {}
    for dataset in DATASETS:
        records = [row["mrr"] for row in results if row["dataset"] == dataset]
        by_dataset[dataset] = {key: mean(row[key] for row in records) for key in records[0]}
    macro = {key: mean(row[key] for row in by_dataset.values()) for key in next(iter(by_dataset.values()))}
    write(PREFIX / "consensus_summary.json", {"query_count": len(results), "macro_mrr": macro, "datasets": by_dataset})
    write(PREFIX / "consensus_queries.json.gz", results)
    print(macro)


def evaluate_guarded():
    from enzyme_miner.mining_prefix import CACHE, MIN_POOL, MIN_SCORE_GAIN, PREFIX_SIZE, candidate_probability

    features, positives, _, queries = load()
    selection = {(row["dataset"], row["query_index"]): row for row in read(OUTPUT / "adaptive_selector_queries.json.gz")}
    held_out = PREFIX / "held_out_choices.json.gz"
    eligible = {(row["dataset"], row["query_index"]) for row in queries
                if not selection[row["dataset"], row["query_index"]]["used_local_calibration"]
                and row["count"] and round(np.expm1(features[row["start"], -1])) > MIN_POOL}
    records = read(held_out)
    by_dataset = {}
    for row in records:
        apply = (row["dataset"], row["query_index"]) in eligible
        row["guarded_mrr"] = row["reciprocal_rank"]["logistic_top3" if apply else "previous"]
        row["eligible"] = apply
    for dataset in DATASETS:
        subset = [row for row in records if row["dataset"] == dataset]
        by_dataset[dataset] = {"queries": len(subset), "eligible_queries": sum(row["eligible"] for row in subset),
                               "previous": mean(row["reciprocal_rank"]["previous"] for row in subset),
                               "guarded": mean(row["guarded_mrr"] for row in subset)}
    macro = {key: mean(row[key] for row in by_dataset.values()) for key in ("previous", "guarded")}
    write(PREFIX / "guarded_summary.json", {
        "macro_mrr": macro, "datasets": by_dataset, "query_count": len(records),
        "policy": {"min_pool_exclusive": MIN_POOL, "prefix_size": PREFIX_SIZE, "score_gain": MIN_SCORE_GAIN,
                   "apply_only_without_local_calibration": True, "cutoff_chosen_after_initial_experiments": True},
    })
    write(PREFIX / "guarded_queries.json.gz", records)
    weights = candidate_weights(queries, positives, np.ones(len(queries), dtype=bool))
    mask = weights > 0
    training = features[mask]
    model, scaling = fit_logistic(training, positives[mask], weights[mask] / weights[mask].mean())
    artifact = {"schema": 1, "means": scaling.mean_.tolist(), "scales": scaling.scale_.tolist(),
                "weights": model.coef_[0].tolist(), "intercept": float(model.intercept_[0]),
                "held_out_sha256": sha256(held_out.read_bytes()).hexdigest()}
    sample = training[np.linspace(0, len(training) - 1, 500, dtype=int)]
    expected = model.predict_proba(scaling.transform(sample))[:, 1]
    measured = [candidate_probability(row, artifact) for row in sample]
    if not np.allclose(expected, measured, rtol=1e-6, atol=1e-7):
        raise ValueError("Exported model does not reproduce scikit-learn")
    write(CACHE, artifact)
    print(macro)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--summarize", action="store_true")
    mode.add_argument("--consensus", action="store_true", help="Replay label-free agreement among evidence groups")
    mode.add_argument("--guarded", action="store_true", help="Replay pool guard and export candidate model")
    args = parser.parse_args()
    PREFIX.mkdir(parents=True, exist_ok=True)
    if args.summarize:
        evaluate()
    elif args.consensus:
        evaluate_consensus()
    elif args.guarded:
        evaluate_guarded()
    else:
        previous = {dataset: {} for dataset in DATASETS}
        for row in read(OUTPUT / "adaptive_selector_queries.json.gz"):
            previous[row["dataset"]][row["query_index"]] = row
        for dataset in DATASETS:
            prepare(dataset, previous[dataset])


if __name__ == "__main__":
    main()
