"""Replay an evidence-based R7 selector while holding out entire studies and reactions."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from statistics import mean

import numpy as np
from sklearn.tree import DecisionTreeRegressor

from enzyme_miner.mining_selector import (ARTIFACT, FEATURES, MAX_RECALL_LOSS, MIN_MRR_GAIN, OPTIONS,
                                         select_order)
from table2_files import read, write


ROOT = Path(__file__).resolve().parents[1] / "runs" / "retrieval_routing"
METRICS = ("recall_at_10", "reciprocal_rank", "recall_at_100")
OPTION_INDEX = {mode: i for i, mode in enumerate(OPTIONS.values())}


def fit(features, scores, datasets, reactions, train):
    counts = Counter(zip(datasets[train], reactions[train]))
    group_counts = Counter(dataset for dataset, reaction in counts)
    weights = np.array([1 / (group_counts[dataset] ** 0.5 * counts[dataset, reaction])
                        for dataset, reaction in zip(datasets[train], reactions[train], strict=True)])
    target = scores[train, :, :2] - scores[train, :1, :2]
    model = DecisionTreeRegressor(max_depth=2, min_samples_leaf=30, random_state=1)
    model.fit(features[train], target.reshape(len(target), -1), sample_weight=weights / weights.mean())
    return model


def portable_model(model):
    tree = model.tree_

    def branch(node):
        left, right = int(tree.children_left[node]), int(tree.children_right[node])
        if left == right:
            return {"improvements": tree.value[node, :, 0].reshape(-1, 2).tolist()}
        return {"feature": int(tree.feature[node]), "threshold": float(tree.threshold[node]),
                "left": branch(left), "right": branch(right)}

    return {"schema": 1, "options": list(OPTIONS), "features": list(FEATURES), "tree": branch(0)}


def evaluated(scores, selected, mask):
    ranks = scores[np.flatnonzero(mask), selected[mask]]
    return dict(zip(METRICS, ranks.mean(axis=0).tolist(), strict=True))


def main():
    held_out = ROOT / "shared_protected_held_out_queries.json.gz"
    data = read(held_out)
    prior = read(ROOT / "summary.json")["shared_protected"]
    studies = {dataset: fold["study"] for fold in prior["external_study_folds"]
               for dataset in fold["test_datasets"]}
    local_folds = {(row["dataset"], row["fold"]) for row in prior["in_domain_reaction_folds"]}
    baselines = read(ROOT / "agent_table2.json")["datasets"]
    datasets = np.array([row["dataset"] for row in data])
    reactions = np.array([row["reaction_group"] for row in data])
    study = np.array([studies[dataset] for dataset in datasets])
    raw = np.array([row["features"] for row in data])
    features = raw.copy()
    features[:, 0] = np.log1p(features[:, 0])
    scores = np.array([[row["strategies"][name] for name in OPTIONS] for row in data])
    previous = np.array([OPTION_INDEX[OPTIONS[row["held_out_selection"]["pilot_only"]]] for row in data])
    fresh = np.zeros(len(data), dtype=int)
    held_out_studies = []
    for name in sorted(set(study)):
        test = study == name
        train = ~test & ~np.isin(reactions, reactions[test])
        model = fit(features, scores, datasets, reactions, train)
        artifact = portable_model(model)
        prediction = model.predict(features[test]).reshape(-1, len(OPTIONS), 2)
        guarded = np.where(prediction[:, :, 0] >= -MAX_RECALL_LOSS, prediction[:, :, 1], -np.inf)
        guarded[:, 0] = MIN_MRR_GAIN
        choices = [OPTION_INDEX[select_order(row.tolist(), artifact)["reranker"]] for row in raw[test]]
        if not np.array_equal(guarded.argmax(axis=1), choices):
            raise ValueError(f"Runtime and training selector disagree on held out study {name}")
        fresh[test] = choices
        held_out_studies.append({"study": name, "train_queries": int(train.sum()), "test_queries": int(test.sum()),
                                 "excluded_shared_reactions": len(set(reactions[~test]) & set(reactions[test]))})
        print(name, int(test.sum()), dict(Counter(list(OPTIONS)[i] for i in choices)), flush=True)

    has_local = np.array([(row["dataset"], int(row["reaction_group"][:16], 16) % 5) in local_folds for row in data])
    policy = np.where(has_local, previous, fresh)
    selectors = {"original": np.zeros(len(data), dtype=int), "local_calibration": previous,
                 "study_held_out": fresh, "prefer_local_else_adaptive": policy}
    results = {}
    for dataset in baselines:
        mask = datasets == dataset
        results[dataset] = {"queries": int(mask.sum()), "independent_reactions": len(set(reactions[mask])),
                            "same_pool_best_single_mrr": baselines[dataset]["strongest_single"]["reciprocal_rank"],
                            "metrics": {name: evaluated(scores, selected, mask) for name, selected in selectors.items()},
                            "adaptive_choices": dict(Counter(list(OPTIONS)[i] for i in policy[mask]))}
    assert np.array_equal(scores[np.arange(len(data)), policy, 2], scores[:, 0, 2])
    macro = {name: {metric: mean(row["metrics"][name][metric] for row in results.values()) for metric in METRICS}
             for name in selectors}
    summary = {"query_count": len(data), "reaction_groups": len(set(reactions)), "studies": held_out_studies,
               "input_sha256": sha256(held_out.read_bytes()).hexdigest(),
               "guard": {"minimum_predicted_mrr_gain": MIN_MRR_GAIN, "maximum_predicted_recall10_loss": MAX_RECALL_LOSS},
               "macro": macro, "datasets": results}
    write(ROOT / "adaptive_selector_summary.json", summary)
    write(ROOT / "adaptive_selector_queries.json.gz", [
        {"dataset": row["dataset"], "query_index": row["query_index"], "study": str(study[i]),
         "selected": list(OPTIONS)[policy[i]], "cross_study": list(OPTIONS)[fresh[i]],
         "used_local_calibration": bool(has_local[i]), "metrics": dict(zip(METRICS, scores[i, policy[i]].tolist()))}
        for i, row in enumerate(data)
    ])
    deployment = portable_model(fit(features, scores, datasets, reactions, np.ones(len(data), dtype=bool)))
    deployment["input_sha256"] = summary["input_sha256"]
    write(ARTIFACT, deployment)
    for name, metrics in macro.items():
        print(name, metrics, flush=True)


if __name__ == "__main__":
    main()
