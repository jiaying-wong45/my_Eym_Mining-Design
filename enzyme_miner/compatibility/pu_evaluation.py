"""Reaction-macro retrieval metrics for observed P among unlabeled candidates."""

from itertools import groupby
from math import comb

import numpy as np

K_VALUES = (1, 5, 10)
METRICS = ("MRR", *(f"Hit@{k}" for k in K_VALUES), *(f"Recall@{k}" for k in K_VALUES))


def pool_metrics(ties, *, k_values=K_VALUES):
    ties = list(ties)
    size = sum(len(block) for block in ties)
    positive_count = sum(sum(block) for block in ties)
    if not positive_count:
        raise ValueError("Retrieval requires an observed positive")
    before, found, mrr = 0, 0, None
    hits, recalls = {}, {}
    for block in ties:
        n, p = len(block), sum(block)
        if p and mrr is None:
            mrr = sum(comb(n - rank, p - 1) / comb(n, p) / (before + rank)
                      for rank in range(1, n - p + 2))
        for k in k_values:
            if before < k <= before + n:
                chosen = k - before
                missed = comb(n - p, chosen) / comb(n, chosen) if not found and chosen <= n - p else 0.
                hits[f"Hit@{k}"] = 1 - missed
                recalls[f"Recall@{k}"] = (found + p * chosen / n) / positive_count
        found += p
        before += n
    return {"MRR": mrr, **hits, **recalls, "pool_size": size, "known_positives": positive_count,
            "unlabeled": size - positive_count}


def per_reaction(predictions, queries):
    # Rounding at seven decimal places absorbs small float32 evaluation differences.
    rounded = np.round(predictions.astype(np.float64), 7)
    report = {}
    for rid, (positive, unknown) in queries.items():
        if not positive:
            continue
        labelled = [(rounded[index], 1) for index in positive] + [(rounded[index], 0) for index in unknown]
        labelled.sort(key=lambda row: -row[0])
        blocks = [[label for _, label in group] for _, group in groupby(labelled, key=lambda row: row[0])]
        report[rid] = pool_metrics(blocks)
    return report


def summarize(per_query, seed, bootstrap=0):
    rng = np.random.default_rng(seed)
    summaries = {}
    for metric in METRICS:
        values = np.array([row[metric] for row in per_query.values() if metric in row])
        entry = {"value": float(values.mean()) if len(values) else None, "eligible_reactions": len(values)}
        if bootstrap and len(values):
            means = rng.choice(values, size=(bootstrap, len(values)), replace=True).mean(1)
            entry["bootstrap_95_percent"] = np.percentile(means, [2.5, 97.5]).tolist()
        summaries[metric] = entry
        if metric.startswith("Hit@"):
            summaries[metric.replace("Hit@", "Top-")] = dict(entry)
    return summaries


def rankings(predictions, features, queries):
    for rid, (positive, unknown) in queries.items():
        if not positive:
            continue
        ordered = sorted((*positive, *unknown), key=lambda i: (-round(float(predictions[i]), 7),
                                                             features.members[i]["pair_id"]))
        position, previous_score = 1, None
        for index, row_index in enumerate(ordered, 1):
            row = features.members[row_index]
            score = round(float(predictions[row_index]), 7)
            if score != previous_score:
                position, previous_score = index, score
            yield {"reaction_id": rid, "sequence_id": row["sequence_id"], "pair_id": row["pair_id"],
                   "observed_status": row["label"], "tie_rank": position, "catalytic_ranking_score": float(predictions[row_index])}


def ablation_summary(normal, perturbed, queries, seed):
    swaps, shifted_scores, eligible = 0, [], 0
    for positive, unknown in queries.values():
        indexes = positive + unknown
        if not positive or len(indexes) < 2:
            continue
        x, y = normal[indexes], perturbed[indexes]
        shifted_scores.append(float(np.mean(np.abs((x - x.mean()) - (y - y.mean())))))
        before = np.sign(np.round(x[:, None] - x, 7))
        after = np.sign(np.round(y[:, None] - y, 7))
        upper = np.triu_indices(len(indexes), 1)
        swaps += int(np.count_nonzero(before[upper] != after[upper]))
        eligible += len(upper[0])
    before = per_reaction(normal, queries)
    after = per_reaction(perturbed, queries)
    differences = np.array([before[rid]["MRR"] - after[rid]["MRR"] for rid in before])
    rng = np.random.default_rng(seed)
    interval = np.percentile(rng.choice(differences, size=(2000, len(differences)), replace=True).mean(1), [2.5, 97.5])
    return {"median_query_centered_score_change": float(np.median(shifted_scores)),
            "fraction_pair_orders_changed": swaps / eligible, "changed_pair_orders": swaps, "pair_orders": eligible,
            "normal_minus_ablation_MRR": float(differences.mean()), "difference_bootstrap_95_percent": interval.tolist(),
            "ablation_mrr": float(np.mean([row["MRR"] for row in after.values()]))}


def random_baseline(per_query, seed):
    return summarize({rid: pool_metrics([[1] * row["known_positives"] + [0] * row["unlabeled"]])
                      for rid, row in per_query.items()}, seed)


def check_metrics():
    test = pool_metrics([[0, 1], [1], [0, 0]])
    assert test["MRR"] == .75 and test["Hit@1"] == .5 and test["Recall@1"] == .25
    assert test["Recall@5"] == 1 and "Hit@10" not in test
    assert pool_metrics([[0] * 8 + [1, 1]])["Hit@5"] == 1 - comb(8, 5) / comb(10, 5)
    return {"tie_aware_mrr": True, "tie_aware_hit_recall": True, "pool_size_cutoff": True}
