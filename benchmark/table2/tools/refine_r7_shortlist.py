"""Replay specialist nominations under the existing R7 ten-candidate budget."""

from collections import Counter
from statistics import mean

import numpy as np

from enzyme_miner.mining_shortlist import interleaved_priority, shortlist_nominees
from refine_r7_prefix import PREFIX, candidate_weights, fit_logistic, load, worst_ranks
from refine_r7_selector import study_groups
from sync_cpu_results import DATASETS
from table2_files import read, write


OUTPUT = PREFIX.parent / "shortlist"
TOP_K = 10
SLOTS = {
    "mmseqs2_at_3": ("mmseqs2", 3),
    "mmseqs2_at_6": ("mmseqs2", 6),
    "pfam_at_6": ("pfam", 6),
    "ezhit_at_6": ("ezhit", 6),
    "agreement_at_6": ("agreement", 6),
    "agreement_at_10": ("agreement", 10),
}
INTERLEAVES = (
    "mmseqs2_interleave",
    "mmseqs2_interleave_keep_two",
    "mmseqs2_interleave_disjoint",
    "mmseqs2_interleave_ties",
    "mmseqs2_interleave_disagree",
)


def promote(rank, candidate, slot):
    """Move a candidate ahead of a whole score group, never breaking existing ties."""
    if rank[candidate] <= TOP_K:
        return rank
    target = rank[rank >= slot].min()
    priority = -rank.astype(float)
    priority[candidate] = -target + 0.5
    return worst_ranks(priority)


def specialists(features):
    columns = {"mmseqs2": features[:, 7], "pfam": features[:, 8], "ezhit": features[:, 9]}
    proposals = {}
    for name, ranks in columns.items():
        first = np.flatnonzero(ranks == 1)
        if len(first) == 1:
            proposals[name] = int(first[0])
    votes = ((features[:, 5:7].max(axis=1) >= 0.3333333).astype(int)
             + (features[:, 7:9].max(axis=1) >= 0.3333333) + (features[:, 9] >= 0.3333333))
    agreement = np.flatnonzero(votes >= 2)
    if len(agreement) == 1:
        proposals["agreement"] = int(agreement[0])
    return proposals


def mmseqs2_first_three(features):
    result = []
    for rank in range(1, 4):
        exact = np.flatnonzero(features[:, 7] == np.float32(1 / rank))
        if len(exact) != 1:
            return []
        result.append(int(exact[0]))
    return result


def resolve_mmseqs2_ties(features, rank):
    """Use fused rank to resolve MMseqs2 score ties."""
    strength = features[:, 7]
    eligible = np.flatnonzero(strength >= np.float32(1 / 3))
    ordered = sorted(eligible, key=lambda i: (-strength[i], rank[i]))
    if len(ordered) < 3:
        return []
    keys = [(strength[i], rank[i]) for i in ordered[:4]]
    if len(set(keys)) != len(keys):
        return []
    return ordered[:3]


def interleave(rank, candidates, keep):
    """Keep the first R7 score groups and interleave up to three specialist hits."""
    priority = np.where(rank <= keep, rank, 2 * rank - keep)
    for depth, candidate in enumerate(candidates):
        priority[candidate] = min(priority[candidate], keep + 2 * depth + 1)
    result = worst_ranks(-priority)
    newly_selected = set(np.flatnonzero((result <= TOP_K) & (rank > TOP_K)))
    if len(np.flatnonzero(result <= TOP_K)) > TOP_K or not newly_selected <= set(candidates):
        raise ValueError("Interleave invalidated the shortlist budget")
    return result


def measure(rank, positives, known_count, fallback):
    if not positives.any():
        return [0.0, fallback]
    return [float(np.count_nonzero(positives & (rank <= TOP_K)) / known_count),
            float(1 / rank[positives].min())]


def positive_denominator(row, positives):
    recall = row["previous"]["recall_at_100"]
    if not positives.any():
        if recall != 0:
            raise ValueError("Positive-label count disagrees with the protected pool")
        return 0
    estimate = positives.sum() / recall
    total = round(estimate)
    if abs(estimate - total) > 1e-7 or total < positives.sum():
        raise ValueError("Invalid positive-label denominator")
    return total


def apply_prefix(rank, probabilities):
    inside = np.flatnonzero(rank <= 3)
    if len(inside) < 2:
        return rank
    first = probabilities[inside[rank[inside] == rank.min()]].max()
    if probabilities[inside].max() <= first + 0.05:
        return rank
    refined = rank.copy()
    refined[inside] = worst_ranks(probabilities[inside], -rank[inside].astype(float))
    return refined


def prefix_scores(queries, features, positives, local, reactions, groups):
    """Reconstruct the guarded third-place rerank from its original held-out fits."""
    result = {}
    for study in sorted(set(groups)):
        eligible = [i for i, row in enumerate(queries)
                    if groups[i] == study and not local[i] and row["count"]
                    and round(np.expm1(features[row["start"], -1])) > 100]
        if not eligible:
            continue
        train = (groups != study) & ~np.isin(reactions, reactions[groups == study])
        weights = candidate_weights(queries, positives, train)
        included = weights > 0
        model, scaling = fit_logistic(features[included], positives[included], weights[included] / weights[included].mean())
        for i in eligible:
            row = queries[i]
            interval = slice(row["start"], row["start"] + row["count"])
            result[i] = model.predict_proba(scaling.transform(features[interval]))[:, 1]
        print(study, "reconstructed prefix fits", len(eligible), flush=True)
    return result


def score_options(rank, proposals, positives, total, before):
    metrics = [before]
    for specialist, slot in SLOTS.values():
        candidate = proposals.get(specialist)
        if candidate is None or rank[candidate] <= TOP_K:
            metrics.append(before)
        else:
            new_rank = promote(rank, candidate, slot)
            if np.count_nonzero(new_rank <= TOP_K) > TOP_K:
                raise ValueError("Exceeded the shortlist budget")
            metrics.append(measure(new_rank, positives, total, before[1]))
    return metrics


def query_features(rows, rank, proposals):
    if not len(rows):
        return [0.0] * 12
    positions = [float(1 / rank[proposals[name]]) if name in proposals else 0.0
                 for name in ("mmseqs2", "pfam", "ezhit", "agreement")]
    first = np.flatnonzero(rank == rank.min())
    return [float(rows[0, -1]), *rows[0, 11:16], *positions,
            float(rows[first, 0].max()), float(rows[first, 7].max())]


def run_shortlist_rule(rank, features, positive, known, before):
    order = dict(enumerate(rank.tolist()))
    sequence = {int(i): round(1 / float(features[i, 7])) for i in np.flatnonzero(features[:, 7] > 0)}
    nominees, reason = shortlist_nominees(order, sequence)
    if not nominees:
        return before, {"applied": False, "reason": reason}
    priority = interleaved_priority(order, nominees)
    updated = worst_ranks(-np.asarray(list(priority.values())))
    shortlist = updated <= TOP_K
    admitted = set(np.flatnonzero(shortlist & (rank > TOP_K)))
    if np.count_nonzero(shortlist) > TOP_K or not admitted <= set(nominees):
        raise ValueError("Runtime shortlist rule exceeded its candidate budget")
    return measure(updated, positive, known, before[1]), {
        "applied": True, "admitted": len(admitted),
        "rank_before": [int(rank[i]) for i in nominees], "rank_after": [int(updated[i]) for i in nominees],
        "first_positive_before": int(rank[positive].min()) if positive.any() else None,
        "first_positive_after": int(updated[positive].min()) if positive.any() else None,
    }


def choose_held_out(frozen_features, current_features, outcomes, available, datasets, reactions, groups):
    from sklearn.tree import DecisionTreeRegressor

    choices = np.zeros(len(groups), dtype=int)
    delta = outcomes - outcomes[:, :1, :]
    for group in sorted(set(groups)):
        test = groups == group
        train = ~test & ~np.isin(reactions, reactions[test])
        by_reaction = Counter(zip(datasets[train], reactions[train], strict=True))
        by_dataset = Counter(dataset for dataset, _ in by_reaction)
        weights = np.array([1 / (by_dataset[name] ** 0.5 * by_reaction[name, reaction])
                            for name, reaction in zip(datasets[train], reactions[train], strict=True)])
        learner = DecisionTreeRegressor(max_depth=3, min_samples_leaf=40, random_state=1)
        learner.fit(frozen_features[train], delta[train].reshape(train.sum(), -1), sample_weight=weights / weights.mean())
        advantage = learner.predict(current_features[test]).reshape(test.sum(), -1, 2)
        gain = np.where((advantage[:, :, 0] >= -0.01) & available[test], advantage[:, :, 1], -np.inf)
        gain[:, 0] = 0.03
        choices[test] = gain.argmax(axis=1)
    return choices


def main():
    features, positives, ranks, queries = load()
    studies = study_groups()
    groups = np.asarray([studies[row["dataset"]] for row in queries])
    datasets = np.asarray([row["dataset"] for row in queries])
    reactions = np.asarray([row["reaction_group"] for row in queries])
    previous = {(row["dataset"], row["query_index"]): row for row in read(PREFIX / "guarded_queries.json.gz")}
    routed = read(PREFIX.parent.parent / "adaptive_selector_queries.json.gz")
    local_choices = {(row["dataset"], row["query_index"]): row["used_local_calibration"] for row in routed}
    local = np.asarray([local_choices[row["dataset"], row["query_index"]] for row in queries])
    prefix = prefix_scores(queries, features, positives, local, reactions, groups)
    macro, raw, query_inputs, baseline_inputs, available = [], [], [], [], []
    interleaved = {name: [] for name in INTERLEAVES}
    traces = {}
    for i, row in enumerate(queries):
        sl = slice(row["start"], row["start"] + row["count"])
        candidate_features, evidence, rank = features[sl], positives[sl], ranks[sl]
        shortlist = apply_prefix(rank, prefix[i]) if i in prefix else rank
        known = positive_denominator(row, evidence)
        before = measure(shortlist, evidence, known, row["previous"]["reciprocal_rank"])
        old = previous[row["dataset"], row["query_index"]]["guarded_mrr"]
        if not (abs(before[1] - old) <= 1e-12 and abs(before[0] - row["previous"]["recall_at_10"]) <= 1e-12):
            raise ValueError(f"Previous strategy differs on {row['dataset']}, {row['query_index']}")

        # Training effects are defined against original R7, which never used benchmark labels.
        # The held-out action is applied to the guarded prefix used by the current agent.
        frozen = np.rint(np.reciprocal(candidate_features[:, 3])).astype(int)
        proposals = specialists(candidate_features)
        frozen_inputs = query_features(candidate_features, frozen, proposals)
        query_inputs.append(query_features(candidate_features, shortlist, proposals))
        baseline_inputs.append(frozen_inputs)
        raw.append(score_options(frozen, proposals, evidence, known, measure(frozen, evidence, known, row["previous"]["reciprocal_rank"])))
        macro.append(score_options(shortlist, proposals, evidence, known, before))
        available.append([True, *(name in proposals and shortlist[proposals[name]] > TOP_K for name, _ in SLOTS.values())])
        unique = mmseqs2_first_three(candidate_features)
        resolved = resolve_mmseqs2_ties(candidate_features, shortlist)
        for name in INTERLEAVES:
            if name == "mmseqs2_interleave_disagree":
                if i in prefix:
                    result, traces[i] = run_shortlist_rule(shortlist, candidate_features, evidence, known, before)
                    interleaved[name].append(result)
                else:
                    interleaved[name].append(before)
                continue
            # The conservative form uses the previously tested pool-size and calibration guard.
            candidates = resolved if name == "mmseqs2_interleave_ties" else unique
            enable = bool(candidates) and any(shortlist[candidate] > TOP_K for candidate in candidates)
            if name == "mmseqs2_interleave_disjoint" and enable:
                enable = i in prefix and all(shortlist[candidate] > TOP_K for candidate in candidates)
            if enable:
                revised = interleave(shortlist, candidates, 2 if name.endswith("keep_two") else 1)
                interleaved[name].append(measure(revised, evidence, known, before[1]))
            else:
                interleaved[name].append(before)

    # Fitting and prediction use the same feature definition but can have different R7 ranks.
    choices = choose_held_out(np.asarray(baseline_inputs), np.asarray(query_inputs), np.asarray(raw),
                              np.asarray(available), datasets, reactions, groups)
    base_options = ("previous", *SLOTS)
    experiment = np.asarray(macro)
    fitted = experiment[np.arange(len(queries)), choices]
    result = {name: experiment[:, i] for i, name in enumerate(base_options)}
    result["held_out_gate"] = fitted
    result["held_out_gate_no_local"] = np.where(local[:, None], experiment[:, 0], fitted)
    result.update({name: np.asarray(values) for name, values in interleaved.items()})
    by_dataset = {}
    for dataset in DATASETS:
        mask = datasets == dataset
        by_dataset[dataset] = {name: dict(zip(("recall_at_10", "mrr"), values[mask].mean(axis=0).tolist(), strict=True))
                               for name, values in result.items()}
    totals = {name: {metric: mean(s[name][metric] for s in by_dataset.values()) for metric in ("recall_at_10", "mrr")}
              for name in result}
    OUTPUT.mkdir(parents=True, exist_ok=True)
    write(OUTPUT / "summary.json", {"macro": totals, "datasets": by_dataset, "query_count": len(queries),
                                    "studies": len(set(groups)), "budget": TOP_K, "eligible_pool_queries": len(prefix),
                                    "shortlists_changed_under_guard": sum(bool(trace["applied"] and trace["admitted"])
                                                                         for trace in traces.values())})
    write(OUTPUT / "queries.json.gz", [
        {"dataset": row["dataset"], "query_index": row["query_index"], "study": str(groups[i]),
         "gate": base_options[choices[i]], "selected_with_local_guard": base_options[0 if local[i] else choices[i]],
         "shortlist_trace": traces.get(i),
         "metrics": {name: values[i].tolist() for name, values in result.items()}}
        for i, row in enumerate(queries)
    ])
    for name, values in totals.items():
        print(name, values)


if __name__ == "__main__":
    main()
