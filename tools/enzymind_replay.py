"""Store the decisions before evaluating public historical outcomes."""

from itertools import combinations
from math import isfinite
from time import perf_counter

from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

from enzyme_miner.enzymind_decision import ORDER, assess, decisions, percentiles
from enzyme_miner.enzymind_experts import EXPERTS, archived_experts, expert_totals


METHODS = ("V0", "V1", *EXPERTS, "V3", "V4", "V5", "V6", "All Models")
PAIRS = (("V4", "V3"), ("V5", "V3"), ("V6", "V4"), ("V6", "V5"), ("V6", "V3"),
         ("V6", "V0"), ("V6", "V1"), ("V4", "fixed_equal_calls"))


def rank_expert(scores):
    return sorted(scores, key=lambda key: (-scores[key], key))


def decision_row(panel, k, rounds, method, order, ids, *, evidence=None, trace=None, seconds=None, **extra):
    record = {"dataset": panel["dataset"], "query_id": panel["query_id"], "split": panel["split"],
              "k": k, "rounds": rounds, "method": method, "ranking": order,
              "top": order[:k], "unranked": sorted(set(ids) - set(order)), "n": len(ids), **extra}
    if evidence is not None:
        record["score"] = evidence["score"]
        record["fixed_ranking"] = evidence["fixed"]
        if method in {"V5", "V6", "Fixed Evidence Control"} or method.startswith("w/o"):
            record["votes"], record["effective_votes"] = evidence["votes"], evidence["runs"]
    if trace is not None:
        record["requests"] = trace
        record.update(expert_totals(trace))
        record["replay_seconds"] += seconds or 0
    return record


def decide_panel(panel, source):
    # The policy sees stable IDs and a callback, never the candidate records or labels.
    ids = tuple(sorted(row["id"] for row in panel["candidates"]))
    if len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate candidate identities in {panel['query_id']}")
    blind = [{"id": row["id"], "scores": row["scores"]} for row in panel["candidates"]]
    budgets = (2, 3, 4)
    sizes = (1, 2) if panel["dataset"] == "A00" else (5, 10)
    for k in sizes:
        if len(ids) < k:
            for rounds in budgets:
                for method in METHODS:
                    yield decision_row(panel, k, rounds, method, [], ids, reason="candidate_pool_smaller_than_k")
            continue
        separate = archived_experts(blind, source)
        singles = {}
        for model in EXPERTS:
            scores = separate.fetch(model, ids)
            started = perf_counter()
            order = rank_expert(scores)
            singles[model] = (scores, order, perf_counter() - started)
        for rounds in budgets:
            fixed, adaptive = archived_experts(blind, source), archived_experts(blind, source)
            shared = decisions(ids, k, fixed.fetch, adaptive.fetch, rounds)
            for method in ("V3", "V4", "V5", "V6"):
                track = "fixed" if method in {"V3", "V5"} else "adaptive"
                trail = fixed if track == "fixed" else adaptive
                evidence = shared[track]
                yield decision_row(
                    panel, k, rounds, method, shared["rankings"][method], ids, evidence=evidence,
                    trace=trail.trace, seconds=shared["ranking_seconds"][method],
                    stop=evidence["stop"], policy_trace=evidence["trace"], physical_trace=track,
                )
            for model, (scores, order, runtime) in singles.items():
                trace = [next(item for item in separate.trace if item["model"] == model)]
                yield decision_row(panel, k, rounds, model, order, ids, trace=trace, seconds=runtime, score=scores)
            yield decision_row(
                panel, k, rounds, "All Models", [], ids, trace=separate.trace, reason="nine_model_cost_reference",
            )
            for method in ("V0", "V1"):
                archived = panel.get("baselines", {}).get(method)
                if isinstance(archived, dict) and archived.get("complete") and set(archived["ranking"]) == set(ids):
                    order = archived["ranking"]
                    yield decision_row(panel, k, rounds, method, order, ids,
                                       provenance=archived.get("provenance"), reason=None)
                else:
                    yield decision_row(panel, k, rounds, method, [], ids, reason="no_verified_exact_panel_ranking")

            equal_calls = len(adaptive.trace)
            prefix = [item["model"] for item in fixed.trace[:equal_calls]]
            transformed = {m: percentiles(ids, fixed.observed[m]) for m in ORDER[:rounds]}
            start = perf_counter()
            equal = assess(ids, k, {m: transformed[m] for m in prefix})
            yield decision_row(panel, k, rounds, "fixed_equal_calls", equal["fixed"], ids,
                               evidence=equal, trace=fixed.trace[:equal_calls], seconds=perf_counter() - start,
                               reason="diagnostic_uses_adaptive_call_count")
            if rounds == 4:
                yield decision_row(panel, k, rounds, "Fixed Evidence Control", shared["rankings"]["V5"], ids,
                                   evidence=shared["fixed"], trace=fixed.trace,
                                   seconds=shared["ranking_seconds"]["V5"])
                for label, excluded in (("Reaction Specificity", {"EzHit", "EnzymeCAGE"}),
                                        ("Substrate Specificity", {"EZSpecificity"}), ("Kinetics", {"CatPred"})):
                    started = perf_counter()
                    reduced = assess(ids, k, {m: values for m, values in transformed.items() if m not in excluded})
                    yield decision_row(panel, k, rounds, f"w/o {label}", reduced["robust"], ids,
                                       evidence=reduced, trace=fixed.trace, seconds=perf_counter() - started,
                                       reason="ablation_after_four_columns_were_requested")


def finite(value):
    try:
        value = float(value)
        return value if isfinite(value) else None
    except (ValueError, TypeError):
        return None


def evaluate(decision, labels):
    order, k = decision["ranking"], decision["k"]
    top = order[:k]
    binary = {key: value for key, label in labels.items()
              if (value := finite(label.get("label_binary"))) in (0, 1)}
    positives = {key for key, value in binary.items() if value == 1}
    enough = len(top) == k
    top_labels_known = all(key in binary for key in top)
    hits = len(set(top) & positives) if enough and top_labels_known else None
    mrr = None
    if order and positives and all(key in binary for key in order):
        mrr = next((1 / index for index, key in enumerate(order, 1) if key in positives), 0.0)
    recall = len(set(top) & positives) / len(positives) if enough and positives else None
    score = decision.get("score", {})
    if "effective_votes" in decision and decision["effective_votes"] >= 2:
        score = {key: decision["votes"][key] * 2 + score[key] for key in order}
    measure = [(binary[key], score[key]) for key in order if key in binary and finite(score.get(key)) is not None]
    auc = ap = scc = None
    if len({label for label, _ in measure}) > 1:
        truth, observed = zip(*measure)
        auc, ap = float(roc_auc_score(truth, observed)), float(average_precision_score(truth, observed))
    continuous = [(label, score[key]) for key in order
                  if (label := finite(labels.get(key, {}).get("label_continuous"))) is not None
                  and finite(score.get(key)) is not None]
    if len(continuous) > 1:
        left, right = zip(*continuous)
        if len(set(left)) > 1 and len(set(right)) > 1:
            scc = finite(spearmanr(left, right).statistic)
    fields = ("dataset", "query_id", "split", "k", "rounds", "method", "n", "logical_calls", "logical_requests",
              "successful_predictions", "cache_hits", "actual_predictions", "actual_batches", "actual_seconds",
              "replay_seconds", "reason")
    return {
        **{key: decision.get(key) for key in fields}, "paradigm": "cache_replay",
        "status": "ok" if hits is not None else "insufficient_top_k" if not enough else "missing_top_k_label",
        "returned": len(order), "unscored": len(decision["unranked"]), "known_positives": len(positives),
        "hits": hits, "p_at_k": hits / k if hits is not None else None,
        "mrr": mrr, "recall_at_k": recall, "auroc": auc, "ap": ap, "scc": scc,
    }


def paired_effects(decisions_by_query, records_by_query):
    for key, group in decisions_by_query.items():
        evaluated = records_by_query[key]
        for left, right in PAIRS:
            if left not in group or right not in group:
                continue
            first, second = group[left], group[right]
            a, b = evaluated[left], evaluated[right]
            outcomes = {}
            for metric in ("hits", "p_at_k", "mrr", "recall_at_k", "logical_calls", "logical_requests", "replay_seconds"):
                outcomes[metric + "_delta"] = a[metric] - b[metric] if a[metric] is not None and b[metric] is not None else None
            direction = outcomes["hits_delta"]
            yield {
                "dataset": key[0], "split": key[1], "query_id": key[2], "k": key[3], "rounds": key[4],
                "comparison": f"{left}-{right}",
                "result": "" if direction is None else "win" if direction > 0 else "loss" if direction < 0 else "tie",
                "replacement_count": len(set(first["top"]) - set(second["top"])) if first["top"] and second["top"] else None,
                **outcomes,
            }
