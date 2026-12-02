"""Apply the screening and sequence-cache policies to supplied model evidence."""

import math
from collections import Counter
from hashlib import sha256


METRICS = ("kcat", "tm", "solubility")
PROPERTY_LIMITS = {"kcat": 0.10, "tm": 0.02, "solubility": 0.03}


def sequence_key(row):
    return row.get("sequence_sha256") or sha256(row["sequence"].encode("ascii")).hexdigest()


def auxiliary_delta(values):
    # Fixed scales allow the same score to be used at different inference budgets.
    evidence = {}
    if "kcat" in values:
        kcat = max(values["kcat"], 1e-3)
        evidence["kcat"] = PROPERTY_LIMITS["kcat"] * max(-1, min(1, math.log10(kcat) / 3))
    if "tm" in values:
        evidence["tm"] = PROPERTY_LIMITS["tm"] * max(-1, min(1, (values["tm"] - 50) / 30))
    if "solubility" in values:
        evidence["solubility"] = PROPERTY_LIMITS["solubility"] * max(-1, min(1, 2 * values["solubility"] - 1))
    return evidence


def sequence_property_scorer(property_scores):
    """Reuse successful sequence-only predictions within one fixed-host replay."""
    cache = {"tm": {}, "solubility": {}}
    models = {}

    def score(query, proteins, selected, metrics):
        keys = {accession: sequence_key(proteins[accession]) for accession in selected}
        values = {accession: {} for accession in selected}
        pending = {}
        trace = {"requested_candidate_metric_calls": 0, "wall_seconds": 0.0, "missing": {}, "cache_hits": 0}
        for accession, key in keys.items():
            missing_metrics = []
            for metric in metrics:
                saved = cache.get(metric, {})
                if key in saved:
                    values[accession][metric] = saved[key]
                    trace["cache_hits"] += 1
                else:
                    missing_metrics.append(metric)
            if missing_metrics:
                pending.setdefault(tuple(missing_metrics), []).append(accession)
        for needed, accessions in pending.items():
            predictions, batch = property_scores(query, proteins, accessions, needed)
            trace["requested_candidate_metric_calls"] += batch["requested_candidate_metric_calls"]
            trace["wall_seconds"] += batch["wall_seconds"]
            trace["missing"].update(batch["missing"])
            models.update(batch["models"])
            for accession, predicted in predictions.items():
                values[accession].update(predicted)
                for metric in predicted.keys() & cache.keys():
                    cache[metric][keys[accession]] = predicted[metric]
        trace["available"] = dict(Counter(metric for value in values.values() for metric in value))
        trace["models"] = {metric: models[metric] for metric in metrics if metric in models}
        return values, trace

    return score


def rank_candidates(method, query, proteins, specificity, k, budget, *, scorer):
    # Published lab identifiers can encode hit counts. Keep tie breaks sequence-derived.
    tie_break = {key: sequence_key(row) for key, row in proteins.items()}
    all_ids = sorted(proteins, key=tie_break.get)
    if method not in {"kcat_only", "property_fusion"} and not specificity:
        return None
    primary = {key: specificity[key][0] for key in all_ids} if specificity else {}
    order = sorted(all_ids, key=lambda key: (-primary[key], tie_break[key])) if primary else all_ids
    if method == "specificity":
        selected, metrics = [], ()
    elif method == "kcat_only":
        selected, metrics = all_ids, ("kcat",)
    elif method in {"property_fusion", "fixed_fusion"}:
        selected, metrics = all_ids, METRICS
    elif method == "fixed_budget":
        selected, metrics = order[:budget], METRICS
    else:
        cutoff = primary[order[k - 1]]
        # Compare proximity to the Top-K boundary with ensemble disagreement.
        selected = sorted(all_ids, key=lambda key: (abs(primary[key] - cutoff) - specificity[key][1], tie_break[key]))[:budget]
        metrics = ("kcat",) if method == "adaptive_kcat" else METRICS
    values, trace = scorer(query, proteins, selected, metrics) if selected else ({}, {
        "requested_candidate_metric_calls": 0, "wall_seconds": 0.0, "available": {}, "missing": {}, "models": {},
    })
    trace["allocated_candidate_metric_calls"] = len(selected) * len(metrics)
    trace["selected_accessions"] = selected
    if method == "kcat_only" and any("kcat" not in values[key] for key in all_ids):
        return {"status": "incomplete_kcat", "trace": trace}
    if method == "property_fusion" and any(not values[key] for key in all_ids):
        return {"status": "incomplete_properties", "trace": trace}
    ranked = []
    for key in all_ids:
        properties = values.get(key, {})
        contributions = auxiliary_delta(properties)
        base = 0.0 if method == "property_fusion" else primary.get(key, 0.0)
        score = properties["kcat"] if method == "kcat_only" else base + sum(contributions.values())
        ranked.append({"accession": key, "family": proteins[key]["family"], "score": round(score, 10),
                       "source_accession": proteins[key]["source_accession"],
                       "specificity": primary.get(key), "ensemble_std": specificity.get(key, (None, None))[1],
                       "predicted_properties": properties,
                       "auxiliary_contributions": {} if method == "kcat_only" else contributions})
    ranked.sort(key=lambda row: (-row["score"], tie_break[row["accession"]]))
    return {"status": "scored", "trace": trace, "ranked": ranked, "top_k": ranked[:k]}
