"""Request-local EnzyMind model access and provenance for one candidate panel."""

from functools import cache
from math import isfinite
from time import perf_counter


EXPERTS = {
    "EzHit": ("P0", "reaction_match", "model_score"),
    "CatPred": ("P0", "kcat", "archived_monotone_kcat_score"),
    "EnzymeCAGE": ("P0", "reaction_match_structure", "model_score"),
    "EZSpecificity": ("P0", "substrate_match", "model_score"),
    "TmProt": ("P1", "tm", "degC"),
    "NetSolP": ("P1", "soluble_expression_E_coli", "model_score"),
    "DLKcat": ("P2", "kcat", "archived_monotone_kcat_score"),
    "UniKP": ("P2", "kcat", "archived_monotone_kcat_score"),
    "DEKP": ("P2", "kcat", "archived_monotone_kcat_score"),
}


def valid_score(value):
    try:
        value = float(value)
        return value if isfinite(value) else None
    except (TypeError, ValueError):
        return None


class ExpertScores:
    """Expose only the scores of the requested expert to the ranking policy."""

    def __init__(self, providers, *, source, unavailable_reason="no_exact_model_cache"):
        self.providers = providers
        self.source = source
        self.unavailable_reason = unavailable_reason
        self.trace = []
        self.observed = {}

    def available(self, model):
        return model in self.providers

    def fetch(self, model, ids):
        started = perf_counter()
        provided = self.providers.get(model)
        reason = self.unavailable_reason if provided is None else None
        try:
            values = provided(ids) if provided is not None else {}
        except (OSError, ValueError, KeyError) as error:
            values, reason = {}, str(error)
        scores = {key: value for key in ids if (value := valid_score(values.get(key))) is not None}
        if not scores and reason is None:
            reason = "no_scores_for_requested_candidates"
        self.observed[model] = scores
        self.trace.append({
            "model": model, "endpoint": EXPERTS[model][1], "source": self.source,
            "logical_requests": len(ids), "successful_predictions": len(scores), "cache_hits": len(scores),
            "actual_predictions": 0, "actual_batches": 0, "actual_seconds": None,
            "replay_seconds": perf_counter() - started, "reason": reason,
        })
        return scores


def expert_totals(trace):
    return {
        "logical_calls": len(trace),
        **{key: sum(item[key] for item in trace) for key in
           ("logical_requests", "successful_predictions", "cache_hits", "actual_predictions", "actual_batches")},
        "actual_seconds": None, "replay_seconds": sum(item["replay_seconds"] for item in trace),
    }


def archived_experts(candidates, source):
    rows = {row["id"]: row["scores"] for row in candidates}

    def request(model, ids):
        return {key: rows[key].get(model) for key in ids}

    return ExpertScores(
        {model: lambda ids, model=model: request(model, ids) for model in EXPERTS},
        source=source,
    )


def workbench_decision(mining, score_file, *, k=5, rounds=4, model_providers=None,
                       score_cache=None, candidate_ids=None):
    """Run the same decision policy for existing scores and trusted model workers."""
    from .enzymind_decision import decisions
    from .mining_ranking import load_ezhit_scores

    selected = set(candidate_ids) if candidate_ids is not None else None
    candidates = [row for row in mining["union"] if selected is None or row["sequence_id"] in selected]
    ids = [row["sequence_id"] for row in candidates]
    if selected is not None and selected != set(ids):
        raise ValueError("The EnzyMind candidate shortlist is outside the workbench pool")
    if len(ids) < k:
        return {"status": "insufficient_candidates", "k": k, "rounds": rounds, "rankings": {}}

    @cache
    def cached_ezhit():
        rows, _ = load_ezhit_scores(score_file, mining["channels"].get("ezhit", {}))
        return rows

    def request_ezhit(requested):
        rows = cached_ezhit()
        return {key: rows.get(key, {}).get("probability") for key in requested}

    def request_cage(requested):
        allowed = set(requested)
        return {row["sequence_id"]: row["structure_score"]
                for row in mining["structure_review"].get("ranking", ())
                if row["sequence_id"] in allowed}

    cached_providers = {"EzHit": request_ezhit, "EnzymeCAGE": request_cage}
    model_providers = model_providers or {}
    fixed = ExpertScores(cached_providers, source="existing_workbench_scores")
    adaptive = ExpertScores(cached_providers, source="existing_workbench_scores")
    fixed_trace, adaptive_trace = [], []
    runtime = None
    if model_providers:
        from .enzymind_runtime import RuntimeExperts

        runtime = RuntimeExperts(mining["reaction"], candidates, model_providers, cache=score_cache)

    @cache
    def run_model(model, requested):
        scores = runtime.fetch(model, requested)
        return scores, runtime.trace[-1]

    def fetch(legacy, trace, model, requested):
        if model in model_providers:
            used = len(runtime.trace)
            scores, record = run_model(model, tuple(sorted(requested)))
            if len(runtime.trace) == used:
                record = {**record, "source": "same_run_reuse", "actual_predictions": 0,
                          "actual_batches": 0, "actual_seconds": None, "provider_calls": 0,
                          "provider_seconds": 0, "cache_hits": len(scores), "persistent_cache_hits": 0,
                          "archive_predictions": 0, "replay_seconds": 0}
        else:
            scores = legacy.fetch(model, requested)
            record = legacy.trace[-1]
        trace.append(record)
        return scores

    result = decisions(ids, k, lambda model, keys: fetch(fixed, fixed_trace, model, keys),
                       lambda model, keys: fetch(adaptive, adaptive_trace, model, keys), rounds=rounds)
    evidence = {}
    for model, (priority, endpoint, _) in EXPERTS.items():
        if priority != "P0":
            continue
        row = next((item for item in fixed_trace if item["model"] == model), None)
        if row:
            evidence[model] = {**row, "candidate_count": len(ids)}
            if model == "EzHit" and model not in model_providers:
                channel = mining["channels"].get("ezhit", {})
                evidence[model].update(
                    retrieval_predictions_this_run=channel.get("predictions_computed_this_run", 0),
                    retrieval_device=channel.get("device"),
                    retrieval_reused=channel.get("prediction_reused"),
                )
        else:
            evidence[model] = {"model": model, "endpoint": endpoint, "source": "not_requested",
                               "candidate_count": len(ids), "successful_predictions": 0,
                               "actual_predictions": 0, "reason": "not_requested"}
    if runtime is not None:
        result["model_predictions"] = runtime.outcomes
    result.update(
        k=k, rounds=rounds, candidate_count=len(ids), model_evidence=evidence,
        status="available_scores" if result["rankings"]["V6"] else "no_scores",
        model_requests={"fixed": fixed_trace, "adaptive": adaptive_trace},
        missing_models=[model for model, row in evidence.items() if not row["successful_predictions"]],
    )
    return result
