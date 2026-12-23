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


def workbench_decision(mining, score_file, *, k=5, rounds=4):
    """Use only registered exact scores that the normal mining workflow already collected."""
    from .enzymind_decision import decisions
    from .mining_ranking import load_ezhit_scores

    ids = [row["sequence_id"] for row in mining["union"]]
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

    providers = {"EzHit": request_ezhit, "EnzymeCAGE": request_cage}
    fixed = ExpertScores(providers, source="existing_workbench_scores")
    adaptive = ExpertScores(providers, source="existing_workbench_scores")
    result = decisions(ids, k, fixed.fetch, adaptive.fetch, rounds=rounds)
    result.update(
        k=k, rounds=rounds,
        status="available_scores" if result["rankings"]["V6"] else "no_scores",
        model_requests={"fixed": fixed.trace, "adaptive": adaptive.trace},
        missing_models=[model for model in ("CatPred", "EZSpecificity") if model not in providers],
    )
    return result
