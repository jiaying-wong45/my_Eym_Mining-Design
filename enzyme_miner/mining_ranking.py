"""Rank the mined sequence union while retaining each channel's evidence and coverage."""

from itertools import groupby
from math import isfinite

from .benchmarks import fingerprint
from .mining_prefix import MIN_POOL, MIN_SCORE_GAIN, PREFIX_SIZE, prefix_model, prefix_probabilities
from .mining_selector import OPTIONS, select_order, selector_features, selector_model
from .mining_shortlist import SHORTLIST_K, interleaved_priority, shortlist_nominees
from .sources import digest
from .compatibility.inputs import read_json


CHANNELS = ("R0", "R1", "R2", "R3", "R4")
SOURCES = ("annotation", "reaction_similarity", "homology", "ezhit")
RERANKERS = ("r7", "sequence_weighted", "mmseqs2", "ezhit", "adaptive", "adaptive_prefix", "adaptive_shortlist")
DEFAULT_R7_RERANKER = "adaptive"
SINGLE_CHANNEL = {"mmseqs2": "R2", "pfam": "R3", "ezhit": "R4"}
PROTECTED_K = 100


def channel_scores(channels, pool, ezhit_scores):
    scores = {name: {} for name in CHANNELS}

    def add(channel, key, value):
        if key in pool and isinstance(value, (int, float)) and isfinite(value):
            scores[channel][key] = max(value, scores[channel].get(key, -float("inf")))

    def identity(row):
        return row.get("sequence_id") or fingerprint(row["sequence"])

    for row in channels.get("annotation", {}).get("candidates", ()):
        matches = {match for item in row.get("retrieval_evidence", ()) for match in item.get("match_types", ())}
        if row.get("exact_reaction_annotation") or "exact_reaction_annotation" in matches:
            add("R0", identity(row), 2.0)
        elif matches & {"full_ec_annotation", "protein_index_ec_match"}:
            add("R0", identity(row), 1.0)
    for row in channels.get("reaction_similarity", {}).get("candidates", ()):
        for item in row.get("evidence", ()):
            add("R1", identity(row), item.get("drfp_tanimoto"))
    for row in channels.get("homology", {}).get("candidates", ()):
        for item in row.get("evidence", ()):
            method = {"MMseqs2": "R2", "Pfam/HMMER": "R3"}.get(item.get("type"))
            if method:
                add(method, identity(row), item.get("bitscore"))
    for row in channels.get("ezhit", {}).get("candidates", ()):
        add("R4", identity(row), row.get("evidence", {}).get("probability"))
    for key in pool.keys() & ezhit_scores.keys():
        add("R4", key, ezhit_scores[key].get("probability"))
    return scores


def ranked_groups(values):
    ordered = sorted(values, key=values.__getitem__, reverse=True)
    # Score groups are ranked together. The stable sequence id breaks only display order.
    offset = 0
    for _, keys in groupby(ordered, key=values.__getitem__):
        group = sorted(keys)
        yield offset + 1, offset + len(group), group
        offset += len(group)


def evidence_ranks(scores):
    ranks = {}
    for name, values in scores.items():
        for first, _, group in ranked_groups(values):
            for key in group:
                ranks.setdefault(key, {})[name] = first
    return ranks


def reciprocal(ranks, name, offset):
    return 1 / (offset + ranks[name]) if name in ranks else 0.0


def fusion(ranks, reranker, exact_annotation=False):
    if reranker in SINGLE_CHANNEL:
        return reciprocal(ranks, SINGLE_CHANNEL[reranker], 60)
    offset = 60 if reranker in {"r7", "homology_ezhit", "mmseqs2_ezhit"} else 10
    a, b, c, d, e = (reciprocal(ranks, name, offset) for name in CHANNELS)
    homology = max(c, d)
    if reranker == "homology_ezhit":
        return homology + e
    if reranker == "mmseqs2_ezhit":
        return c + e
    if reranker == "sequence_weighted":
        return 0.5 * a + 0.75 * b + max(2 * c, d) + e
    if reranker == "model_weighted":
        return 0.25 * a + 0.25 * b + 0.5 * homology + 3 * e
    if reranker == "corroborated":
        supported = homology > 0 or e >= 1 / 20
        if not exact_annotation:
            a = 0.25 * a if supported else 0.0
        return a + (0.75 * b if supported else 0.0) + homology + e
    return a + b + homology + e


def rank_scores(scores, reranker="r7", *, protected_k=PROTECTED_K):
    """Return protected, recalibrated positions and the original R7 ranks for scored proteins."""
    if reranker not in OPTIONS.values() or protected_k < 1:
        raise ValueError("Unknown R7 reranker or invalid protected prefix")
    ranks = evidence_ranks(scores)
    baseline = {key: fusion(value, "r7") for key, value in ranks.items()}
    original_rank = {key: last for _, last, group in ranked_groups(baseline) for key in group}
    retained = {key for key, position in original_rank.items() if position <= protected_k}
    annotation = scores.get("R0", {})
    selected = {key: (fusion(ranks[key], reranker, annotation.get(key) == 2.0), baseline[key]) for key in retained}
    return {"scored_count": len(baseline), "protected_count": len(retained),
            "ranking": [{"sequence_id": key, "rank": last, "original_r7_rank": original_rank[key],
                         "r7_score": baseline[key], "rerank_score": selected[key][0],
                         "channel_ranks": ranks[key]}
                        for _, last, group in ranked_groups(selected) for key in group]}


def load_ezhit_scores(path, channel):
    checksum = channel.get("scores_sha256")
    if not checksum:
        return {}, "retrieved_hits"
    try:
        if digest(path) == checksum:
            rows = read_json(path)
            if isinstance(rows, dict):
                return rows, "verified_score_artifact"
    except (OSError, ValueError):
        pass
    return {}, "score_artifact_unavailable"


def rerank_prefix(ranking, scores):
    if len(scores["R4"]) <= MIN_POOL:
        return {"applied": False, "reason": "within_original_pool_budget"}
    rows = [row for row in ranking if row["rank"] <= PREFIX_SIZE]
    if len(rows) < 2:
        return {"applied": False, "reason": "insufficient_prefix_candidates"}
    try:
        probabilities = prefix_probabilities(rows, scores, prefix_model())
    except (OSError, ValueError, KeyError, TypeError):
        return {"applied": False, "reason": "prefix_model_unavailable"}
    first = max(probabilities[row["sequence_id"]] for row in rows if row["rank"] == rows[0]["rank"])
    if max(probabilities.values()) <= first + MIN_SCORE_GAIN:
        return {"applied": False, "reason": "insufficient_score_gain"}
    by_id = {row["sequence_id"]: row for row in rows}
    ordering = {key: (probabilities[key], -row["rank"]) for key, row in by_id.items()}
    new_prefix = []
    for _, last, keys in ranked_groups(ordering):
        for key in keys:
            row = by_id[key]
            row["rank_before_prefix"] = row["rank"]
            row["rank"] = last
            new_prefix.append(row)
    ranking[:len(rows)] = new_prefix
    return {"applied": True, "reason": "candidate_score_gain", "prefix_size": len(rows)}


def rerank_shortlist(ranking):
    rows = {row["sequence_id"]: row for row in ranking}
    current_rank = {key: row["rank"] for key, row in rows.items()}
    sequence_rank = {key: row["channel_ranks"]["R2"] for key, row in rows.items() if "R2" in row["channel_ranks"]}
    nominees, reason = shortlist_nominees(current_rank, sequence_rank)
    if not nominees:
        return {"applied": False, "reason": reason}
    priorities = interleaved_priority(current_rank, nominees)
    updated = []
    for _, last, keys in ranked_groups({key: -value for key, value in priorities.items()}):
        for key in keys:
            row = rows[key]
            if row["rank"] != last:
                row["rank_before_shortlist"] = row["rank"]
                row["rank"] = last
            updated.append(row)
    admitted = [row["sequence_id"] for row in updated
                if row["rank"] <= SHORTLIST_K < current_rank[row["sequence_id"]]]
    ranking[:] = updated
    return {"applied": True, "reason": reason, "admitted": admitted}


def rank_mined_union(channels, candidates, ezhit_file, *, reranker=DEFAULT_R7_RERANKER, limit=None):
    """Produce an agent result using the frozen union and available, verified channel scores."""
    if reranker not in RERANKERS:
        raise ValueError("未知 R7 重排策略。")
    pool = {row["sequence_id"]: row for row in candidates}
    stored, source = load_ezhit_scores(ezhit_file, channels.get("ezhit", {}))
    scores = channel_scores(channels, pool, stored)
    incomplete = [name for name in SOURCES if not channels.get(name, {}).get("complete")]
    effective, fallback, selection = reranker, None, None
    if reranker != "r7" and (incomplete or source == "score_artifact_unavailable"):
        effective, fallback = "r7", "incomplete_evidence"
    elif reranker in {"adaptive", "adaptive_prefix", "adaptive_shortlist"}:
        if not pool or pool.keys() != scores["R4"].keys():
            effective, fallback = "r7", "adaptive_requires_full_ezhit_scores"
        else:
            try:
                selection = select_order(selector_features(scores), selector_model())
            except (OSError, ValueError, KeyError, TypeError):
                effective, fallback = "r7", "adaptive_selector_unavailable"
            else:
                effective = selection["reranker"]
    ranked = rank_scores(scores, effective)
    required = (SINGLE_CHANNEL | {"sequence_weighted": "R2"}).get(effective)
    if required and not any(required in row["channel_ranks"] for row in ranked["ranking"]):
        effective, fallback = "r7", "reranker_has_no_scores_in_protected_pool"
        ranked = rank_scores(scores, effective)
    elif effective in {"ezhit", "sequence_weighted"} and any("R4" not in row["channel_ranks"] for row in ranked["ranking"]):
        effective, fallback = "r7", "incomplete_ezhit_coverage_in_protected_pool"
        ranked = rank_scores(scores, effective)
    prefix = None
    if reranker in {"adaptive_prefix", "adaptive_shortlist"}:
        prefix = (rerank_prefix(ranked["ranking"], scores) if fallback is None
                  else {"applied": False, "reason": fallback})
    k = SHORTLIST_K if limit is None else max(0, min(PROTECTED_K, limit))
    shortlist = None
    if reranker == "adaptive_shortlist":
        if fallback is not None:
            shortlist = {"applied": False, "reason": fallback}
        elif k != SHORTLIST_K or len(pool) <= MIN_POOL:
            shortlist = {"applied": False, "reason": "outside_validated_pool_or_shortlist_size"}
        elif prefix["reason"] == "prefix_model_unavailable":
            shortlist = {"applied": False, "reason": prefix["reason"]}
        else:
            shortlist = rerank_shortlist(ranked["ranking"])
    for row in ranked["ranking"]:
        row["accession"] = pool[row["sequence_id"]]["accession"]
    status = "empty" if not ranked["scored_count"] else "cutoff_tie" if not ranked["ranking"] else (
        "partial" if incomplete or fallback or source == "score_artifact_unavailable" else "complete")
    return {**ranked, "status": status,
            "method": "R7", "candidate_pool": "retrieved_sequence_union", "candidate_count": len(pool),
            "protected_k": PROTECTED_K, "requested_reranker": reranker, "applied_reranker": effective,
            "fallback_reason": fallback, "incomplete_sources": incomplete, "adaptive_selection": selection,
            "prefix_refinement": prefix, "shortlist_refinement": shortlist,
            "channel_score_counts": {name: len(values) for name, values in scores.items()},
            "ezhit_score_source": source, "requested_shortlist_k": k,
            "shortlist": [row for row in ranked["ranking"] if row["rank"] <= k]}
