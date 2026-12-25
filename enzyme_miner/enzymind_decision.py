"""Replay frozen candidate panels using the EnzyMind V3–V6 decision rules."""

from itertools import groupby
from math import isfinite
from statistics import mean
from time import perf_counter


E, T, C, S = "EzHit", "CatPred", "EnzymeCAGE", "EZSpecificity"
ORDER = (E, T, C, S)
PRIMARY = (E, T, C)
AUX_POLICY = "primary-three-aux-ezspecificity-v1"


def percentiles(ids, values):
    """Convert an observed column to within-query percentiles with average ties."""
    valid = []
    for candidate in ids:
        try:
            value = float(values.get(candidate))
        except (TypeError, ValueError):
            continue
        if isfinite(value):
            valid.append((value, candidate))
    valid.sort()
    size = len(valid)
    if size < 2 or valid[0][0] == valid[-1][0]:
        return {}
    result = {}
    below = 0
    for _, entries in groupby(valid, key=lambda pair: pair[0]):
        tied = list(entries)
        percentile = (below + (len(tied) - 1) / 2) / (size - 1)
        result.update((candidate, percentile) for _, candidate in tied)
        below += len(tied)
    return result


def _assess(ids, k, visible):
    usable = [model for model in ORDER if visible.get(model)]

    def fixed(omit=None):
        score = {}
        for candidate in ids:
            values = [visible[model][candidate] for model in usable
                      if model != omit and candidate in visible[model]]
            if values:
                score[candidate] = round(mean(values), 12)
        order = sorted(score, key=lambda candidate: (-score[candidate], candidate))
        top = set(order[:k])
        clear = len(order) > k and score[order[k - 1]] > score[order[k]]
        return score, order, top, clear

    started = perf_counter()
    score, base, top, clear = fixed()
    base_seconds = perf_counter() - started

    started = perf_counter()
    votes = dict.fromkeys(base, 0)
    changes, runs = {}, 0
    stable = clear and len(usable) >= 2
    if len(usable) >= 2:
        for model in usable:
            _, _, alternative, gap = fixed(model)
            changes[model] = len(top - alternative)
            stable = stable and gap and top == alternative
            if len(alternative) == k:
                runs += 1
                for candidate in alternative:
                    votes[candidate] += 1
    omission_seconds = perf_counter() - started

    started = perf_counter()
    robust = (sorted(base, key=lambda candidate: (-votes[candidate], -score[candidate], candidate))
              if runs >= 2 else base[:])
    vote_sort_seconds = perf_counter() - started

    result = {
        "fixed": base,
        "robust": robust,
        "score": score,
        "votes": votes,
        "runs": runs,
        "changes": changes,
        "stable": stable,
        "unranked": sorted(set(ids) - set(base)),
    }
    return result, base_seconds, omission_seconds, vote_sort_seconds


def assess(ids, k, visible):
    """Rank candidate IDs using only the supplied, already-normalized columns."""
    return _assess(ids, k, visible)[0]


def _replay(ids, k, fetch, adaptive, rounds, eligible=ORDER):
    ids = tuple(sorted(ids))
    if len(set(ids)) != len(ids) or not 1 <= k <= len(ids) or rounds not in (2, 3, 4):
        raise ValueError("Check unique IDs, K and budget")
    visible, trace = {}, []
    if tuple(eligible) not in (ORDER, PRIMARY):
        raise ValueError("Unrecognized scoring policy")
    rounds = min(rounds, len(eligible))
    reason = "budget" if rounds < len(eligible) else "exhausted"
    normalization_seconds = adaptive_assessment_seconds = 0.0
    for step in range(rounds):
        if not adaptive or step < 2 or len(eligible) == 3:
            model = eligible[step]
        elif step == 2:
            changes = result["changes"]
            model = C if not visible[E] or changes.get(E, 0) >= changes.get(T, 0) else S
        else:
            model = S if C in visible else C

        values = fetch(model, ids)
        started = perf_counter()
        visible[model] = percentiles(ids, values)
        normalization_seconds += perf_counter() - started
        result, base_seconds, omission_seconds, vote_sort_seconds = _assess(ids, k, visible)
        adaptive_assessment_seconds += base_seconds + omission_seconds
        trace.append((model, len(visible[model]), result["changes"], result["stable"]))
        if adaptive and result["stable"] and step + 1 < rounds:
            reason = "stable"
            break

    if adaptive:
        fixed_seconds = normalization_seconds + adaptive_assessment_seconds
        robust_seconds = fixed_seconds + vote_sort_seconds
    else:
        fixed_seconds = normalization_seconds + base_seconds
        robust_seconds = fixed_seconds + omission_seconds + vote_sort_seconds
    return {**result, "trace": trace, "stop": reason, "requests": len(trace) * len(ids)}, fixed_seconds, robust_seconds


def replay(ids, k, fetch, adaptive, rounds=4, *, eligible=ORDER):
    """Run the Appendix A policy. Fetch only the requested model for the frozen IDs."""
    return _replay(ids, k, fetch, adaptive, rounds, eligible)[0]


def decisions(ids, k, fixed_fetch, adaptive_fetch, rounds=4, *, eligible=ORDER):
    """Run two fetch trajectories and return their four results and ranking times.

    Times exclude model fetches. Adaptive times include the earlier assessments
    needed to choose models. Robust times include the final vote-based sort.
    """
    ids = tuple(ids)
    fixed, v3_seconds, v5_seconds = _replay(ids, k, fixed_fetch, False, rounds, eligible)
    adaptive, v4_seconds, v6_seconds = _replay(ids, k, adaptive_fetch, True, rounds, eligible)
    return {
        "fixed": fixed,
        "adaptive": adaptive,
        "rankings": {
            "V3": fixed["fixed"], "V4": adaptive["fixed"],
            "V5": fixed["robust"], "V6": adaptive["robust"],
        },
        "ranking_seconds": {"V3": v3_seconds, "V4": v4_seconds, "V5": v5_seconds, "V6": v6_seconds},
    }


def selftest():
    ids = list("abcdef")
    columns = {
        E: [4, 5, 6, 2, 1, 3],
        T: [5, 4, 2, 1, 6, 3],
        C: [2, 1, 5, 3, 6, 4],
        S: [6, 5, 2, 3, 1, 4],
    }

    def fetch(model, keys):
        source = dict(zip(ids, columns[model]))
        return {candidate: source[candidate] for candidate in keys}

    result = replay(ids, 2, fetch, True, 4)
    assert result["fixed"][:2] == ["a", "b"] and result["robust"][:2] == ["a", "c"]
    assert result["requests"] == 24 and result["runs"] == 4
    assert result["votes"] == dict(a=3, b=1, c=2, d=0, e=2, f=0)
    assert result == replay(ids[::-1], 2, fetch, True, 4)

    columns[T] = columns[E][:]
    del columns[C], columns[S]
    early = replay(ids, 2, fetch, True, 4)
    assert early["stop"] == "stable" and early["requests"] == 12

    single = replay(ids, 2, lambda model, keys: fetch(model, keys) if model == E else {}, True)
    assert single["fixed"] == single["robust"] and single["requests"] == 24

    empty = replay(ids, 2, lambda model, keys: {}, True)
    assert empty["fixed"] == [] and empty["unranked"] == ids
    print("OK")


if __name__ == "__main__":
    selftest()
