"""Budgeted ranking shared by the CPU retrieval tools."""


def rank_hits(scores, keys, k=None):
    ranked = sorted(((score, key) for key, score in scores.items() if key in keys), reverse=True)
    if k is not None and len(ranked) > k:
        if ranked[k - 1][0] == ranked[k][0]:
            return [key for score, key in ranked if score > ranked[k][0]]
        ranked = ranked[:k]
    return [key for _, key in ranked]
