"""Compare the probabilities of candidates already ranked in the first three."""

from functools import lru_cache
from math import exp, log1p
from pathlib import Path
from statistics import median

from .compatibility.inputs import read_json
from .mining_selector import float32


CACHE = Path(__file__).with_name("r7_prefix.json")
CHANNELS = ("R0", "R1", "R2", "R3", "R4")
FEATURE_COUNT = 17
PREFIX_SIZE = 3
MIN_SCORE_GAIN = 0.05
MIN_POOL = 100


@lru_cache(maxsize=1)
def prefix_model():
    model = read_json(CACHE)
    if model["schema"] != 1 or any(len(model[key]) != FEATURE_COUNT for key in ("means", "scales", "weights")):
        raise ValueError("Unsupported candidate tie breaker")
    return model


def features_for_prefix(rows, scores):
    probabilities = {key: float32(value) for key, value in scores["R4"].items()}
    typical = float32(median(probabilities.values()))
    best = max(probabilities.values())
    pool_size = len(probabilities)
    coverage = [len(scores[name]) / pool_size for name in CHANNELS]
    results = {}
    for row in rows:
        key = row["sequence_id"]
        probability = probabilities[key]
        channel_rank = row["channel_ranks"]
        contributions = [1 / channel_rank[name] if name in channel_rank else 0.0 for name in CHANNELS]
        results[key] = [probability, float32(probability - typical), float32(probability - best),
                        1 / row["original_r7_rank"], row["r7_score"], *contributions,
                        sum(rank <= 5 for rank in channel_rank.values()), *coverage, log1p(pool_size)]
    return results


def candidate_probability(vector, model):
    standardized = [float32(float32(float32(value) - center) / scale) for value, center, scale in
                    zip(vector, model["means"], model["scales"], strict=True)]
    score = model["intercept"] + sum(value * weight for value, weight in zip(standardized, model["weights"], strict=True))
    z = exp(-abs(score))
    return 1 / (1 + z) if score >= 0 else z / (1 + z)


def prefix_probabilities(rows, scores, model):
    return {key: candidate_probability(vector, model) for key, vector in features_for_prefix(rows, scores).items()}
