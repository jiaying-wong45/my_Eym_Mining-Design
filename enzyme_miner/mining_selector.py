"""Choose a calibrated ranker using query evidence available before validation."""

from functools import lru_cache
from heapq import nlargest
from math import log1p
from pathlib import Path
from statistics import median
from struct import pack, unpack

from .compatibility.inputs import read_json


OPTIONS = {
    "R7": "r7", "R2": "mmseqs2", "R3": "pfam", "R4": "ezhit",
    "omit_R0_R1": "homology_ezhit", "R2_R4": "mmseqs2_ezhit",
    "sharp_R7": "sharp_rrf", "sequence_weighted": "sequence_weighted",
    "model_weighted": "model_weighted", "corroborated": "corroborated",
}
FEATURES = (
    "candidate_pool", "sequence_coverage", "family_coverage", "reaction_coverage",
    "annotation_coverage", "ezhit_top1_median_margin", "sequence_ezhit_top10_agreement",
)
MIN_MRR_GAIN = 0.05
MAX_RECALL_LOSS = 0.025
ARTIFACT = Path(__file__).with_name("r7_selector.json")


def float32(value):
    return unpack("f", pack("f", value))[0]


def head(scores):
    top = nlargest(10, scores.values())
    return {key for key, score in scores.items() if score >= top[-1]} if top else set()


def selector_features(scores):
    predictions = {key: float32(value) for key, value in scores["R4"].items()}
    n = len(predictions)
    coverage = [len(scores[name]) / n for name in ("R2", "R3", "R1", "R0")]
    sequence_top, model_top = head(scores["R2"]), head(predictions)
    agreement = len(sequence_top & model_top) / len(sequence_top | model_top)
    margin = float32(max(predictions.values()) - float32(median(predictions.values())))
    return [n, *coverage, margin, agreement]


def select_order(features, model):
    transformed = [log1p(features[0]), *features[1:]]
    # Scikit-learn evaluates split boundaries on float32 inputs.
    values = [float32(value) for value in transformed]
    branch = model["tree"]
    while "feature" in branch:
        branch = branch["left"] if values[branch["feature"]] <= branch["threshold"] else branch["right"]
    estimates = dict(zip(OPTIONS, branch["improvements"], strict=True))
    first = max((name for name, (recall, _) in estimates.items() if recall >= -MAX_RECALL_LOSS),
                key=lambda name: estimates[name][1])
    selected = first if estimates[first][1] > MIN_MRR_GAIN else "R7"
    recall, mrr = estimates[selected]
    return {"reranker": OPTIONS[selected], "expected_mrr_change": mrr,
            "expected_recall_at_10_change": recall, "features": dict(zip(FEATURES, features, strict=True))}


@lru_cache(maxsize=1)
def selector_model():
    model = read_json(ARTIFACT)
    if model["schema"] != 1 or model["options"] != list(OPTIONS) or model["features"] != list(FEATURES):
        raise ValueError("Unsupported R7 selector model")
    return model
