"""Model A, Model B and their positive–unlabeled objectives."""

import math
from collections import defaultdict

import numpy as np
import torch
from torch import nn

from .training_data import REACTION_DIM


class SequenceScorer(nn.Module):
    def __init__(self, width):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(69, width), nn.GELU(), nn.Linear(width, 1))

    def forward(self, sequence, chemistry=None, sequence_lookup=None, reaction_lookup=None):
        return self.net(sequence).squeeze(-1)[sequence_lookup]


class ReactionScorer(nn.Module):
    def __init__(self, width):
        super().__init__()
        self.sequence = nn.Sequential(nn.Linear(69, width), nn.GELU())
        self.reaction = nn.Sequential(nn.Linear(REACTION_DIM, width), nn.LayerNorm(width), nn.GELU())
        self.score = nn.Sequential(nn.Linear(3 * width, width), nn.GELU(), nn.Linear(width, 1))

    def forward(self, sequence, chemistry, sequence_lookup, reaction_lookup):
        protein = self.sequence(sequence)[sequence_lookup]
        reaction = self.reaction(chemistry)[reaction_lookup]
        return self.score(torch.cat((protein, reaction, protein * reaction), dim=1)).squeeze(-1)


def scores(model, features, indexes, center, scale, chemistry=None):
    pairs = features.pairs[indexes]
    sequence_ids, sequence_lookup = np.unique(pairs[:, 0], return_inverse=True)
    sequence = torch.from_numpy((features.sequence[sequence_ids] - center) / scale)
    sequence_lookup = torch.from_numpy(sequence_lookup)
    if isinstance(model, SequenceScorer):
        return model(sequence, sequence_lookup=sequence_lookup)
    if chemistry is None:
        chemistry = features.reaction
    reaction_ids, reaction_lookup = np.unique(pairs[:, 1], return_inverse=True)
    inputs = torch.from_numpy(chemistry[reaction_ids].astype(np.float32))
    return model(sequence, inputs, sequence_lookup, torch.from_numpy(reaction_lookup))


def nnpu(positive, unknown, prior):
    positive_risk = prior * torch.sigmoid(-positive).mean()
    negative_risk = torch.sigmoid(unknown).mean() - prior * torch.sigmoid(positive).mean()
    reported_risk = positive_risk + negative_risk.clamp_min(0)
    # Kiryo et al. algorithm 1, beta=0 and gamma=1.
    objective = torch.where(negative_risk >= 0, positive_risk + negative_risk, -negative_risk)
    return objective, reported_risk, negative_risk


def ranking_risk(pu_risk, prior):
    # For symmetric pairwise loss, expected P/P risk is exactly 1/2,
    # including self-ties in the empirical independent ordered draws.
    return (pu_risk - prior / 2) / (1 - prior)


def grouped(rows):
    queries = defaultdict(lambda: ([], []))
    for index, row in enumerate(rows):
        positive, unknown = queries[row["reaction_id"]]
        (positive if row["label"] == "P" else unknown).append(index)
    return dict(sorted(queries.items()))


def ranking_batch(model, features, groups, center, scale, prior):
    # Score each unique sequence and reaction once, then compare only within its own reaction.
    indexes = np.array([i for pos, unl in groups for i in (*pos, *unl)], dtype=np.int32)
    output = scores(model, features, indexes, center, scale)
    risks, cursor = [], 0
    for positive, unknown in groups:
        middle = cursor + len(positive)
        end = middle + len(unknown)
        risks.append(torch.sigmoid(output[None, middle:end] - output[cursor:middle, None]).mean())
        cursor = end
    corrected = ranking_risk(torch.stack(risks), prior)
    return corrected.clamp_min(0).mean(), corrected


@torch.inference_mode()
def predict(model, features, center, scale, chemistry=None, indexes=None):
    model.eval()
    if indexes is None:
        indexes = np.arange(len(features.members))
    return np.concatenate([scores(model, features, indexes[start:start + 512], center, scale, chemistry).numpy()
                           for start in range(0, len(indexes), 512)])


def loss_values(predictions, labels, queries, method, prior):
    predictions = torch.from_numpy(predictions)
    if method == "nnpu":
        _, risk, raw_negative = nnpu(predictions[labels], predictions[~labels], prior)
        return float(risk), float(raw_negative)
    risks = torch.stack([torch.sigmoid(predictions[unknown][None, :] - predictions[positive][:, None]).mean()
                         for positive, unknown in queries.values() if positive and unknown])
    corrected = ranking_risk(risks, prior)
    return float(corrected.clamp_min(0).mean()), float(corrected.mean())


def check_losses():
    # A synthetic mixture with known labels is used only for arithmetic verification.
    p = torch.tensor([0.5, -0.2], dtype=torch.float64, requires_grad=True)
    n = torch.tensor([-0.4, -1.3], dtype=torch.float64)
    unknown = torch.cat([p.detach(), n.repeat(19)])
    prior = .05
    objective, risk, negative = nnpu(p, unknown, prior)
    reference = prior * torch.sigmoid(-p).mean() + (1 - prior) * torch.sigmoid(n).mean()
    assert torch.allclose(risk, reference) and torch.allclose(objective, risk) and negative > 0
    objective.backward()
    assert torch.isfinite(p.grad).all()
    p_high = torch.tensor([10.], requires_grad=True)
    correction, reported, negative = nnpu(p_high, torch.tensor([-10.]), prior)
    correction.backward()
    assert negative < 0 and torch.allclose(correction, -negative) and reported >= 0 and p_high.grad > 0
    pu = torch.sigmoid(unknown[None, :] - p.detach()[:, None]).mean()
    pp = torch.sigmoid(p[None, :] - p[:, None]).mean()
    pn = torch.sigmoid(n[None, :] - p.detach()[:, None]).mean()
    assert torch.allclose(pp, torch.full_like(pp, 0.5)) and torch.allclose(ranking_risk(pu, prior), pn)
    assert ranking_risk(0.0, prior) < 0 < ranking_risk(1.0, prior)
    assert math.isclose(float(ranking_risk(0.5, prior)), 0.5)
    return {"nnpu_mixture_identity": True, "nnpu_negative_risk_gradient": True,
            "conditional_pairwise_mixture_identity": True, "pairwise_ties": True}
