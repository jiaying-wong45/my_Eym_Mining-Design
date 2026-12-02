"""Counterfactual validation and an independent check of the PU risk."""

from collections import defaultdict
from itertools import combinations

import numpy as np
import torch
from scipy.special import expit

from .audit import require
from .feature_probe import FP_SIZE
from .pu_diagnostics import describe
from .pu_evaluation import per_reaction
from .pu_models import check_losses, ranking_risk

PRIORS = (.01, .03, .05, .10, .20)
METRICS = ("MRR", "Hit@1", "Hit@5", "Hit@10")


def paired_metrics(first, second, seed):
    require(first.keys() == second.keys(), "Paired metric pools differ")
    rng = np.random.default_rng(seed)
    result = {}
    for metric in METRICS:
        values = [first[rid][metric] - second[rid][metric] for rid in first
                  if metric in first[rid] and metric in second[rid]]
        if not values:
            continue
        values = np.asarray(values)
        bootstrap = rng.choice(values, size=(2000, len(values)), replace=True).mean(1)
        result[metric] = {"difference": float(values.mean()), "reactions": len(values),
                          "ci95": np.percentile(bootstrap, (2.5, 97.5)).tolist()}
    return result


def permuted_inputs(validation, reaction_ec, seed):
    chemistry = validation.reaction
    rng = np.random.default_rng(seed)
    groups = defaultdict(list)
    for rid, index in validation.ids["reaction_id"].items():
        groups[tuple(sorted(reaction_ec[rid]))].append(index)
    permutations = {}
    # A cyclic permutation over a shuffled ordering forbids self-matches.
    for trial in range(5):
        ordering = rng.permutation(len(chemistry))
        assignment = np.empty_like(ordering)
        assignment[ordering] = np.roll(ordering, 1)
        permutations[f"shuffle_{trial + 1}"] = chemistry[assignment]
    within_ec = np.arange(len(chemistry))
    for group in groups.values():
        order = rng.permutation(group)
        within_ec[order] = np.roll(order, 1)
    reversed_input = chemistry.copy()
    reversed_input[:, FP_SIZE:2 * FP_SIZE] = chemistry[:, 2 * FP_SIZE:3 * FP_SIZE]
    reversed_input[:, 2 * FP_SIZE:3 * FP_SIZE] = chemistry[:, FP_SIZE:2 * FP_SIZE]
    reversed_input[:, 3 * FP_SIZE:4 * FP_SIZE + 1] *= -1
    reversed_input[:, -4:] = chemistry[:, [-2, -1, -4, -3]]
    flip_bit = chemistry.copy()
    flip_bit[:, 4 * FP_SIZE] *= -1
    return {**permutations, "same_ec_shuffle": chemistry[within_ec],
            "zero": np.zeros_like(chemistry), "reverse": reversed_input, "direction_bit_only": flip_bit}


def score_change(normal, changed, queries, seed):
    before, after = per_reaction(normal, queries), per_reaction(changed, queries)
    centered, total, raw, changed_pair = [], 0, [], 0
    for pos, unl in queries.values():
        if not pos or not unl:
            continue
        idx = pos + unl
        a, b = normal[idx].astype(float), changed[idx].astype(float)
        raw.extend(np.abs(a - b))
        centered.extend(np.abs((a - a.mean()) - (b - b.mean())))
        i, j = np.triu_indices(len(idx), 1)
        changed_pair += int(np.count_nonzero(np.sign(np.round(a[i] - a[j], 7))
                                             != np.sign(np.round(b[i] - b[j], 7))))
        total += len(i)
    return {"abs_score_change_mean": float(np.mean(raw)), "centered_abs_score_change_mean": float(np.mean(centered)),
            "changed_order_fraction": changed_pair / total, "changed_orders": changed_pair, "within_pool_pairs": total,
            "MRR_after": float(np.mean([r["MRR"] for r in after.values()])),
            "normal_minus_intervention": paired_metrics(before, after, seed)}


def conditional_case_panel(validation, reaction_ec):
    by_seq = defaultdict(lambda: {"P": [], "U": []})
    by_rxn = defaultdict(dict)
    for index, row in enumerate(validation.members):
        by_seq[row["sequence_id"]][row["label"]].append(index)
        by_rxn[row["reaction_id"]][row["sequence_id"]] = index
    cases, reciprocal = [], []
    for sid, sides in by_seq.items():
        for first in sides["P"]:
            for second in sides["U"]:
                r1 = validation.members[first]["reaction_id"]
                r2 = validation.members[second]["reaction_id"]
                common = sorted(set(by_rxn[r1]) & set(by_rxn[r2]) - {sid})
                controls = [(by_rxn[r1][c], by_rxn[r2][c]) for c in common]
                shared_u = [(a, b) for a, b in controls if not validation.positive[a] and not validation.positive[b]]
                for a, b in controls:
                    if not validation.positive[a] and validation.positive[b] and sid < validation.members[b]["sequence_id"]:
                        reciprocal.append((first, second, a, b))
                cases.append((sid, first, second, shared_u, bool(reaction_ec[r1] & reaction_ec[r2])))
    return cases, reciprocal


def evaluate_conditional(panel, scores, seed):
    cases, reciprocal = panel
    rng = np.random.default_rng(seed)
    result = {}
    for subset, select in (("all_reactions", lambda same: True), ("same_ec", lambda same: same)):
        raw, paired = defaultdict(list), defaultdict(list)
        for sid, p, u, controls, same in cases:
            if not select(same):
                continue
            delta = float(scores[p] - scores[u])
            raw[sid].append(delta)
            if controls:
                a, b = np.array(controls).T
                paired[sid].append(delta - float(np.mean(scores[a] - scores[b])))
        details = {}
        for name, values in (("same_protein", raw), ("same_protein_and_identical_comparators", paired)):
            if not values:
                details[name] = {"proteins": 0, "comparisons": 0}
                continue
            collected = np.array([np.mean(delta) for delta in values.values()])
            win = np.array([np.mean((np.array(delta) > 1e-7) + .5 * (np.abs(delta) <= 1e-7))
                            for delta in values.values()])
            intervals = np.percentile(rng.choice(win, (2000, len(win)), replace=True).mean(1), [2.5, 97.5])
            details[name] = {"proteins": len(values), "comparisons": sum(map(len, values.values())),
                             "protein_macro_mean_margin": float(collected.mean()),
                             "protein_macro_observed_P_preferred": float(win.mean()),
                             "preference_ci95_by_protein": intervals.tolist()}
        result[subset] = details
    result["reciprocal_crossovers"] = {
        "comparisons": len(reciprocal),
        "both_observed_positives_outrank_the_alternative": sum(
            bool(scores[p] > scores[a] + 1e-7 and scores[b] > scores[u] + 1e-7)
            for p, u, a, b in reciprocal)}
    return result


def risk_audit(seed):
    # Arithmetic and numerical gradient checks use artificial scalar scores only.
    rng = np.random.default_rng(seed)
    p = np.array([1.6, 2.1, 3.0, 4.4])
    n = np.array([-4.0, -2.5, -1.7, .1])
    h = lambda a, b: expit(b[None, :] - a[:, None]).mean()
    pn, pp = h(p, n), h(p, p)
    pp_without_self = float(np.mean([(.5 * (expit(a - b) + expit(b - a))) for a, b in combinations(p, 2)]))
    require(np.isclose(pp, .5) and np.isclose(pp_without_self, .5) and h(p[:1], p[:1]) == .5,
            "Independent P/P correction failed")
    algebra = []
    for numerator in (1, 3, 5, 10, 20):
        prior = numerator / 100
        u = np.concatenate((np.tile(p, numerator), np.tile(n, 100 - numerator)))
        pu = h(p, u)
        independent = (pu - prior * pp) / (1 - prior)
        require(np.isclose(independent, pn, atol=1e-12)
                and np.isclose(ranking_risk(torch.tensor(pu), prior).item(), independent, atol=1e-12),
                "The implemented PU risk disagrees with independent enumeration")
        wrong_p = p + 3
        biased = (h(wrong_p, u) - prior / 2) / (1 - prior)
        algebra.append({"true_prior": prior, "PN_expected": pn, "corrected_expected": independent,
                        "biased_P_corrected": biased, "biased_P_target_using_same_anchor": h(wrong_p, n),
                        "wrong_prior_05_corrected": (pu - .05 * .5) / .95})
    inputs = torch.tensor([.01, .24], dtype=torch.float64, requires_grad=True)
    ranking_risk(inputs, .05).clamp_min(0).sum().backward()
    require(np.allclose(inputs.grad.numpy(), [0., 1 / .95]), "Truncation gradient is incorrect")
    hetero = []
    for positive_count, unknown_count, true_prior in ((1, 8, .05), (1, 25, .05), (5, 25, .05), (1, 8, .20)):
        positive = rng.choice(p, size=(6000, positive_count))
        positive_mix = rng.random((6000, unknown_count)) < true_prior
        unknown = np.where(positive_mix, rng.choice(p, positive_mix.shape), rng.choice(n, positive_mix.shape))
        pu = expit(unknown[:, None, :] - positive[:, :, None]).mean(axis=(1, 2))
        for assumed in (.01, .05, .20):
            raw = (pu - assumed / 2) / (1 - assumed)
            hetero.append({"P": positive_count, "U": unknown_count, "pi_true": true_prior, "pi_assumed": assumed,
                           "PN_population_risk": pn, "raw_mean": float(raw.mean()), "raw_sd": float(raw.std()),
                           "clipped_mean": float(np.maximum(raw, 0).mean()), "clipped_fraction": float(np.mean(raw < 0))})
    return {"synthetic_mixture_identities": check_losses(), "independent_P_P": pp,
            "independent_P_P_without_diagonal": pp_without_self, "clipping_gradient": inputs.grad.tolist(),
            "enumerated": algebra, "monte_carlo": hetero,
            "pi_r_estimation": "Not identified by observed P/U counts or candidate-stratum IPW."}


def summarize_raw_risk(raw):
    raw = np.asarray(raw)
    return {"mean": float(raw.mean()), "sd": float(raw.std()), "distribution": describe(raw),
            "clipped_fraction": float(np.mean(raw < 0))}
