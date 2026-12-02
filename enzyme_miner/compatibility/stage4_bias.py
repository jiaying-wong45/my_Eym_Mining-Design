"""Audit the observed source cohorts using only train and validation memberships."""

import json
import random
from collections import Counter, defaultdict

import numpy as np
from scipy.spatial.distance import jensenshannon
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from ..models import ALPHABET
from .audit import LICENSE, require
from .dataset import identifier
from .inputs import read_json, rows
from .prepare import POOL_SIZE_PER_STRATUM
from .pu_diagnostics import STRATA, describe, frozen_metadata
from .pu_models import grouped
from .training_data import DATA, write_csv


def label_records(fold):
    records = {}
    for label in ("P", "U"):
        records[label] = {r["sequence_id"]: r["sequence_group40"] for r in fold.members if r["label"] == label}
    return [(sid, group, label == "P") for label, group_by_seq in records.items() for sid, group in group_by_seq.items()]


def classifier_checkpoint(method):
    transform, estimator = method.steps[0][1], method.steps[1][1]
    if isinstance(transform, StandardScaler):
        state = {"type": "StandardScaler", "mean": transform.mean_.tolist(), "scale": transform.scale_.tolist()}
    else:
        state = {"type": "DictVectorizer", "feature_order": transform.get_feature_names_out().tolist()}
    return {"transform": state, "class_order": estimator.classes_.tolist(),
            "coefficients": estimator.coef_.tolist(), "intercept": estimator.intercept_.tolist()}


def source_experiment(train, validation, families, seed, *, weights=None):
    first, second = [label_records(fold) for fold in (train, validation)]
    y, y_val = [np.array([row[2] for row in records]) for records in (first, second)]
    groups = [row[1] for row in first]
    seq, seq_val = [fold.sequence[[fold.ids["sequence_id"][row[0]] for row in records]]
                    for fold, records in ((train, first), (validation, second))]
    cv = list(StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(seq, y, groups))
    results = {}
    names = ["log_length", *list(ALPHABET), *(f"dipeptide_bin_{i:02d}" for i in range(48))]
    for name, colon in (("length", slice(0, 1)), ("composition", slice(1, 21)), ("dipeptides", slice(21, 69)),
                       ("length_composition", slice(0, 21)), ("length_dipeptides", [0, *range(21, 69)]),
                       ("composition_dipeptides", slice(1, 69)), ("all_69", slice(None)),
                       ("family_tags_diagnostic_only", None)):
        if colon is None:
            x, xv = [[{tag: 1 for tag in families[row[0]]} for row in records] for records in (first, second)]
            x, xv = np.asarray(x, dtype=object), np.asarray(xv, dtype=object)
            transform = DictVectorizer()
        else:
            x, xv = seq[:, colon], seq_val[:, colon]
            transform = StandardScaler()
        method = make_pipeline(transform, LogisticRegression(class_weight="balanced", max_iter=1000, random_state=seed))
        fold_auc, checkpoints = [], []
        for fit, holdout in cv:
            method.fit(x[fit], y[fit])
            fold_auc.append(float(roc_auc_score(y[holdout], method.decision_function(x[holdout]))))
            if weights is not None:
                checkpoints.append(classifier_checkpoint(method))
        method.fit(x, y)
        if weights is not None:
            weights[name] = {"cross_validation_fit_checkpoints": checkpoints, "train_fit_checkpoint": classifier_checkpoint(method)}
        entry = {"fold_auroc": fold_auc, "mean_auroc": float(np.mean(fold_auc)),
                 "independent_sequence_validation_auroc": float(roc_auc_score(y_val, method.decision_function(xv)))}
        if name == "all_69":
            coef = method[-1].coef_[0]
            entry["largest_absolute_standardized_coefficients"] = sorted(
                zip(names, coef.tolist(), strict=True), key=lambda item: -abs(item[1]))[:15]
        results[name] = entry
    return results


def distances(first, second):
    keys = sorted(first.keys() | second.keys())
    a, b = [np.array([profile.get(key, 0.) for key in keys]) for profile in (first, second)]
    a /= a.sum()
    b /= b.sum()
    return {"jensen_shannon_divergence_bits": float(jensenshannon(a, b, base=2.) ** 2),
            "total_variation": float(np.abs(a - b).sum() / 2)}


def weighted_median(values, weights):
    order = np.argsort(values)
    return float(values[order][np.searchsorted(np.cumsum(weights[order]), weights.sum() * .5)])


def profile(records, fold, families, reaction_ec, protein_ec, taxon, weights):
    u = Counter()
    for row, weight in zip(records, weights, strict=True):
        u[row["sequence_id"]] += float(weight)
    sids = list(u)
    counts = np.array([u[sid] for sid in sids])
    x = fold.sequence[[fold.ids["sequence_id"][sid] for sid in sids]].astype(float)
    protein_len = np.round(np.expm1(x[:, 0]))
    tag_rates = {}
    for prefix in ("PF", "IPR"):
        tag_rates[prefix] = dict(Counter(tag for sid in sids for tag in families[sid] if tag.startswith(prefix)))
    family_mass, ec_mass, taxon_mass, rxn_mass = Counter(), Counter(), Counter(), Counter()
    for sid, weight in u.items():
        for tag in families[sid] or {"unmapped"}:
            family_mass[tag] += weight
        for ec_class in {ec[0] for ec in protein_ec[sid]} or {"unmapped"}:
            ec_mass[ec_class] += weight
        if len(taxon[sid]) == 1:
            taxon_mass[next(iter(taxon[sid]))] += weight
    for row, weight in zip(records, weights, strict=True):
        classes = reaction_ec[row["reaction_id"]] or {"unmapped"}
        for ec_class in classes:
            rxn_mass[ec_class] += float(weight) / len(classes)
    normalize = lambda values: {key: value / sum(values.values()) for key, value in values.items()}
    return {"pairs": len(records), "sequences": len(sids), "length_unique": describe(protein_len),
            "length_pair_weighted_median": weighted_median(protein_len, counts),
            "aa_unique_mean": dict(zip(ALPHABET, x[:, 1:21].mean(0).tolist(), strict=True)),
            "aa_pair_weighted_mean": dict(zip(ALPHABET, np.average(x[:, 1:21], weights=counts, axis=0).tolist(), strict=True)),
            "family_counts_unique": tag_rates, "family_pair_mass": normalize(family_mass),
            "protein_ec_weighted": normalize(ec_mass), "reaction_ec_weighted": normalize(rxn_mass),
            "taxon_pair_mass_given_resolved": normalize(taxon_mass),
            "taxon_unique_counts": dict(Counter(next(iter(taxon[sid])) for sid in sids if len(taxon[sid]) == 1)),
            "taxon_unique_resolved": sum(len(taxon[sid]) == 1 for sid in sids),
            "taxon_unique_ambiguous": sum(len(taxon[sid]) > 1 for sid in sids)}


def bias_analysis(train, validation, out, seed, *, source_weights=None):
    sids = set(train.ids["sequence_id"]) | set(validation.ids["sequence_id"])
    rids = set(train.ids["reaction_id"]) | set(validation.ids["reaction_id"])
    universe_info = read_json(DATA / "candidate_universe.json")
    universe = set(universe_info["sequence_ids"])
    protein_ec, taxon, source_hashes = frozen_metadata(sids, universe)
    families = {r["sequence_id"]: set(json.loads(r["pfam_ids"]) + json.loads(r["interpro_ids"]))
                for r in rows(DATA / "proteins.csv") if r["sequence_id"] in sids}
    reaction_ec = {r["reaction_id"]: {ec[0] for ec in json.loads(r["ec"])}
                   for r in rows(DATA / "reactions.csv") if r["reaction_id"] in rids}
    ec_universe = defaultdict(set)
    for sid in universe:
        for ec in protein_ec[sid]:
            ec_universe[ec[0]].add(sid)
    roster, counts = {}, {}
    for pool in rows(DATA / "candidate_pools.csv"):
        rid, pid = pool["reaction_id"], pool["pool_id"]
        if rid not in rids or pool["license_state"] != LICENSE:
            continue
        same = set().union(*(ec_universe[c] for c in reaction_ec[rid]))
        rng = random.Random(int(rid, 16))
        selection = []
        for eligible, stratum in zip((same, universe - same), STRATA, strict=True):
            count = min(len(eligible), POOL_SIZE_PER_STRATUM)
            selection.extend([[sid, stratum] for sid in rng.sample(sorted(eligible), count)])
            counts[pid, stratum] = (len(eligible), count)
        require(selection == json.loads(pool["selection"]) and pid == identifier(universe_info["universe_id"], rid, selection),
                "Frozen pool could not be replayed")
        roster[pid] = dict(selection)
    unknown_ids = {r["pair_id"] for f in (train, validation) for r in f.members if r["label"] == "U"}
    unknown = {r["pair_id"]: r for r in rows(DATA / "U.csv") if r["pair_id"] in unknown_ids}
    require(unknown.keys() == unknown_ids and all(r["license_state"] == LICENSE for r in unknown.values()),
            "Missing or invalid U metadata")
    results, sampling_rows, pool_rows = {}, [], []
    for fold_name, fold in (("train", train), ("validation", validation)):
        weights, strat = {}, {}
        for row in fold.members:
            if row["label"] != "U":
                continue
            pid, sid = row["pair_id"], row["sequence_id"]
            source = unknown[pid]
            st, pool = source["stratum"], source["pool_id"]
            require(roster[pool].get(sid) == st, "U outside its stratum")
            n, k = counts[pool, st]
            weights[pid], strat[pid] = n / k, st
            sampling_rows.append({"fold": fold_name, "pair_id": pid, "reaction_id": row["reaction_id"],
                                  "stratum": st, "draw_probability": k / n, "inverse_probability": n / k})
        paired = grouped(fold.members)
        for rid, (pos, unk) in paired.items():
            positives = [fold.members[i]["sequence_id"] for i in pos]
            ids = [fold.members[i]["pair_id"] for i in unk]
            mass = sum(weights[p] for p in ids)
            count = sum(strat[p] == STRATA[0] for p in ids)
            weighted_same = sum(weights[p] for p in ids if strat[p] == STRATA[0])
            pool_rows.append({"fold": fold_name, "reaction_id": rid, "reaction_ec_classes": "|".join(sorted(reaction_ec[rid])),
                              "P": len(pos), "U": len(unk), "P_outside_original_universe": sum(s not in universe for s in positives),
                              "U_same_ec": count, "ipw_U_same_ec_fraction": weighted_same / mass if mass else None,
                              "observed_P_fraction_among_assembled_rows": len(pos) / (len(pos) + len(unk))})
        pos = [r for r in fold.members if r["label"] == "P"]
        unl = [r for r in fold.members if r["label"] == "U"]
        p = profile(pos, fold, families, reaction_ec, protein_ec, taxon, np.ones(len(pos)))
        u = profile(unl, fold, families, reaction_ec, protein_ec, taxon, np.ones(len(unl)))
        w = np.array([weights[r["pair_id"]] for r in unl])
        ipw_u = profile(unl, fold, families, reaction_ec, protein_ec, taxon, w)
        same = np.array([strat[r["pair_id"]] == STRATA[0] for r in unl])
        fold_pools = [r for r in pool_rows if r["fold"] == fold_name]
        mixed = [r for r in fold_pools if r["P"] and r["U"]]
        results[fold_name] = {"P": p, "U": u, "ipw_U": ipw_u, "u_same_ec_raw": float(same.mean()),
                              "u_same_ec_ipw": float(w[same].sum() / w.sum()), "ipw_ess": float(w.sum() ** 2 / (w @ w)),
                              "u_draw_probability": describe(1 / w),
                              "P_outside_universe": sum(r["P_outside_original_universe"] for r in fold_pools),
                              "reaction_counts": {"all": len(fold_pools), "mixed": len(mixed),
                                                  "P_only": sum(not r["U"] for r in fold_pools),
                                                  "U_only": sum(not r["P"] for r in fold_pools),
                                                  "mixed_one_P": sum(r["P"] == 1 for r in mixed)},
                              "mixed_pools_observed_P_fraction": describe(r["observed_P_fraction_among_assembled_rows"] for r in mixed),
                              "mixed_pools_P_counts": describe(r["P"] for r in mixed),
                              "mixed_pools_U_counts": describe(r["U"] for r in mixed),
                              "distribution_distances": {name: {"P_to_U": distances(p[name], u[name]),
                                                                "P_to_ipw_U": distances(p[name], ipw_u[name])}
                                                         for name in ("reaction_ec_weighted", "family_pair_mass",
                                                                      "aa_pair_weighted_mean", "protein_ec_weighted")}}
    write_csv(out / "reaction_source_counts.csv", tuple(pool_rows[0]), pool_rows)
    write_csv(out / "u_sampling.csv", tuple(sampling_rows[0]), sampling_rows)
    return ({"folds": results, "source_classifier": source_experiment(train, validation, families, seed, weights=source_weights),
             "verified_snapshot_hashes": source_hashes, "replayed_pools": len(roster)}, reaction_ec)
