"""Run the six fourth-stage checks in order on the sealed train/validation protocol."""

import argparse
from collections import Counter
from datetime import datetime
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfile
import sys
from time import perf_counter
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.decomposition import TruncatedSVD
import torch
from torch import nn

from ..sources import ROOT, digest
from .audit import dump, require
from .dataset import identifier
from .feature_probe import FP_SIZE
from .inputs import read_json, rows
from .pu_evaluation import per_reaction
from .pu_models import SequenceScorer, grouped, predict
from .stage4 import (EPOCHS, EXPERIMENTS, MDE, PATIENCE, PRIOR, PROTOCOL, SEED, THREADS, WIDTH,
                     Experiment, FusionModel, ReactionProjection, train_run, verify_members,
                     verify_without_opening_test, with_chemistry)
from .stage4_analysis import conditional_case_panel, evaluate_conditional, paired_metrics, permuted_inputs, risk_audit, score_change
from .stage4_bias import bias_analysis
from .stage4_report import FEATURE_BLOCKS
from .train_pilot import memory_mib
from .training_data import RESULTS, REVIEW, FoldFeatures, write_csv

STEPS = ("01_read_only", "02_source_and_loss", "03_feature_ablation", "04_reaction_interventions",
         "05_overfit_control", "06_comparison")
LOSSES = ("ranking", "nnpu")
FOLDS = ("train", "validation")
OPTIMIZED = Experiment("B_optimized", "drfp", dropout=.15, decay=.03, rank=64)
INTERACTION_WIDTH = 12


def prevent_test_access(event, arguments):
    if event != "open" or not isinstance(arguments[0], (str, bytes, Path)):
        return
    path = str(arguments[0]).replace("\\", "/").lower()
    if path.endswith(("/test_candidates.csv", "/positive_extensions.csv", "/test_pool_sizes.csv")):
        raise PermissionError("The compatibility independent test files are sealed for stage 4")


def readonly_checks():
    integrity = verify_without_opening_test()
    split = {fold: [] for fold in FOLDS}
    for row in rows(REVIEW / PROTOCOL / "members.csv"):
        if row["fold"] in split:
            split[row["fold"]].append(row)
    members = {fold: SimpleNamespace(members=split[fold]) for fold in FOLDS}
    overlap = verify_members(members)
    keys = read_json(REVIEW / PROTOCOL / "feature_keys_by_fold.json")
    fold_scope = {}
    for fold, batch in split.items():
        fold_scope[fold] = {"counts": dict(Counter(row["label"] for row in batch)),
                            "pair_membership_sha256": identifier(sorted(row["pair_id"] for row in batch)),
                            "feature_whitelists": {name: {"count": len(ids), "sha256": identifier(ids)}
                                                   for name, ids in keys[fold].items()}}
    return {"integrity": integrity, "train_validation_overlap": overlap, "folds": fold_scope}


def fold_for_mixed_support(train):
    groups = grouped(train.members)
    mixed = {rid for rid, (p, u) in groups.items() if p and u}
    indexes = [index for index, row in enumerate(train.members) if row["reaction_id"] in mixed]
    support = SimpleNamespace(members=[train.members[i] for i in indexes], pairs=train.pairs[indexes],
                              positive=train.positive[indexes], sequence=train.sequence, reaction=train.reaction)
    require(support.positive.sum() == train.positive.sum(), "A positive would be dropped by common support")
    return support


class DrfpProjection:
    def __init__(self, reactions):
        self.svd = TruncatedSVD(n_components=OPTIMIZED.rank, n_iter=5, random_state=SEED).fit(self.sparse_drfp(reactions))

    @staticmethod
    def sparse_drfp(reactions):
        return csr_matrix(reactions[:, :FP_SIZE], dtype=np.float32)

    def transform(self, reactions):
        return self.svd.transform(self.sparse_drfp(reactions))


class BoundedInteraction(nn.Module):
    """Sequence baseline plus a small bounded sequence–reaction interaction."""

    def __init__(self):
        super().__init__()
        self.sequence = nn.Sequential(nn.Linear(69, WIDTH), nn.GELU())
        self.sequence_score = nn.Linear(WIDTH, 1)
        self.protein_interaction = nn.Linear(WIDTH, INTERACTION_WIDTH)
        self.reaction_interaction = nn.Linear(OPTIMIZED.rank, INTERACTION_WIDTH, bias=False)
        self.dropout = nn.Dropout(OPTIMIZED.dropout)

    def forward(self, sequence, chemistry, sequence_lookup, reaction_lookup):
        protein = self.sequence(sequence)[sequence_lookup]
        left = self.dropout(self.protein_interaction(protein).tanh())
        right = self.dropout(self.reaction_interaction(chemistry).tanh())[reaction_lookup]
        interaction = (left * right).mean(dim=1)
        return self.sequence_score(protein).squeeze(-1) + interaction


def common_config():
    return {"seed": SEED, "protocol": PROTOCOL, "folds": FOLDS, "test_sealed": True,
            "prior": PRIOR, "epochs": EPOCHS, "patience": PATIENCE, "minimum_mrr_improvement": MDE,
            "algorithm": "AdamW", "lr": .001, "hidden_width": WIDTH, "cpu_threads": THREADS,
            "bootstrap_repetitions": 2000,
            "libraries": {name: version(name) for name in ("torch", "numpy", "rdkit", "drfp", "scikit-learn")}}


def fit_one(config, loss, train, validation, directory, projection, hashes, model_factory=None):
    settings = {**common_config(), "variant": vars(config), "loss": loss, "stage": directory.name,
                "architecture": model_factory.__name__ if model_factory else ("SequenceScorer" if config.name == "A" else "FusionModel"),
                "training_membership": {"P": int(train.positive.sum()), "U": int((~train.positive).sum()),
                                        "sha256": identifier(sorted(r["pair_id"] for r in train.members))},
                "model_inputs": "whitelisted sequence and chemistry features only",
                "normalization": "fit using frozen training sequence table"}
    result, _ = train_run(config, loss, train, validation, directory, projection, None, None, model_factory=model_factory)
    path = directory / f"{config.name}_{loss}"
    dump(path / "config.json", settings)
    dump(path / "data_sha256.json", hashes)
    require((path / "epochs.csv").is_file() and (path / "weights.pt").is_file(), "Training artifacts incomplete")
    return result


def checkpoint_scores(path, val, inputs):
    weights = torch.load(path, weights_only=True, map_location="cpu")
    architecture = weights["architecture"]
    specification = weights["experiment"]
    if architecture == "SequenceScorer":
        model = SequenceScorer(WIDTH)
    elif architecture == "FusionModel":
        model = FusionModel(weights["reaction_dimensions"], specification["dropout"])
    else:
        require(architecture == "BoundedInteraction", "Invalid optimization checkpoint architecture")
        model = BoundedInteraction()
    model.load_state_dict(weights["state_dict"])
    center, scale = [weights[key].numpy() for key in ("sequence_center", "sequence_scale")]
    components = weights["projection_components"]
    if components is not None:
        projection = lambda x: DrfpProjection.sparse_drfp(x) @ components.numpy().T
    else:
        projection = ReactionProjection(Experiment(**specification), val.reaction).transform
    data = with_chemistry(val, projection(val.reaction))
    return {key: predict(model, data, center, scale, projection(matrix)) for key, matrix in inputs.items()}


def interventions_one(source, val, perturbations, panel, dest, hashes, include_blocks=False):
    dest.mkdir()
    weight = dest / "weights.pt"
    copyfile(source / "weights.pt", weight)
    require(digest(weight) == digest(source / "weights.pt"), "Intervention weight changed")
    matrices = {"normal": val.reaction, **perturbations}
    if include_blocks:
        for name, slice_ in FEATURE_BLOCKS.items():
            masked = val.reaction.copy()
            masked[:, slice_] = 0
            matrices[f"remove_{name}"] = masked
    values = checkpoint_scores(weight, val, matrices)
    queries = grouped(val.members)
    fit_mrr = read_json(source / "metrics.json")["validation"]["MRR"]["value"]
    report = {"normal_MRR": fit_mrr, "interventions": {name: score_change(values["normal"], score, queries, SEED)
                                                       for name, score in values.items()},
              "fixed_protein": evaluate_conditional(panel, values["normal"], SEED)}
    require(np.isclose(report["interventions"]["normal"]["MRR_after"], fit_mrr, rtol=0, atol=1e-12),
            "Reopened checkpoint does not reproduce normal validation MRR")
    if source.name.startswith("A_") or source.name.startswith("B1_"):
        require(report["interventions"]["reverse"]["abs_score_change_mean"] == 0.,
                "Direction invariance failed for a direction-free model")
    dump(dest / "config.json", {**common_config(), "training_performed": False, "perturbation_seed": SEED + 31,
                                "checkpoint": source.name, "checkpoint_sha256": digest(weight),
                                "evaluation_conditions": list(matrices), "paired_pool_candidate_membership_fixed": True})
    dump(dest / "data_sha256.json", hashes)
    dump(dest / "metrics.json", report)
    entries = [{"condition": name, "MRR": stats["MRR_after"], "changed_order_fraction": stats["changed_order_fraction"],
                "mean_score_change": stats["abs_score_change_mean"],
                "mean_centered_score_change": stats["centered_abs_score_change_mean"]}
               for name, stats in report["interventions"].items()]
    write_csv(dest / "evaluation_log.csv", tuple(entries[0]), entries)
    return report, per_reaction(values["normal"], queries)


def log_event(out, stage, state, notes=None):
    with (out / "execution_log.jsonl").open("a", encoding="utf-8") as handle:
        record = {"time": datetime.now().astimezone().isoformat(timespec="milliseconds"), "stage": stage, "status": state}
        handle.write(json.dumps(record | (notes or {}), ensure_ascii=False) + "\n")
    print(f"{stage} {state}", flush=True)


def open_step(out, name, hashes):
    destination = out / name
    destination.mkdir()
    dump(destination / "config.json", {**common_config(), "stage": name})
    dump(destination / "data_sha256.json", hashes)
    log_event(out, name, "started")
    return destination


def model_table(directory, summary, comparisons):
    records = []
    for name, row in summary.items():
        mse = comparisons[name]["MRR"]
        records.append({"run": name, "loss": row["loss"], "epoch": row["best_epoch"],
                        "effective_parameters": row["effective_parameters"], "train_minus_validation_MRR": row["mrr_gap_at_checkpoint"],
                        **{metric: row["validation"][metric]["value"] for metric in ("MRR", "Top-1", "Top-5", "Top-10")},
                        "MRR_delta_vs_A": mse["difference"], "paired_ci95_lo": mse["ci95"][0], "paired_ci95_hi": mse["ci95"][1]})
    write_csv(directory / "model_comparison.csv", tuple(records[0]), records)


def run(out):
    started = perf_counter()
    sys.addaudithook(prevent_test_access)
    first_check = readonly_checks()
    out.mkdir(parents=True, exist_ok=False)
    hashes = first_check["integrity"]["train_validation_inputs"]
    first = open_step(out, STEPS[0], hashes)
    dump(first / "metrics.json", first_check)
    log_event(out, STEPS[0], "completed", {"stage3_artifacts_verified": first_check["integrity"]["stage3_outputs_verified"]})

    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    second = open_step(out, STEPS[1], hashes)
    train, validation = [FoldFeatures(PROTOCOL, fold) for fold in FOLDS]
    source_weights = {}
    bias, ec = bias_analysis(train, validation, second, SEED, source_weights=source_weights)
    dump(second / "source_bias.json", bias)
    dump(second / "source_weights.json", source_weights)
    dump(second / "pu_loss_audit.json", risk_audit(SEED))
    dump(second / "data_sha256.json", hashes | bias["verified_snapshot_hashes"])
    dump(second / "config.json", {**common_config(), "stage": STEPS[1], "source_only_classifier": "LogisticRegression",
                                  "class_weight": "balanced", "source_validation": "5-fold 40%-sequence-group split",
                                  "source_iterations": 1000, "sampling_weights_applied_to_training": False,
                                  "synthetic_repetitions_per_setting": 6000})
    log_event(out, STEPS[1], "completed", {"source_auroc": bias["source_classifier"]["all_69"]["mean_auroc"]})

    third = open_step(out, STEPS[2], hashes)
    scoped = fold_for_mixed_support(train)
    diagnostic_runs = {}
    for config in EXPERIMENTS[:5]:
        projection = ReactionProjection(config, scoped.reaction)
        for loss in LOSSES:
            name = f"{config.name}_{loss}"
            diagnostic_runs[name] = fit_one(config, loss, scoped, validation, third, projection, hashes)
            log_event(out, STEPS[2], "fit", {"run": name, "checkpoint_epoch": diagnostic_runs[name]["best_epoch"]})
    dump(third / "metrics.json", diagnostic_runs)
    log_event(out, STEPS[2], "completed", {"fits": len(diagnostic_runs)})

    fourth = open_step(out, STEPS[3], hashes)
    alternatives = permuted_inputs(validation, ec, SEED + 31)
    panel = conditional_case_panel(validation, ec)
    intervention_results, scores_by_run = {}, {}
    for name in diagnostic_runs:
        intervention_results[name], scores_by_run[name] = interventions_one(
            third / name, validation, alternatives, panel, fourth / name, hashes, name.startswith("B4_"))
        log_event(out, STEPS[3], "evaluated", {"run": name})
    dump(fourth / "metrics.json", intervention_results)
    log_event(out, STEPS[3], "completed", {"evaluation_pools": len(scores_by_run["A_ranking"])})

    fifth = open_step(out, STEPS[4], hashes)
    projection = DrfpProjection(scoped.reaction)
    rationale = {"architecture": "bounded sequence/DRFP cross-term plus a sequence score",
                 "why": "A single compact chemistry interaction following the measured DRFP dependence and dense B4 train/validation gap",
                 "B4_observed_mrr_gap": diagnostic_runs["B4_ranking"]["mrr_gap_at_checkpoint"],
                 "B1_same_EC_input_effect": intervention_results["B1_ranking"]["interventions"]["same_ec_shuffle"]["normal_minus_intervention"]["MRR"],
                 "rank": OPTIMIZED.rank, "interaction_units": INTERACTION_WIDTH, "dropout": OPTIMIZED.dropout,
                 "weight_decay": OPTIMIZED.decay, "hyperparameter_trials": 1,
                 "svd_explained_variance": float(projection.svd.explained_variance_ratio_.sum())}
    dump(fifth / "optimization_decision.json", rationale)
    optimized = {}
    for loss in LOSSES:
        name = f"{OPTIMIZED.name}_{loss}"
        optimized[name] = fit_one(OPTIMIZED, loss, scoped, validation, fifth, projection, hashes, BoundedInteraction)
        log_event(out, STEPS[4], "fit", {"run": name, "checkpoint_epoch": optimized[name]["best_epoch"]})
    dump(fifth / "metrics.json", optimized)
    log_event(out, STEPS[4], "completed", {"fits": len(optimized)})

    sixth = open_step(out, STEPS[5], hashes)
    for name in optimized:
        intervention_results[name], scores_by_run[name] = interventions_one(
            fifth / name, validation, alternatives, panel, sixth / name, hashes)
        log_event(out, STEPS[5], "evaluated", {"run": name})
    full = diagnostic_runs | optimized
    comparisons = {name: paired_metrics(scores_by_run[name], scores_by_run[f"A_{result['loss']}"], SEED)
                   for name, result in full.items()}
    model_table(sixth, full, comparisons)
    require(first_check == readonly_checks(), "Stage-3 artifacts, protected models or approved memberships changed")
    dump(sixth / "metrics.json", {"runs": full, "paired_comparisons_vs_A": comparisons, "optimized_interventions":
                                 {name: intervention_results[name] for name in optimized},
                                 "optimization_decision": rationale, "wall_seconds": perf_counter() - started,
                                 "memory": memory_mib(), "completed_steps": STEPS})
    log_event(out, STEPS[5], "completed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS / "compatibility_stage4_execution")
    path = parser.parse_args().out.resolve()
    require(path.is_relative_to(RESULTS) and not path.exists(), "Choose a new directory under results")
    run(path)


if __name__ == "__main__":
    main()
