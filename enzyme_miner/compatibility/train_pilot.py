"""Train the four approved single-seed, sequence-cluster pilot runs."""

import argparse
import ctypes
import os
from datetime import datetime, timedelta, timezone
from importlib.metadata import version
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
import torch

from ..sources import ROOT, digest
from .audit import dump, require
from .feature_probe import FP_SIZE, check_features
from .pu_diagnostics import diagnose
from .pu_evaluation import (ablation_summary, check_metrics, per_reaction, random_baseline, rankings, summarize)
from .pu_models import (ReactionScorer, SequenceScorer, check_losses, grouped, loss_values, nnpu, predict,
                        ranking_batch, scores)
from .training_data import RESULTS, FoldFeatures, audit_cohort, protected_files, verify_frozen, write_csv

PROTOCOL = "sequence_cluster"
SEED = 20261201
PRIOR = .05
WIDTH = 48
EPOCHS = 24
PATIENCE = 7
THREADS = 6
RUNS = (("A", "nnpu"), ("A", "ranking"), ("B", "nnpu"), ("B", "ranking"))
RANKING_FIELDS = ("reaction_id", "sequence_id", "pair_id", "observed_status", "tie_rank", "catalytic_ranking_score")


def memory_mib():
    if os.name != "nt":
        import resource
        return {"process_peak_rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}
    from ctypes import wintypes

    class ProcessMemoryCounters(ctypes.Structure):
        _fields_ = [("size", wintypes.DWORD), ("page_faults", wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in ("peak_working_set", "working_set", "quota_peak_paged", "quota_paged",
                                                "quota_peak_nonpaged", "quota_nonpaged", "pagefile", "peak_pagefile")]

    get_process = ctypes.WinDLL("kernel32", use_last_error=True).GetCurrentProcess
    get_process.restype = wintypes.HANDLE
    get_memory = ctypes.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
    get_memory.argtypes = (wintypes.HANDLE, ctypes.POINTER(ProcessMemoryCounters), wintypes.DWORD)
    counters = ProcessMemoryCounters()
    counters.size = ctypes.sizeof(counters)
    if not get_memory(get_process(), ctypes.byref(counters), counters.size):
        raise ctypes.WinError(ctypes.get_last_error())
    return {"process_peak_rss_mib": counters.peak_working_set / (1024 ** 2),
            "process_rss_mib": counters.working_set / (1024 ** 2)}


def epoch_batches(method, positive, unknown, matched, rng):
    if method == "ranking":
        order = rng.permutation(len(matched))
        for offset in range(0, len(order), 16):
            yield [matched[i] for i in order[offset:offset + 16]]
        return
    order = rng.permutation(unknown)
    positive_order = rng.permutation(positive)
    for step, offset in enumerate(range(0, len(order), 512)):
        # Cycle small independent P batches while visiting U once per epoch.
        p = positive_order[(np.arange(96) + step * 96) % len(positive_order)]
        yield p, order[offset:offset + 512]


def validation_ablations(model, features, full, queries, center, scale):
    rng = np.random.default_rng(SEED + 31)
    chemistry = features.reaction
    reverse = chemistry.copy()
    reverse[:, FP_SIZE:2 * FP_SIZE] = chemistry[:, 2 * FP_SIZE:3 * FP_SIZE]
    reverse[:, 2 * FP_SIZE:3 * FP_SIZE] = chemistry[:, FP_SIZE:2 * FP_SIZE]
    reverse[:, 3 * FP_SIZE:4 * FP_SIZE + 1] *= -1
    reverse[:, -4:] = chemistry[:, [-2, -1, -4, -3]]
    check = {
        "validation_reaction_shuffle": chemistry[rng.permutation(len(chemistry))],
        "zero_reaction_blocks": np.zeros_like(chemistry),
        "reverse_direction_and_swap_sides": reverse,
    }
    return {name: ablation_summary(full, predict(model, features, center, scale, features_after), queries, SEED + 62)
            for name, features_after in check.items()}


def fit(kind, method, train, validation, out):
    start, cpu_start = perf_counter(), process_time()
    rng = np.random.default_rng(SEED)
    torch.manual_seed(SEED)
    destination = out / f"model_{kind.lower()}_{method}"
    destination.mkdir()
    model = (SequenceScorer if kind == "A" else ReactionScorer)(WIDTH)
    center = train.sequence.mean(0)
    scale = np.maximum(train.sequence.std(0), np.float32(1e-4))
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=.01)
    train_queries, val_queries = grouped(train.members), grouped(validation.members)
    positive, unknown = np.flatnonzero(train.positive), np.flatnonzero(~train.positive)
    matched = [(p, u) for p, u in train_queries.values() if p and u]
    history, best_epoch, best_mrr, best_state = [], 0, -np.inf, None
    for epoch in range(EPOCHS + 1):
        model.train()
        backprop, corrected, grad_norm = [], [], []
        if epoch:
            for batch in epoch_batches(method, positive, unknown, matched, rng):
                optimizer.zero_grad(set_to_none=True)
                if method == "nnpu":
                    p, u = batch
                    prediction = scores(model, train, np.concatenate((p, u)), center, scale)
                    loss, _, raw = nnpu(prediction[:len(p)], prediction[len(p):], PRIOR)
                else:
                    loss, raw = ranking_batch(model, train, batch, center, scale, PRIOR)
                require(torch.isfinite(loss).item(), f"Nonfinite training objective in {kind}/{method}/{epoch}")
                loss.backward()
                grad_norm.append(float(torch.nn.utils.clip_grad_norm_(model.parameters(), 10., error_if_nonfinite=True)))
                optimizer.step()
                backprop.append(float(loss.detach()))
                corrected.extend((raw.detach().reshape(-1) < 0).tolist())
        train_score, val_score = (predict(model, fold, center, scale) for fold in (train, validation))
        require(np.isfinite(train_score).all() and np.isfinite(val_score).all(), "Nonfinite ranking score")
        train_loss, train_raw = loss_values(train_score, train.positive, train_queries, method, PRIOR)
        val_loss, val_raw = loss_values(val_score, validation.positive, val_queries, method, PRIOR)
        train_mrr = summarize(per_reaction(train_score, train_queries), SEED)["MRR"]["value"]
        val_mrr = summarize(per_reaction(val_score, val_queries), SEED)["MRR"]["value"]
        row = {"epoch": epoch, "train_risk": train_loss, "validation_risk": val_loss, "train_mrr": train_mrr,
               "validation_mrr": val_mrr, "mean_update_objective": float(np.mean(backprop)) if backprop else None,
               "train_raw_corrected_risk": train_raw, "validation_raw_corrected_risk": val_raw,
               "negative_correction_fraction": float(np.mean(corrected)) if corrected else None,
               "mean_gradient_norm": float(np.mean(grad_norm)) if grad_norm else None,
               "wall_seconds": perf_counter() - start}
        history.append(row)
        print(f"{kind}/{method} epoch {epoch:02d} risk {train_loss:.5f}/{val_loss:.5f} MRR {train_mrr:.4f}/{val_mrr:.4f}",
              flush=True)
        if epoch and val_mrr > best_mrr + 1e-5:
            best_mrr, best_epoch = val_mrr, epoch
            best_state = {name: value.detach().clone() for name, value in model.state_dict().items()}
        if epoch - best_epoch >= PATIENCE:
            break
    require(best_epoch > 0 and best_state is not None, "No optimized checkpoint was selected")
    model.load_state_dict(best_state)
    torch.save({"state_dict": best_state, "sequence_center": torch.from_numpy(center),
                "sequence_scale": torch.from_numpy(scale), "model": kind, "loss": method, "prior": PRIOR,
                "width": WIDTH, "score_name": "catalytic_ranking_score"}, destination / "weights.pt")
    write_csv(destination / "epochs.csv", tuple(history[0]), history)
    train_scores = predict(model, train, center, scale)
    validation_scores = predict(model, validation, center, scale)
    train_per_rxn = per_reaction(train_scores, train_queries)
    val_per_rxn = per_reaction(validation_scores, val_queries)
    rank_records = list(rankings(validation_scores, validation, val_queries))
    write_csv(destination / "validation_rankings.csv", RANKING_FIELDS, rank_records)
    per_rxn = [{"reaction_id": rid, **result} for rid, result in val_per_rxn.items()]
    eval_fields = ("reaction_id", "pool_size", "known_positives", "unlabeled", "MRR",
                   "Hit@1", "Hit@5", "Hit@10", "Recall@1", "Recall@5", "Recall@10")
    write_csv(destination / "validation_per_reaction.csv", eval_fields, per_rxn)
    worst = sorted((r for r in per_rxn if r["unlabeled"]), key=lambda r: (r["MRR"], r["reaction_id"]))[:25]
    write_csv(destination / "validation_difficult_cases.csv", eval_fields, worst)
    spread = [np.std(validation_scores[p + u].astype(float)) for p, u in val_queries.values() if p and u]
    fields = {"model": kind, "loss": method, "epochs_run": len(history) - 1, "checkpoint_epoch": best_epoch,
              "parameters": sum(item.numel() for item in model.parameters()),
              "train_query_count_used_by_ranking": len(matched), "train": summarize(train_per_rxn, SEED),
              "validation": summarize(val_per_rxn, SEED, bootstrap=2000),
              "validation_random_baseline": random_baseline(val_per_rxn, SEED),
              "validation_positive_only_pools": sum(not x["unlabeled"] for x in val_per_rxn.values()),
              "validation_mixed_pools_mrr": float(np.mean([x["MRR"] for x in val_per_rxn.values() if x["unlabeled"]])),
              "validation_scores": {"std": float(validation_scores.std()), "min": float(validation_scores.min()),
                                    "max": float(validation_scores.max()), "mixed_pool_median_std": float(np.median(spread)),
                                    "mixed_pool_near_tie_fraction": float(np.mean(np.asarray(spread) < 1e-6))},
              "initial_train_risk": history[0]["train_risk"], "final_train_risk": history[-1]["train_risk"],
              "best_checkpoint_train_risk": history[best_epoch]["train_risk"],
              "min_train_risk": min(x["train_risk"] for x in history),
              "initial_validation_mrr": history[0]["validation_mrr"],
              "best_checkpoint_validation_risk": history[best_epoch]["validation_risk"],
              "initial_validation_risk": history[0]["validation_risk"],
              "train_validation_mrr_gap": history[best_epoch]["train_mrr"] - best_mrr,
              "validation_reaction_ablations": validation_ablations(model, validation, validation_scores,
                                                                  val_queries, center, scale) if kind == "B" else None,
              "resources": {"wall_seconds": perf_counter() - start, "cpu_seconds": process_time() - cpu_start,
                            **memory_mib()}}
    dump(destination / "metrics.json", fields)
    return fields, history


def plot_losses(out, histories):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, panels = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    for ax, (name, history, checkpoint) in zip(panels.flat, histories, strict=True):
        epochs = [r["epoch"] for r in history]
        ax.plot(epochs, [r["train_risk"] for r in history], label="Train", color="#155c7a")
        ax.plot(epochs, [r["validation_risk"] for r in history], label="Validation", color="#b05c2e")
        ax.axvline(checkpoint, linewidth=1, color="#606060", linestyle="--", label="Saved checkpoint")
        ax.set(title=name, xlabel="Epoch", ylabel="PU risk")
        ax.grid(axis="y", alpha=.22)
        ax.legend(fontsize=8)
    fig.savefig(out / "loss_curves.png", dpi=155)
    plt.close(fig)


def run(out):
    started = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    frozen = verify_frozen()
    protected = protected_files()
    checks, missing_assays = audit_cohort()
    dump(out / "data_sha256.json", frozen)
    dump(out / "leakage_audit.json", {"protocols": checks, "records_without_primary_assay_id": missing_assays,
                                     "test_features_built": False, "test_scored": False})
    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    imports = {name: version(name) for name in ("torch", "numpy", "rdkit", "drfp", "scikit-learn")}
    dump(out / "training_config.json", {"protocol": PROTOCOL, "seed": SEED, "prior": PRIOR, "hidden_width": WIDTH,
                                       "epoch_limit": EPOCHS, "patience": PATIENCE, "cpu_threads": THREADS,
                                       "adamw_lr": .001, "adamw_weight_decay": .01, "nnpu_batch_P": 96,
                                       "nnpu_batch_U_max": 512, "ranking_batch_reactions": 16, "libraries": imports,
                                       "checkpoint_selection": "validation macro MRR among optimized epochs; improvement threshold 1e-5",
                                       "held_test": True, "run_list": RUNS, "bootstrap": 2000})
    dump(out / "feature_config.json", {"sequence_width": 69, "sequence_features": "existing composition+dipeptide",
                                      "sequence_normalization": "unique train sequences only",
                                      "reaction_width": 4 * FP_SIZE + 5,
                                      "reaction_blocks": ["DRFP2048", "reactant Morgan2048", "product Morgan2048",
                                                          "signed Morgan change2048", "direction", "reactant stereo specified",
                                                          "reactant stereo unspecified", "product stereo specified",
                                                          "product stereo unspecified"],
                                      "cofactor_annotations": False, "storage": "int8 per unique reaction per fold; batched float32",
                                      "allowed_source_columns": ["sequence", "canonical_reactants", "canonical_products"],
                                      "feature_checks": check_features(), "loss_checks": check_losses(),
                                      "metric_checks": check_metrics()})
    print("Frozen inputs and all protocol rosters verified. Building training features.", flush=True)
    train = FoldFeatures(PROTOCOL, "train")
    bias = diagnose(train, out, SEED)
    dump(out / "pu_bias.json", bias)
    print(f"P/U diagnostic complete. Source AUROC {bias['source_separability']['mean_source_auroc']:.4f}.", flush=True)
    validation = FoldFeatures(PROTOCOL, "validation")
    results, histories = [], []
    for kind, method in RUNS:
        result, history = fit(kind, method, train, validation, out)
        results.append(result)
        histories.append((f"Model {kind} · {method}", history, result["checkpoint_epoch"]))
    plot_losses(out, histories)
    require(verify_frozen() == frozen and protected_files() == protected, "Original input or existing model changed")
    dump(out / "protected_sha256.json", protected)
    dump(out / "summary.json", {"runs": results, "wall_seconds": perf_counter() - started, **memory_mib(),
                               "independent_test_status": "frozen and verified; held for approved full training",
                               "total_frozen_files_including_manifests": len(frozen)})
    dump(out / "artifacts_sha256.json", {path.relative_to(out).as_posix(): digest(path)
                                       for path in sorted(out.rglob("*")) if path.is_file()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS / ("compatibility_stage3_pilot_" + datetime.now(
        timezone(timedelta(hours=8))).strftime("%Y%m%d_%H%M%S")))
    path = parser.parse_args().out.resolve()
    require(path.is_relative_to(ROOT) and path != ROOT, "Output must be below the project root")
    run(path)


if __name__ == "__main__":
    main()
