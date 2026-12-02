"""Export fourth-stage comparisons and independently inspect trained feature blocks."""

import argparse
from pathlib import Path

import numpy as np
import torch
from scipy.sparse import csr_matrix

from ..sources import digest
from .audit import dump, require
from .feature_probe import FP_SIZE
from .inputs import read_json, rows
from .pu_models import grouped, predict
from .stage4 import BIT_DIM, PROTOCOL, SEED, THREADS, FusionModel, with_chemistry
from .stage4_analysis import METRICS, score_change
from .training_data import RESULTS, FoldFeatures, write_csv

FEATURE_BLOCKS = {
    "DRFP": slice(0, FP_SIZE),
    "substrate_Morgan": slice(FP_SIZE, 2 * FP_SIZE),
    "product_Morgan": slice(2 * FP_SIZE, 3 * FP_SIZE),
    "signed_change": slice(3 * FP_SIZE, BIT_DIM),
    "direction_bit": slice(BIT_DIM, BIT_DIM + 1),
    "stereocenter_counts": slice(BIT_DIM + 1, None),
}


def feature_interventions(out):
    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    validation = FoldFeatures(PROTOCOL, "validation")
    queries = grouped(validation.members)
    result = {}
    for variant in ("B4", "B4_optimized"):
        for loss in ("ranking", "nnpu"):
            key = f"{variant}_{loss}"
            checkpoint = torch.load(out / key / "weights.pt", weights_only=True, map_location="cpu")
            model = FusionModel(checkpoint["reaction_dimensions"], checkpoint["experiment"]["dropout"])
            model.load_state_dict(checkpoint["state_dict"])
            center, scale = [checkpoint[k].numpy() for k in ("sequence_center", "sequence_scale")]
            components = checkpoint["projection_components"]

            def projected(matrix):
                if components is None:
                    return matrix
                bits = csr_matrix(matrix[:, :BIT_DIM], dtype=np.float32) @ components.numpy().T
                return np.concatenate((bits, matrix[:, BIT_DIM:]), axis=1)

            val_data = with_chemistry(validation, projected(validation.reaction))
            full = predict(model, val_data, center, scale)
            controls = {}
            for block, part in FEATURE_BLOCKS.items():
                chemistry = validation.reaction.copy()
                chemistry[:, part] = 0
                after = predict(model, val_data, center, scale, projected(chemistry))
                controls[block] = score_change(full, after, queries, SEED)
            result[key] = controls
    return result


def export_tables(out, summary, block_ablations):
    performance, perturbations = [], []
    for key, row in summary["runs"].items():
        diff = summary["comparisons"][key]["vs_A"]["MRR"]
        record = {"experiment": key, "loss": row["loss"], "active_reaction_features": row["active_reaction_features"],
                  "effective_parameters": row["effective_parameters"], "best_epoch": row["best_epoch"],
                  "train_MRR": row["train"]["train_mrr"], "MRR_gap": row["mrr_gap_at_checkpoint"],
                  "MRR_difference_vs_A": diff["difference"], "MRR_difference_vs_A_ci95_lo": diff["ci95"][0],
                  "MRR_difference_vs_A_ci95_hi": diff["ci95"][1]}
        for metric in METRICS:
            stats = row["validation"][metric]
            record |= {f"val_{metric}": stats["value"], f"val_{metric}_ci95_lo": stats["bootstrap_95_percent"][0],
                       f"val_{metric}_ci95_hi": stats["bootstrap_95_percent"][1],
                       f"val_{metric}_pools": stats["eligible_reactions"]}
        performance.append(record)
        interventions = row["interventions"] | {
            f"remove_{block}": changes for block, changes in block_ablations.get(key, {}).items()}
        for name, control in interventions.items():
            effect = control["normal_minus_intervention"]["MRR"]
            perturbations.append({"experiment": key, "intervention": name, "after_MRR": control["MRR_after"],
                                  "normal_minus_after_MRR": effect["difference"], "ci95_low": effect["ci95"][0],
                                  "ci95_high": effect["ci95"][1], "changed_pair_order_fraction": control["changed_order_fraction"],
                                  "absolute_score_change": control["abs_score_change_mean"],
                                  "query_centered_score_change": control["centered_abs_score_change_mean"]})
    write_csv(out / "model_comparison.csv", tuple(performance[0]), performance)
    write_csv(out / "intervention_comparison.csv", tuple(perturbations[0]), perturbations)


def plot_validation(out, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    labels = ["B1", "B2", "B3", "B4", "Dropout", "Weight decay", "SVD", "Optimized B4"]
    keys = ("B1", "B2", "B3", "B4", "B4_dropout", "B4_decay", "B4_svd", "B4_optimized")
    colors = {"B4": "#A4562F", "B4_optimized": "#16726E", "A": "#4B638D"}
    fig, axs = plt.subplots(1, 2, width_ratios=(1, 1.10), figsize=(11.6, 5.1), layout="constrained")
    ax = axs[0]
    ax.axvline(0, color="#465973", linewidth=1, linestyle="--")
    for loss, offset, color, shape in (("ranking", -.15, "#16726E", "o"), ("nnpu", .15, "#675793", "s")):
        for i, key in enumerate(keys):
            diff = summary["comparisons"][f"{key}_{loss}"]["vs_A"]["MRR"]
            value, (low, high) = diff["difference"], diff["ci95"]
            ax.errorbar(value, i + offset, xerr=[[value - low], [high - value]], color=color,
                        marker=shape, markersize=4, capsize=2, label=loss if i == 0 else None)
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.set_xlabel("Validation MRR difference vs. Model A\nPaired 95% bootstrap intervals by reaction")
    ax.set_title("Feature sets and regularization", loc="left")
    ax.grid(axis="x", alpha=.18)
    ax.legend(frameon=False, loc="lower left")
    ax = axs[1]
    for name, label in (("A", "A"), ("B4", "B4"), ("B4_optimized", "Optimized B4")):
        entries = list(rows(out / f"{name}_ranking" / "epochs.csv"))
        x = [int(e["epoch"]) for e in entries]
        for fld, style, alpha in (("validation_mrr", "-", 1), ("train_mrr", "--", .65)):
            ax.plot(x, [float(e[fld]) for e in entries], style, color=colors[name], alpha=alpha,
                    label=label if fld == "validation_mrr" else None)
        checkpoint = summary["runs"][f"{name}_ranking"]["best_epoch"]
        match = next(e for e in entries if int(e["epoch"]) == checkpoint)
        ax.scatter([checkpoint], [float(match["validation_mrr"])], s=20, color=colors[name], zorder=5)
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.set(ylabel="MRR", xlabel="Epoch  |  dashed = train, solid = validation", ylim=(.08, 1.025))
    ax.set_title("Overfitting under PU ranking", loc="left")
    ax.grid(axis="y", alpha=.18)
    ax.legend(frameon=False, loc="lower right")
    fig.savefig(out / "validation_review.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS / "compatibility_stage4_diagnostics")
    out = parser.parse_args().out.resolve()
    require(out.is_relative_to(RESULTS), "Output must be under results")
    summary = read_json(out / "summary.json")
    blocks = feature_interventions(out)
    dump(out / "full_model_feature_blocks.json", blocks)
    export_tables(out, summary, blocks)
    plot_validation(out, summary)
    dump(out / "artifacts_sha256.json", {p.relative_to(out).as_posix(): digest(p) for p in sorted(out.rglob("*"))
                                        if p.is_file() and p.name != "artifacts_sha256.json"})


if __name__ == "__main__":
    main()
