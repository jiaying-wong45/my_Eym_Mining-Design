"""Run the fourth-stage diagnostic matrix on frozen train/validation folds."""

import argparse
import json
from dataclasses import asdict, dataclass
from itertools import combinations
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np
import torch
from scipy.sparse import csr_matrix
from sklearn.decomposition import TruncatedSVD
from torch import nn

from ..sources import ROOT, digest
from .audit import dump, require
from .feature_probe import FP_SIZE
from .inputs import read_json, rows
from .pu_evaluation import per_reaction, summarize
from .pu_models import SequenceScorer, grouped, nnpu, predict, ranking_batch, ranking_risk, scores
from .stage4_analysis import (PRIORS, conditional_case_panel, evaluate_conditional, paired_metrics,
                             permuted_inputs, risk_audit, score_change, summarize_raw_risk)
from .stage4_bias import bias_analysis
from .train_pilot import PRIOR, PROTOCOL, SEED, THREADS, WIDTH, epoch_batches, memory_mib
from .training_data import (DATA, KEY_FIELDS, MANIFESTS, RESULTS, REVIEW, FoldFeatures,
                            protected_files, write_csv)

EPOCHS = 13
PATIENCE = 5
MDE = .0001
BIT_DIM = FP_SIZE * 4
SOURCE_TABLES = ("P.csv", "U.csv", "proteins.csv", "reactions.csv", "candidate_pools.csv",
                 "candidate_universe.json", "source_manifest.json")


@dataclass(frozen=True)
class Experiment:
    name: str
    blocks: str
    dropout: float = 0.
    decay: float = .01
    rank: int = 0


EXPERIMENTS = (
    Experiment("A", "sequence"),
    Experiment("B1", "drfp"),
    Experiment("B2", "morgan"),
    Experiment("B3", "drfp_direction"),
    Experiment("B4", "full"),
    Experiment("B4_dropout", "full", dropout=.20),
    Experiment("B4_decay", "full", decay=.10),
    Experiment("B4_svd", "full", rank=64),
    Experiment("B4_optimized", "full", dropout=.20, decay=.10, rank=64),
)


def verify_without_opening_test():
    for path, expected in MANIFESTS.items():
        require(digest(path) == expected, f"Frozen manifest has changed: {path.name}")
    requests = {DATA: SOURCE_TABLES, REVIEW: ("feature_input_scope.json", f"{PROTOCOL}/members.csv",
                                              f"{PROTOCOL}/feature_keys_by_fold.json")}
    checked = {}
    for root, names in requests.items():
        hashes = read_json(root / "sha256.json")
        for name in names:
            path = root / name
            require(digest(path) == hashes[name], f"Frozen input changed: {name}")
            checked[path.relative_to(ROOT).as_posix()] = hashes[name]
    pilot_dir = RESULTS / "compatibility_stage3_pilot"
    pilot_artifacts = read_json(pilot_dir / "artifacts_sha256.json")
    require(all(digest(pilot_dir / name) == expected for name, expected in pilot_artifacts.items()),
            "Stage 3 frozen output has changed")
    return {"train_validation_inputs": checked,
            "stage3_output_manifest": digest(pilot_dir / "artifacts_sha256.json"),
            "stage3_outputs_verified": len(pilot_artifacts), "protected_app_and_models": protected_files(),
            "independent_test_tables_opened": False, "independent_test_predictions": False}


def verify_members(folds):
    pair_sets = []
    frozen_keys = read_json(REVIEW / PROTOCOL / "feature_keys_by_fold.json")
    for name, data in folds.items():
        require(all(row["fold"] == name for row in data.members), "Unexpected fold member")
        for field in ("sequence_id", "reaction_id", "sequence_group40"):
            require(sorted({r[field] for r in data.members}) == frozen_keys[name][field], "Fold scope mismatch")
        records = {r["pair_id"]: r for r in data.members}
        require(len(records) == len(data.members), "Duplicate pair")
        found = set()
        for source in ("P", "U"):
            for row in rows(DATA / f"{source}.csv"):
                pid = row["pair_id"]
                if pid not in records:
                    continue
                require(row["license_state"] == "cleared_with_attribution" and row["label"] == source
                        and all(row[k] == records[pid][k] for k in KEY_FIELDS), "Invalid training or validation pairing")
                found.add(pid)
        require(found == records.keys(), "A frozen split pair is missing")
        pair_sets.append({field: {r[field] for r in data.members}
                          for field in ("sequence_id", "sequence_group40", "pair_id", "reaction_id")})
    counts = {field: len(pair_sets[0][field] & pair_sets[1][field]) for field in pair_sets[0]}
    require(all(counts[k] == 0 for k in ("sequence_id", "sequence_group40", "pair_id")), "Train/validation leakage")
    return counts


class FusionModel(nn.Module):
    def __init__(self, reaction_dimensions, dropout):
        super().__init__()
        self.sequence = nn.Sequential(nn.Linear(69, WIDTH), nn.GELU())
        self.reaction = nn.Sequential(nn.Linear(reaction_dimensions, WIDTH), nn.LayerNorm(WIDTH), nn.GELU(),
                                      nn.Dropout(dropout))
        self.score = nn.Sequential(nn.Linear(3 * WIDTH, WIDTH), nn.GELU(), nn.Dropout(dropout), nn.Linear(WIDTH, 1))

    def forward(self, sequence, chemistry, sequence_lookup, reaction_lookup):
        protein = self.sequence(sequence)[sequence_lookup]
        reaction = self.reaction(chemistry)[reaction_lookup]
        return self.score(torch.cat((protein, reaction, protein * reaction), dim=1)).squeeze(-1)


def mask_for(blocks, width):
    mask = np.zeros(width, dtype=bool)
    if blocks in ("drfp", "drfp_direction"):
        mask[:FP_SIZE] = True
    if blocks == "drfp_direction":
        mask[BIT_DIM] = True
    if blocks == "morgan":
        mask[FP_SIZE:3 * FP_SIZE] = True
    if blocks == "full":
        mask[:] = True
    return mask


class ReactionProjection:
    def __init__(self, config, train):
        self.mask = mask_for(config.blocks, train.shape[1])
        self.svd = None
        if config.rank:
            sparse = csr_matrix(train[:, :BIT_DIM], dtype=np.float32)
            self.svd = TruncatedSVD(n_components=config.rank, n_iter=5, random_state=SEED).fit(sparse)

    def transform(self, chemistry):
        if self.svd:
            bits = self.svd.transform(csr_matrix(chemistry[:, :BIT_DIM], dtype=np.float32))
            return np.concatenate((bits, chemistry[:, BIT_DIM:]), axis=1)
        if self.mask.all():
            return chemistry
        return chemistry * self.mask


def with_chemistry(fold, matrix):
    return SimpleNamespace(members=fold.members, pairs=fold.pairs, sequence=fold.sequence,
                           positive=fold.positive, reaction=matrix)


def risk_snapshot(predictions, labels, queries, method):
    predictions = torch.from_numpy(predictions)
    if method == "nnpu":
        _, adjusted, raw = nnpu(predictions[labels], predictions[~labels], PRIOR)
        return float(adjusted), float(raw), None, None
    pu = torch.stack([torch.sigmoid(predictions[u][None, :] - predictions[p][:, None]).mean()
                      for p, u in queries.values() if p and u]).numpy()
    raw = ranking_risk(pu, PRIOR)
    return float(np.maximum(raw, 0).mean()), float(raw.mean()), float(raw.std()), float(np.mean(raw < 0))


def sensitivity(predictions, queries):
    pu = [float(torch.sigmoid(torch.from_numpy(predictions[u][None, :] - predictions[p][:, None])).mean())
          for p, u in queries.values() if p and u]
    return {str(prior): summarize_raw_risk(ranking_risk(np.array(pu), prior)) for prior in PRIORS}


def train_run(config, method, train, val, out, projection, chemistry, panel, *, model_factory=None):
    started = perf_counter()
    torch.manual_seed(SEED)
    rng = np.random.default_rng(SEED)
    log = out / f"{config.name}_{method}"
    log.mkdir()
    train_data = with_chemistry(train, projection.transform(train.reaction))
    val_data = with_chemistry(val, projection.transform(val.reaction))
    seq_only = config.blocks == "sequence"
    model = (model_factory() if model_factory else
             (SequenceScorer(WIDTH) if seq_only else FusionModel(train_data.reaction.shape[1], config.dropout)))
    center, scale = train.sequence.mean(0), np.maximum(train.sequence.std(0), np.float32(1e-4))
    optimizer = torch.optim.AdamW(model.parameters(), lr=1.e-3, weight_decay=config.decay)
    train_q, val_q = grouped(train.members), grouped(val.members)
    p, u = np.flatnonzero(train.positive), np.flatnonzero(~train.positive)
    matched = [(pos, unk) for pos, unk in train_q.values() if pos and unk]
    epochs, best_state, best_epoch, best_mrr = [], None, 0, -np.inf
    for epoch in range(EPOCHS + 1):
        updates = []
        gradients = []
        model.train()
        if epoch:
            for batch in epoch_batches(method, p, u, matched, rng):
                optimizer.zero_grad(set_to_none=True)
                if method == "nnpu":
                    pos, unl = batch
                    prediction = scores(model, train_data, np.concatenate((pos, unl)), center, scale)
                    loss, _, raw = nnpu(prediction[:len(pos)], prediction[len(pos):], PRIOR)
                else:
                    loss, raw = ranking_batch(model, train_data, batch, center, scale, PRIOR)
                require(bool(torch.isfinite(loss)), "Non-finite loss")
                loss.backward()
                gradients.append(float(torch.nn.utils.clip_grad_norm_(model.parameters(), 10., error_if_nonfinite=True)))
                optimizer.step()
                updates.extend(raw.detach().reshape(-1).tolist())
        train_score, val_score = [predict(model, data, center, scale) for data in (train_data, val_data)]
        require(np.isfinite(train_score).all() and np.isfinite(val_score).all(), "Nonfinite predictions")
        train_metrics, val_metrics = per_reaction(train_score, train_q), per_reaction(val_score, val_q)
        train_mrr, val_mrr = [float(np.mean([v["MRR"] for v in metrics.values()])) for metrics in (train_metrics, val_metrics)]
        t, t_raw, t_sd, t_clip = risk_snapshot(train_score, train.positive, train_q, method)
        v, v_raw, v_sd, v_clip = risk_snapshot(val_score, val.positive, val_q, method)
        stats = summarize_raw_risk(updates) if updates else None
        epochs.append({"epoch": epoch, "train_mrr": train_mrr, "validation_mrr": val_mrr, "train_risk": t,
                       "validation_risk": v, "train_raw": t_raw, "validation_raw": v_raw,
                       "train_query_risk_sd": t_sd, "validation_query_risk_sd": v_sd,
                       "train_fraction_queries_clipped": t_clip, "validation_fraction_queries_clipped": v_clip,
                       "update_raw_mean": stats["mean"] if stats else None, "update_raw_sd": stats["sd"] if stats else None,
                       "update_fraction_corrected_or_clipped": stats["clipped_fraction"] if stats else None,
                       "gradient_norm_mean": float(np.mean(gradients)) if gradients else None})
        if epoch and val_mrr > best_mrr + MDE:
            best_epoch, best_mrr = epoch, val_mrr
            best_state = {name: tensor.detach().clone() for name, tensor in model.state_dict().items()}
        if epoch - best_epoch >= PATIENCE:
            break
    require(best_state is not None, "Missing trained checkpoint")
    model.load_state_dict(best_state)
    train_score, val_score = [predict(model, data, center, scale) for data in (train_data, val_data)]
    val_metrics = per_reaction(val_score, val_q)
    weight_file = log / "weights.pt"
    checkpoint = {"state_dict": best_state, "sequence_center": torch.from_numpy(center),
                  "sequence_scale": torch.from_numpy(scale), "experiment": asdict(config), "objective": method,
                  "reaction_dimensions": train_data.reaction.shape[1],
                  "projection_components": torch.from_numpy(projection.svd.components_) if projection.svd else None,
                  "architecture": type(model).__name__}
    torch.save(checkpoint, weight_file)
    checkpoint_copy = torch.load(weight_file, weights_only=True, map_location="cpu")
    model.load_state_dict(checkpoint_copy["state_dict"])
    require(np.array_equal(val_score, predict(model, val_data, center, scale)), "Weights round-trip changed predictions")
    write_csv(log / "epochs.csv", tuple(epochs[0]), epochs)
    val_records = [{"reaction_id": rid, **entry} for rid, entry in val_metrics.items()]
    metric_fields = ("reaction_id", "pool_size", "known_positives", "unlabeled", "MRR",
                     "Hit@1", "Hit@5", "Hit@10", "Recall@1", "Recall@5", "Recall@10")
    write_csv(log / "validation_per_reaction.csv", metric_fields, val_records)
    if chemistry is None:
        interventions = {}
    elif seq_only:
        reversed_scores = predict(model, val_data, center, scale, chemistry["reverse"])
        require(np.array_equal(val_score, reversed_scores), "Sequence-only baseline unexpectedly depends on reaction")
        interventions = {"reverse_negative_control": score_change(val_score, reversed_scores, val_q, SEED)}
    else:
        interventions = {}
        for name, raw in chemistry.items():
            alternative = predict(model, val_data, center, scale, projection.transform(raw))
            interventions[name] = score_change(val_score, alternative, val_q, SEED)
        if config.name == "B1":
            require(interventions["reverse"]["abs_score_change_mean"] == 0., "DRFP unexpectedly encodes direction")
    total = sum(parameter.numel() for parameter in model.parameters())
    effective = total if seq_only or projection.svd is not None else total - int((~projection.mask).sum()) * WIDTH
    result = {"variant": asdict(config), "loss": method, "parameters": total, "effective_parameters": effective,
              "active_reaction_features": (0 if seq_only else train_data.reaction.shape[1] if config.rank
                                           else int(projection.mask.sum())),
              "train": epochs[best_epoch], "initial": epochs[0], "last": epochs[-1],
              "best_epoch": best_epoch, "epochs_run": len(epochs) - 1,
              "mrr_gap_at_checkpoint": epochs[best_epoch]["train_mrr"] - best_mrr,
              "validation": summarize(val_metrics, SEED, 2000), "interventions": interventions,
              "fixed_protein": evaluate_conditional(panel, val_score, SEED) if panel is not None else None,
              "train_frozen_checkpoint_risk_by_prior": sensitivity(train_score, train_q),
              "wall_seconds": perf_counter() - started}
    dump(log / "metrics.json", result)
    print(f"{config.name}/{method} epoch {best_epoch:02d}/{len(epochs)-1:02d}; "
          f"MRR {epochs[best_epoch]['train_mrr']:.4f}/{best_mrr:.4f}; elapsed {result['wall_seconds']:.1f}s", flush=True)
    return result, val_metrics


def run(out):
    started = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    verification = verify_without_opening_test()
    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    dump(out / "config.json", {"seed": SEED, "pi": PRIOR, "width": WIDTH, "max_epochs": EPOCHS,
                              "patience": PATIENCE, "minimum_mrr_improvement": MDE,
                              "experiments": [asdict(x) for x in EXPERIMENTS], "objectives": ["ranking", "nnpu"],
                              "optimizer": "AdamW", "lr": .001, "device": "CPU", "protocol": PROTOCOL,
                              "feature_scale_fit": "train sequences only", "svd_fit": "train unique reactions only",
                              "early_stop": "trained checkpoint with best validation MRR within improvement criterion",
                              "evaluation_pools": "all original validation queries with P; no candidate rows changed"})
    dump(out / "pu_loss_audit.json", risk_audit(SEED))
    train = FoldFeatures(PROTOCOL, "train")
    validation = FoldFeatures(PROTOCOL, "validation")
    folds = {"train": train, "validation": validation}
    verification["train_validation_overlaps"] = verify_members(folds)
    diagnostics, ec = bias_analysis(train, validation, out, SEED)
    dump(out / "source_bias.json", diagnostics)
    print("P/U cohort diagnostics and risk checks completed.", flush=True)
    panel = conditional_case_panel(validation, ec)
    chemistry = permuted_inputs(validation, ec, SEED + 31)
    outputs, per_model, projections = {}, {}, {}
    for config in EXPERIMENTS:
        key = (config.blocks, config.rank)
        if key not in projections:
            projections[key] = ReactionProjection(config, train.reaction)
        for method in ("ranking", "nnpu"):
            name = f"{config.name}_{method}"
            outputs[name], per_model[name] = train_run(config, method, train, validation,
                                                       out, projections[key], chemistry, panel)
    train_observed = {r["reaction_id"] for r in train.members if r["label"] == "P"}
    comparisons = {}
    for key, result in outputs.items():
        method = result["loss"]
        base = per_model[f"A_{method}"]
        group = per_model[key]
        comparisons[key] = {"vs_A": paired_metrics(group, base, SEED),
                            "by_train_positive_seen": {label: paired_metrics(
                                {rid: entry for rid, entry in group.items() if (rid in train_observed) == seen},
                                {rid: entry for rid, entry in base.items() if (rid in train_observed) == seen}, SEED)
                                for label, seen in (("seen_train_P", True), ("no_train_P", False))}}
    require(verify_without_opening_test() == {k: v for k, v in verification.items() if k != "train_validation_overlaps"},
            "An input or protected file changed during training")
    dump(out / "integrity.json", verification)
    dump(out / "summary.json", {"runs": outputs, "comparisons": comparisons, "wall_seconds": perf_counter() - started,
                               "svd_train_explained_variance": float(projections["full", 64].svd.explained_variance_ratio_.sum()),
                               **memory_mib()})


def run_matched_support(out):
    """Repeat nnPU on the exact pair support already used by PU ranking."""
    started = perf_counter()
    reference = read_json(out / "summary.json")
    before = verify_without_opening_test()
    directory = out / "matched_training_support"
    directory.mkdir(exist_ok=False)
    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    full = FoldFeatures(PROTOCOL, "train")
    validation = FoldFeatures(PROTOCOL, "validation")
    verify_members({"train": full, "validation": validation})
    groups = grouped(full.members)
    matched = {rid for rid, (p, u) in groups.items() if p and u}
    indices = [i for i, r in enumerate(full.members) if r["reaction_id"] in matched]
    scoped = SimpleNamespace(members=[full.members[i] for i in indices], pairs=full.pairs[indices],
                             positive=full.positive[indices], sequence=full.sequence, reaction=full.reaction)
    require(scoped.positive.sum() == full.positive.sum(), "Matched support dropped a P pair")
    ec = {r["reaction_id"]: {ec[0] for ec in json.loads(r["ec"])}
          for r in rows(DATA / "reactions.csv") if r["reaction_id"] in validation.ids["reaction_id"]}
    panel = conditional_case_panel(validation, ec)
    chemical = permuted_inputs(validation, ec, SEED + 31)
    output, tables, projections = {}, {}, {}
    for config in EXPERIMENTS:
        key = (config.blocks, config.rank)
        if key not in projections:
            projections[key] = ReactionProjection(config, full.reaction)
        output[config.name], tables[config.name] = train_run(
            config, "nnpu", scoped, validation, directory, projections[key], chemical, panel)
    comparisons = {name: paired_metrics(table, tables["A"], SEED) for name, table in tables.items()}
    comparison_to_ranking = {name: {"same_support_nnpu": data["validation"]["MRR"]["value"],
                                    "full_fold_nnpu": reference["runs"][f"{name}_nnpu"]["validation"]["MRR"]["value"],
                                    "same_support_ranking": reference["runs"][f"{name}_ranking"]["validation"]["MRR"]["value"]}
                             for name, data in output.items()}
    require(before == verify_without_opening_test(), "Protected data changed")
    dump(directory / "summary.json", {"runs": output, "comparisons_vs_A": comparisons,
                                     "compare_objectives": comparison_to_ranking,
                                     "train_reactions": len(matched), "P": int(scoped.positive.sum()),
                                     "U": int((~scoped.positive).sum()), "wall_seconds": perf_counter() - started})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS / "compatibility_stage4_diagnostics")
    parser.add_argument("--matched-support", action="store_true")
    args = parser.parse_args()
    path = args.out.resolve()
    require(path.is_relative_to(RESULTS), "Output must be below results")
    if args.matched_support:
        run_matched_support(path)
    else:
        require(not path.exists(), "Choose a new directory in results")
        run(path)


if __name__ == "__main__":
    main()
