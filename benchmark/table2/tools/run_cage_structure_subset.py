"""Evaluate a frozen EnzymeCAGE structure-matched subset."""

import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import pickle
from statistics import mean

import torch
import yaml

from config import Config
from enzyme_miner.sources import digest
from infer import inference
from utils import seed_everything
from tools.final_resource_esmc_token_audit import PUBLISHER_BYTES, PUBLISHER_SHA256, load_author_model, verified_embeddings
from run_mmseqs_panels import BUDGETS, ROOT, rank_metrics


STAGE = ROOT / "runs/gpu_preparation/R5"
ASSETS = ROOT / "models/EnzymeCAGE"
ENCODER_WEIGHT = ASSETS / "ESMC-600M/esmc_600m_2024_12_v0.pth"
MODEL_CHECKPOINT = ASSETS / "checkpoints/pretrain/seed_42/epoch_19.pth"


def write(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def verified_graphs(proteins):
    desired = defaultdict(list)
    for key, row in proteins.items():
        if sha256(row["sequence"].encode("ascii")).hexdigest() != row["sequence_sha256"]:
            raise ValueError(f"Sequence identity changed for pocket input {key}")
        desired[row["graph_shard"]].append((key, row))
    for name, requested in desired.items():
        shard = STAGE / "graphs" / name
        graph_file = shard.with_suffix(".pt")
        receipt = json.loads(shard.with_suffix(".json").read_text(encoding="utf-8"))
        if digest(graph_file) != receipt["graph_file_sha256"]:
            raise ValueError(f"Frozen pocket shard changed: {name}")
        arrays = torch.load(graph_file, map_location="cpu", weights_only=False)
        records = {(row["uid"], row["sequence_sha256"]): row for row in receipt["records"]}
        for key, row in requested:
            source = row["UniprotID"], row["sequence_sha256"]
            graph, indices = arrays[source], records[source]["sequence_indices"]
            if len(graph[0]) != len(indices) or not indices or min(indices) < 0 or max(indices) >= len(row["sequence"]):
                raise ValueError(f"Pocket no longer aligns to sequence for {source[0]}")
            yield key, graph, indices


def features(proteins, out, device):
    encoder = None
    cache = out / ("esmc_cache" if device == "cpu" else "esmc_cache_cuda")
    cache.mkdir(exist_ok=True)
    gvp, nodes, means = {}, {}, {}
    for position, (key, graph, indices) in enumerate(verified_graphs(proteins), 1):
        sequence = proteins[key]["sequence"]
        provenance = {"sequence_sha256": proteins[key]["sequence_sha256"], "indices": indices,
                      "weights_sha256": PUBLISHER_SHA256}
        path = cache / f"P{key}.pt"
        prior = torch.load(path, map_location="cpu", weights_only=True) if path.is_file() else {}
        if (prior.get("provenance") != provenance or prior["pocket"].shape != (len(indices), 1152)
                or prior["mean"].shape != (1152,) or not torch.isfinite(prior["pocket"]).all()
                or not torch.isfinite(prior["mean"]).all()):
            if encoder is None:
                encoder, tokenizer, _ = load_author_model(ENCODER_WEIGHT)
                encoder.to(device)
            vectors, _ = verified_embeddings(encoder, tokenizer, sequence)
            vectors = vectors.to(dtype=torch.float32, device="cpu")
            # Match the indexing and pooling used by the published feature pipeline.
            prior = {"provenance": provenance, "pocket": vectors[indices].clone(),
                     "mean": vectors.mean(dim=0)}
            pending = path.with_suffix(".tmp")
            torch.save(prior, pending)
            pending.replace(path)
        gvp[f"P{key}"] = graph
        nodes[f"P{key}"] = prior["pocket"]
        means[sequence] = prior["mean"]
        if position % 64 == 0 or position == len(proteins):
            print(f"EnzymeCAGE encoded {position}/{len(proteins)} structures", flush=True)
    torch.save(gvp, out / "pocket_graphs.pt")
    torch.save(nodes, out / "pocket_esmc.pt")
    with (out / "sequence_esmc.pkl").open("wb") as stream:
        pickle.dump(means, stream, protocol=4)


def candidate_rows(scope, out):
    fields = ("table2_query", "UniprotID", "sequence", "CANO_RXN_SMILES", "Label")
    candidates = {}
    with (out / "candidates.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for i, row in enumerate(scope["queries"]):
            pool = {str(key) for key in scope["pools"][str(row["pool"])]}
            positive = {str(key) for key in row["positive"]}
            if not positive or not positive <= pool:
                raise ValueError(f"A scoring query has no known candidate in its structure subset: {i}")
            for key in sorted(pool):
                writer.writerow({"table2_query": i, "UniprotID": f"P{key}", "sequence": scope["proteins"][key]["sequence"],
                                 "CANO_RXN_SMILES": row["CANO_RXN_SMILES"], "Label": int(key in positive)})
            candidates[i] = {f"P{key}" for key in pool}, {f"P{key}" for key in positive}
    return candidates


def evaluate(out, candidates, queries):
    scored = defaultdict(dict)
    with (out / "candidates_epoch_19.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            i, key, value = int(row["table2_query"]), row["UniprotID"], float(row["pred"])
            if key in scored[i] or not 0 <= value <= 1:
                raise ValueError(f"Unexpected EnzymeCAGE prediction for {i}, {key}")
            scored[i][key] = value
    if any(scored[i].keys() != pool for i, (pool, _) in candidates.items()):
        raise ValueError("EnzymeCAGE predictions do not cover the verified scoring pairs")
    return [{"query": queries[i]["query"], "split": queries[i]["split"], **rank_metrics(scored[i], positive, len(pool))}
            for i, (pool, positive) in candidates.items()]


def structure_sources(proteins):
    sources = set()
    for receipt_path in (STAGE / "public_structures").rglob("structure_receipt.json"):
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        hashes = {row["sequence_sha256"] for row in proteins.values() if row["graph_shard"] == receipt["graph_shard"]}
        sources.update(row["source"] for row in receipt["structures"] if row["sequence_sha256"] in hashes)
    return sorted(sources)


def load_inputs(dataset):
    frozen = STAGE / "structure_overlap" / dataset
    source = frozen / "scoring_input.json.gz"
    with gzip.open(source, "rt", encoding="utf-8") as stream:
        scope = json.load(stream)
    assets = frozen / "reactions"
    if not (assets / "input_receipt.json").is_file():
        shared = "labelled_reactions" if dataset in ("D02", "D03") else "reactions"
        assets = STAGE / "structure_overlap" / shared
    if not (assets / "input_receipt.json").is_file():
        raise ValueError(f"Stage the published reactions for {dataset} first")
    staged = json.loads((assets / "input_receipt.json").read_text(encoding="utf-8"))
    if "input_sha256" in staged and staged["input_sha256"] != digest(source):
        raise ValueError(f"Generated reaction features no longer match the frozen {dataset} pool")
    reactions = {row["CANO_RXN_SMILES"] for row in scope["queries"]}
    with (assets / "rxn2fp.pkl").open("rb") as stream:
        fingerprints = pickle.load(stream)
    if staged["reaction_features_by_dataset"].get(dataset) != len(reactions) or not reactions <= fingerprints.keys():
        raise ValueError(f"Prepared reaction features do not cover {dataset}")
    for name in ("reacting_center.pkl", "molecule_conformation/mol2id.csv"):
        if not (assets / name).is_file():
            raise FileNotFoundError(assets / name)
    if ENCODER_WEIGHT.stat().st_size != PUBLISHER_BYTES:
        raise ValueError("Incomplete published ESM-C checkpoint")
    receipts = json.loads((ASSETS.parent / "verified_checkpoints.json").read_text(encoding="utf-8"))
    checkpoint, = (row for row in receipts if ASSETS.parent / row["file"] == MODEL_CHECKPOINT)
    if digest(MODEL_CHECKPOINT) != checkpoint["sha256"]:
        raise ValueError("EnzymeCAGE checkpoint checksum differs from the release")
    return source, scope, assets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    dataset = args.dataset
    if args.threads < 1:
        parser.error("--threads must be positive")
    source, scope, assets = load_inputs(dataset)
    if args.check:
        print(f"{dataset}: verified {len(scope['queries'])} EnzymeCAGE queries and {len(scope['proteins'])} proteins")
        return
    if torch.cuda.is_available() != (args.device == "cuda"):
        parser.error("Select --device cuda with a visible GPU or hide GPUs for --device cpu")
    torch.set_num_threads(args.threads)
    out = ROOT / "runs/gpu_formal/R5" / dataset
    out.mkdir(parents=True, exist_ok=True)
    source_hash = digest(source)
    summary_path = out / "summary.json"
    public_sources = structure_sources(scope["proteins"])
    if summary_path.is_file() and (out / "per_query.json").is_file():
        result = json.loads(summary_path.read_text(encoding="utf-8"))
        if result.get("input_sha256") == source_hash and result.get("weights_sha256") == PUBLISHER_SHA256:
            if public_sources:
                result.update(protocol="exact-sequence public structures with P2Rank pockets and directed reactions",
                              structure_sources=public_sources)
                write(summary_path, result)
            print(f"{dataset}: reusing verified EnzymeCAGE scores on {result['device']}", flush=True)
            return
    seed_everything(42)
    candidates = candidate_rows(scope, out)
    features(scope["proteins"], out, args.device)
    original = ASSETS / "code/config/infer/Enzyme-405.yaml"
    config = yaml.safe_load(original.read_text(encoding="utf-8"))
    batch_size = 32 if args.device == "cuda" else 8
    config.update({"data_path": str(out / "candidates.csv"), "result_dir": str(out),
                   "ckpt_dir": str(MODEL_CHECKPOINT.parent), "protein_gvp_feat": str(out / "pocket_graphs.pt"),
                   "esm_node_feature": str(out / "pocket_esmc.pt"), "esm_mean_feature": str(out / "sequence_esmc.pkl"),
                   "rxn_fp": str(assets / "rxn2fp.pkl"), "reaction_center": str(assets / "reacting_center.pkl"),
                   "mol_conformation": str(assets / "molecule_conformation"), "batch_size": batch_size})
    config_path = out / "config.yaml"
    config_path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    inference(Config(str(config_path)))
    rows = evaluate(out, candidates, scope["queries"])
    metrics = ("reciprocal_rank", *(f"recall_at_{k}" for k in BUDGETS))
    report = {"dataset": dataset, "method": "R5 EnzymeCAGE", "device": args.device, "queries": len(candidates),
              "protocol": "exact-sequence and directed-reaction match to official structure assets",
              "scored_pairs": sum(len(pool) for pool, _ in candidates.values()),
              "batch_size": batch_size,
              "weights_sha256": PUBLISHER_SHA256, "input_sha256": source_hash,
              **{name: mean(row[name] for row in rows) for name in metrics}}
    assets_receipt = json.loads((assets / "input_receipt.json").read_text(encoding="utf-8"))
    report["reaction_features_source"] = assets_receipt.get("source", "published EnzymeCAGE reaction assets")
    if public_sources:
        report.update(protocol="exact-sequence public structures with P2Rank pockets and directed reactions",
                      structure_sources=public_sources)
    write(out / "per_query.json", rows)
    write(out / "summary.json", report)
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
