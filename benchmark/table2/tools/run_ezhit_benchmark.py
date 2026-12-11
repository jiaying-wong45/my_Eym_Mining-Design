"""Prepare EzHit reaction features on CPU or score the frozen Table 2 inputs."""

import argparse
from bisect import bisect_left, bisect_right
import gzip
import json
from pathlib import Path
from statistics import mean, median

import numpy as np
import torch

from enzyme_miner.ezhit_full_encoder import FullEncoder, fp32_weights
from enzyme_miner.ezhit_full_worker import author_module, exclusive
from enzyme_miner.screening_assets import CHECKPOINTS, ENCODER, SOURCE, verify_assets
from enzyme_miner.sources import digest


ROOT = Path(__file__).resolve().parents[1]
PREP = ROOT / "runs/gpu_preparation/R4"
OUTPUT = ROOT / "runs/gpu_formal/R4"
SUBSET_INPUT = PREP / "fusion_subsets"
SUBSET_OUTPUT = ROOT / "runs/cpu_supplemental/R4_fusion_subsets"
MODELS = ROOT / "models/EzHit"
READY = MODELS / "benchmark_runtime"
DATASETS = ("D01", "D02", "D03", "D04", "A00", "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09", "A10", "A11", "A12", "A13", "A14", "A15",
            "B01", "B02", "B03", "B04")
BUDGETS = (10, 50, 100, 500)
PROTEIN_DTYPES = {"float32": torch.float32, "bfloat16": torch.bfloat16}


def read(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return json.load(handle)
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, value):
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, separators=(",", ":")) + "\n", encoding="utf-8")
    temporary.replace(path)


def stage_model():
    READY.mkdir(parents=True, exist_ok=True)
    files = {**{name: MODELS / "code" / name for name in SOURCE},
             "checkpoints": MODELS / "checkpoints", "prott5": MODELS / "ProtT5"}
    for name, source in files.items():
        target = READY / name
        if not target.exists() and not target.is_symlink():
            target.symlink_to(source)
    verify_assets(READY)


def make_features(author, reactions):
    try:
        drfp = author.make_drfp_features(reactions, standardize_smiles=True, uncharge=True,
                                         filter_charged_single_atom=True).numpy()
        morgan = author.make_reactant_morgan_features(reactions).numpy()
    except (ValueError, RuntimeError) as error:
        if len(reactions) == 1:
            yield reactions[0], None, str(error).splitlines()[0]
            return
        middle = len(reactions) // 2
        yield from make_features(author, reactions[:middle])
        yield from make_features(author, reactions[middle:])
        return
    for rxn, first, second in zip(reactions, drfp, morgan, strict=True):
        if np.isfinite(first).all() and np.isfinite(second).all() and np.any(first) and np.any(second):
            yield rxn, (first, second), None
        else:
            yield rxn, None, "empty or nonfinite author fingerprint"


def prepare_features(author, dataset):
    path = PREP / dataset
    source = path / "queries.json.gz"
    reactions = sorted({row["reaction"] for row in read(source)})
    drfp = np.empty((len(reactions), 2048), dtype=np.float32)
    morgan = np.empty_like(drfp)
    indexes, skipped = {}, {}
    for start in range(0, len(reactions), 256):
        for rxn, features, failure in make_features(author, reactions[start:start + 256]):
            if failure:
                skipped[rxn] = failure
            else:
                position = len(indexes)
                indexes[rxn] = position
                drfp[position], morgan[position] = features
    if not indexes:
        raise ValueError(f"No valid EzHit reaction features for {dataset}")
    scratch = path / "reaction_features.tmp.npz"
    np.savez_compressed(scratch, drfp=drfp[:len(indexes)], morgan=morgan[:len(indexes)])
    output = path / "reaction_features.npz"
    scratch.replace(output)
    write(path / "feature_receipt.json", {"query_sha256": digest(source), "feature_sha256": digest(output),
                                         "row": indexes, "skipped": skipped, "valid_reactions": len(indexes)})
    print(f"{dataset} CPU features: {len(indexes)} reactions, {len(skipped)} excluded", flush=True)


def check_inputs(dataset, prepared=PREP):
    path = prepared / dataset
    receipt = read(path / "feature_receipt.json")
    if (digest(path / "queries.json.gz") != receipt["query_sha256"]
            or digest(path / "reaction_features.npz") != receipt["feature_sha256"]):
        raise ValueError(f"{dataset} prepared reaction inputs changed")
    return path, receipt


def prepare_fusion_subset(dataset):
    source, features = check_inputs(dataset)
    fusion = PREP.parent / "R7" / dataset
    receipt = read(fusion / "shared_scope_receipt.json")
    frozen = fusion / "shared_scope.json.gz"
    if (digest(frozen) != receipt["sha256"] or
            any(digest(source / name) != checksum for name, checksum in receipt["input_sha256"].items())):
        raise ValueError(f"{dataset} frozen fusion scope differs from the original model inputs")
    proteins, queries, pools = (read(source / name) for name in ("proteins.json.gz", "queries.json.gz", "pools.json.gz"))
    index, selected_queries, selected_pools = {}, [], []
    for row in read(frozen):
        i = row["query_index"]
        query = queries[i]
        allowed = set(row["candidate_ids"])
        original_pool = [k for k in pools[query["pool"]] if proteins[k][0] in allowed]
        known = {k for k in query["positive"] if proteins[k][0] in allowed}
        if ({proteins[k][0] for k in original_pool} != allowed or
                {proteins[k][0] for k in known} != set(row["positive_ids"]) or query["reaction"] != row["reaction"]):
            raise ValueError(f"{dataset} candidate or query identity differs in shared scope: {i}")
        pool = [index.setdefault(k, len(index)) for k in original_pool]
        selected_queries.append({**query, "query_index": i, "pool": len(selected_pools),
                                 "positive": sorted(index[k] for k in known)})
        selected_pools.append(pool)
    if len(selected_queries) != receipt["queries"] or sum(map(len, selected_pools)) != receipt["scored_pairs"]:
        raise ValueError(f"{dataset} shared scope count changed")
    subset = SUBSET_INPUT / dataset
    subset.mkdir(parents=True, exist_ok=True)
    scope = {"shared_scope_sha256": receipt["sha256"], "original_inputs_sha256": receipt["input_sha256"]}
    contract_path = subset / "scope_contract.json"
    if contract_path.is_file():
        if read(contract_path) != scope:
            raise ValueError(f"{dataset} existing EzHit subset has a different shared scope")
        check_inputs(dataset, SUBSET_INPUT)
        return
    for name, value in (("proteins", [proteins[k] for k in index]), ("queries", selected_queries), ("pools", selected_pools)):
        target = subset / f"{name}.json.gz"
        temporary = target.with_suffix(".tmp")
        with gzip.open(temporary, "wt", encoding="utf-8") as stream:
            json.dump(value, stream, separators=(",", ":"))
        temporary.replace(target)
    fingerprints = subset / "reaction_features.npz"
    if not fingerprints.is_file():
        fingerprints.symlink_to(source / fingerprints.name)
    write(subset / "feature_receipt.json", {**features, "query_sha256": digest(subset / "queries.json.gz")})
    check_inputs(dataset, SUBSET_INPUT)
    write(contract_path, scope)
    print(f"{dataset} fusion subset: {len(index)} sequences, {len(selected_queries)} queries, {receipt['scored_pairs']} pairs", flush=True)


def array(path, shape, dtype):
    result = np.lib.format.open_memmap(path, mode="r+" if path.is_file() else "w+", dtype=dtype, shape=shape)
    if result.shape != shape or result.dtype != np.dtype(dtype):
        raise ValueError(f"Incompatible checkpoint array: {path}")
    return result


def reusable_fusion_vectors(dataset, proteins, contract, output):
    subset, result = SUBSET_INPUT / dataset, SUBSET_OUTPUT / dataset
    if dataset != "D03" or contract["device"] != "cpu" or not (result / "summary.json").is_file():
        return {}
    scope = read(subset / "scope_contract.json")
    previous = read(result / "input_contract.json")
    if any(contract.get(name) != value for name, value in scope["original_inputs_sha256"].items()):
        raise ValueError("Cached fusion sequences refer to different full EzHit inputs")
    encoder_keys = ("device", "checkpoints", "encoder", "max_protein_length", "protein_dtype")
    if any(previous.get(key) != contract.get(key) for key in encoder_keys):
        return {}
    path = subset / "proteins.json.gz"
    if digest(path) != previous[path.name]:
        raise ValueError("Cached sequence identities changed")
    selected = read(path)
    vectors = np.load(result / "embeddings.npy", mmap_mode="r", allow_pickle=False)
    if (read(result / "encoder_progress.json")["completed"] != len(selected) or
            vectors.shape != (len(selected), 1024) or vectors.dtype != np.float32 or not np.isfinite(vectors).all()):
        raise ValueError("Incomplete CPU sequence embedding cache")
    matched = {tuple(row): i for i, row in enumerate(selected)}
    reused = {i: vectors[matched[tuple(row)]] for i, row in enumerate(proteins) if tuple(row) in matched}
    write(output / "embedding_reuse.json", {"source": str(result.relative_to(ROOT)), "cached_embeddings": len(reused),
          "source_proteins_sha256": previous[path.name], "source_embeddings_sha256": digest(result / "embeddings.npy")})
    print(f"{dataset}: reusing {len(reused)} verified CPU sequence embeddings", flush=True)
    return reused


def embed(encoder, proteins, path, token_budget, reused):
    vector_path = path / "embeddings.npy"
    cursor_file = path / "encoder_progress.json"
    limit = encoder.max_protein_length
    lengths = [min(len(seq), limit) if limit is not None else len(seq) for _, seq in proteins]
    order = sorted(range(len(proteins)), key=lambda i: (lengths[i], i), reverse=True)
    cursor = read(cursor_file)["completed"] if cursor_file.exists() else 0
    if cursor and not vector_path.is_file():
        raise ValueError("Missing embedding data for the saved encoder progress")
    if not 0 <= cursor <= len(order):
        raise ValueError("Invalid saved encoder progress")
    vectors = array(vector_path, (len(proteins), 1024), np.float32)
    while cursor < len(order):
        width = lengths[order[cursor]] + 1
        size = min(max(1, token_budget // width), len(order) - cursor)
        while True:
            indices = order[cursor:cursor + size]
            to_encode = [index for index in indices if index not in reused]
            try:
                if to_encode:
                    block = encoder.encode([proteins[index][1] for index in to_encode]).numpy()
                break
            except torch.cuda.OutOfMemoryError:
                if size == 1:
                    raise
            torch.cuda.empty_cache()
            size //= 2
        if to_encode:
            vectors[to_encode] = block
        for index in indices:
            if index in reused:
                vectors[index] = reused[index]
        cursor += size
        if cursor == len(order) or cursor // 256 != (cursor - size) // 256:
            vectors.flush()
            write(cursor_file, {"completed": cursor})
            print(f"EzHit encoded {cursor}/{len(order)}", flush=True)
    return vectors


def recall(scores, pool, known):
    membership = {index: position for position, index in enumerate(pool) if index in known}
    ascending = np.sort(scores)
    ranks = [len(scores) - bisect_left(ascending, scores[position]) for position in membership.values()]
    return {"candidate_pool": len(pool), "known_positive": len(known), "retrieved": len(pool),
            "reciprocal_rank": 1 / min(ranks), **{f"recall_at_{k}": sum(rank <= k for rank in ranks) / len(known)
                                                for k in BUDGETS}}


def score_pairs(author, models, vectors, first, second, pools, queries, feature_index, offsets,
                device, batch, scores, cursor_file, cursor, *, coalesce):
    while cursor < len(queries):
        end = cursor + 1
        if coalesce:
            end = max(end, bisect_right(offsets, int(offsets[cursor]) + batch * 16, lo=end) - 1)
        rows = queries[cursor:end]
        protein_ids = np.concatenate([np.asarray(pools[row["pool"]], dtype=np.int64) for row in rows])
        reactions = [feature_index[row["reaction"]] for row in rows]
        if len(rows) > 1:
            reaction_ids = np.repeat(reactions, np.diff(offsets[cursor:end + 1]))
        for start in range(0, len(protein_ids), batch):
            block = slice(start, start + batch)
            embedding = torch.from_numpy(vectors[protein_ids[block]])
            if len(rows) == 1:
                count = len(embedding)
                drfp = first[reactions[0]].expand(count, -1)
                morgan = second[reactions[0]].expand(count, -1)
            else:
                drfp = first[reaction_ids[block]]
                morgan = second[reaction_ids[block]]
            result = author.predict_ensemble(models, embedding, drfp, morgan, device=device, batch_size=batch)
            values = result.iloc[:, 0].to_numpy(dtype=np.float32)
            if not np.isfinite(values).all():
                raise ValueError(f"Nonfinite EzHit scores between queries {cursor} and {end}")
            offset = int(offsets[cursor]) + start
            scores[offset:offset + len(values)] = values
        if coalesce or end % 64 == 0 or end == len(queries):
            scores.flush()
            write(cursor_file, {"completed": end})
            print(f"EzHit scored {end}/{len(queries)} queries", flush=True)
        cursor = end


def score_dataset(dataset, author, models, encoder, device, token_budget, batch, *, prepared=PREP, results=OUTPUT):
    source, receipt = check_inputs(dataset, prepared)
    output = results / dataset
    output.mkdir(parents=True, exist_ok=True)
    paths = ["proteins.json.gz", "queries.json.gz", "pools.json.gz", "reaction_features.npz", "feature_receipt.json"]
    contract = {name: digest(source / name) for name in paths}
    contract.update(device=str(device), checkpoints=CHECKPOINTS, encoder=ENCODER["pytorch_model.bin"])
    if encoder.max_protein_length is not None:
        contract["max_protein_length"] = encoder.max_protein_length
    if encoder.dtype == torch.bfloat16:
        contract["protein_dtype"] = "bfloat16"
    config = output / "input_contract.json"
    if config.exists():
        prior = read(config)
        if (output / "summary.json").is_file() and (output / "pair_scores.npy").is_file():
            if {key: value for key, value in prior.items() if key != "device"} == {
                key: value for key, value in contract.items() if key != "device"
            }:
                print(f"{dataset} complete on {prior['device']}; reusing verified scores", flush=True)
                return
        if prior != contract:
            raise ValueError(f"Existing {dataset} scores were produced for a different input or device")
    write(config, contract)
    proteins, queries, pools = (read(source / name) for name in paths[:3])
    reused = reusable_fusion_vectors(dataset, proteins, contract, output) if prepared == PREP else {}
    vectors = embed(encoder, proteins, output, token_budget, reused)
    with np.load(source / "reaction_features.npz", allow_pickle=False) as features:
        first, second = (torch.from_numpy(features[key]) for key in ("drfp", "morgan"))
    evaluated = [row for row in queries if row["reaction"] in receipt["row"]]
    offsets = np.cumsum([0, *(len(pools[row["pool"]]) for row in evaluated)], dtype=np.int64)
    score_path = output / "pair_scores.npy"
    cursor_file = output / "score_progress.json"
    cursor = read(cursor_file)["completed"] if cursor_file.exists() else 0
    if not 0 <= cursor <= len(evaluated) or (cursor and not score_path.is_file()):
        raise ValueError("Invalid saved score progress")
    scores = array(score_path, (int(offsets[-1]),), np.float32)
    score_pairs(author, models, vectors, first, second, pools, evaluated, receipt["row"], offsets,
                device, batch, scores, cursor_file, cursor, coalesce=dataset == "D04")
    per_query = []
    for i, row in enumerate(evaluated):
        values = scores[offsets[i]:offsets[i + 1]]
        pool = pools[row["pool"]]
        if dataset == "B01":
            best = sorted(range(len(pool)), key=lambda j: (-float(values[j]), proteins[pool[j]][0]))[:10]
            result = {"substrate": row["query"], "measured": len(pool), "retrieved_measured": len(pool),
                      "top10_measured": len(best),
                      "median_top10_mean_maxv": median(row["activity"][str(pool[j])] for j in best)}
        else:
            result = {"query": row["query"], "split": row["split"], **recall(values, pool, set(row["positive"]))}
        per_query.append(result)
    report = {"dataset": dataset, "method": "R4 EzHit", "device": str(device), "queries": len(per_query),
              "excluded_unscorable_queries": len(queries) - len(evaluated), "pairs_scored": int(offsets[-1])}
    if encoder.max_protein_length is not None:
        report["max_protein_length"] = encoder.max_protein_length
        report["truncated_proteins"] = sum(len(seq) > encoder.max_protein_length for _, seq in proteins)
    report["protein_dtype"] = str(encoder.dtype).removeprefix("torch.")
    if dataset == "B01":
        report.update(metrics=per_query, recall_at_100=None, recall_at_500=None)
    else:
        report.update({key: mean(row[key] for row in per_query)
                       for key in [*(f"recall_at_{k}" for k in BUDGETS), "reciprocal_rank"]})
    write(output / "per_query.json", per_query)
    write(output / "summary.json", report)
    print(json.dumps(report), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "check", "score", "weights"))
    parser.add_argument("datasets", nargs="*")
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    parser.add_argument("--batch-size", type=int, default=1024)
    parser.add_argument("--max-tokens", type=int, default=2048)
    parser.add_argument("--max-protein-length", type=int, help="Limit ProtT5 input residues per protein")
    parser.add_argument("--protein-dtype", choices=PROTEIN_DTYPES, help="Override the ProtT5 inference precision")
    parser.add_argument("--cpu-threads", type=int, default=4)
    parser.add_argument("--fusion-subset", action="store_true", help="Score only the frozen D03 fusion candidates")
    args = parser.parse_args()
    datasets = args.datasets or DATASETS
    if set(datasets) - set(DATASETS) or min(args.batch_size, args.max_tokens, args.cpu_threads) < 1:
        parser.error("Use listed datasets and positive batch sizes and CPU thread counts")
    if args.max_protein_length is not None and args.max_protein_length < 1:
        parser.error("--max-protein-length must be positive")
    if args.fusion_subset and (args.action != "score" or tuple(datasets) != ("D03",)):
        parser.error("The fusion subset supports only D03 scoring")
    torch.set_num_threads(args.cpu_threads)
    stage_model()
    if args.action == "weights":
        _, receipt = fp32_weights(READY / "prott5/pytorch_model.bin", PREP / "fp32_weights", ENCODER["pytorch_model.bin"])
        print(f"CPU FP32 cache verified: {receipt['bytes']} bytes", flush=True)
        return
    author = author_module(READY)
    if args.action == "prepare":
        for dataset in datasets:
            prepare_features(author, dataset)
        return
    for dataset in datasets:
        check_inputs(dataset)
    if args.action == "check":
        print(f"Verified EzHit model and features for {len(datasets)} datasets", flush=True)
        return
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        parser.error("No CUDA device visible")
    native_dtype = "bfloat16" if device.type == "cuda" and torch.cuda.is_bf16_supported() else "float32"
    torch.backends.cuda.matmul.allow_tf32 = False
    models = author.load_models([str(READY / name) for name in CHECKPOINTS], device=device)
    prepared, results = (SUBSET_INPUT, SUBSET_OUTPUT) if args.fusion_subset else (PREP, OUTPUT)
    encoder = None
    for dataset in datasets:
        destination = results / dataset
        destination.mkdir(parents=True, exist_ok=True)
        with exclusive(destination / "writer.lock"):
            contract = destination / "input_contract.json"
            dtype_name = args.protein_dtype or (read(contract).get("protein_dtype", "float32")
                                                 if contract.is_file() else native_dtype)
            if dtype_name == "bfloat16" and native_dtype != "bfloat16":
                parser.error("The selected ProtT5 precision requires CUDA BF16 support")
            dtype = PROTEIN_DTYPES[dtype_name]
            if encoder is None or encoder.dtype != dtype:
                del encoder
                encoder = FullEncoder(author, READY, PREP / "fp32_weights", ENCODER["pytorch_model.bin"], device,
                                      max_protein_length=args.max_protein_length, dtype=dtype)
            if args.fusion_subset:
                prepare_fusion_subset(dataset)
            score_dataset(dataset, author, models, encoder, device, args.max_tokens, args.batch_size,
                          prepared=prepared, results=results)


if __name__ == "__main__":
    main()
