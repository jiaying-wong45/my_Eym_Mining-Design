"""Recover individual EzHit outputs from verified historical encoder caches."""

from hashlib import sha256
from enzyme_miner.compatibility.batching import batched
import json
import re
import sys

import torch
import transformers

from .compatibility.inputs import read_json
from .ezhit_full_encoder import native_length
from .ezhit_full_store import value_hash
from .mining_ezhit import state_signature
from .screening_assets import ASSETS
from .sources import digest, write_json


def tensor_batch_key(inputs):
    key = sha256()
    for name in ("input_ids", "attention_mask"):
        tensor = inputs[name]
        key.update(str((tensor.shape, tensor.dtype)).encode("ascii"))
        key.update(tensor.contiguous().numpy().tobytes())
    return key.hexdigest()


def cached_features(author, tokenizer, old_cache, proteins, keys, tokens, *, partial=False):
    vectors = {}
    lengths = [min(proteins[key]["length"], 1022) + 1 for key in keys]
    for block in author.make_dynamic_batches(lengths, max_tokens=tokens):
        selected = [keys[index] for index in block]
        inputs = native_length(author, tokenizer, [proteins[key]["sequence"] for key in selected], limit=1022)
        cache = old_cache / (tensor_batch_key(inputs) + ".pt")
        if not cache.is_file():
            if partial:
                continue
            raise FileNotFoundError(f"Missing verified legacy embedding {cache.name}")
        try:
            hidden = torch.load(cache, map_location="cpu", weights_only=True)
            shape = (*inputs["input_ids"].shape, 1024)
            if not isinstance(hidden, torch.Tensor) or hidden.shape != shape or hidden.dtype != torch.float32 or not hidden.isfinite().all():
                raise ValueError(f"Malformed legacy embedding {cache.name}")
        except (OSError, RuntimeError, ValueError) as error:
            if partial:
                continue
            raise ValueError(f"Unreadable legacy embedding {cache.name}") from error
        pool = author.mean_pool_reps(hidden, inputs["attention_mask"])
        vectors.update(zip(selected, pool, strict=True))
        del hidden
    return vectors


def old_artifacts(legacy, proteins, queries, python, old_predictor):
    signature = state_signature(proteins, queries, 32, "cpu", 2200, python)
    folder = legacy / "checkpoints" / signature
    if not folder.is_dir():
        raise FileNotFoundError("No legacy EzHit checkpoints match this library, reaction input and original assets")
    parameters = {"encoder_dtype": "float32", "cpu_fp32_linear": False,
                  "assets": {asset.name: asset.sha256 for asset in ASSETS}, "offload_encoder": True,
                  "worker": digest(old_predictor)}
    original_config = sha256(json.dumps(parameters, sort_keys=True).encode("utf-8")).hexdigest()
    runtime = (original_config, torch.__version__, transformers.__version__, torch.backends.cpu.get_cpu_capability(),
               4, torch.get_num_interop_threads(), sys.platform)
    namespace = sha256(repr(runtime).encode("utf-8")).hexdigest()
    return signature, folder, legacy / "encoder_cache" / namespace


def recover(author, tokenizer, proteins, queries, python, legacy, store, run_head, work):
    """Read original predictions as-is and add missing heads without another ProtT5 forward."""
    signature, folder, cache = old_artifacts(legacy, proteins, queries, python,
                                             old_predictor=work["old_predictor"])
    completed, invalid = store.completed()
    query_ids = [item["id"] for item in queries]
    old_threads = torch.get_num_threads()
    results, missing, references, partial = [], [], [], []
    torch.set_num_threads(4)
    try:
        for counter, group in enumerate(batched(sorted(proteins), 32), 1):
            path = folder / f"{counter:06}.scores.json"
            if not path.is_file():
                ordered = sorted(group, key=lambda key: (proteins[key]["length"], key))
                required = {key for key in group if proteins[key]["length"] <= 1022} - completed
                if not required:
                    continue
                vectors = {}
                for log in (folder / f"{counter:06}.log", folder / f"{counter:06}.retry.log"):
                    if log.is_file():
                        token_plan = re.search(r"dynamic batches=.*?max_tokens=(\d+)",
                                               log.read_text(encoding="utf-8", errors="replace"))
                        if token_plan:
                            vectors.update(cached_features(author, tokenizer, cache, proteins, ordered,
                                                           int(token_plan[1]), partial=True))
                selected = [key for key in ordered if key in required and key in vectors]
                if selected:
                    scores = run_head(selected, torch.stack([vectors[key] for key in selected]))
                    store.save({key: {"encoded_length": proteins[key]["length"], "scores": fields,
                                      "source": "legacy_encoder_batch_without_fusion"} for key, fields in scores.items()})
                    completed.update(selected)
                    partial.extend(selected)
                continue
            document = read_json(path)
            if document["signature"] != signature:
                raise ValueError("Legacy score receipt signature differs from this run")
            checksum = digest(path)
            scores = {(query, key): (mean, std) for query, key, mean, std in document["scores"]}
            if len(document["scores"]) != len(scores) or scores.keys() != {
                    (query, key) for query in query_ids for key in group}:
                raise ValueError("Legacy receipt does not cover the expected reaction and protein pairs")
            if not all(0 <= mean <= 1 and 0 <= std <= 1 for mean, std in scores.values()):
                raise ValueError("Legacy receipt has invalid scores")
            store.save_legacy([(key, query, mean, std, checksum) for (query, key), (mean, std) in scores.items()])
            references.append(checksum)
            required = {key for key in group if proteins[key]["length"] <= 1022} - completed
            if not required:
                continue
            ordered = sorted(group, key=lambda key: (proteins[key]["length"], key))
            try:
                pooled = cached_features(author, tokenizer, cache, proteins, ordered, document["metadata"]["max_tokens"])
            except (FileNotFoundError, ValueError) as error:
                missing.append({"receipt": path.name, "reason": str(error), "proteins": sorted(required)})
                continue
            recovered = run_head(ordered, torch.stack([pooled[key] for key in ordered]))
            stored = {}
            for key, pairs in recovered.items():
                if key not in required:
                    continue
                largest_delta = 0
                for query, fields in pairs.items():
                    mean, std = scores[query, key]
                    delta = max(abs(fields["ensemble"] - mean), abs(fields["std"] - std))
                    largest_delta = max(largest_delta, delta)
                    if delta > 1e-6:
                        raise ValueError(f"Legacy head recovery differs from stored score for {query} {key}: {delta}")
                    fields["ensemble"], fields["std"] = mean, std
                stored[key] = {"encoded_length": proteins[key]["length"], "scores": pairs,
                               "source": "legacy_identical_inputs", "legacy_receipt": checksum,
                               "recovered_head_max_difference": largest_delta}
            store.save(stored)
            completed.update(stored)
            results.extend(stored)
    finally:
        torch.set_num_threads(old_threads)
    proof = []
    for key, record in store.score_rows():
        if record["source"] == "legacy_identical_inputs":
            old = store.db.execute("SELECT reaction, ensemble, std FROM legacy WHERE sequence=?", (key,)).fetchall()
            if len(old) != len(queries) or any((record["scores"][r]["ensemble"], record["scores"][r]["std"])
                                              != (mean, std) for r, mean, std in old):
                raise ValueError("Stored legacy ensemble score differs from the preserved value")
            proof.append([key, value_hash(record), record["recovered_head_max_difference"]])
    write_json(work["output"] / "legacy_audit.json", {
        "legacy_signature": signature, "source_batch_sha256": references, "restored_this_run": len(results),
        "verified_reloaded_scores": len(proof), "maximum_head_replay_difference": max((p[2] for p in proof), default=None),
        "original_ensemble_values_equal_after_reload": True if proof else None,
        "cache_rows": proof, "missing_or_invalid": missing, "invalid_full_results_removed": invalid,
        "legacy_total_proteins": store.db.execute("SELECT count(DISTINCT sequence) FROM legacy").fetchone()[0],
        "legacy_proteins_with_full_length_recovered": len(proof),
        "unfinished_legacy_encoder_rows_recovered_this_run": sorted(partial)})
    return len(proof)
