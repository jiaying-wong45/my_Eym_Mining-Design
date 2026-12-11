"""Resumable whole-library retrieval using the author's EzHit predictor."""

from datetime import datetime, timezone
from enzyme_miner.compatibility.batching import batched
import json
from pathlib import Path
from time import perf_counter

from .benchmarks import fingerprint
from .screening import official_scores
from .screening_assets import ASSETS, REVISIONS
from .sources import digest, write_json


def state_signature(proteins, queries, batch_size, device, max_tokens, python):
    return fingerprint(json.dumps({
        "schema": 1, "sequence_ids": sorted(proteins), "queries": queries, "batch_size": batch_size,
        "maximum_tokens": max_tokens, "precision": "float32", "device": device, "runtime": str(python.resolve()),
        "assets": {asset.name: asset.sha256 for asset in ASSETS},
        "adapter": digest(Path(__file__).with_name("ezhit_worker.py")),
    }, sort_keys=True))


def memory_error(log):
    diagnostic = log.read_text(encoding="utf-8", errors="replace").lower() if log.exists() else ""
    return any(msg in diagnostic for msg in ("not enough memory", "out of memory", "can't allocate memory"))


def model_retrieval(library, queries, work, model_dir, python, *, minimum, batch_size=32, device="cpu",
                    max_tokens=2200, scorer=official_scores):
    """Score every eligible protein, checkpoint batches, and preserve all raw records."""
    if not queries or not 0 <= minimum <= 1 or min(batch_size, max_tokens) < 1:
        raise ValueError("Invalid EzHit search configuration")
    proteins = library["proteins"]
    signature = state_signature(proteins, queries, batch_size, device, max_tokens, python)
    batches = work / "checkpoints" / signature
    batches.mkdir(parents=True, exist_ok=True)
    for query in queries:
        (work / query["id"]).mkdir(parents=True, exist_ok=True)
    scores = {query["id"]: {} for query in queries}
    grouped = list(batched(sorted(proteins), batch_size))
    provenance, errors = [], []
    started = perf_counter()
    utc = datetime.now(timezone.utc).isoformat()

    def report():
        for query_id, values in scores.items():
            missing = sorted(proteins.keys() - values.keys())
            hits = [{**proteins[key], "evidence": {"probability": score[0], "ensemble_std": score[1],
                                                  "author_encoder_truncated": proteins[key]["length"] > 1022}}
                    for key, score in values.items() if score[0] >= minimum]
            report_dir = work / query_id
            summary = {"channel": "ezhit", "query": next(query for query in queries if query["id"] == query_id),
                       "complete": library["complete"] and not missing and not errors,
                       "status": "incomplete" if missing or errors or not library["complete"] else "complete",
                       "library_complete": library["complete"], "library_accessions": library["accessions"],
                       "library_sequences": len(proteins), "evaluated": len(values), "candidate_count": len(hits),
                       "unevaluated": len(missing), "minimum_probability": minimum, "signature": signature,
                       "batches_expected": len(grouped), "batches_processed": len(provenance),
                       "cache_batches": sum(item["cached"] for item in provenance),
                       "started_at_utc": utc, "elapsed_seconds": perf_counter() - started, "batch_provenance": provenance,
                       "revisions": REVISIONS, "errors": errors}
            write_json(report_dir / "candidates.json", hits)
            write_json(report_dir / "scores.json", values)
            summary["candidate_sha256"] = digest(report_dir / "candidates.json")
            summary["scores_sha256"] = digest(report_dir / "scores.json")
            write_json(report_dir / "status.json", summary)

    for number, identifiers in enumerate(grouped, 1):
        target = batches / f"{number:06}.scores.json"
        log = batches / f"{number:06}.log"
        expected = {(q["id"], key) for q in queries for key in identifiers}
        cached = target.is_file()
        retry_log = None
        try:
            if cached:
                try:
                    receipt = json.loads(target.read_text(encoding="utf-8"))
                    predicted = {(query, key): (point, spread) for query, key, point, spread in receipt["scores"]}
                    if (receipt["signature"] != signature or predicted.keys() != expected or
                            len(receipt["scores"]) != len(expected) or
                            not all(0 <= point <= 1 and 0 <= spread <= 1 for point, spread in predicted.values())):
                        raise ValueError("Checkpoint does not match the frozen search")
                except (OSError, ValueError, TypeError, KeyError):
                    cached = False
            if not cached:
                batch = {key: {**proteins[key], "accession": key} for key in identifiers}
                def infer(tokens, attempt_log):
                    return scorer({"queries": queries}, batch, model_dir, python, device,
                                  "float32", tokens, False, encoder_cache=work / "encoder_cache",
                                  offload_encoder=device == "cpu", run_log=attempt_log)

                retry = max_tokens > 1024 and memory_error(log)
                if not retry:
                    try:
                        predicted, metadata = infer(max_tokens, log)
                    except ValueError:
                        if max_tokens <= 1024 or not memory_error(log):
                            raise
                        retry = True
                if retry:
                    retry_log = batches / f"{number:06}.retry.log"
                    predicted, metadata = infer(1024, retry_log)
                    metadata["memory_retry"] = {"initial_token_budget": max_tokens, "retry_token_budget": 1024,
                                                "retry_log": str(retry_log.relative_to(work))}
                if predicted.keys() != expected:
                    raise ValueError("EzHit score coverage differs from the submitted batch")
                receipt = {"signature": signature, "metadata": metadata,
                           "scores": [[*pair, *score] for pair, score in predicted.items()]}
                write_json(target, receipt)
        except (OSError, ValueError) as error:
            errors.append({"batch": number, "reason": str(error), "log": str(log.relative_to(work)),
                           "retry_log": str(retry_log.relative_to(work)) if retry_log else None,
                           "sequence_ids": list(identifiers)})
            report()
            break
        for (query_id, key), score in predicted.items():
            scores[query_id][key] = score
        provenance.append({"batch": number, "sequences": len(identifiers), "cached": cached,
                           "checkpoint_sha256": digest(target), "inference": receipt["metadata"],
                           "log": str(log.relative_to(work))})
        report()
    if not grouped:
        report()
    return scores
