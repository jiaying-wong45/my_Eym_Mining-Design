"""Independent sequence properties for the opt-in integration run only."""
from dataclasses import asdict
import json
import os
from pathlib import Path
import subprocess
import sys

from .checkpoints import input_signature
from .enzymind_runtime import ExactScoreCache, ModelIdentity, _candidate_rows, _valid_score
from .sources import ROOT, digest, write_json

MODELS = ("TmProt", "NetSolP")
P1 = ROOT / "results/EnzyMind_P1"
WORKER = Path("tools/enzymind_p1_worker.py")


def config_profiles():
    path = Path(os.environ.get("ENZYME_MINER_P1_CONFIG", P1 / "resources_v1/runtime.json"))
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.is_file() else {}


def candidates_for(mining, candidate_ids):
    ids = list(dict.fromkeys(candidate_ids))
    selected = set(ids)
    pool = {}
    for row in mining["union"]:
        key = row["sequence_id"]
        if key in selected:
            pool.update(_candidate_rows([row]))
    if set(pool) != selected:
        raise ValueError("Missing full-length decision candidate")
    return [pool[key] for key in ids]


def identity_for(name, profile):
    endpoint, unit = ("tm", "degC") if name == "TmProt" else ("soluble_expression_E_coli", "probability")
    if not profile.get("assets") or int(profile["threads"]) < 1 or int(profile["batch_size"]) < 1:
        raise ValueError("P1 profile must specify model assets and positive batch parameters")
    return ModelIdentity(name, profile["version"], input_signature(profile["assets"]), endpoint, unit)


def _dispatch(name, rows, profile, work, scope, compare):
    request = dict(model=name, rows=rows, scope=scope, assets=profile["assets"], compare=compare,
                   batch_size=profile["batch_size"], threads=profile["threads"])
    folder = work / name / input_signature(request)[:16]
    target = folder / "output"
    receipt = target / "predictions.json"
    existing = receipt.is_file()
    relative = lambda path: path.resolve().relative_to(ROOT).as_posix()
    path = folder / "request.json"
    manifest = folder / "cci_job.json"
    page = work / name / "monitor.html"
    if path.is_file() and json.loads(path.read_text(encoding="utf8")) != request:
        raise ValueError("Requested batch differs from saved inputs")
    if not path.exists():
        write_json(path, request)
    def command(side):
        return [profile.get(side + "_python") or "python", WORKER.as_posix(), "--request", relative(path),
                "--root", profile.get(side + "_root") or "unconfigured", "--out", relative(target),
                "--device", "cuda" if side == "remote" else "cpu"]
    spec = {"inputs": [relative(path), WORKER.as_posix()], "local": command("local"), "remote": command("remote"),
            "output": relative(target), "resume_remote": True,
            "publish": {"directory": relative(target), "files": ["predictions.json"]}}
    if manifest.exists() and json.loads(manifest.read_text(encoding="utf8")) != spec:
        raise ValueError("Dispatch configuration changed for a saved request")
    if not manifest.exists():
        write_json(manifest, spec)
    if not (folder / "published.json").exists():
        print(f"{name} · {len(rows)} · {page.as_uri()}", flush=True)
        cmd = [sys.executable, "tools/cci_job.py", relative(manifest), "--monitor-page", str(page), "--wait-for-dispatch"]
        if os.environ.get("ENZYME_MINER_P1_CPU_AFTER_NOTICE") == "1" and profile.get("local_root"):
            cmd.append("--local-after-notice")
        exit_code = subprocess.call(cmd, cwd=ROOT)
        if exit_code and not receipt.exists():
            raise RuntimeError(f"{name} dispatch incomplete. Resume {relative(manifest)}")
        if exit_code == 0:
            write_json(folder / "published.json", {"verified": True})
        else:
            print("Publication pending", relative(manifest), flush=True)
    response = json.loads(receipt.read_text(encoding="utf8"))
    status = json.loads((target / "status.json").read_text(encoding="utf8"))
    if (status["files_sha256"]["predictions.json"] != digest(receipt) or response["model"] != name or
            scope != response["scope"] or (compare and response["compared"] != 2) or
            set(response["results"]) != {r["sequence_id"] for r in rows}):
        raise ValueError("Invalid P1 receipt")
    return {**response, "reused_receipt": existing}


def _predict(name, rows, profile, work, compare):
    identity = identity_for(name, profile)
    scope = input_signature({"model": asdict(identity), "worker": digest(ROOT / WORKER),
                             "preprocessing": "published-fasta-v1", "batch_size": profile["batch_size"],
                             "threads": profile["threads"]})
    cache = ExactScoreCache(work / "scores.sqlite3")
    ids = [r["sequence_id"] for r in rows]
    saved = cache.load(scope, ids, identity.unit)
    todo = [row for row in rows if row["sequence_id"] not in saved]
    fresh = {}
    reused = False
    if todo:
        response = _dispatch(name, todo, profile, work, scope, compare)
        fresh = response["results"]
        reused = response.get("reused_receipt", False)
    records, successes = {}, []
    for row in rows:
        key, length = row["sequence_id"], len(row["sequence"])
        raw = saved[key] if key in saved else fresh[key]
        ok = raw["status"] == "ok"
        if ok and (not _valid_score(raw["score"], identity.unit) or
                   (key in fresh and raw["input_length"] != min(length, 1022))):
            raise ValueError(f"Invalid author value or length for {key}")
        if ok and key in fresh:
            successes.append(dict(sequence_id=key, score=raw["score"], source="live"))
        records[key] = {**asdict(identity), "status": raw["status"], "score": raw.get("score"),
                        "source": "exact_cache" if key in saved or reused else "native",
                        "length": length, "input_length": min(length, 1022) if ok else raw.get("input_length"),
                        "host": "E. coli" if name == "NetSolP" else None,
                        "input_start": 1 if ok else None, "scope": scope}
    if successes:
        cache.save(scope, successes)
    return records


def predict_p1(mining, candidate_ids, config, workspace, *, compare=False, longseq_methods=None):
    """Read only full sequences. Never attach predictions to performance or decision state."""
    if longseq_methods is not None:
        from .enzymind_longseq import predict_longseq
        return predict_longseq(mining, candidate_ids, config, workspace, methods=longseq_methods)
    rows = candidates_for(mining, candidate_ids)
    results = {}
    for name in MODELS:
        if name not in config:
            continue
        try:
            results[name] = _predict(name, rows, config[name], Path(workspace), compare)
        except (OSError, RuntimeError, ValueError, KeyError, subprocess.SubprocessError) as exc:
            print(name, repr(exc), flush=True)
            results[name] = {r["sequence_id"]: {"name": name, "status": "execution_error", "error": str(exc)}
                             for r in rows}
    return results
