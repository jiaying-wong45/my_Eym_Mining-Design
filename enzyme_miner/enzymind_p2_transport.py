"""CCI transport shared by direct script checks and new P2 requests."""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

from .checkpoints import input_signature
from .sources import ROOT, digest, write_json

P2 = ROOT / "results/EnzyMind_P2"
WORKER = Path("tools/enzymind_p2_worker.py")
MODELS = ("DLKcat", "UniKP", "DEKP")
FULL_SOURCES = (Path("tools/enzymind_full_inputs.py"),Path("enzyme_miner/long_sequence.py"))
LONG_ROOT = ROOT / "results/EnzyMind_longseq_p0"


def input_revision():
    return input_signature(["p2-full-1",1000,2510,*[digest(ROOT/f) for f in (WORKER,*FULL_SOURCES)]])


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def config_profiles():
    path = Path(os.environ.get("ENZYME_MINER_P2_CONFIG", P2 / "resources_v1/runtime.json"))
    return read(path) if path.exists() else {}


def relative(path):
    return Path(path).resolve().relative_to(ROOT).as_posix()


def dispatch(workspace, model, profile, inputs, *, kind="batch"):
    if model not in MODELS or not inputs or not profile.get("assets"):
        raise ValueError("Missing verified P2 model configuration")
    payload = dict(
        model=model,
        kind=kind,
        assets=profile["assets"],
        version=profile["version"],
        worker=digest(ROOT / WORKER),
        input_revision=input_revision(),
        compare=bool(profile.get("compare_windows",False)),
        rows=inputs,
        units_verified=profile.get("units_verified", False),
    )
    scope = payload["scope"] = input_signature(payload)
    folder = Path(workspace).resolve() / "jobs" / model / scope[:16]
    if not folder.is_relative_to(P2.resolve()) and not folder.is_relative_to(LONG_ROOT.resolve()):
        raise ValueError("P2 requires an isolated project directory")
    request, manifest, target = folder / "request.json", folder / "cci_job.json", folder / "out"
    paths = list(dict.fromkeys(r["pdbpath"] for r in inputs if r.get("pdbpath")))

    def command(side):
        return [
            profile.get(side + "_python") or "python",
            WORKER.as_posix(),
            "--root",
            profile.get(side + "_root") or "unconfigured",
            "--request",
            relative(request),
            "--out",
            relative(target),
            "--device",
            "cuda" if side == "remote" else "cpu",
        ]

    job = dict(
        inputs=[relative(request), WORKER.as_posix(), *(p.as_posix() for p in FULL_SOURCES), *paths],
        remote=command("remote"),
        local=command("local"),
        resume_remote=True,
        output=relative(target),
        publish=dict(directory=relative(target), files=["check.json"]),
    )
    for path, obj in ((request, payload), (manifest, job)):
        if not path.exists():
            write_json(path, obj)
        if read(path) != obj:
            raise ValueError("P2 manifest collision")
    published = folder / "published.json"
    reused = (target / "status.json").is_file()
    if not published.exists() or not reused:
        page = Path(workspace).resolve() / (model + "_monitor.html")
        print(model, kind, len(inputs), page.as_uri(), flush=True)
        cmd = [
            sys.executable,
            "tools/cci_job.py",
            relative(manifest),
            "--monitor-page",
            str(page),
            "--wait-for-dispatch",
        ]
        if os.environ.get("ENZYME_MINER_P2_CPU_AFTER_NOTICE") == "1" and profile.get("local_root"):
            cmd.append("--local-after-notice")
        code = subprocess.call(cmd, cwd=ROOT)
        if code and not (target / "status.json").is_file():
            raise RuntimeError("CCI incomplete: " + relative(manifest))
        if not code:
            write_json(published, dict(verified=True))
    status = read(target / "status.json")
    if not status["complete"] or any(
        status["files_sha256"].get(f) != digest(target / f) for f in ("check.json", "kcat.csv", "native.json")
    ):
        raise ValueError("P2 receipt checksum mismatch")
    receipt = read(target / "check.json")
    if (
        receipt["scope"] != scope
        or receipt["model"] != model
        or receipt["kind"] != kind
        or receipt["output_sha256"] != digest(target / "kcat.csv")
    ):
        raise ValueError("Wrong P2 receipt")
    with (target / "kcat.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    proofs=read(target/"native.json").get("residue_proofs",{})
    for row in rows:
        row["residue_proof"]=proofs.get(row["prediction_key"])
    return rows, dict(calculation=scope, origin=relative(target), reused=reused, published=published.exists())
