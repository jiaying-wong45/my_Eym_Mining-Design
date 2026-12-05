"""Launch full-library EzHit scoring with its independent model runtime."""

import argparse
from contextlib import closing
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess

from .sources import ROOT


def snapshot(source, destination, library_path):
    from .ezhit_full_store import ScoreStore
    from .ezhit_full_worker import export, read_library

    source, destination = source.resolve(), destination.resolve()
    if source == destination:
        raise ValueError("Use a separate directory for the read-only run snapshot")
    destination.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect((source / "scores.sqlite3").as_uri() + "?mode=ro", uri=True)) as active:
        with closing(sqlite3.connect(destination / "scores.sqlite3")) as copied:
            active.backup(copied)
    with closing(sqlite3.connect(destination / "scores.sqlite3")) as copied:
        contract = json.loads(copied.execute("SELECT json FROM config").fetchone()[0])
    library, checksum = read_library(library_path)
    if checksum != contract["library_sha256"]:
        raise ValueError("The requested library does not match the copied score database")
    for name in ("run_config.json", "legacy_audit.json"):
        if (source / name).exists():
            shutil.copy2(source / name, destination / name)
    store = ScoreStore(destination / "scores.sqlite3", contract,
                       {key: row["length"] for key, row in library["proteins"].items()})
    try:
        store.completed()
        export(destination, store, library["proteins"], contract["queries"], library["complete"])
    finally:
        store.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    data = ROOT / "data" / "phase3"
    tools = ROOT / "data" / "tools"
    executable = "Scripts/python.exe" if os.name == "nt" else "bin/python"
    parser.add_argument("--python", type=Path, default=tools / "compatibility_env" / executable)
    local_library = data / "cellulomonas_fimi_atcc484.json"
    parser.add_argument("--library", type=Path, default=local_library if local_library.is_file() else
                        ROOT / "experiments" / "ezhit_full_protein_library.json.gz")
    parser.add_argument("--query-file", type=Path, default=ROOT / "experiments" / "ezhit_full_hydrolysis_inputs.json")
    parser.add_argument("--model", type=Path, default=tools / "ezhit")
    parser.add_argument("--dependencies", type=Path, default=tools / "sequence_audit_sources" / "deps")
    legacy = data / "ezhit"
    parser.add_argument("--legacy", type=Path, default=legacy if (legacy / "checkpoints").is_dir() else None)
    parser.add_argument("--reuse-full", type=Path, help="Reuse sequence-matched scores from a verified full run.")
    parser.add_argument("--weight-cache", type=Path, help="Reuse verified on-disk FP32 model weights.")
    parser.add_argument("--legacy-python", type=Path, default=tools / "compatibility_env" / executable)
    parser.add_argument("--output", type=Path, default=data / "ezhit_full")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--max-tokens", type=int, default=2000)
    parser.add_argument("--recover-only", action="store_true")
    parser.add_argument("--snapshot-to", type=Path)
    args = parser.parse_args()
    if args.snapshot_to is not None:
        snapshot(args.output, args.snapshot_to, args.library)
        return 0
    options = ["-u", "-X", "faulthandler", "-m", "enzyme_miner.ezhit_full_worker"]
    for name in ("library", "query_file", "model", "dependencies", "legacy_python", "output"):
        options.extend(("--" + name.replace("_", "-"), str(getattr(args, name).resolve())))
    if args.reuse_full:
        options.extend(("--reuse-full", str(args.reuse_full.resolve())))
    elif args.legacy:
        options.extend(("--legacy", str(args.legacy.resolve())))
    options.extend(("--device", args.device, "--threads", str(args.threads), "--max-tokens", str(args.max_tokens)))
    if args.recover_only:
        options.append("--recover-only")
    if args.weight_cache:
        options.extend(("--weight-cache", str(args.weight_cache.resolve())))
    environment = {**os.environ, "HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1",
                   "OMP_NUM_THREADS": str(args.threads), "MKL_NUM_THREADS": str(args.threads)}
    try:
        return subprocess.run([str(args.python.resolve()), *options], cwd=ROOT, env=environment).returncode
    except OSError as error:
        parser.exit(1, f"EzHit model runtime could not be started: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
