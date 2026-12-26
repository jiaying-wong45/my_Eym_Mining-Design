"""Isolate the long-sequence runs before importing workbench and history modules."""

import os
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "results/EnzyMind_longseq_p0"
OUT = RUNS / "v1"


def prepare_run(out, run):
    out = Path(out).resolve()
    if not out.is_relative_to(RUNS.resolve()) or out == RUNS.resolve() or Path(run).name != run:
        raise ValueError("Invalid long sequence output")
    os.environ["ENZYME_MINER_EXCLUDE_AF3"] = "1"
    os.environ["ENZYME_MINER_LONGSEQ_RUN"] = run
    os.environ["ENZYME_MINER_LONGSEQ_OUTPUT"] = str(out)
    if run in {"R10", "R11", "G11", "M11"}:
        os.environ["ENZYME_MINER_LIBRARY_OVERLAY"] = str(out / "library" / "snapshot.json")
    else:
        os.environ.pop("ENZYME_MINER_LIBRARY_OVERLAY", None)
    run_dir = out / run
    work = run_dir / "workbench"
    for key, sub in (
        ("HISTORY_DB", "history.sqlite3"),
        ("WORKBENCH_TASKS", "tasks"),
        ("P0_WORKBENCH", "models"),
        ("EZHIT_WRITE_ROOT", "ezhit_retrieval"),
    ):
        os.environ["ENZYME_MINER_" + key] = str(work / sub)
    for key, sub, source in (
        ("RAW_CACHE", "raw", "raw"),
        ("STRUCTURE_CACHE", "structure", "structure_review_cache"),
    ):
        target = (run_dir if run == "R00" else out / "shared") / "cache" / sub
        os.environ["ENZYME_MINER_" + key] = str(target)
        if not (target / ".initialized").is_file():
            target.mkdir(parents=True, exist_ok=True)
            seed = out / "R00/cache" / sub
            shutil.copytree(
                seed if run != "R00" and (seed / ".initialized").exists() else ROOT / "data" / source,
                target,
                dirs_exist_ok=True,
                ignore=shutil.ignore_patterns(
                    "af3", "AF3", "tmp*", ".ranges", "*.tmp", "*.lock", ".initialized"
                ),
            )
            (target / ".initialized").touch()
    return run_dir


def baseline(out, run="R00"):
    root = prepare_run(out, run)
    from tools.enzymind_longseq_workbench import fresh
    from tools.enzymind_p0_workbench import REQUESTS
    from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
    from enzyme_miner.sources import write_json, digest
    from enzyme_miner.multichannel import agent_options

    _, meta = library_context(CURRENT_LIBRARY)
    options = vars(agent_options(root, True))
    entry = dict(
        database=meta,
        queries=REQUESTS,
        exclude_af3=True,
        limits={k: v for k, v in options.items() if isinstance(v, (int, float, bool))},
        historical={
            name: digest(ROOT / "results" / name / "SUMMARY.md")
            for name in ("EnzyMind_P0/p0_v4_1", "EnzyMind_P2/p2_v1")
        },
    )
    write_json(root / "config.json", entry)
    fresh(root)
    for case in REQUESTS:
        if not (root / "workbench" / case / "longseq_before.json").is_file():
            raise RuntimeError("Incomplete baseline " + case)


if __name__ == "__main__":
    import sys

    baseline(OUT, *sys.argv[1:])
