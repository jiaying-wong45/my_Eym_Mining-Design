"""Submit a frozen EzHit request through the project CCI launcher."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from .compatibility.inputs import read_json
from .sources import ROOT, write_json


PROFILE = ROOT / "data" / "tools" / "ezhit_cci.json"


def configured_profile():
    selected = Path(os.environ.get("ENZYME_MINER_EZHIT_CCI_PROFILE", PROFILE))
    return selected if selected.is_file() else None


def run_cci(profile, bundle, library, queries, log, report=None, *, reuse_full=None):
    """Use the same job manifest on retry and keep the returned score bundle intact."""
    options = read_json(profile)
    required = ("python", "model", "weight_cache")
    for key in required:
        if not isinstance(options.get(key), str) or not options[key].startswith("/"):
            raise ValueError(f"Invalid absolute CCI path for EzHit {key}")

    def relative(path):
        return path.resolve().relative_to(ROOT).as_posix()

    library_name, query_name = relative(library), relative(queries)
    result = bundle / "cci_result"
    destination = relative(result)
    monitor = bundle / "monitor.html"
    manifest = bundle / "cci_job.json"
    code = bundle / "worker_source"
    command = ["env", f"PYTHONPATH={relative(code)}", "HF_HUB_OFFLINE=1", "TRANSFORMERS_OFFLINE=1",
               options["python"], "-u", "-m", "enzyme_miner.ezhit_full_worker", "--device", "cuda:0",
               "--threads", "8", "--max-tokens", "3000", "--model", options["model"], "--weight-cache",
               options["weight_cache"], "--dependencies", "unused", "--library", library_name,
               "--query-file", query_name, "--output", destination, "--seal", "--agent-contract"]
    inputs = [library_name, query_name]
    reuse_artifacts = []
    if reuse_full is not None:
        reuse_names = ("status.json", "resume_validation.json", "scores.sqlite3")
        inputs.extend(relative(reuse_full / name) for name in reuse_names)
        command.extend(("--reuse-full", relative(reuse_full)))
        reuse_artifacts.append("cross_library_reuse.json")
    if not manifest.is_file():
        # Freeze runnable sources so a later edit cannot change the identity of a submitted job.
        sources = []
        package = ROOT / "enzyme_miner"
        for source in sorted([*package.rglob("*.py"), *package.rglob("*.json")]):
            frozen = code / relative(source)
            frozen.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, frozen)
            sources.append(relative(frozen))
        write_json(manifest, {"inputs": [*inputs, *sources], "output": destination, "remote": command,
                          "local": ["python", "-c", "raise SystemExit('Use the configured agent CPU backend')"],
                          "publish": {"directory": f"results/ezhit_agent_runs/{bundle.name}",
                                      "files": ["status.json", "resume_validation.json", "scores.sqlite3", "batches.json",
                                                "run_config.json", "fusion.tsv", "checkpoints.tsv", "per_protein.tsv", *reuse_artifacts]}})
    elif reuse_full is not None and command != read_json(manifest)["remote"]:
        raise ValueError("CCI resume must use the original scoring and reuse inputs")
    environment = {**os.environ, "GIT_TERMINAL_PROMPT": "0", "GCM_INTERACTIVE": "Never", "PYTHONIOENCODING": "utf-8"}
    launch = [sys.executable, "-u", str(ROOT / "tools" / "cci_job.py"), str(manifest), "--monitor-page", str(monitor)]
    with log.open("a", encoding="utf-8", buffering=1) as stream:
        with subprocess.Popen(launch, cwd=ROOT, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, encoding="utf-8", errors="replace") as worker:
            for line in worker.stdout:
                stream.write(line)
                if report and (match := re.fullmatch(r"CCI monitor URL: (http://127\.0\.0\.1:\d+/)", line.strip())):
                    report("ezhit", "monitor", url=match[1])
            returncode = worker.wait()
    return returncode, result, monitor
