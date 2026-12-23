"""Submit a frozen EzHit request through the project CCI launcher."""

import json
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


def prepare_cci_manifest(profile, bundle, library, queries, *, reuse_full=None, local_command=None):
    """Freeze the inputs and both device commands before the first launch."""
    manifest = bundle / "cci_job.json"
    if manifest.is_file() and reuse_full is None:
        return manifest
    if profile is None and not local_command:
        raise ValueError("没有配置 EzHit 所需的 CCI 模型环境。")
    required = ("python", "model", "weight_cache")
    options = read_json(profile) if profile else {key: f"/unconfigured-ezhit/{key}" for key in required}
    for key in required:
        if not isinstance(options.get(key), str) or not options[key].startswith("/"):
            raise ValueError(f"Invalid absolute CCI path for EzHit {key}")

    def relative(path):
        return path.resolve().relative_to(ROOT).as_posix()

    library_name, query_name = relative(library), relative(queries)
    result = bundle / "cci_result"
    destination = relative(result)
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
        spec = {"inputs": [*inputs, *sources], "output": destination, "remote": command, "resume_remote": True,
                "local": local_command or ["python", "-c", "raise SystemExit('No CPU worker in this manifest')"],
                "publish": {"directory": f"results/ezhit_agent_runs/{bundle.name}",
                            "files": ["status.json", "resume_validation.json", "scores.sqlite3", "batches.json",
                                      "run_config.json", "fusion.tsv", "checkpoints.tsv", "per_protein.tsv", *reuse_artifacts]}}
        if local_command:
            spec["resume_local"] = True
        if profile is None:
            spec["cci_profile_missing"] = True
        write_json(manifest, spec)
    elif reuse_full is not None and command != read_json(manifest)["remote"]:
        raise ValueError("CCI resume must use the original scoring and reuse inputs")
    return manifest


def run_cci(profile, bundle, library, queries, log, report=None, *, reuse_full=None, local_command=None):
    """Resume an existing route or allow a notified CPU fallback before remote submission."""
    manifest = prepare_cci_manifest(profile, bundle, library, queries, reuse_full=reuse_full, local_command=local_command)
    spec = read_json(manifest)
    result = ROOT / spec["output"]
    monitor = bundle / "monitor.html"
    receipt = bundle / "launch_status.json"
    environment = {**os.environ, "GIT_TERMINAL_PROMPT": "0", "GCM_INTERACTIVE": "Never", "PYTHONIOENCODING": "utf-8"}
    environment.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1")
    launch = [sys.executable, "-u", str(ROOT / "tools" / "cci_job.py"), str(manifest), "--monitor-page", str(monitor)]
    if local_command or spec.get("resume_local"):
        launch.extend(("--wait-for-dispatch", "--portable-ezhit"))

    def notify(state, **details):
        if report:
            report("ezhit", state, **details)
        elif message := details.get("message"):
            print(message, flush=True)
        elif url := details.get("url"):
            print(f"EzHit 实时进度 {url}", flush=True)

    def invoke(stream, options):
        state = {}
        with subprocess.Popen([*launch, *options], cwd=ROOT, env=environment, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace") as worker:
            for line in worker.stdout:
                stream.write(line)
                line = line.strip()
                if match := re.fullmatch(r"CCI monitor URL: (http://127\.0\.0\.1:\d+/)", line):
                    url = match[1]
                    write_json(bundle / "live_monitor.json", {"url": url})
                    notify("monitor", url=url)
                elif match := re.fullmatch(r"CCI task id: ([0-9a-f]{64})", line):
                    notify("task_identity", cci_task_id=match[1], cci_manifest=str(manifest.relative_to(ROOT)))
                elif line.startswith("CCI_UNREACHABLE:"):
                    state.update(status="unreachable", reason=line.partition(":")[2].strip())
                elif line.startswith("EZHIT_BACKEND:"):
                    notify("backend", backend=line.partition(":")[2].strip())
                elif line.startswith("EZHIT_BACKEND_UNAVAILABLE:"):
                    notify("backend_unavailable", message=line.partition(":")[2].strip())
                elif line.startswith("EZHIT_ROUTE:"):
                    notify("backend_route", route=read_event(line))
                elif line.startswith("EZHIT_PROGRESS:"):
                    progress = read_event(line)
                    if progress:
                        notify("compute_progress", **progress)
                elif line.startswith("EZHIT_CHECKPOINT:"):
                    if (count := line.partition(":")[2].strip()).isdigit():
                        notify("checkpoint_saved", completed=int(count))
                elif line.startswith("EZHIT_COMPUTE_PENDING:"):
                    reason = line.partition(":")[2].strip()
                    state.update(status="compute_pending", reason=reason)
                    notify("compute_pending", message=reason)
                elif line.startswith("EZHIT_STOPPED:"):
                    state.update(status="stopped", reason=line.partition(":")[2].strip())
                elif line.startswith("CCI_SSH_AUTHORIZATION_REQUIRED:"):
                    reason = "工作台无法使用 CCI 的 SSH 配置或认证。请从 Windows 用户会话打开 Start-Agent.cmd，再继续原任务。"
                    state.update(status="compute_pending", reason=reason)
                    notify("compute_pending", message=reason)
                elif line.startswith(("CCI_GPU_CHECK_FAILED:", "CCI job exited", "Local CPU task incomplete")):
                    state.update(status="failed", reason=line)
                elif line.startswith("Results saved locally. GitHub publication pending:"):
                    state.update(status="publication_pending", reason=line.partition(":")[2].strip())
                    notify("publication_pending", message="EzHit 分数已保存在本地，GitHub 同步待重试。")
                elif line.startswith("Verified GitHub result: "):
                    state.update(status="published", publication_url=line.split(": ", 1)[1])
                elif line.startswith("CCI dispatch queue:"):
                    notify("queued", message="EzHit 正在等待前一个 CCI 任务释放执行入口。")
                elif line.startswith(("CCI connection interrupted.", "CCI completed. Waiting to retry result download.")):
                    notify("reconnecting", message="CCI 连接中断，正在接续原任务并等待回传。")
                elif line.startswith("CCI unreachable. Using the notified local CPU fallback:"):
                    notify("cpu_running", message="再次连接 CCI 失败，已开始本机 CPU 推理。")
            returncode = worker.wait()
        state["returncode"] = returncode
        write_json(receipt, state)
        return returncode, state

    with log.open("a", encoding="utf-8", buffering=1) as stream:
        notify("task_identity", cci_manifest=str(manifest.relative_to(ROOT)))
        (bundle / "live_monitor.json").unlink(missing_ok=True)
        returncode, state = invoke(stream, [])
        if returncode and state.get("status") == "unreachable" and spec.get("resume_local"):
            notify("cpu_fallback", message=f"远端算力暂不可用（{state['reason']}）。重新核对后仍无可用 GPU 时，"
                   "本机将用 CPU 小批接续，内存不足时等待释放。")
            returncode, _ = invoke(stream, ["--local-after-notice"])
    return returncode, result, monitor


def read_event(line):
    try:
        fields = json.loads(line.partition(":")[2])
    except ValueError:
        return {}
    return fields if isinstance(fields, dict) else {}
