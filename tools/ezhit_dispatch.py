"""Keep a single EzHit task while switching between authorized execution hosts."""

from contextlib import closing, contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shlex
import sqlite3
import subprocess
from time import monotonic
from uuid import uuid4

if __package__:
    from .ezhit_autodl_setup import initialize
    from .ezhit_gpu_config import dedicated_key, linux_path, read_profile
else:
    from ezhit_autodl_setup import initialize
    from ezhit_gpu_config import dedicated_key, linux_path, read_profile


SCORES = "scores.sqlite3"
SNAPSHOT_INTERVAL = 45
SNAPSHOT_CODE = """
from contextlib import closing
import sqlite3, sys
with closing(sqlite3.connect(sys.argv[1])) as source, closing(sqlite3.connect(sys.argv[2])) as target:
    source.backup(target)
    if target.execute('PRAGMA quick_check').fetchone() != ('ok',):
        raise RuntimeError('Invalid score snapshot')
"""
RUNTIME_PROBE = """
from importlib.metadata import version
import json, sys, torch, transformers
versions = [torch.__version__.split('+', 1)[0], transformers.__version__, version('rdkit'), version('drfp')]
expected = json.loads(sys.argv[1])
assert versions == expected, f'Incompatible EzHit runtime: {versions}; expected {expected}'
assert torch.version.cuda, 'The installed Torch runtime has no CUDA support'
"""
GPU_PROBE = RUNTIME_PROBE + """
assert torch.cuda.device_count() == 1, 'EzHit needs exactly one visible CUDA GPU'
test = torch.ones((128, 128), device='cuda:0')
assert (test @ test)[0, 0].item() == 128.0, 'CUDA test failed'
"""
RESOURCE_ERROR = re.compile(r"out of memory|cuda error|cannot allocate memory|can't allocate memory|"
                            r"paging file|memory allocation|no cuda device", re.I)


class IncompleteRun(RuntimeError):
    """A worker exited with a usable snapshot and pending scores."""


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def endpoint_key(profile):
    return profile["host"].casefold(), profile.get("user"), profile.get("port")


def emit_progress(view):
    try:
        update = json.loads(view["progress"])
    except (KeyError, ValueError):
        return
    print(f"EZHIT_PROGRESS: {json.dumps(update, ensure_ascii=False)}", flush=True)


def database(path, *, immutable=False):
    mode = "?mode=ro&immutable=1" if immutable else "?mode=ro"
    return sqlite3.connect(path.resolve().as_uri() + mode, uri=True, timeout=5)


def check_snapshot(path, previous=None, *, immutable=True):
    with closing(database(path, immutable=immutable)) as db:
        if db.execute("PRAGMA quick_check").fetchone() != ("ok",):
            raise ValueError("EzHit 检查点未通过 SQLite 校验。")
        configs = db.execute("SELECT digest, json FROM config").fetchall()
        if len(configs) != 1 or sha256(configs[0][1].encode("utf-8")).hexdigest() != configs[0][0]:
            raise ValueError("EzHit 检查点缺少唯一的评分配置。")
        contract = json.loads(configs[0][1])
        count = 0
        for checksum, record in db.execute("SELECT digest, json FROM scores"):
            if sha256(record.encode("utf-8")).hexdigest() != checksum:
                raise ValueError("EzHit 检查点含有校验失败的评分行。")
            count += 1
        if previous and previous.is_file():
            db.execute("ATTACH DATABASE ? AS previous", (previous.resolve().as_uri() + "?mode=ro&immutable=1",))
            old = db.execute("SELECT json FROM previous.config").fetchone()
            old_contract = json.loads(old[0])
            old_contract["torch"] = old_contract["torch"].split("+", 1)[0]
            contract["torch"] = contract["torch"].split("+", 1)[0]
            if old_contract != contract:
                raise ValueError("检查点的反应、候选库或模型版本不一致。")
            if db.execute("""
                SELECT 1 FROM previous.scores AS old LEFT JOIN main.scores AS new ON new.sequence = old.sequence
                WHERE new.digest IS NULL OR new.digest != old.digest LIMIT 1
            """).fetchone():
                raise ValueError("新的检查点缺少已经保存的分数，或旧分数被改动。")
        return count


def snapshot_local(source, snapshot, *, allow_older=False):
    partial = snapshot.with_suffix(".part")
    partial.unlink(missing_ok=True)
    if not source.is_file():
        return
    try:
        with closing(database(source)) as db, closing(sqlite3.connect(partial)) as copy:
            db.backup(copy)
        if allow_older and snapshot.is_file() and check_snapshot(partial) < check_snapshot(snapshot):
            check_snapshot(snapshot, partial)
            return
        check_snapshot(partial, snapshot)
        partial.replace(snapshot)
    finally:
        partial.unlink(missing_ok=True)


@contextmanager
def ssh_options(job, profile):
    options = list(job.OPTIONS)
    try:
        if profile.get("port"):
            job.OPTIONS.extend(("-o", f"Port={profile['port']}"))
        if profile.get("user"):
            job.OPTIONS.extend(("-o", f"User={profile['user']}"))
        if profile.get("identity_file"):
            job.OPTIONS.extend(("-i", profile["identity_file"]))
        yield
    finally:
        job.OPTIONS[:] = options


def remote_command(spec, profile):
    command = spec["remote"].copy()
    if "python" in profile:
        worker = command.index("enzyme_miner.ezhit_full_worker")
        command[worker - 3] = profile["python"]
        for flag, key in (("--model", "model"), ("--weight-cache", "weight_cache")):
            command[command.index(flag) + 1] = profile[key]
    return command


def preflight(job, spec, profile, snapshot, page=None):
    host = profile["host"]
    with ssh_options(job, profile):
        if reason := job.preflight_connection_failure(host):
            return None, reason
        try:
            gpu = job.available_gpu(host)
            command = remote_command(spec, profile)
            python = command[command.index("enzyme_miner.ezhit_full_worker") - 3]
            model = command[command.index("--model") + 1]
            ready = f"test -x {shlex.quote(python)} && test -s {shlex.quote(model + '/prott5/pytorch_model.bin')}"
            expected = ["2.15.0", "4.57.6", "2026.9.2", "0.3.7"]
            if snapshot.is_file():
                with closing(database(snapshot, immutable=True)) as db:
                    config = json.loads(db.execute("SELECT json FROM config").fetchone()[0])
                features = config.get("feature_versions", {})
                expected = [config["torch"].split("+", 1)[0], config["transformers"],
                            features.get("rdkit", expected[2]), features.get("drfp", expected[3])]
            check = shlex.join([python, "-c", RUNTIME_PROBE, json.dumps(expected)])
            if profile.get("initialize") and job.ssh(
                host, f"if {ready} && {check} >/dev/null 2>&1; then echo ready; fi", timeout=120
            ).strip() != "ready":
                def stage(message):
                    print("EZHIT_PROGRESS: " + json.dumps({"message": message}, ensure_ascii=False), flush=True)
                    if page:
                        job.render_monitor(page, "正在准备 AutoDL 环境", detail=message, gpu=gpu)

                stage("核对 AutoDL 环境")
                if page:
                    with job.serve_monitor(page):
                        initialize(job, spec, profile, stage)
                else:
                    initialize(job, spec, profile, stage)
            probe = shlex.join([python, "-c", GPU_PROBE, json.dumps(expected)])
            job.ssh(host, f"{ready} && {probe}", timeout=120)
            return gpu, None
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            detail = (getattr(error, "stderr", None) or str(error)).strip()
            if isinstance(error, subprocess.CalledProcessError) and not getattr(error, "stderr", None):
                detail = "实例上未找到 EzHit 的 Python 或模型文件，请核对远端环境目录。"
            return None, detail.splitlines()[-1][:500]


def snapshot_remote(job, host, remote, output, snapshot):
    """Use SQLite's backup API so a live WAL never gets copied as a raw database."""
    name = f"checkpoint-{uuid4().hex}.sqlite3"
    source = f"work/{output}/{SCORES}"
    where = shlex.quote(remote)
    create = shlex.join(["python3", "-c", SNAPSHOT_CODE, source, name])
    checksum = job.ssh(host, f"cd {where} && if test -s {shlex.quote(source)}; then "
                            f"{create} && sha256sum {name}; fi", timeout=60).split()
    if not checksum:
        return
    partial = snapshot.with_suffix(".part")
    try:
        job.scp(f"{host}:{remote}/{name}", partial)
        if not re.fullmatch("[0-9a-f]{64}", checksum[0]) or job.digest(partial) != checksum[0]:
            raise ValueError("远端检查点 SHA-256 核验失败。")
        count = check_snapshot(partial, snapshot)
        partial.replace(snapshot)
        print(f"EZHIT_CHECKPOINT: {count}", flush=True)
    finally:
        partial.unlink(missing_ok=True)
        try:
            job.ssh(host, f"cd {where} && rm -f -- {name}", timeout=12)
        except (OSError, subprocess.SubprocessError):
            pass


def checked_result(job, path, snapshot):
    status = read_json(path / "status.json")
    receipt = read_json(path / "resume_validation.json")
    if not status["complete"] or not status["database_complete"] or status["pending"] or status["failed"]:
        raise IncompleteRun("EzHit 还有未评分候选，已保留检查点。")
    if receipt["sqlite_integrity_check"] != "ok" or job.digest(path / SCORES) != receipt["sqlite_backup_sha256"]:
        raise ValueError("回传评分数据库的 SHA-256 不匹配。")
    if check_snapshot(path / SCORES, snapshot) != status["proteins"] or status["full_length_scored"] != status["proteins"]:
        raise ValueError("回传评分数据库的覆盖数不匹配。")


def move_result(path, target, folder):
    previous = folder / "previous-output"
    # Recover a service interruption between renames without overwriting the retained checkpoint.
    if target.exists():
        backup = previous if not previous.exists() else folder / f"previous-output-{uuid4().hex}"
        target.rename(backup)
    else:
        backup = previous
    try:
        path.rename(target)
    except OSError:
        if not target.exists() and backup.exists():
            backup.rename(target)
        raise


def run_remote(job, root, spec, task, folder, target, page, state, snapshot, retirement, *, prepare=None):
    profile, remote = state["endpoint"], state["remote"]
    label, host = profile["provider"], profile["host"]
    returned = folder / "returned"

    def stopped():
        job.save_state(folder, route="ready", complete=False, monitor=str(page))
        job.render_monitor(page, "已停止", gpu=label, finished=True)
        raise job.JobStopped

    def finalize(path, checksum, view):
        if job.workbench_stop_requested():
            snapshot_local(path / SCORES, snapshot)
            path.rename(folder / f"stopped-{uuid4().hex}")
            stopped()
        try:
            checked_result(job, path, snapshot)
        except IncompleteRun:
            snapshot_local(path / SCORES, snapshot)
            path.rename(folder / f"incomplete-{uuid4().hex}")
            raise
        move_result(path, target, folder)
        job.save_state(folder, **{**state, "complete": True, "sha256": checksum, "monitor_view": view})
        job.finish_publication(root, target, folder, task, spec, page)

    if returned.is_dir():
        try:
            finalize(returned, job.digest(folder / "result.tar.gz"), state.get("monitor_view", {}))
        except IncompleteRun as error:
            return str(error)
        return None
    next_snapshot = 0
    reported_disconnect = False
    stop_sent = False

    def released():
        try:
            confirmation = read_json(retirement)
        except (FileNotFoundError, ValueError):
            return False
        if confirmation != {"host": host, "remote": remote}:
            return False
        retirement.unlink()
        return True

    def poll(status, view):
        nonlocal next_snapshot, reported_disconnect, stop_sent
        if status == "disconnected":
            if not reported_disconnect:
                reported_disconnect = True
                print(f"EZHIT_ROUTE: {json.dumps({'host': host, 'remote': remote, 'disconnected': True})}", flush=True)
            return
        if reported_disconnect:
            reported_disconnect = False
            print(f"EZHIT_ROUTE: {json.dumps({'host': host, 'remote': remote, 'disconnected': False})}", flush=True)
        if job.workbench_stop_requested():
            if status == "running":
                if not stop_sent:
                    output = shlex.quote(f"work/{spec['output']}")
                    marker = shlex.quote(f"work/{spec['output']}/request_stop")
                    job.ssh(host, f"cd {shlex.quote(remote)} && mkdir -p -- {output} && touch -- {marker}")
                    stop_sent = True
                return
            snapshot_remote(job, host, remote, spec["output"], snapshot)
            stopped()
        emit_progress(view)
        if status == "0" or (status == "running" and monotonic() < next_snapshot):
            return
        next_snapshot = monotonic() + SNAPSHOT_INTERVAL
        try:
            snapshot_remote(job, host, remote, spec["output"], snapshot)
        except (OSError, ValueError, subprocess.SubprocessError, sqlite3.Error) as error:
            print(f"EZHIT_CHECKPOINT_PENDING: {error}", flush=True)

    print(f"EZHIT_BACKEND: {label}", flush=True)
    print(f"EZHIT_ROUTE: {json.dumps({'host': host, 'remote': remote, 'disconnected': False})}", flush=True)
    with ssh_options(job, profile), job.serve_monitor(page):
        if prepare is not None:
            try:
                job.prepare(host, remote, folder, prepare, remote_command(spec, profile), spec["output"], resume=True)
            except (OSError, ValueError, subprocess.SubprocessError) as error:
                reason = f"{label} 无法准备输入（{error}）"
                print(f"EZHIT_BACKEND_UNAVAILABLE: {reason}", flush=True)
                return reason
            job.save_state(folder, **state)
        try:
            code, view = job.process_remote(host, remote, folder, spec["output"], returned, page, resume=True,
                                            on_poll=poll, finalize=finalize, provider=label, released=released,
                                            stop_requested=job.workbench_stop_requested)
        except IncompleteRun as error:
            return str(error)
    if code == "0":
        return None
    reason = f"{label} 评分进程已停止（{code}）"
    if code not in {"interrupted", "retired", "137", "143"} and not RESOURCE_ERROR.search(view["log"]):
        reason += "。请查看任务日志。"
        print(f"EZHIT_COMPUTE_PENDING: {reason}", flush=True)
        raise SystemExit(reason)
    print(f"EZHIT_REMOTE_STOPPED: {reason}", flush=True)
    return reason


def run_cpu(job, root, spec, task, folder, target, page, snapshot, request_gpu):
    if job.workbench_stop_requested():
        raise job.JobStopped
    target.mkdir(parents=True, exist_ok=True)
    if snapshot.is_file():
        existing = target / SCORES
        if not existing.is_file() or check_snapshot(snapshot) > check_snapshot(existing, immutable=False):
            staging = folder / f"cpu-seed-{uuid4().hex}"
            staging.mkdir()
            snapshot_local(snapshot, staging / SCORES)
            move_result(staging, target, folder)
    stop = target / "request_stop"
    if request_gpu.is_file():
        request_gpu.unlink()
    job.save_state(folder, route="local", complete=False, monitor=str(page))
    print("EZHIT_BACKEND: 本机 CPU", flush=True)
    print("EZHIT_ROUTE: {}", flush=True)
    last_progress = ""

    def on_update(view):
        nonlocal last_progress
        if view["progress"] != last_progress:
            last_progress = view["progress"]
            emit_progress(view)
            try:
                completed = json.loads(last_progress).get("completed")
            except ValueError:
                completed = None
            if type(completed) is int:
                print(f"EZHIT_CHECKPOINT: {completed}", flush=True)
        if request_gpu.is_file() or job.workbench_stop_requested():
            stop.touch()

    with job.monitor_local_command(spec["local"], cwd=root, page=page, progress=folder / "progress.json",
                                   log=folder / "local.log", memory_retry_output=target,
                                   on_update=on_update) as (code, view):
        if job.workbench_stop_requested():
            snapshot_local(target / SCORES, snapshot)
            stop.unlink(missing_ok=True)
            job.render_monitor(page, "已停止", finished=True, **view)
            raise job.JobStopped
        if not code and (target / "status.json").is_file() and read_json(target / "status.json")["complete"]:
            checked_result(job, target, snapshot)
            job.save_state(folder, route="local", complete=True, monitor=str(page), monitor_view=view)
            job.finish_publication(root, target, folder, task, spec, page)
            return False
        if request_gpu.is_file() and stop.is_file():
            snapshot_local(target / SCORES, snapshot)
            stop.unlink()
            request_gpu.unlink()
            return True
        snapshot_local(target / SCORES, snapshot)
        reason = "本机评分尚未完成，检查点已保存。可以接入已准备好的 GPU 或从检查点继续。"
        job.render_monitor(page, "等待算力", detail=reason, finished=True, **view)
        print(f"EZHIT_COMPUTE_PENDING: {reason}", flush=True)
        raise SystemExit(1)


def dispatch(job, args, root, spec, task, folder, target, inputs, page, state):
    snapshot = folder / "resume.sqlite3"
    request_gpu = args.spec.parent / "request_gpu"
    retirement = args.spec.parent / "retired_gpu.json"
    primary = {"provider": "CCI", "host": args.host, "remote_root": job.REMOTE_ROOT}
    if spec.get("cci_profile_missing"):
        current = Path(os.environ.get("ENZYME_MINER_EZHIT_CCI_PROFILE", root / "data/tools/ezhit_cci.json"))
        if current.is_file():
            primary.update({key: linux_path(read_json(current)[key]) for key in ("python", "model", "weight_cache")})
        else:
            primary["not_configured"] = True
    excluded = {tuple(endpoint) for endpoint in state.get("stopped_endpoints", ())} if args.local_after_notice else set()
    previous_route = state.get("route")
    if (target / "status.json").is_file() and read_json(target / "status.json")["complete"]:
        checked_result(job, target, snapshot)
        job.save_state(folder, **{**state, "complete": True})
        job.finish_publication(root, target, folder, task, spec, page)
        return
    if previous_route in {"cci", "autodl"}:
        state = {**state, "endpoint": state.get("endpoint", primary),
                 "remote": state.get("remote", f"{job.REMOTE_ROOT}/{task}")}
        if run_remote(job, root, spec, task, folder, target, page, state, snapshot, retirement) is None:
            return
        excluded.add(endpoint_key(state["endpoint"]))
        state = {"route": "ready", "complete": False, "monitor": str(page), "stopped_endpoints": list(excluded)}
        job.save_state(folder, **state)
    elif (target / SCORES).is_file():
        snapshot_local(target / SCORES, snapshot, allow_older=True)

    while True:
        if job.workbench_stop_requested():
            raise job.JobStopped
        failed = []
        try:
            standby = read_profile(root)
        except (OSError, TypeError, ValueError, KeyError) as error:
            standby = None
            failed.append(f"AutoDL · 配置无效（{error}）")
        key = dedicated_key(root)
        if standby and standby["port"] and key.is_file():
            standby["identity_file"] = str(key)
        profiles = [primary, {**standby, "provider": "AutoDL"}] if standby else [primary]
        for profile in profiles:
            label = profile["provider"]
            if profile.get("not_configured"):
                failed.append("CCI · 尚未配置模型运行环境")
                continue
            key = endpoint_key(profile)
            if key in excluded:
                continue
            try:
                gpu, reason = preflight(job, spec, profile, snapshot, page)
            except job.LocalSSHError as error:
                if label == "CCI":
                    raise
                gpu, reason = None, str(error)
            if reason:
                failed.append(f"{label} · {reason}")
                print(f"EZHIT_BACKEND_UNAVAILABLE: {label} · {reason}", flush=True)
                continue
            if job.workbench_stop_requested():
                raise job.JobStopped
            remote = f"{profile['remote_root']}/{task}"
            if excluded or state.get("route") == "ready":
                remote += f"-{uuid4().hex[:8]}"
            page.parent.mkdir(parents=True, exist_ok=True)
            job.render_monitor(page, f"正在准备 {label} 评分", gpu=gpu)
            payload = inputs + ([(f"{spec['output']}/{SCORES}", snapshot, job.digest(snapshot))]
                                if snapshot.is_file() else [])
            state = {"route": label.casefold(), "endpoint": profile, "remote": remote, "complete": False,
                     "monitor": str(page)}
            failure = run_remote(job, root, spec, task, folder, target, page, state, snapshot, retirement, prepare=payload)
            if failure is None:
                return
            failed.append(failure)
            excluded.add(key)
            state = {"route": "ready", "complete": False, "monitor": str(page), "stopped_endpoints": list(excluded)}
            job.save_state(folder, **state)

        if job.workbench_stop_requested():
            raise job.JobStopped
        if not args.local_after_notice:
            summary = "；".join(failed) or "当前没有已核验的可用 GPU。"
            print(f"CCI_UNREACHABLE: {summary}", flush=True)
            raise SystemExit(1)
        executable = Path(spec["local"][0])
        if executable.is_absolute() and not executable.is_file():
            print("EZHIT_COMPUTE_PENDING: 本机 EzHit 运行环境不可用。可接入备用 GPU，已有评分已保留。", flush=True)
            raise SystemExit(1)
        print("CCI unreachable. Using the notified local CPU fallback: no available GPU", flush=True)
        if not run_cpu(job, root, spec, task, folder, target, page, snapshot, request_gpu):
            return
        excluded.clear()
