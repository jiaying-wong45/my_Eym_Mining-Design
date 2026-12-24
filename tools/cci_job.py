"""Run a prepared project job once on CCI, or on the notified local fallback."""

import argparse
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
import errno
from hashlib import file_digest, sha256
from html import escape
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
from threading import Event, Thread
import time
from uuid import uuid4

if __package__:
    from .publish_job_results import publish_results
else:
    from publish_job_results import publish_results


HOST = "my-cci-bio-wjy"
REMOTE_ROOT = "/data/L202500764/codex-jobs"
OPTIONS = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "-o",
           "StrictHostKeyChecking=yes", "-o", "ServerAliveInterval=15", "-o", "ServerAliveCountMax=2"]
SHANGHAI = timezone(timedelta(hours=8))


class LocalSSHError(RuntimeError):
    """The launcher needs a working local SSH configuration or authorization."""


class JobStopped(RuntimeError):
    """A workbench task was stopped by its owner."""


WORKBENCH_STOP_FILE = "ENZYME_MINER_WORKBENCH_STOP_FILE"


def workbench_stop_requested():
    path = os.environ.get(WORKBENCH_STOP_FILE)
    return bool(path and Path(path).is_file())


def run(arguments, *, cwd=None, timeout=None):
    return subprocess.run(arguments, cwd=cwd, check=True, timeout=timeout)


def ssh(host, command, *, timeout=30):
    return subprocess.run(["ssh", *OPTIONS, host, command], check=True, timeout=timeout,
                          text=True, encoding="utf-8", errors="replace", capture_output=True).stdout


def scp(source, destination):
    run(["scp", *OPTIONS, str(source), str(destination)])


def require_ssh_alias(host):
    if host.casefold() != HOST.casefold():
        return
    try:
        settings = subprocess.run(["ssh", "-G", host], check=True, timeout=10, text=True,
                                  encoding="utf-8", errors="replace", capture_output=True).stdout
    except (OSError, subprocess.SubprocessError) as error:
        raise LocalSSHError("OpenSSH could not read its effective configuration") from error
    options = dict(line.split(maxsplit=1) for line in settings.splitlines()
                   if line.startswith(("hostname ", "proxyjump ", "proxycommand ")))
    hostname = options.get("hostname", "")
    proxy = any(options.get(name, "none").casefold() != "none" for name in ("proxyjump", "proxycommand"))
    if not hostname or (hostname.casefold() == host.casefold() and not proxy):
        raise LocalSSHError(f"OpenSSH did not load the configured alias {host}. Run the CCI launcher from a session "
                            "authorized to read the existing user SSH configuration and credentials.")


def connection_error(error):
    reason = (getattr(error, "stderr", None) or str(error)).strip()
    local_errors = ("permission denied", "host key verification failed", "identification has changed",
                    "bad permissions", "no such identity", "no matching host key type", "bad configuration option")
    if isinstance(error, OSError) or any(message in reason.casefold() for message in local_errors):
        raise LocalSSHError(reason) from error
    return reason


def preflight_connection_failure(host):
    require_ssh_alias(host)
    try:
        ssh(host, "true")
    except (OSError, subprocess.SubprocessError) as error:
        return connection_error(error)
    return None


def available_gpu(host):
    output = ssh(host, "nvidia-smi --query-gpu=name --format=csv,noheader").splitlines()
    devices = [device.strip() for device in output if device.strip()]
    if len(devices) != 1:
        raise ValueError(f"CCI is reachable with {len(devices)} visible GPUs. Expected exactly one.")
    return devices[0]


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def project_path(root, raw):
    pure = PurePosixPath(raw)
    if not pure.parts or pure.is_absolute() or ".." in pure.parts or ":" in raw or "\\" in raw:
        raise ValueError(f"Expected a project-relative path: {raw}")
    path = (root / Path(*pure.parts)).resolve()
    if not path.is_relative_to(root):
        raise ValueError(f"Path escapes the project: {raw}")
    return path


@contextmanager
def lock(path, *, wait=False, stop=None):
    with path.open("a+b") as handle:
        if handle.tell() == 0:
            handle.write(b"\0")
            handle.flush()
        handle.seek(0)
        notified = False
        while True:
            try:
                if os.name == "nt":
                    import msvcrt

                    msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
                else:
                    import fcntl

                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except OSError as error:
                if not wait or error.errno not in {errno.EACCES, errno.EAGAIN, errno.EDEADLK}:
                    raise
                if stop and stop():
                    raise JobStopped from error
                if not notified:
                    print("CCI dispatch queue: waiting for the current job", flush=True)
                    notified = True
                time.sleep(3)
        yield


def save_state(folder, **state):
    temp = folder / ".route.json.tmp"
    temp.write_text(json.dumps(state) + "\n", encoding="utf-8")
    temp.replace(folder / "route.json")


def finish_publication(root, target, folder, task, spec, page):
    state = json.loads((folder / "route.json").read_text(encoding="utf-8"))
    publication = state.get("publication")
    view = state.get("monitor_view", {})
    if not publication:
        print(f"Publishing verified results to GitHub: {target}", flush=True)
        if page.is_file():
            render_monitor(page, "结果已校验，正在同步到 GitHub", detail=str(target), **view)
        try:
            publication = publish_results(root, target, folder, task, spec.get("publish", {}))
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            if page.is_file():
                render_monitor(page, "结果已校验，等待 GitHub 同步", detail=str(error), finished=True, **view)
            raise SystemExit(f"Results saved locally. GitHub publication pending: {error}\n"
                             "Rerun the same job specification to retry publication only.") from error
        save_state(folder, **{**state, "publication": publication})
    print(f"Verified GitHub result: {publication['url']}", flush=True)
    if page.is_file():
        render_monitor(page, "结果已校验并同步到 GitHub", detail=str(target),
                       publication_url=publication["url"], finished=True, **view)


def render_monitor(page, state, *, detail="", gpu="", progress="", log="", elapsed_seconds=None,
                   publication_url="", finished=False):
    local = gpu.startswith("本机 ")
    title = "本机任务监控" if local else "CCI 任务监控"
    try:
        metrics = json.loads(progress) if progress else {}
    except ValueError:
        metrics = {}
    if not isinstance(metrics, dict):
        metrics = {}
    if not finished and metrics.get("phase") == "waiting_memory":
        state = "等待内存释放"
    try:
        completed, total = int(metrics["completed"]), int(metrics["total"])
        if total < 1 or not 0 <= completed <= total:
            raise ValueError("Out-of-range progress")
        update = (f"<strong>{completed:,} / {total:,}</strong>"
                  f'<progress aria-label="任务进度" value="{completed}" max="{total}"></progress>')
    except (ValueError, TypeError, KeyError, OverflowError):
        update = '<progress aria-label="等待进度数据"></progress>' if local and not finished else ""
    if metrics.get("message"):
        update += "<p>" + escape(str(metrics["message"])) + "</p>"
    refresh_interval = 5 if local else 15
    refresh = "" if finished else f'<meta http-equiv="refresh" content="{refresh_interval}">'
    elapsed = ""
    if elapsed_seconds is not None:
        minutes, seconds = divmod(elapsed_seconds, 60)
        elapsed = f'<p class="muted">已用时 {minutes} 分 {seconds:02d} 秒</p>'
    publication = (f'<p><a href="{escape(publication_url, quote=True)}">查看 GitHub 结果</a></p>'
                   if publication_url else "")
    markup = f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">{refresh}
<title>{title}</title>
<style>
html {{ background:#10151c; color:#edf3fa; font:16px/1.55 system-ui,sans-serif }}
main {{ margin:auto; max-width:880px; padding:clamp(16px,5vw,56px) }}
h1 {{ font-size:clamp(1.7rem,5vw,2.6rem); margin:.25em 0 }}
h2 {{ font-size:1.05rem; margin:0 0 10px }} .state {{ color:#8ae4cb; font-weight:700 }}
section {{ margin:20px 0; padding:20px; border:1px solid #354459; background:#19232f; border-radius:14px }}
progress {{ width:100%; display:block; margin:10px 0; accent-color:#8ae4cb }}
pre {{ white-space:pre-wrap; overflow-wrap:anywhere; font:14px/1.5 ui-monospace,monospace }}
.muted {{ color:#a9b9cc }}
</style></head>
<body><main><h1>{title}</h1><p class="state">{escape(state)}</p>
<p>{escape(detail)}</p><section>{update}<h2>计算设备</h2>{escape(gpu or "等待服务器状态")}</section>
<section><h2>最近日志</h2><pre>{escape(log or "等待任务输出")}</pre></section>
{publication}{elapsed}
<p class="muted">更新于 {escape(datetime.now(SHANGHAI).isoformat(timespec="seconds"))}</p>
</main></body></html>
"""
    temporary = page.with_suffix(".html.tmp")
    temporary.write_text(markup, encoding="utf-8")
    try:
        for attempt in range(5):
            try:
                temporary.replace(page)
                break
            except PermissionError:
                if attempt == 4:
                    raise
                time.sleep(0.05)
    finally:
        temporary.unlink(missing_ok=True)


@contextmanager
def serve_monitor(page, *, report_url=None, wait_for_final_view=False):
    """Expose only this job's generated monitor on the local loopback interface."""
    viewed, viewed_final = Event(), Event()

    class MonitorHandler(BaseHTTPRequestHandler):
        def do_GET(self):
            if self.path != "/":
                self.send_error(404)
                return
            try:
                payload = page.read_bytes()
            except OSError:
                self.send_error(503, "CCI monitor is being updated")
                return
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)
            viewed.set()
            if b'<meta http-equiv="refresh"' not in payload:
                viewed_final.set()

        def log_message(self, format, *args):
            pass

    try:
        server = ThreadingHTTPServer(("127.0.0.1", 0), MonitorHandler)
    except OSError as error:
        print(f"CCI monitor HTTP unavailable: {error}. The local HTML file is still available.", flush=True)
        yield
        return
    with server:
        monitor = Thread(target=server.serve_forever, daemon=True)
        monitor.start()
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"CCI monitor URL: {url}", flush=True)
        try:
            if report_url:
                report_url(url)
            yield
        finally:
            if wait_for_final_view and viewed.is_set():
                viewed_final.wait(timeout=6)
            server.shutdown()
            monitor.join()


def remote_update(host, where):
    observed = ssh(host, f"""cd {where} || exit 1
printf '__STATE__\\n'
if test -s exit; then cat exit
elif test -f resumable && flock -n worker.lock true; then echo interrupted
else echo running; fi
printf '__GPU__\\n'; nvidia-smi --query-gpu=name,utilization.gpu,memory.used,memory.total --format=csv,noheader
printf '__PROGRESS__\\n'; if test -s progress.json; then head -c 16000 progress.json; printf '\\n'; fi
printf '__LOG__\\n'; if test -s job.log; then tail -n 12 job.log | tail -c 9000; fi
""")
    sections = re.split(r"^__(STATE|GPU|PROGRESS|LOG)__[ \t]*$", observed, flags=re.MULTILINE)
    return {name.lower(): value.strip() for name, value in zip(sections[1::2], sections[2::2])}


def launch_script(command, output, *, resume=False, native_stop=False):
    setup = '''scratch="$job/work"
mkdir -p -- "$scratch"
if ! test -f "$job/inputs_ready"; then
    tar --no-same-owner --no-same-permissions -xf "$job/input.tar" -C "$scratch"
    touch "$job/inputs_ready"
fi''' if resume else '''scratch=$(mktemp -d /tmp/codex-cci.XXXXXXXX)
tar --no-same-owner --no-same-permissions -xf "$job/input.tar" -C "$scratch"'''
    execution = shlex.join(command)
    if native_stop:
        execution = f"""setsid {execution} &
native_pid=$!
while kill -0 "$native_pid" 2>/dev/null; do
    if test -f "$job/stop_native"; then
        kill -TERM -- "-$native_pid" 2>/dev/null || true
        for _ in 1 2 3; do
            kill -0 -- "-$native_pid" 2>/dev/null || break
            sleep 1
        done
        kill -KILL -- "-$native_pid" 2>/dev/null || true
        wait "$native_pid" || true
        exit 75
    fi
    sleep 1
done
wait "$native_pid"
"""
    return f"""#!/usr/bin/env bash
set -euo pipefail
umask 077
job=$(pwd)
exec >>"$job/job.log" 2>&1
finish() {{
    code=$?
    printf '%s\\n' "$code" >"$job/.exit.tmp"
    mv -- "$job/.exit.tmp" "$job/exit"
}}
trap finish EXIT
{setup}
cd "$scratch"
export CUDA_VISIBLE_DEVICES=0
export CCI_PROGRESS_FILE="$job/progress.json"
{execution}
test -d {shlex.quote(output)}
tar -czf "$job/.result.tar.gz.tmp" -- {shlex.quote(output)}
mv -- "$job/.result.tar.gz.tmp" "$job/result.tar.gz"
(cd "$job"; sha256sum result.tar.gz > result.sha256)
"""


def prepare(host, remote, folder, inputs, command, output, *, resume=False, native_stop=False):
    bundle = folder / "input.tar"
    with tarfile.open(bundle, "w") as archive:
        for relative, path, expected in inputs:
            if digest(path) != expected:
                raise ValueError(f"Input changed while preparing the job: {relative}")
            archive.add(path, arcname=relative, recursive=False)
    script = folder / "worker.sh"
    script.write_text(launch_script(command, output, resume=resume, native_stop=native_stop), encoding="utf-8", newline="\n")
    ssh(host, f"umask 077; mkdir -p -- {shlex.quote(remote)}; test ! -e {shlex.quote(remote + '/started')}")
    scp(bundle, f"{host}:{remote}/input.tar")
    scp(script, f"{host}:{remote}/worker.sh")
    receipt = f"{digest(bundle)}  input.tar\n{digest(script)}  worker.sh\n"
    ssh(host, f"cd {shlex.quote(remote)} && printf %s {shlex.quote(receipt)} | sha256sum --quiet -c -",
        timeout=300)
    if resume:
        ssh(host, f"cd {shlex.quote(remote)} && flock -n worker.lock true && touch resumable")


def extract_result(package, output, target):
    """Stage only the contents of the declared output directory before installing it."""
    prefix = PurePosixPath(output)

    def strip_output_prefix(member, destination):
        name = PurePosixPath(member.name)
        if not name.is_relative_to(prefix) or ".." in name.parts or not (member.isdir() or member.isfile()):
            raise ValueError(f"Unexpected entry in CCI result archive: {member.name}")
        if name == prefix:
            if not member.isdir():
                raise ValueError("CCI result archive must contain an output directory")
            return None
        return tarfile.data_filter(member.replace(name=name.relative_to(prefix).as_posix()), destination)

    target.parent.mkdir(parents=True, exist_ok=True)
    # On Windows a 0700 temporary directory imposes an owner-only ACL which
    # survives the rename. Stage beside the target to inherit the project ACL.
    parent = target.parent.resolve()
    staging = parent / f".cci-result-{uuid4().hex}"
    staging.mkdir(mode=0o777 if os.name == "nt" else 0o700)
    try:
        with tarfile.open(package) as archive:
            if not any(PurePosixPath(member.name) == prefix and member.isdir() for member in archive.getmembers()):
                raise ValueError("CCI result archive is missing the declared output directory")
            archive.extractall(staging, filter=strip_output_prefix)
        staging.rename(target)
    except BaseException:
        if staging.resolve().parent == parent:
            shutil.rmtree(staging)
        raise


def process_remote(host, remote, folder, output, target, page, *, resume=False, on_poll=None, finalize=None,
                   provider="CCI", released=None, stop_requested=None, native_stop=False):
    where = shlex.quote(remote)
    sent = False
    last = ""
    view = {"gpu": "", "progress": "", "log": ""}
    while True:
        if released and released():
            return "retired", view
        try:
            stopping = native_stop and workbench_stop_requested()
            if stopping:
                ssh(host, f"cd {where} && touch stop_native")
                if not sent:
                    raise JobStopped()
            if not sent and not (stop_requested and stop_requested()):
                if resume:
                    # The worker inherits the open lock so another tracker cannot start a duplicate.
                    ssh(host, f"cd {where} && {{ flock -n 9 || exit 0; "
                              'if test -s exit && test "$(cat exit)" = 0; then exit 0; fi; '
                              "mkdir -p started; if test -e exit; then mv -- exit last_exit; fi; "
                              + ("if test -e stop_native; then rm -- stop_native; fi; " if native_stop else "") +
                              "nohup bash worker.sh </dev/null >>launch.log 2>&1 & } 9>worker.lock")
                else:
                    ssh(host, f"cd {where} && "
                              "{ if mkdir started 2>/dev/null; then "
                              "nohup bash worker.sh </dev/null >launch.log 2>&1 & fi; }")
                sent = True
            update = remote_update(host, where)
            state = update.pop("state")
            view.update(update)
            if state != last:
                print(f"CCI: {state}", flush=True)
            last = state
            if on_poll:
                on_poll(state, view)
            if state != "running":
                break
            message = f"正在停止 {provider} 作业" if stopping or (stop_requested and stop_requested()) else f"正在 {provider} 运行"
            render_monitor(page, message, **view)
        except (OSError, subprocess.SubprocessError):
            if last != "disconnected":
                print("CCI connection interrupted. Tracking the same remote job on reconnect.", flush=True)
            last = "disconnected"
            if on_poll:
                on_poll(last, view)
            render_monitor(page, f"{provider} 连接中断", detail="等待重新连接同一远端任务", **view)
        time.sleep(15)

    if state != "0":
        if native_stop and state == "75" and workbench_stop_requested():
            raise JobStopped()
        if on_poll:
            return state, view
        render_monitor(page, "CCI 任务失败", detail=f"退出码 {state}", finished=True, **view)
        raise SystemExit(f"CCI job exited with {state}.\n{view['log']}")
    render_monitor(page, "计算完成，正在回传", **view)
    package = folder / "result.tar.gz"
    while True:
        try:
            expected = ssh(host, f"cd {where} && cat result.sha256").split()[0]
            if not re.fullmatch(r"[0-9a-f]{64}", expected):
                raise ValueError("Invalid CCI result checksum")
            if not package.is_file() or digest(package) != expected:
                partial = folder / ".result.tar.gz.part"
                scp(f"{host}:{remote}/result.tar.gz", partial)
                if digest(partial) != expected:
                    raise ValueError("Downloaded result SHA-256 does not match CCI")
                partial.replace(package)
            break
        except subprocess.SubprocessError:
            print("CCI completed. Waiting to retry result download.", flush=True)
            render_monitor(page, "计算完成，等待重新下载", **view)
            time.sleep(15)
    extract_result(package, output, target)
    if finalize:
        finalize(target, expected, view)
        return state, view
    save_state(folder, route="cci", complete=True, sha256=expected, monitor=str(page), monitor_view=view)
    render_monitor(page, "已回传并校验", detail=str(target), finished=True, **view)
    print(f"Downloaded and verified: {target}", flush=True)


@contextmanager
def monitor_local_command(command, *, cwd, page, progress, log, device="cpu", environment=None, report_url=None,
                          memory_retry_output=None, on_update=None):
    page.parent.mkdir(parents=True, exist_ok=True)
    progress.unlink(missing_ok=True)
    environment = {**os.environ, **(environment or {}), "CCI_PROGRESS_FILE": str(progress)}
    if device == "cpu":
        for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
            environment.setdefault(variable, "1")
    label = "本机 CPU" if device == "cpu" else f"本机 {device}"
    state = f"正在使用{label}计算"
    started = time.monotonic()

    def view():
        update, tail = "", ""
        try:
            update = progress.read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            pass
        try:
            with log.open("rb") as stream:
                stream.seek(max(0, os.fstat(stream.fileno()).st_size - 9000))
                tail = "\n".join(stream.read(9000).decode("utf-8", errors="replace").splitlines()[-12:])
        except OSError:
            pass
        return {"gpu": label, "progress": update, "log": tail,
                "elapsed_seconds": int(time.monotonic() - started)}

    render_monitor(page, state, **view())
    print(f"Local monitor: {page}", flush=True)
    with serve_monitor(page, report_url=report_url, wait_for_final_view=True):
        try:
            for retry in range(3):
                with log.open("ab") as stream:
                    offset = stream.tell()
                    with subprocess.Popen(command, cwd=cwd, env=environment, stdout=stream,
                                          stderr=subprocess.STDOUT) as worker:
                        while True:
                            try:
                                code = worker.wait(timeout=2)
                                break
                            except subprocess.TimeoutExpired:
                                current = view()
                                if on_update:
                                    on_update(current)
                                render_monitor(page, state, **current)
                if (not code or memory_retry_output is None or retry == 2
                        or (memory_retry_output / "request_stop").exists()
                        or not native_memory_failure(log, offset, code)):
                    break
                render_monitor(page, "等待内存释放", detail="本机运行库内存不足，正在等待后重新启动评分进程。", **view())
                time.sleep(5)
                if (memory_retry_output / "request_stop").exists():
                    break
        except OSError as error:
            render_monitor(page, "本机任务启动失败", detail=str(error), finished=True, **view())
            raise
        yield code, view()


def native_memory_failure(log, offset, code):
    # Native workers can exit before Python can catch the allocation error.
    if os.name == "nt" and (code & 0xffffffff) in (0xc0000017, 0xc000009a, 0xc000012d):
        return True
    with log.open("rb") as stream:
        stream.seek(max(offset, os.fstat(stream.fileno()).st_size - 9000))
        return b"openblas error: memory allocation still failed" in stream.read().lower()


def process_local(root, target, folder, task, spec, page):
    progress = folder / "progress.json"
    log = folder / "local.log"
    save_state(folder, route="local", complete=False, monitor=str(page))
    command = spec["local"]
    memory_retry = target if "enzyme_miner.ezhit_full_worker" in command else None
    with monitor_local_command(command, cwd=root, page=page, progress=progress, log=log,
                               memory_retry_output=memory_retry) as (code, view):
        status_path = target / "status.json"
        complete = target.is_dir()
        if spec.get("resume_local"):
            complete = status_path.is_file() and json.loads(status_path.read_text(encoding="utf-8")).get("complete")
        if code or not complete:
            detail = f"退出码 {code}" if code else "输出尚未完成"
            render_monitor(page, "本机 CPU 任务中断", detail=detail, finished=True, **view)
            raise SystemExit(f"Local CPU task incomplete (exit code {code}). See {log}")
        save_state(folder, route="local", complete=True, monitor=str(page), monitor_view=view)
        finish_publication(root, target, folder, task, spec, page)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path, nargs="?")
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--host", default=HOST)
    parser.add_argument("--monitor-page", type=Path)
    checks = parser.add_mutually_exclusive_group()
    checks.add_argument("--check-connection", action="store_true", help="Verify effective SSH access and the visible GPU.")
    checks.add_argument("--check-ssh-config", action="store_true", help="Verify the local SSH alias without connecting.")
    parser.add_argument("--local-after-notice", action="store_true",
                        help="Permit CPU only after notifying the user about this job's failed CCI connection")
    parser.add_argument("--wait-for-dispatch", action="store_true", help="Queue behind an active job")
    parser.add_argument("--portable-ezhit", action="store_true", help="Enable checkpoint migration between EzHit workers")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", args.host):
        parser.error("Expected an SSH alias or IP address")
    if args.check_ssh_config or args.check_connection:
        require_ssh_alias(args.host)
        if args.check_ssh_config:
            print(f"CCI SSH alias loaded: {args.host}", flush=True)
            return
        try:
            print(f"Using CCI GPU: {available_gpu(args.host)}", flush=True)
        except (OSError, subprocess.SubprocessError) as error:
            raise SystemExit(f"CCI_CHECK_FAILED: {connection_error(error)}") from error
        except ValueError as error:
            parser.error(str(error))
        return
    if args.spec is None:
        parser.error("A job specification is required unless running a check")
    root = args.project.resolve()
    spec = json.loads(args.spec.read_text(encoding="utf-8"))
    output = spec["output"]
    target = project_path(root, output)
    inputs = [(name, project_path(root, name)) for name in spec.get("inputs", [])]
    if any(not path.is_file() or path.is_relative_to(target) for _, path in inputs):
        parser.error("Inputs must be existing files outside the job output directory")
    inputs = [(name, path, digest(path)) for name, path in inputs]
    signature = [spec, args.host, [(name, checksum) for name, _, checksum in inputs]]
    task = sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
    print(f"CCI task id: {task}", flush=True)
    remote_options = {"resume": True} if spec.get("resume_remote") else {}
    if spec.get("native_stop"):
        remote_options["native_stop"] = True
    workspace = root / ".cci-jobs"
    folder = workspace / task
    folder.mkdir(parents=True, exist_ok=True)
    remote = f"{REMOTE_ROOT}/{task}"
    with lock(workspace / "dispatch.lock", wait=args.wait_for_dispatch,
              stop=workbench_stop_requested if args.portable_ezhit or spec.get("native_stop") else None):
        receipt = folder / "route.json"
        state = json.loads(receipt.read_text()) if receipt.exists() else {}
        page = (args.monitor_page or Path(state.get("monitor", folder / "monitor.html"))).resolve()
        if state.get("complete") and target.is_dir():
            print(f"Existing completed result: {target}", flush=True)
            if state.get("route") == "cci" and page.is_file():
                print(f"CCI monitor: {page}", flush=True)
            finish_publication(root, target, folder, task, spec, page)
            return
        if args.portable_ezhit:
            if not (spec.get("resume_local") and spec.get("resume_remote")):
                parser.error("Portable EzHit requires resumable remote and local commands")
            if __package__:
                from .ezhit_dispatch import dispatch
            else:
                from ezhit_dispatch import dispatch
            dispatch(sys.modules[__name__], args, root, spec, task, folder, target, inputs, page, state)
            return
        if state.get("route") == "local" and spec.get("resume_local"):
            process_local(root, target, folder, task, spec, page)
            return
        if target.exists():
            parser.error(f"Output already exists. Use a new output path or verify the existing result: {target}")
        if state.get("route") == "cci":
            require_ssh_alias(args.host)
            page.parent.mkdir(parents=True, exist_ok=True)
            print(f"CCI monitor: {page}", flush=True)
            if not page.is_file():
                render_monitor(page, "正在恢复 CCI 作业")
            with serve_monitor(page):
                process_remote(args.host, remote, folder, output, target, page, **remote_options)
                finish_publication(root, target, folder, task, spec, page)
            return
        if state.get("route") == "local":
            parser.error("A local worker was already started for this job. Check it before retrying.")
        if reason := preflight_connection_failure(args.host):
            if not args.local_after_notice:
                raise SystemExit(f"CCI_UNREACHABLE: {reason}\nNotify the user before rerunning with --local-after-notice.")
            print(f"CCI unreachable. Using the notified local CPU fallback: {reason}", flush=True)
            process_local(root, target, folder, task, spec, page)
            return
        try:
            gpu = available_gpu(args.host)
        except (OSError, subprocess.SubprocessError) as error:
            raise SystemExit(f"CCI_GPU_CHECK_FAILED: {connection_error(error)}") from error
        except ValueError as error:
            parser.error(str(error))
        print(f"Using CCI GPU: {gpu}", flush=True)
        page.parent.mkdir(parents=True, exist_ok=True)
        render_monitor(page, "正在上传 CCI 输入", gpu=gpu)
        print(f"CCI monitor: {page}", flush=True)
        with serve_monitor(page):
            try:
                prepare(args.host, remote, folder, inputs, spec["remote"], output, **remote_options)
            except (OSError, ValueError, subprocess.SubprocessError) as error:
                render_monitor(page, "CCI 输入上传失败", detail=str(error), finished=True, gpu=gpu)
                raise
            save_state(folder, route="cci", complete=False, monitor=str(page))
            process_remote(args.host, remote, folder, output, target, page, **remote_options)
            finish_publication(root, target, folder, task, spec, page)


if __name__ == "__main__":
    try:
        main()
    except LocalSSHError as error:
        raise SystemExit(f"CCI_SSH_AUTHORIZATION_REQUIRED: {error}") from error
    except JobStopped:
        raise SystemExit("EZHIT_STOPPED: 工作台已停止本次评分。") from None
