"""Monitor this workstation's routes to the workbench and CCI."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from html import escape
from http.client import HTTPException
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import subprocess
import sys
from threading import Thread
from time import monotonic, sleep
from urllib.error import HTTPError
from urllib.request import ProxyHandler, Request, build_opener

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from enzyme_miner.sources import ROOT, https_proxy, write_json


ENDPOINTS = {
    "GitHub": "https://github.com/",
    "UniProt": "https://rest.uniprot.org/uniprotkb/search?query=reviewed%3Atrue&size=1",
    "Rhea": "https://www.rhea-db.org/",
}
REPORT = ROOT / "logs" / "network-health.json"
HEALTHY_INTERVAL = 60
RETRY_INTERVAL = 15


def http_status(url, proxy=None, *, workbench=False):
    started = monotonic()
    opener = build_opener(ProxyHandler({"https": proxy} if proxy else {}))
    request = Request(url, method="GET" if workbench else "HEAD", headers={"User-Agent": "Eym-Mining-Network-Watch/1"})
    try:
        with opener.open(request, timeout=5) as response:
            correct_service = not workbench or response.read(8).strip() == b"ok"
            return {"ok": correct_service, "message": f"HTTP {response.status}" if correct_service else "响应不匹配",
                    "milliseconds": round((monotonic() - started) * 1000)}
    except HTTPError as error:
        error.close()
        return {"ok": False, "message": f"HTTP {error.code}"}
    except (HTTPException, OSError, ValueError) as error:
        reason = getattr(error, "reason", error)
        if isinstance(reason, TimeoutError) or "timed out" in str(reason).lower():
            return {"ok": False, "message": "连接超时"}
        return {"ok": False, "message": "连接失败"}


def cci_status():
    executable = Path(sys.executable)
    if executable.name.lower() == "pythonw.exe":
        executable = executable.with_name("python.exe")
    command = [str(executable), str(ROOT / "tools" / "cci_job.py"), "--check-connection"]
    flags = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
    try:
        completed = subprocess.run(command, cwd=ROOT, capture_output=True, text=True,
                                   encoding="utf-8", errors="replace", timeout=30, creationflags=flags)
    except subprocess.TimeoutExpired:
        return {"ok": False, "message": "SSH 检查超时"}
    except OSError:
        return {"ok": False, "message": "无法运行 SSH 检查"}
    prefix = "Using CCI GPU: "
    for line in completed.stdout.splitlines():
        if completed.returncode == 0 and line.startswith(prefix):
            return {"ok": True, "message": line.removeprefix(prefix)}
    reason = completed.stderr.lower()
    if "cci_ssh_authorization_required:" in reason:
        message = "SSH 配置、认证或主机密钥校验失败"
    elif "timed out" in reason:
        message = "SSH 连接超时"
    elif "connection refused" in reason:
        message = "SSH 端口拒绝连接"
    else:
        message = "CCI 连接或单卡检查失败"
    return {"ok": False, "message": message}


def read_report():
    try:
        return json.loads(REPORT.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def check_network():
    proxy = https_proxy()
    with ThreadPoolExecutor(max_workers=9) as pool:
        gpu = pool.submit(cci_status)
        workbench = {port: pool.submit(http_status, f"http://127.0.0.1:{port}/_stcore/health", workbench=True)
                     for port in (8502, 8501)}
        routes = {name: {"直连": pool.submit(http_status, url)} for name, url in ENDPOINTS.items()}
        if proxy:
            for name, url in ENDPOINTS.items():
                routes[name]["项目代理"] = pool.submit(http_status, url, proxy)
        services = {name: {route: probe.result() for route, probe in checks.items()} for name, checks in routes.items()}
        local = {str(port): probe.result() for port, probe in workbench.items()}
        cci = gpu.result()
    online = {name: any(route["ok"] for route in checks.values()) for name, checks in services.items()}
    online.update({"CCI": cci["ok"], "本机工作台": any(row["ok"] for row in local.values())})
    checked = datetime.now().astimezone().isoformat(timespec="seconds")
    previous = read_report()
    interval = HEALTHY_INTERVAL if all(online.values()) else RETRY_INTERVAL
    report = {"checked_at": checked, "changed_at": previous.get("changed_at", checked)
              if previous.get("online") == online else checked, "next_check_seconds": interval,
              "online": online, "cci": cci, "workbench": local, "services": services}
    write_json(REPORT, report)
    return report


def dashboard(report):
    def row(name, route, result):
        label = "正常" if result["ok"] else "暂不可用"
        latency = f" · {result['milliseconds']} ms" if "milliseconds" in result else ""
        values = (name, route, label, f"{result['message']}{latency}")
        return "<tr>" + "".join(f"<td>{escape(value)}</td>" for value in values) + "</tr>"

    rows = []
    if report:
        rows.append(row("CCI", "SSH", report["cci"]))
        rows.extend(row("本机工作台", port, result) for port, result in report["workbench"].items())
        for name, routes in report["services"].items():
            rows.extend(row(name, route, result) for route, result in routes.items())
        summary = f"最近检查 {report['checked_at']} · 每 {report['next_check_seconds']} 秒复查"
        age = (datetime.now().astimezone() - datetime.fromisoformat(report["checked_at"])).total_seconds()
        if age > report["next_check_seconds"] + 40:
            summary = "最近的监测记录已过期。" + summary
    else:
        summary = "正在等待首次检查"
    return f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta http-equiv="refresh" content="10">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>项目网络状态</title>
<style>body{{font:16px system-ui,sans-serif;background:#f3f7f9;color:#172b3d;margin:2rem auto;padding:0 1rem;max-width:55rem}}
table{{border-collapse:collapse;background:white;width:100%}}th,td{{padding:.65rem;text-align:left;border-bottom:1px solid #d7e4e9}}</style>
<h1>项目网络状态</h1><p>{escape(summary)}</p><table><thead><tr><th>服务</th><th>链路</th><th>状态</th><th>检查结果</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table></html>"""


class DashboardHandler(BaseHTTPRequestHandler):
    def do_GET(self):
        if self.path != "/":
            self.send_error(404)
            return
        body = dashboard(read_report()).encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *_args):
        pass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--once", action="store_true", help="Check once and print the report.")
    parser.add_argument("--port", type=int, default=8767, help="Dashboard port on 127.0.0.1.")
    args = parser.parse_args()
    if args.once:
        print(json.dumps(check_network()))
        return
    with ThreadingHTTPServer(("127.0.0.1", args.port), DashboardHandler) as server:
        Thread(target=server.serve_forever, daemon=True).start()
        try:
            while True:
                sleep(check_network()["next_check_seconds"])
        except KeyboardInterrupt:
            pass
        finally:
            server.shutdown()


if __name__ == "__main__":
    main()
