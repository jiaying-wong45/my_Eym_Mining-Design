"""Resume a pinned Pfam-A release by HTTP range and show real transfer progress."""

import argparse
from concurrent.futures import ThreadPoolExecutor, wait
from http.client import IncompleteRead
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import re
import shutil
from time import monotonic, sleep
from urllib.error import HTTPError, URLError
from urllib.request import ProxyHandler, Request, build_opener

from enzyme_miner.sources import https_proxy
from tools.cci_job import render_monitor, serve_monitor
from tools.scan_pfam_release import PFAM_BYTES, PFAM_MD5, PFAM_URL, PFAM_VERSION, checksum, write


TOTAL = PFAM_BYTES
CHUNK = 4 * 1024**2
CONTENT_RANGE = re.compile(r"^bytes (\d+)-(\d+)/(\d+)$")


def transferred(chunks):
    count = 0
    for path in chunks.glob("*.*"):
        if path.suffix in {".chunk", ".part"}:
            try:
                count += path.stat().st_size
            except FileNotFoundError:
                continue
    return count


def view_transfer(output):
    """Read actual range files on every request, independent of the download controller."""
    chunks = output / "pfam39_ranges"
    baseline, started = transferred(chunks), monotonic()

    class TransferHandler(BaseHTTPRequestHandler):
        def do_GET(self):
            if self.path != "/":
                self.send_error(404)
                return
            count = transferred(chunks)
            rate = max(0, count - baseline) / max(monotonic() - started, 1)
            state = "完整文件已通过官方校验" if (output / "transfer_receipt.json").is_file() else "正在接收或校验分段"
            html = (f'<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta http-equiv="refresh" content="5">'
                    f'<title>Pfam-A 下载进度</title></head><body><main><h1>Pfam-A {PFAM_VERSION}</h1>'
                    f'<p>{state}</p><p><strong>{count / 1024**2:,.1f} / {TOTAL / 1024**2:,.1f} MiB</strong></p>'
                    f'<progress aria-label="已下载文件比例" value="{count}" max="{TOTAL}"></progress>'
                    f'<p>{rate / 1024:,.0f} KiB/s · 每 5 秒刷新</p></main></body></html>').encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(html)))
            self.end_headers()
            self.wfile.write(html)

        def log_message(self, format, *args):
            pass

    with ThreadingHTTPServer(("127.0.0.1", 0), TransferHandler) as server:
        print(f"Pfam transfer URL: http://127.0.0.1:{server.server_port}/", flush=True)
        server.serve_forever()


def fetch_chunk(directory, number, start, stop, proxy):
    done = directory / f"{number:04d}.chunk"
    partial = done.with_suffix(".part")
    size = stop - start + 1
    if done.is_file() and done.stat().st_size == size:
        return done
    for attempt in range(6):
        offset = partial.stat().st_size if partial.is_file() else 0
        if offset == size:
            partial.replace(done)
            return done
        if offset > size:
            raise ValueError(f"Chunk {number} exceeds its declared range")
        opener = build_opener(ProxyHandler({"https": proxy})) if proxy else build_opener()
        request = Request(PFAM_URL, headers={"Range": f"bytes={start + offset}-{stop}", "Cache-Control": "no-cache",
                                             "User-Agent": "Eym-Mining-Pfam-transfer/1.0"})
        try:
            with opener.open(request, timeout=30) as response:
                match = CONTENT_RANGE.fullmatch(response.headers.get("Content-Range", ""))
                if response.status != 206 or not match or tuple(map(int, match.groups())) != (start + offset, stop, TOTAL):
                    raise ValueError(f"Server returned an unexpected range for chunk {number}")
                with partial.open("ab") as handle:
                    while data := response.read(64 * 1024):
                        handle.write(data)
            if partial.stat().st_size == size:
                partial.replace(done)
                return done
        except HTTPError as error:
            if error.code not in {429, 500, 502, 503, 504}:
                raise
            retry = error.headers.get("Retry-After", "")
            sleep(max(2, int(retry) if retry.isdigit() else 2 ** attempt))
        except (IncompleteRead, TimeoutError, URLError, ConnectionResetError):
            sleep(min(16, 2 ** attempt))
    raise OSError(f"Chunk {number} has an incomplete response. Its downloaded bytes remain on disk.")


def fetch(output, monitor, workers):
    chunks = output / "pfam39_ranges"
    chunks.mkdir(parents=True, exist_ok=True)
    archive = output / f"Pfam-A-{PFAM_VERSION}-{PFAM_MD5}.hmm.gz"
    if archive.is_file():
        if archive.stat().st_size != TOTAL or checksum(archive, "md5") != PFAM_MD5:
            raise ValueError("Existing Pfam archive has a different checksum")
        record_transfer(output, archive)
        return archive
    ranges = [(number, start, min(start + CHUNK, TOTAL) - 1) for number, start in enumerate(range(0, TOTAL, CHUNK))]
    proxy = https_proxy()
    render_monitor(monitor, "正在准备完整 Pfam-A 数据库传输")

    with serve_monitor(monitor), ThreadPoolExecutor(max_workers=workers) as pool:
        initial, started = transferred(chunks), monotonic()
        paths, pending = {}, ranges
        for retry in range(3):
            tasks = {pool.submit(fetch_chunk, chunks, *item, proxy): item for item in pending}
            pending, errors = [], []
            while tasks:
                done, _ = wait(tasks, timeout=5)
                for future in done:
                    item = tasks.pop(future)
                    if error := future.exception():
                        errors.append(f"Range {item[0]}: {error}")
                        pending.append(item)
                    else:
                        paths[item[0]] = future.result()
                count = transferred(chunks)
                rate = (count - initial) / max(monotonic() - started, 1)
                try:
                    render_monitor(monitor, f"正在下载 Pfam-A {PFAM_VERSION}", gpu="本机网络传输",
                                   progress=json.dumps({"completed": count, "total": TOTAL, "message":
                                       f"{count / 1024**2:.1f} / {TOTAL / 1024**2:.1f} MiB · {rate / 1024:.0f} KiB/s · {len(errors)} 个分段待重试"}))
                except OSError as error:
                    print(f"Monitor update delayed: {error}", flush=True)
            if not pending:
                break
            write(output / "transfer_errors.json", {"complete": False, "received_bytes": count,
                                                    "attempt": retry + 1, "errors": errors})
            if retry < 2:
                sleep(2 ** (retry + 1))
        if pending:
            raise OSError(f"Failed {len(pending)} range(s). Successful chunks and partial transfers were preserved.")
        temporary = archive.with_suffix(".gz.pending")
        with temporary.open("wb") as stream:
            for number, _, _ in ranges:
                with paths[number].open("rb") as source:
                    shutil.copyfileobj(source, stream)
        if temporary.stat().st_size != TOTAL or checksum(temporary, "md5") != PFAM_MD5:
            raise ValueError("Downloaded Pfam chunks do not match the pinned official checksum")
        temporary.replace(archive)
        record_transfer(output, archive)
        render_monitor(monitor, "Pfam-A 下载已校验", finished=True,
                       progress=json.dumps({"completed": TOTAL, "total": TOTAL, "message": "官方 MD5 验证通过"}))
    return archive


def record_transfer(output, archive):
    write(output / "transfer_receipt.json", {"complete": True, "release": PFAM_VERSION, "bytes": TOTAL,
          "sha256": checksum(archive), "provider_md5": PFAM_MD5, "url": PFAM_URL})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--monitor", type=Path)
    parser.add_argument("--view-only", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=6)
    args = parser.parse_args()
    if args.view_only:
        view_transfer(args.output)
        return
    if not args.monitor:
        parser.error("Pass --monitor for a download")
    args.monitor.parent.mkdir(parents=True, exist_ok=True)
    print(fetch(args.output, args.monitor, args.workers))


if __name__ == "__main__":
    main()
