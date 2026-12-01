"""Resume large public dataset downloads in validated HTTP byte ranges."""

import argparse
import hashlib
import json
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime

from .sources import RAW, digest, report_download, valid, write_json


def range_snapshot(job, workers):
    name, url, size, checksum, scheme = job
    path = RAW / name
    meta = RAW / f"{name}.meta.json"
    if path.is_file() and meta.is_file():
        known = json.loads(meta.read_text(encoding="utf-8"))
        if known["sha256"] == digest(path) and path.stat().st_size == size:
            return known
    folder = RAW / ".ranges" / f"{name}.{checksum[:12]}"
    folder.mkdir(parents=True, exist_ok=True)
    chunk = 1_500_000
    intervals = [(start, min(start + chunk, size) - 1) for start in range(0, size, chunk)]

    def save_part(interval):
        start, end = interval
        piece = folder / f"{start:012d}.bin"
        if piece.exists() and piece.stat().st_size == end - start + 1:
            return piece
        temp = piece.with_suffix(".part")
        header = piece.with_suffix(".headers")
        original_range = rf"^Content-Range:\s*bytes {start}-{end}/{size}\s*$"
        previous_headers = header.read_text(encoding="latin1") if header.exists() else ""
        offset = temp.stat().st_size if temp.exists() and re.search(original_range, previous_headers, re.I | re.M) else 0
        if offset > end - start + 1:
            offset = 0
        if offset == end - start + 1:
            os.replace(temp, piece)
            header.unlink(missing_ok=True)
            return piece
        incoming = piece.with_suffix(".tail") if offset else temp
        incoming_headers = piece.with_suffix(".tail-headers") if offset else header
        requested_start = start + offset
        result = subprocess.run(
            ["curl", "-4", "--fail", "--silent", "--show-error", "--location", "--retry", "2",
             "--retry-max-time", "240", "--connect-timeout", "12", "--max-time", "160",
             "--header", "Accept: application/vnd.github.raw+json" if scheme == "git" else "Accept: */*",
             "--range", f"{requested_start}-{end}", "--dump-header", str(incoming_headers),
             "--output", str(incoming), url],
            capture_output=True, encoding="utf-8", errors="replace", check=False, timeout=440,
        )
        ranges = incoming_headers.read_text(encoding="latin1") if incoming_headers.exists() else ""
        expected = rf"^Content-Range:\s*bytes {requested_start}-{end}/{size}\s*$"
        if result.returncode or not re.search(expected, ranges, re.I | re.M) or (
            not incoming.exists() or incoming.stat().st_size != end - requested_start + 1
        ):
            raise ValueError(f"{start}–{end} {result.stderr.strip() or '服务器未返回请求的完整分段'}")
        if offset:
            with temp.open("ab") as partial:
                partial.write(incoming.read_bytes())
            incoming.unlink()
            incoming_headers.unlink(missing_ok=True)
        os.replace(temp, piece)
        header.unlink(missing_ok=True)
        return piece

    errors = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(save_part, interval): interval for interval in intervals}
        for count, future in enumerate(as_completed(futures), 1):
            try:
                future.result()
                print(f"{name} {count}/{len(intervals)} ranges", flush=True)
            except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
                errors.append(str(exc))
    if errors:
        return {"file": name, "errors": [{"url": url, "error": item} for item in errors]}
    temp = folder / "assembled.part"
    verify = hashlib.sha1() if scheme == "git" else hashlib.md5()
    if scheme == "git":
        verify.update(f"blob {size}\0".encode("ascii"))
    with temp.open("wb") as handle:
        for start, _ in intervals:
            data = (folder / f"{start:012d}.bin").read_bytes()
            verify.update(data)
            handle.write(data)
    if verify.hexdigest() != checksum or not valid(temp, path.suffix):
        raise ValueError(f"{name} 全文件校验失败。")
    os.replace(temp, path)
    for start, _ in intervals:
        (folder / f"{start:012d}.bin").unlink()
    record = {
        "file": name, "requested_url": url,
        "retrieved_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "bytes": size, "sha256": digest(path), "upstream_checksum": {scheme: checksum},
        "license": "参见作者存档及上游数据库条款", "method": "validated HTTP range download",
    }
    write_json(meta, record)
    return record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dataset", choices=("kcat", "promelt-train", "promelt-test"))
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=4)
    args = parser.parse_args()
    if args.dataset == "kcat":
        tree = json.loads((RAW / "catpred_db_tree.json").read_text(encoding="utf-8"))
        item = next(item for item in tree["tree"] if item["path"].endswith("/kcat-random_trainvaltest.csv"))
        job = (
            "kcat.csv", f"https://api.github.com/repos/maranasgroup/CatPred-DB/contents/{item['path']}?ref={tree['sha']}",
            item["size"], item["sha"], "git",
        )
    else:
        if args.dataset == "promelt-train":
            name, size, checksum = "train_promelt_seq.csv", 18790084, "be76c50032a4461b16fcbbdaa1dd4118"
        else:
            name, size, checksum = "test_promelt_seq.csv", 3560559, "f946d430f5a1d09357765e33200c1786"
        url = f"https://zenodo.org/records/20067528/files/{name}?download=1"
        job = (name, url, size, checksum, "md5")
    row = range_snapshot(job, args.workers)
    report_download(row)
    if "errors" in row:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
