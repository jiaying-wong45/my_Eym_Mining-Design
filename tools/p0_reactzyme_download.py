"""Download a pinned ReactZyme release with validated HTTP byte ranges."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
import json
from pathlib import Path
import re
import shutil
import subprocess

from tools.p0_public_benchmarks import ARCHIVES


FOLDER = ARCHIVES / "ReactZyme"
BLOCK = 2 * 1024 * 1024
PRIORITY = ("time_split.zip", "enzyme_smi_split.zip", "reaction_smi_split.zip")
CONTENT_RANGE = re.compile(r"^content-range:\s*bytes (\d+)-(\d+)/(\d+)", re.I | re.M)


def valid(path, record):
    if not path.is_file() or path.stat().st_size != record["size"]:
        return False
    with path.open("rb") as stream:
        return file_digest(stream, "md5").hexdigest() == record["checksum"].removeprefix("md5:")


def fetch_block(job):
    name, bounds, total, target = job
    start, end = bounds
    expected = end - start
    urls = (f"https://zenodo.org/records/13635807/files/{name}",
            f"https://zenodo.org/records/11494913/files/{name}?download=1",
            f"https://zenodo.org/api/records/13635807/files/{name}/content")
    partial = target.with_suffix(".incoming")
    headers = target.with_suffix(".headers")
    for attempt in range(5):
        current_size = target.stat().st_size if target.is_file() else 0
        if current_size == expected:
            return target
        if current_size > expected:
            raise ValueError(f"Invalid stored block length for {target.name}")
        offset = start + current_size
        partial.unlink(missing_ok=True)
        headers.unlink(missing_ok=True)
        subprocess.run(["curl.exe", "-fLsS", "--connect-timeout", "12", "--max-time", "100",
                        "--speed-time", "15", "--speed-limit", "1024", "--max-filesize", str(end - offset),
                        "--range", f"{offset}-{end - 1}", "--dump-header", str(headers),
                        "-o", str(partial), urls[attempt % len(urls)]], capture_output=True)
        if not headers.is_file() or not partial.is_file():
            continue
        ranges = CONTENT_RANGE.findall(headers.read_text(encoding="latin1"))
        if not ranges or tuple(map(int, ranges[-1])) != (offset, end - 1, total):
            continue
        if not 0 < partial.stat().st_size <= end - offset:
            continue
        with target.open("ab") as stream, partial.open("rb") as source:
            shutil.copyfileobj(source, stream)
        partial.unlink()
    return target if target.is_file() and target.stat().st_size == expected else None


def download(record, workers):
    name, total = record["key"], record["size"]
    if Path(name).name != name:
        raise ValueError("The record contains an unexpected filename")
    final = FOLDER / name
    if valid(final, record):
        print(f"{name}: verified existing file", flush=True)
        return True
    parts = FOLDER / "ranges" / name
    parts.mkdir(parents=True, exist_ok=True)
    jobs = [(name, (offset, min(total, offset + BLOCK)), total, parts / f"{offset:012}.block")
            for offset in range(0, total, BLOCK)]
    prefix = final.with_name(final.name + ".part")
    if prefix.is_file():
        with prefix.open("rb") as stream:
            for _, (start, end), _, path in jobs:
                if end > prefix.stat().st_size:
                    break
                if not path.exists():
                    stream.seek(start)
                    path.write_bytes(stream.read(end - start))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        complete = list(pool.map(fetch_block, jobs))
    if any(item is None for item in complete):
        print(f"{name}: {sum(item is not None for item in complete)}/{len(jobs)} ranges complete", flush=True)
        return False
    assembled = final.with_name(final.name + ".assembling")
    with assembled.open("wb") as stream:
        for path in complete:
            with path.open("rb") as part:
                shutil.copyfileobj(part, stream)
    if not valid(assembled, record):
        raise ValueError(f"Publisher MD5 does not match assembled {name}")
    assembled.replace(final)
    print(f"{name}: publisher MD5 verified", flush=True)
    return True


if __name__ == "__main__":
    FOLDER.mkdir(parents=True, exist_ok=True)
    manifest = FOLDER / "zenodo-13635807.json"
    if not manifest.is_file():
        downloaded = manifest.with_suffix(".json.part")
        subprocess.run(["curl.exe", "-fLsS", "--connect-timeout", "10", "--max-time", "45",
                        "-o", str(downloaded), "https://zenodo.org/api/records/13635807"], check=True)
        if json.loads(downloaded.read_bytes())["id"] != 13635807:
            raise ValueError("Unexpected Zenodo record")
        downloaded.replace(manifest)
    index = json.loads(manifest.read_bytes())
    specs = {entry["key"]: entry for entry in index["files"]}
    names = (*PRIORITY, *sorted(specs.keys() - set(PRIORITY)))
    results = [download(specs[name], workers=8) for name in names]
    raise SystemExit(0 if all(results) else 1)
