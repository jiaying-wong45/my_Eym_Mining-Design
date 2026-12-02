"""Retrieve the immutable public EzHit training CSV archive for an exposure audit."""

import argparse
import hashlib
import shutil
import tarfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.request import ProxyHandler, Request, build_opener
from uuid import uuid4

from .screening_assets import DEFAULT_DIR
from .sources import https_proxy


RECORD = "https://zenodo.org/records/20278478"
URL = f"{RECORD}/files/csv.tar.gz?download=1"
SIZE = 926141442
MD5 = "93c2bf36a8575c8a16deab793682f463"
BLOCK = 8 * 1024 * 1024
DEFAULT_ARCHIVE = DEFAULT_DIR / "training" / "csv.tar.gz"


def verify_archive(path):
    if path.stat().st_size != SIZE:
        raise ValueError("Training archive length differs from the versioned Zenodo record")
    with path.open("rb") as handle:
        checksum = hashlib.file_digest(handle, "md5").hexdigest()
    if checksum != MD5:
        raise ValueError("Training archive differs from the versioned Zenodo record")


def fetch_archive(destination, workers=4):
    if destination.is_file():
        verify_archive(destination)
        return
    parts = destination.with_name(destination.name + ".ranges")
    parts.mkdir(parents=True, exist_ok=True)
    proxy = https_proxy()

    def download(start):
        stop = min(start + BLOCK, SIZE) - 1
        part = parts / str(start)
        if part.is_file() and part.stat().st_size == stop - start + 1:
            return part
        temporary = part.with_name(f".{part.name}.{uuid4().hex}.part")
        try:
            for attempt in range(4):
                try:
                    # Keep concurrent Range requests distinct in HTTP intermediary caches.
                    request = Request(f"{URL}&range={start}-{stop}&attempt={attempt}", headers={
                        "Range": f"bytes={start}-{stop}", "User-Agent": "enzyme-miner-training-audit/1.0"
                    })
                    opener = build_opener(ProxyHandler({"https": proxy} if proxy else {}))
                    with opener.open(request, timeout=45) as response, temporary.open("wb") as handle:
                        if response.headers.get("Content-Range") != f"bytes {start}-{stop}/{SIZE}":
                            raise OSError("Unexpected training archive response range")
                        shutil.copyfileobj(response, handle)
                    if temporary.stat().st_size != stop - start + 1:
                        raise OSError("Truncated training archive response")
                    temporary.replace(part)
                    return part
                except OSError:
                    if attempt == 3:
                        raise
        finally:
            temporary.unlink(missing_ok=True)

    temporary = destination.with_name(f".{destination.name}.{uuid4().hex}.part")
    try:
        starts = range(0, SIZE, BLOCK)
        with ThreadPoolExecutor(workers) as pool:
            downloads = [pool.submit(download, start) for start in starts]
            for index, future in enumerate(as_completed(downloads), 1):
                future.result()
                if index % 16 == 0 or index == len(starts):
                    print(f"[EzHit training archive] {index}/{len(starts)} byte ranges ready", flush=True)
        with temporary.open("wb") as handle:
            for start in starts:
                path = parts / str(start)
                with path.open("rb") as block:
                    shutil.copyfileobj(block, handle)
        verify_archive(temporary)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=4)
    parser.add_argument("--list-csv", action="store_true", help="List CSV members without extracting their contents")
    args = parser.parse_args()
    try:
        if args.fetch:
            fetch_archive(args.archive, args.workers)
        else:
            verify_archive(args.archive)
        if args.list_csv:
            with tarfile.open(args.archive, mode="r|gz") as bundle:
                for member in bundle:
                    if member.isfile() and member.name.lower().endswith(".csv"):
                        print(f"{member.name}\t{member.size}")
    except (OSError, ValueError, tarfile.TarError) as error:
        parser.error(str(error))
    print(f"Verified EzHit training archive: {args.archive}")


if __name__ == "__main__":
    main()
