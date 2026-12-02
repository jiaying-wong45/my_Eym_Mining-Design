"""Prepare pinned upstream EzHit inference assets for the screening replay."""

import argparse
import shutil
from collections import namedtuple
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import ProxyHandler, Request, build_opener
from uuid import uuid4

from .sources import ROOT, digest, download_through_proxy, https_proxy


DEFAULT_DIR = ROOT / "data" / "tools" / "ezhit"
REVISIONS = {"code": "fc8f7db48548d4b7ab2874e48db476020dc28516",
             "weights": "bdf191340a19aef46d92b641508915e0fa29b6e0",
             "prott5": "94a6abc029ae13029317b140b7424e012bf8dfbf"}
CHECKPOINTS = {
    f"checkpoints/binarycls_best_val_seed{seed}.pt": sha for seed, sha in enumerate((
        "ff3a145bccfd4f7066475cfdc4f3b9f3342d0ffa7e46f83c9bb9f56cac0aecf7",
        "d6f81ea11b1d73acb6bf0cf0473785737958b49bc0b9f002d06c16af58eb1dad",
        "0a2d6ceafe3ed5726e9a26749b30cca495be9aae983828c6526fbf5086b22c86",
        "097cbf7d66b1ad9624726e47fbe0b410e28b943a1c7eb7a4041d635eeec01b60",
        "76db6b5eb71837e39913fb1c11bd37a0a9cf6d5a8a9e45d4881eda35d58be4eb",
    ), 40)
}
SOURCE = {"predict.py": "a809b35425fbcf0b35f6c8a691a3ba5b46dc07ffb53ca7e67d2784fb9d086013",
          "kan.py": "3ce0cce6b0fb52b855b908e2ddc10da739f026ae2ffcd7daa448d92d15f99cf2"}
ENCODER = {
    "config.json": "c93cc8c31433fb062cad1825a9c16cde962a2015c8a3b10cfdc5f76a85128db3",
    "special_tokens_map.json": "a4b8dfd3d9a75b0f6f9ddbcb52b147c7377f08aa9310e182829cda2a55684334",
    "spiece.model": "74da7b4afcde53faa570114b530c726135bdfcdb813dec3abfb27f9d44db7324",
    "tokenizer_config.json": "d3adf2fb21d1242b5c0b72602f02ce5b0c43f767c0f957e3b57a67b2f93bf4f2",
    "pytorch_model.bin": "7f51ba885541c7dc569d46b796af57cc7a2ba7945107dced4f19d1b5ec091157",
}
ENCODER_BYTES = 2416373051
CHUNK = 8 * 1024 * 1024
Asset = namedtuple("Asset", "name url sha256")
ASSETS = (
    *(Asset(name, f"https://raw.githubusercontent.com/ld139/EzHit/{REVISIONS['code']}/{name}", sha)
      for name, sha in SOURCE.items()),
    *(Asset(name, f"https://huggingface.co/deanluo/EzHit/resolve/{REVISIONS['weights']}/{name}", sha)
      for name, sha in CHECKPOINTS.items()),
    *(Asset(f"prott5/{name}",
            f"https://huggingface.co/Rostlab/prot_t5_xl_half_uniref50-enc/resolve/{REVISIONS['prott5']}/{name}", sha)
      for name, sha in ENCODER.items()),
)


def encoder_download(url, output, workers, request_bytes):
    ranges = output.parent / "ranges"
    ranges.mkdir(exist_ok=True)
    proxy = https_proxy()
    starts = range(0, ENCODER_BYTES, CHUNK)
    attempt_id = uuid4().hex[:10]

    def fetch_range(start, end):
        size = end - start + 1
        for attempt in range(4):
            try:
                query = "download=true" if attempt == 0 else f"chunk={start}-{end}&retry={attempt}&run={attempt_id}"
                req = Request(f"{url}?{query}", headers={"Range": f"bytes={start}-{end}"})
                opener = build_opener(ProxyHandler({"https": proxy} if proxy else {}))
                with opener.open(req, timeout=40) as response:
                    if response.headers.get("Content-Range") != f"bytes {start}-{end}/{ENCODER_BYTES}":
                        raise OSError("server returned an unexpected byte range")
                    content = response.read(size)
                if len(content) != size:
                    raise OSError("partial response")
                return content
            except OSError as error:
                failure = error
        raise OSError(f"Encoder bytes {start}–{end}: {failure}")

    def download(start):
        part = ranges / str(start)
        end = min(start + CHUNK, ENCODER_BYTES)
        if part.is_file() and part.stat().st_size == end - start:
            return part
        temp = ranges / f".{start}.{uuid4().hex}.part"
        try:
            with temp.open("wb") as handle:
                for offset in range(start, end, request_bytes):
                    handle.write(fetch_range(offset, min(offset + request_bytes, end) - 1))
            temp.replace(part)
        finally:
            temp.unlink(missing_ok=True)
        return part

    with ThreadPoolExecutor(max_workers=workers) as pool, output.open("wb") as handle:
        for part in pool.map(download, starts):
            with part.open("rb") as source:
                shutil.copyfileobj(source, handle)


def verify_assets(folder, *, download=False, workers=8, request_bytes=CHUNK):
    for asset in ASSETS:
        path = folder / asset.name
        if path.is_file() and digest(path) == asset.sha256:
            continue
        if not download:
            raise ValueError(f"Missing or invalid pinned EzHit asset: {asset.name}")
        path.parent.mkdir(parents=True, exist_ok=True)
        output = path.with_name(f".{path.name}.{uuid4().hex}.part")
        try:
            if asset.name.endswith("/pytorch_model.bin"):
                encoder_download(asset.url, output, workers, request_bytes)
            else:
                download_through_proxy(asset.url + "?download=true", output, "*/*", 300, https_proxy())
            if digest(output) != asset.sha256:
                raise ValueError(f"Checksum mismatch for downloaded {asset.name}")
            output.replace(path)
        finally:
            output.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=DEFAULT_DIR)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(1, 17), default=8)
    parser.add_argument("--range-mib", type=int, choices=(1, 2, 4, 8), default=8,
                        help="Use smaller HTTP requests if the connection truncates large byte ranges")
    args = parser.parse_args()
    try:
        verify_assets(args.directory, download=args.download, workers=args.workers, request_bytes=args.range_mib * 1024**2)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"{len(ASSETS)} pinned EzHit files verified")


if __name__ == "__main__":
    main()
