"""Stage and verify the released EzHit and EnzymeCAGE input files."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path
import shutil
import time
from urllib.error import URLError
from urllib.request import Request, urlopen
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1] / "models"
CHUNK = 16 * 1024 * 1024
HF = "https://huggingface.co"
EZ = f"{HF}/deanluo/EzHit/resolve/main/checkpoints"
T5 = f"{HF}/Rostlab/prot_t5_xl_half_uniref50-enc/resolve/main"
CAGE = f"{HF}/GENTEL-Lab/EnzymeCAGE/resolve/ac96042514a7ae321de2b79f78e746f1a790ef96"
ESMC = f"{HF}/biohub/esmc-600m-2024-12/resolve/e4d83bc7e10fd55c92e598e545f4a76bf04a6e5c/data/weights"
EZ_CHECKSUMS = (
    "ff3a145bccfd4f7066475cfdc4f3b9f3342d0ffa7e46f83c9bb9f56cac0aecf7",
    "d6f81ea11b1d73acb6bf0cf0473785737958b49bc0b9f002d06c16af58eb1dad",
    "0a2d6ceafe3ed5726e9a26749b30cca495be9aae983828c6526fbf5086b22c86",
    "097cbf7d66b1ad9624726e47fbe0b410e28b943a1c7eb7a4041d635eeec01b60",
    "76db6b5eb71837e39913fb1c11bd37a0a9cf6d5a8a9e45d4881eda35d58be4eb",
)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def api_url(url):
    return f"{url}?download=true" if url.startswith(HF) else url


def fetch(url, destination, bounds=None):
    attempt = 0
    while attempt < 4:
        previous_size = destination.stat().st_size if bounds and destination.is_file() else 0
        try:
            headers = {"User-Agent": "EnzLoop-preflight"}
            request_url, mode = url, "wb"
            if bounds:
                start, end, size = bounds
                existing = destination.stat().st_size if destination.is_file() else 0
                if existing == end - start + 1:
                    return
                if existing > end - start + 1:
                    destination.unlink()
                    existing = 0
                first = start + existing
                headers["Range"] = f"bytes={first}-{end}"
                request_url += f"{'&' if '?' in url else '?'}segment={first}"
                mode = "ab"
            with urlopen(Request(request_url, headers=headers), timeout=30) as source:
                if bounds and source.headers.get("Content-Range") != f"bytes {first}-{end}/{size}":
                    raise ValueError("Server returned an unexpected byte range")
                with destination.open(mode) as output:
                    shutil.copyfileobj(source, output, 2**20)
            if bounds and destination.stat().st_size != end - start + 1:
                raise ValueError("Byte range has the wrong length")
            return
        except (URLError, OSError, ValueError, HTTPException):
            current_size = destination.stat().st_size if bounds and destination.is_file() else 0
            attempt = 0 if current_size > previous_size else attempt + 1
            if attempt == 4:
                raise
            time.sleep(attempt + 1)


def download(spec, workers):
    rel, url, size, expected = spec
    target = ROOT / rel
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_file():
        digest = sha256(target)
        if (size is not None and target.stat().st_size != size) or (expected and digest != expected):
            raise ValueError(f"Preexisting asset did not match its release: {rel}")
    else:
        pending = target.with_name(target.name + ".part")
        if size and size > 128 * 1024 * 1024:
            parts = pending.with_name(pending.name + "s")
            parts.mkdir(exist_ok=True)
            chunks = [(start, min(start + CHUNK, size) - 1) for start in range(0, size, CHUNK)]

            def segment(span):
                start, end = span
                piece = parts / str(start)
                if not piece.is_file() or piece.stat().st_size != end - start + 1:
                    fetch(api_url(url), piece, (start, end, size))
                return piece

            with ThreadPoolExecutor(max_workers=workers) as pool, pending.open("wb") as stream:
                for count, piece in enumerate(pool.map(segment, chunks), 1):
                    with piece.open("rb") as block:
                        shutil.copyfileobj(block, stream, 2**20)
                    if count % 24 == 0 or count == len(chunks):
                        print(f"{rel}: {count}/{len(chunks)} verified-length segments", flush=True)
        else:
            fetch(api_url(url), pending)

        digest = sha256(pending)
        if (size is not None and pending.stat().st_size != size) or (expected and digest != expected):
            raise ValueError(f"Asset did not match its release: {rel}")
        if rel.endswith(".zip"):
            with ZipFile(pending) as archive:
                if archive.testzip() is not None:
                    raise ValueError(f"Invalid source archive: {rel}")
        os.replace(pending, target)
        if size and size > 128 * 1024 * 1024:
            shutil.rmtree(parts)
    print(f"{rel}: {target.stat().st_size} bytes, SHA-256 {digest}", flush=True)
    return {"file": str(rel), "source": url, "bytes": target.stat().st_size, "sha256": digest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("checkpoints", "prott5", "esmc", "pfam"))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--esmc-mirror", action="store_true", help="Use the EnzymeCAGE archive's recorded ESM-C mirror")
    args = parser.parse_args()
    group = args.group
    if args.workers < 1:
        parser.error("--workers must be positive")
    if group == "checkpoints":
        assets = []
        for seed, digest in zip(range(40, 45), EZ_CHECKSUMS):
            filename = f"binarycls_best_val_seed{seed}.pt"
            assets.append((f"EzHit/checkpoints/{filename}", f"{EZ}/{filename}", 21095215, digest))
        assets += [
            ("EnzymeCAGE/checkpoints/pretrain/seed_42/epoch_19.pth",
             f"{CAGE}/pretrain/seed_42/epoch_19.pth", 51337093,
             "8ab2bb4bdbde2adff9949bf645daf4292cabe4095273b1022aadc7c292ef24c2"),
            ("EzHit/source.zip", "https://codeload.github.com/ld139/EzHit/zip/fc8f7db48548d4b7ab2874e48db476020dc28516", None, None),
            ("EnzymeCAGE/source.zip", "https://codeload.github.com/GENTEL-lab/EnzymeCAGE/zip/84997aab938d1c93fee21501ddc5325b5a15402d", None, None),
        ]
    elif group == "prott5":
        assets = [(f"EzHit/ProtT5/{name}", f"{T5}/{name}", size, None) for name, size in
                  (("config.json", 656), ("special_tokens_map.json", 1787),
                   ("spiece.model", 237990), ("tokenizer_config.json", 25))]
        assets.append(("EzHit/ProtT5/pytorch_model.bin", f"{T5}/pytorch_model.bin", 2416373051,
                       "7f51ba885541c7dc569d46b796af57cc7a2ba7945107dced4f19d1b5ec091157"))
    elif group == "esmc":
        filename = "esmc_600m_2024_12_v0.pth"
        source = ESMC.replace(HF, "https://hf-mirror.com") if args.esmc_mirror else ESMC
        assets = [(f"EnzymeCAGE/ESMC-600M/{filename}", f"{source}/{filename}", 2300275866,
                   "8ef856e1a237ee3f995442df997a962e70057faadecf38fc0c8561bd3c2f4324")]
    else:
        assets = [("Pfam/39.0/Pfam-A.hmm.gz",
                   "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0/Pfam-A.hmm.gz", 658389433,
                   "277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e")]
    with ThreadPoolExecutor(max_workers=min(args.workers, len(assets))) as pool:
        receipts = list(pool.map(lambda spec: download(spec, args.workers), assets))
    (ROOT / f"verified_{group}.json").write_text(json.dumps(receipts, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
