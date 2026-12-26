"""Scan every HMM in a pinned Pfam-A release against a complete frozen protein library."""

import argparse
import gzip
from hashlib import file_digest, sha256
from itertools import batched
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import perf_counter


PFAM_VERSION = "39.0"
PFAM_COUNT = 53275
PFAM_BYTES = 658389433
PFAM_MD5 = "743b20dde4c846dfd67ef30913a4c7b3"
PFAM_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"


def checksum(path, algorithm="sha256"):
    with path.open("rb") as handle:
        return file_digest(handle, algorithm).hexdigest()


def write(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def progress(count, total, phase):
    if destination := os.environ.get("CCI_PROGRESS_FILE"):
        write(Path(destination), {"completed": count, "total": total, "message": phase})


def fetch_pfam(cache, *, require_cached=False):
    target = cache / f"Pfam-A-{PFAM_VERSION}-{PFAM_MD5}.hmm.gz"
    if target.is_file():
        if target.stat().st_size == PFAM_BYTES and checksum(target, "md5") == PFAM_MD5:
            return target
        raise ValueError("Cached Pfam-A archive does not match the official release size and checksum")
    if require_cached:
        raise FileNotFoundError(f"The complete official Pfam-A archive is required at {target}")
    partial = target.with_suffix(".gz.part")
    progress(partial.stat().st_size if partial.exists() else 0, PFAM_BYTES,
             "Downloading the Pfam-A archive (bytes; HMM scan follows checksum verification)")
    subprocess.run(["curl", "--fail", "--location", "--retry", "4", "--retry-delay", "2", "--continue-at", "-",
                    "--output", str(partial), PFAM_URL], check=True)
    if partial.stat().st_size != PFAM_BYTES or checksum(partial, "md5") != PFAM_MD5:
        raise ValueError("Pfam-A archive does not match the official release checksum")
    partial.replace(target)
    return target


def load_targets(path, easel):
    with gzip.open(path, "rb") as handle:
        payload = handle.read()
    library = json.loads(payload)
    if not (library.get("complete") and library.get("proteins")):
        raise ValueError("Pfam scan requires a complete frozen protein library")
    alphabet = easel.Alphabet.amino()
    sequences = easel.DigitalSequenceBlock(alphabet)
    for key, protein in sorted(library["proteins"].items()):
        sequence = protein["sequence"]
        if key != sha256(sequence.encode("ascii")).hexdigest() or len(sequence) != protein["length"]:
            raise ValueError(f"Invalid sequence checksum or length for {key}")
        sequences.append(easel.TextSequence(name=key.encode("ascii"), sequence=sequence).digitize(alphabet))
    return sequences, sha256(payload).hexdigest()


def decode(value):
    return value.decode("ascii") if isinstance(value, bytes) else value


def scan_batch(hmmer, profiles, proteins, threads, destination):
    temporary = destination.with_suffix(".tmp")
    counts = {"sequence_hits": 0, "domains": 0}
    with gzip.open(temporary, "wt", encoding="utf-8", compresslevel=5) as stream:
        for profile, hits in zip(profiles, hmmer.hmmsearch(profiles, proteins, cpus=threads, bit_cutoffs="gathering"), strict=True):
            accession = decode(profile.accession)
            for hit in hits:
                if not hit.included:
                    continue
                counts["sequence_hits"] += 1
                for domain in hit.domains:
                    if not domain.included:
                        continue
                    alignment = domain.alignment
                    stream.write(json.dumps({"sequence_id": decode(hit.name), "profile": accession,
                                             "profile_name": decode(profile.name), "profile_length": int(profile.M),
                                             "start": alignment.target_from, "end": alignment.target_to,
                                             "hmm_start": alignment.hmm_from, "hmm_end": alignment.hmm_to,
                                             "sequence_bitscore": hit.score, "sequence_evalue": hit.evalue,
                                             "bitscore": domain.score, "independent_evalue": domain.i_evalue,
                                             "conditional_evalue": domain.c_evalue, "evidence": "pfam_family_domain"},
                                            separators=(",", ":"), allow_nan=False) + "\n")
                    counts["domains"] += 1
    temporary.replace(destination)
    return counts


def run(args):
    if min(args.threads, args.batch_size) < 1:
        raise ValueError("Threads and batch size must be positive")
    args.cache.mkdir(parents=True, exist_ok=True)
    if args.dependencies:
        sys.path.insert(0, str(args.dependencies.resolve()))
    import pyhmmer
    from pyhmmer import easel, hmmer, plan7

    progress(0, PFAM_COUNT, "Verifying the complete official Pfam-A archive")
    archive = fetch_pfam(getattr(args,"archive_cache",args.cache), require_cached=args.require_cached_archive)
    proteins, library_hash = load_targets(args.library, easel)
    key = sha256(f"v1:{library_hash}:{PFAM_MD5}:{pyhmmer.__version__}:{args.batch_size}".encode()).hexdigest()
    saves = args.cache / key
    saves.mkdir(exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    scanned, seen, manifests, batches = 0, set(), [], []
    started = perf_counter()
    with gzip.open(archive, "rb") as archive_stream, plan7.HMMFile(archive_stream) as profiles:
        for number, batch in enumerate(batched(profiles, args.batch_size), 1):
            accessions = [decode(profile.accession) for profile in batch]
            if not all(accessions) or len(set(accessions)) != len(accessions) or seen.intersection(accessions):
                raise ValueError("Duplicated or unlabelled Pfam profile")
            seen.update(accessions)
            signature = sha256("\n".join(accessions).encode()).hexdigest()
            path = saves / f"{number:04d}.jsonl.gz"
            receipt = saves / f"{number:04d}.json"
            record = json.loads(receipt.read_text(encoding="utf-8")) if receipt.is_file() else None
            cached = bool(record and path.is_file() and record["profile_sha256"] == signature and
                          record["domains_sha256"] == checksum(path))
            if not cached:
                batch_start = perf_counter()
                stats = scan_batch(hmmer, batch, proteins, args.threads, path)
                record = {"profile_sha256": signature, "domains_sha256": checksum(path), "profiles": len(batch),
                          "first_accession": accessions[0], "last_accession": accessions[-1], "stats": stats,
                          "seconds": perf_counter() - batch_start}
                write(receipt, record)
            manifests.append({**record, "batch": number, "cache_hit": cached})
            batches.append(path)
            scanned += len(batch)
            progress(scanned, PFAM_COUNT, "Full-library HMMER profile batches")
            print(f"Pfam-A {scanned}/{PFAM_COUNT} profiles against {len(proteins)} sequences", flush=True)
    if scanned != PFAM_COUNT:
        raise ValueError(f"The pinned Pfam release contains {scanned} parsed profiles, expected {PFAM_COUNT}")
    combined = args.output / "domains.jsonl.gz"
    with combined.open("wb") as output:
        for chunk in batches:
            with chunk.open("rb") as stream:
                shutil.copyfileobj(stream, output)
    batches_file = args.output / "batches.json"
    write(batches_file, manifests)
    write(args.output / "status.json", {"complete": True, "profiles": scanned, "proteins": len(proteins),
          "domains": sum(record["stats"]["domains"] for record in manifests), "pfam_version": PFAM_VERSION,
          "pfam_url": PFAM_URL, "pfam_md5": PFAM_MD5, "pfam_sha256": checksum(archive),
          "library_sha256": library_hash, "pyhmmer_version": pyhmmer.__version__, "threads": args.threads,
          "thresholds": "Pfam gathering cutoffs", "evidence_type": "family_domain",
          "wall_seconds": perf_counter() - started,
          "files_sha256": {combined.name: checksum(combined), batches_file.name: checksum(batches_file)}})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--require-cached-archive", action="store_true",
                        help="Require a fully verified pre-staged archive before starting any scan.")
    parser.add_argument("--dependencies", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--batch-size", type=int, default=256)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
