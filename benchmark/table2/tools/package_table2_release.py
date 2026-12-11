"""Build separate Table 2 data and complete updated source ZIP64 releases."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
from copy import copy
from hashlib import sha256
import io
import json
import os
from pathlib import Path, PurePosixPath
from shutil import copyfileobj
from time import localtime
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo
from zlib import crc32


BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[1]
ORIGINAL = "my_Eym_Mining-Design-main.zip"
PROJECT = "my_Eym_Mining-Design-main"
ARCHIVES = (ORIGINAL, "D02-D03_EnzymeCAGE_dataset.zip", "D04_ESIBank_BRENDA_benchmark_tables.zip", "ReactZyme.zip", "测试集.zip")
DATA = ROOT / "EnzLoop_Table2_Data_Results.zip"
RECOVERY = ROOT / "EnzLoop_Table2_R7_Adaptive_Update.zip"
SOURCE = ROOT / "my_Eym_Mining-Design-main_updated.zip"
REPORTS = ("TABLE2_RETRIEVAL_BENCHMARK.md", "TABLE2_RETRIEVAL_ABLATION.md")
CHUNK = 4 * 1024 * 1024
SKIP_DIRS = {"__pycache__", ".git", "tmp", "esmc_cache", "esmc_cache_cuda", "hf_cache", "fp32_weights", ".cache"}
STORE = {".gz", ".zip", ".pt", ".pth", ".bin", ".safetensors", ".npz", ".npy", ".whl"}


def regular_files(directory, skip_dirs=SKIP_DIRS):
    for base, dirs, files in os.walk(directory):
        dirs[:] = sorted(name for name in dirs if name not in skip_dirs and not name.endswith(".parts"))
        for name in sorted(files):
            if name.endswith((".tmp", ".part", ".lock", ".pyc")) or name.startswith(".fuse_hidden"):
                continue
            path = Path(base) / name
            if path.is_file() and not path.is_symlink():
                yield path


def hashes(stream, sink=None):
    sha, crc, count = sha256(), 0, 0
    while block := stream.read(CHUNK):
        sha.update(block)
        crc = crc32(block, crc)
        count += len(block)
        if sink is not None:
            sink.write(block)
    return sha.hexdigest(), crc, count


def index_originals(stack):
    index = defaultdict(lambda: defaultdict(list))
    for filename in ARCHIVES:
        archive = stack.enter_context(ZipFile(ROOT / filename))
        for member in archive.infolist():
            if not member.is_dir():
                index[member.file_size][member.CRC].append((archive, member))
    return index


def original_duplicate(path, size, original, cached):
    if size not in original:
        return None
    with path.open("rb") as source:
        digest, crc, _ = hashes(source)
    for archive, member in original[size].get(crc, ()):
        key = archive.filename, member.filename
        if key not in cached:
            with archive.open(member) as stream:
                cached[key] = hashes(stream)[0]
        if cached[key] == digest:
            return {"archive": Path(archive.filename).name, "member": member.filename, "sha256": digest}
    return None


def archive_file(out, path, name):
    stat = path.stat()
    info = ZipInfo.from_file(path, name)
    info.compress_type = ZIP_STORED if path.suffix in STORE else ZIP_DEFLATED
    info._compresslevel = 1
    with path.open("rb") as source, out.open(info, "w", force_zip64=stat.st_size >= (1 << 30)) as target:
        sha, crc, count = hashes(source, target)
    if count != stat.st_size or path.stat().st_mtime_ns != stat.st_mtime_ns or info.CRC != crc:
        raise ValueError(f"Input changed during packaging: {path}")
    return {"path": name, "size": count, "sha256": sha}


def bulk_paths():
    yield from regular_files(BASE / "runs", SKIP_DIRS | {"channel_ablation"})
    yield from regular_files(BASE / "data")
    for relative in ("EnzymeCAGE/checkpoints", "EnzymeCAGE/ESMC-600M", "EzHit/checkpoints", "EzHit/ProtT5", "Pfam"):
        yield from regular_files(BASE / "models" / relative)
    # The verified ProtT5 checkpoint is shared with an earlier run and is reached by a symlink here.
    yield BASE / "models/EzHit/ProtT5/pytorch_model.bin"
    yield from sorted((BASE / "models").glob("verified_*.json"))
    yield from sorted((BASE / "tools").glob("*.tar.gz"))
    yield from regular_files(BASE / "tools/mmseqs2-20-ae60e")


def add_data(out, paths, included, excluded):
    def name(path):
        return path.relative_to(ROOT).as_posix()

    hashed = {}
    with ExitStack() as stack:
        originals = index_originals(stack)
        for path in dict.fromkeys(paths):
            relative = name(path)
            duplicate = original_duplicate(path, path.stat().st_size, originals, hashed)
            if duplicate:
                excluded.append({"path": relative, **duplicate})
                continue
            included.append(archive_file(out, path, relative))
            if len(included) % 500 == 0:
                print(f"{len(included)} files added, {out.fp.tell() / 1024**3:.2f} GiB written", flush=True)


def data_bulk():
    pending = DATA.with_suffix(".zip.part")
    included, excluded = [], []
    with ZipFile(pending, "w", allowZip64=True) as out:
        add_data(out, bulk_paths(), included, excluded)
        out.writestr("_bulk_inventory.json", json.dumps({"files": included, "already_in_existing_zips": excluded}, ensure_ascii=False))
    print(f"Bulk ZIP complete: {len(included)} files, {pending.stat().st_size / 1024**3:.2f} GiB", flush=True)


def data_finish():
    pending = DATA.with_suffix(".zip.part")
    with ZipFile(pending, "r") as source:
        bulk = json.loads(source.read("_bulk_inventory.json"))
        if "TABLE2_DATA_INDEX.json" in source.namelist():
            raise ValueError("The staged data ZIP has already been finalized")
    with ZipFile(pending, "a", allowZip64=True) as out:
        files = [*(ROOT / name for name in REPORTS), *regular_files(BASE / "manifests"),
                 *regular_files(BASE / "runs/channel_ablation"),
                 *regular_files(BASE / "models/EnzymeCAGE/code/dataset"),
                 *(BASE / "models/EnzymeCAGE/code/feature/pkgs/rxnmapper").rglob("*.bin")]
        add_data(out, files, bulk["files"], bulk["already_in_existing_zips"])
        out.writestr("TABLE2_DATA_INDEX.json", json.dumps(bulk, ensure_ascii=False, indent=2) + "\n")
    with ZipFile(pending) as archive:
        indexed = {row["path"]: row for row in bulk["files"]}
        expected = {*indexed, "_bulk_inventory.json", "TABLE2_DATA_INDEX.json"}
        if len(archive.namelist()) != len(expected) or set(archive.namelist()) != expected:
            raise ValueError("Result archive content does not match its file inventory")
        for index, (name, metadata) in enumerate(indexed.items(), start=1):
            with archive.open(name) as stream:
                sha, _, size = hashes(stream)
            if (sha, size) != (metadata["sha256"], metadata["size"]):
                raise ValueError(f"Result archive integrity check failed: {name}")
            if index % 1000 == 0:
                print(f"Verified {index}/{len(indexed)} archived files", flush=True)
    pending.replace(DATA)
    print(f"Release data ZIP verified: {len(indexed)} files, {DATA.stat().st_size} bytes", flush=True)


def recovery_inputs():
    yield from ((path.relative_to(ROOT).as_posix(), path) for path in (
        *bulk_paths(), *regular_files(BASE / "manifests"), *regular_files(BASE / "runs/channel_ablation"),
        *regular_files(BASE / "models/EnzymeCAGE/code/dataset"),
        *regular_files(BASE / "models/EzHit/benchmark_runtime"),
        *(BASE / "models/EnzymeCAGE/code/feature/pkgs/rxnmapper").rglob("*.bin"),
        *(BASE / "models").glob("*/source.zip"),
        *(ROOT / name for name in (*REPORTS, "TABLE2_RETRIEVAL_ROUTING.md", "TABLE2_FILE_INDEX.tsv.gz")),
    ))
    source = BASE / "source"
    for path in (*regular_files(source / "results"), *regular_files(source / "output"),
                 *regular_files(source / "data"), *(source / "experiments").glob("*.gz")):
        yield path.relative_to(source).as_posix(), path


def original_project_data(archive, covered):
    for info in archive.infolist():
        if info.is_dir():
            continue
        name = PurePosixPath(info.filename).relative_to(PROJECT)
        if (name.parts[0] not in {"results", "output"}
                and not (name.parts[0] == "experiments" and name.suffix == ".gz")):
            continue
        if name.as_posix() not in covered:
            with archive.open(info) as stream:
                digest, _, _ = hashes(stream)
            yield {"path": name.as_posix(), "archive": ORIGINAL, "member": info.filename, "sha256": digest}


def recovery_bulk():
    """Stage the original inputs and verified benchmark payload for the recovery ZIP."""
    pending = RECOVERY.with_suffix(".zip.part")
    indexed, duplicates = {}, {}
    fresh = dict(recovery_inputs())
    with ExitStack() as stack:
        old = stack.enter_context(ZipFile(DATA))
        previous_index = json.loads(old.read("TABLE2_DATA_INDEX.json"))
        originals = index_originals(stack)
        for row in previous_index["already_in_existing_zips"]:
            if row["path"] not in fresh:
                duplicates[row["path"]] = row
        with ZipFile(pending, "w", allowZip64=True) as out:
            for row in previous_index["files"]:
                name = row["path"]
                info = old.getinfo(name)
                local = fresh.get(name)
                if local is not None:
                    stat = local.stat()
                    date = localtime(stat.st_mtime)[:6]
                    unchanged = stat.st_size == row["size"] and date[:5] == info.date_time[:5] and abs(date[5] - info.date_time[5]) <= 1
                    if not unchanged:
                        continue
                    del fresh[name]
                target = copy(info)
                # The old central directory's ZIP64 offset is not valid in a local file header.
                target.extra = b""
                target._compresslevel = 1
                with old.open(info) as stream, out.open(target, "w", force_zip64=info.file_size >= (1 << 30)) as dest:
                    sha, _, size = hashes(stream, dest)
                if (sha, size) != (row["sha256"], row["size"]):
                    raise ValueError(f"Previous archive contents changed: {name}")
                indexed[name] = row
                if len(indexed) % 500 == 0:
                    print(f"Transferred {len(indexed)} benchmark files, {out.fp.tell() / 1024**3:.2f} GiB", flush=True)

            matched = {}
            for name, path in sorted(fresh.items()):
                duplicate = original_duplicate(path, path.stat().st_size, originals, matched)
                if duplicate:
                    duplicates[name] = {"path": name, **duplicate}
                else:
                    indexed[name] = archive_file(out, path, name)

            original = stack.enter_context(ZipFile(ROOT / ORIGINAL))
            for row in original_project_data(original, indexed.keys() | duplicates.keys()):
                duplicates[row["path"]] = row
            archives = {}
            for filename in ARCHIVES:
                archives[filename] = archive_file(out, ROOT / filename, filename)
                print(f"Embedded original archive: {filename}", flush=True)
    inventory = {"schema": 2, "files": list(indexed.values()), "embedded_original_archives": list(archives.values()),
                 "already_in_existing_zips": list(duplicates.values())}
    RECOVERY.with_suffix(".index.part").write_text(json.dumps(inventory, ensure_ascii=False), encoding="utf-8")
    print(f"Recovery payload staged: {pending.stat().st_size / 1024**3:.2f} GiB", flush=True)


def recovery_finish():
    pending = RECOVERY.with_suffix(".zip.part")
    state = RECOVERY.with_suffix(".index.part")
    inventory = json.loads(state.read_text(encoding="utf-8"))
    wheelhouse = BASE / "wheelhouse"
    if not (wheelhouse / "agent-linux-cp311.lock").is_file():
        raise ValueError("Missing locked offline Agent environment")
    with ZipFile(pending, "a", allowZip64=True) as out:
        for path in (*regular_files(wheelhouse), wheelhouse / "agent-linux-cp311.lock"):
            inventory["files"].append(archive_file(out, path, path.relative_to(ROOT).as_posix()))
        out.writestr("TABLE2_DATA_INDEX.json", json.dumps(inventory, ensure_ascii=False, indent=2) + "\n")
    with ZipFile(pending) as archive:
        entries = inventory["files"] + inventory["embedded_original_archives"]
        expected = {row["path"] for row in entries} | {"TABLE2_DATA_INDEX.json"}
        if len(archive.namelist()) != len(expected) or set(archive.namelist()) != expected:
            raise ValueError("Recovery ZIP does not match its inventory")
        if failed := archive.testzip():
            raise ValueError(f"Recovery ZIP failed CRC verification: {failed}")
    pending.replace(RECOVERY)
    state.unlink()
    print(f"Recovery ZIP verified: {len(inventory['files'])} files, "
          f"{len(inventory['already_in_existing_zips'])} restored from embedded originals, "
          f"{RECOVERY.stat().st_size / 1024**3:.2f} GiB", flush=True)


def recovery_zip():
    recovery_bulk()
    recovery_finish()


def project_source(out):
    source_files = {path.relative_to(BASE / "source").as_posix(): path for path in regular_files(BASE / "source")
                    if path.relative_to(BASE / "source").parts[0] != "results"}
    source_files = {name: path for name, path in source_files.items()
                    if not (name.startswith("experiments/") and path.suffix == ".gz")
                    and not name.startswith("data/agent_multichannel/")}
    with ZipFile(ROOT / ORIGINAL) as old:
        for row in old.infolist():
            if row.is_dir():
                continue
            rel = PurePosixPath(row.filename).relative_to(PROJECT)
            if (rel.parts[0] in {"results", "output"} or
                    (rel.parts[0] == "experiments" and rel.suffix == ".gz") or rel.as_posix() in source_files):
                continue
            with old.open(row) as payload, out.open(row.filename, "w") as stream:
                copyfileobj(payload, stream, CHUNK)
    for relative, path in sorted(source_files.items()):
        archive_file(out, path, f"{PROJECT}/{relative}")


def source_zip():
    pending = SOURCE.with_suffix(".zip.part")
    with ZipFile(pending, "w", compression=ZIP_DEFLATED, compresslevel=3) as out:
        project_source(out)
        bench_scripts = [*sorted(BASE.glob("*.sh")), *sorted((BASE / "tools").glob("*.py")),
                         *sorted((BASE / "tools").glob("*.sh")), BASE / "README.md", BASE / "requirements-ablation.txt"]
        for package in ("EnzymeCAGE", "EzHit"):
            vendor = BASE / "models" / package / "code"
            bench_scripts.extend(path for path in regular_files(vendor) if path.suffix != ".bin"
                                 and path.relative_to(vendor).parts[0] != "dataset")
        for path in bench_scripts:
            archive_file(out, path, f"{PROJECT}/{path.relative_to(ROOT).as_posix()}")
    with ZipFile(pending) as archive:
        if len(archive.namelist()) != len(set(archive.namelist())) or archive.testzip() is not None:
            raise ValueError("Updated source ZIP failed integrity checks")
        for name in ("app.py", "run_agent.py", "benchmark/table2/tools/ablate_retrieval_channels.py", "benchmark/table2/README.md"):
            archive.getinfo(f"{PROJECT}/{name}")
        count = len(archive.namelist())
    pending.replace(SOURCE)
    print(f"Release source ZIP verified: {count} files, {SOURCE.stat().st_size} bytes", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("data-bulk", "data-finish", "source", "recovery", "recovery-bulk", "recovery-finish"))
    args = parser.parse_args()
    {"data-bulk": data_bulk, "data-finish": data_finish, "source": source_zip, "recovery": recovery_zip,
     "recovery-bulk": recovery_bulk, "recovery-finish": recovery_finish}[args.stage]()


if __name__ == "__main__":
    main()
