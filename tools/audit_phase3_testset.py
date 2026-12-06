"""Inventory the immutable experimental test archive without extracting executables."""

import argparse
from collections import Counter
import csv
from hashlib import file_digest
from io import BytesIO, TextIOWrapper
import json
from pathlib import Path, PurePosixPath
import shutil
from zipfile import BadZipFile, ZipFile

from enzyme_miner.sources import ROOT, write_json
from tools.phase3_ablation import write_csv


INPUT = ROOT / "output/测试集.zip"


def schema(bundle, info, row):
    suffix = PurePosixPath(info.filename).suffix.lower()
    if suffix in {".csv", ".tsv"}:
        with bundle.open(info) as stream:
            text = TextIOWrapper(stream, encoding="utf-8-sig", errors="replace", newline="")
            head = next((line for line in text if line.strip() and not line.startswith("#")), "")
            sep = "\t" if suffix == ".tsv" else max((",", ";", "\t"), key=head.count)
            columns = next(csv.reader([head], delimiter=sep))
            row["header"] = json.dumps(columns, ensure_ascii=False)
            row["tabular_rows"] = sum(bool(values) for values in csv.reader(text, delimiter=sep))
            row["delimiter"] = sep
    elif suffix == ".xlsx":
        from openpyxl import load_workbook

        book = load_workbook(BytesIO(bundle.read(info)), read_only=True, data_only=True)
        row["sheet_dimensions"] = json.dumps({sheet.title: [sheet.max_row, sheet.max_column] for sheet in book}, ensure_ascii=False)
        book.close()
    elif suffix == ".xls":
        import xlrd

        book = xlrd.open_workbook(file_contents=bundle.read(info), on_demand=True)
        row["sheet_dimensions"] = json.dumps({sheet.name: [sheet.nrows, sheet.ncols] for sheet in book.sheets()}, ensure_ascii=False)
        book.release_resources()
    elif suffix == ".fasta" or info.filename.lower().endswith(".fasta.txt"):
        with bundle.open(info) as stream:
            row["fasta_headers"] = sum(line.startswith(b">") for line in stream)
    elif suffix == ".md":
        row["document_lines"] = len(bundle.read(info).decode("utf-8-sig", errors="replace").splitlines())
    elif suffix == ".json" and info.file_size < 50_000_000:
        value = json.loads(bundle.read(info))
        row["top_level_json"] = json.dumps(list(value) if isinstance(value, dict) else {"array_length": len(value)}, ensure_ascii=False)


def files(bundle, prefix=""):
    for info in bundle.infolist():
        if info.is_dir():
            continue
        with bundle.open(info) as stream:
            checksum = file_digest(stream, "sha256").hexdigest()
        row = {"path": prefix+info.filename, "bytes": info.file_size, "sha256": checksum, "inspection": "byte_verified"}
        if PurePosixPath(info.filename).name.startswith("._"):
            row["inspection"] = "appledouble_metadata"
            yield row
            continue
        try:
            schema(bundle, info, row)
        except (ImportError, UnicodeError, ValueError, KeyError, csv.Error, BadZipFile) as error:
            row["inspection"] = f"schema_unavailable: {type(error).__name__}: {error}"
        yield row
        if info.filename.lower().endswith(".zip"):
            with ZipFile(BytesIO(bundle.read(info))) as nested:
                yield from files(nested, prefix+info.filename+"!/")


def run(source, root):
    out = root / "testset_audit"
    out.mkdir(parents=True, exist_ok=True)
    frozen = out / "测试集.zip"
    with source.open("rb") as stream:
        expected = file_digest(stream, "sha256").hexdigest()
    if not frozen.exists():
        shutil.copyfile(source, frozen)
    with frozen.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError("The experimental testset copy differs from the original")
    with ZipFile(frozen) as bundle:
        raw_metadata = {name: bundle.read(name) for name in ("README.md", "来源与覆盖.tsv", "文件清单.tsv", "4.2_已有实验子集.tsv")}
        inventory = list(files(bundle))
    for name, data in raw_metadata.items():
        (out / name).write_bytes(data)
    sources = list(csv.DictReader(raw_metadata["来源与覆盖.tsv"].decode("utf-8-sig").splitlines(), delimiter="\t"))
    if len(sources) != 20 or len({row["编号"] for row in sources}) != 20:
        raise ValueError("Unexpected number of declared experimental data sources")
    directories = Counter(row["path"].split("/", 1)[0] for row in inventory if "!/" not in row["path"])
    nested = Counter(row["path"].split("/", 1)[0] for row in inventory if "!/" in row["path"])
    unresolved = Counter(row["path"].split("/", 1)[0] for row in inventory if row["inspection"].startswith("schema_unavailable"))
    manifest = [{"dataset_id": row["编号"], "name": row["数据集"], "directory": row["目录"],
                 "declared_coverage": row["收录范围"], "source": row["原始来源"],
                 "files": directories[row["目录"]], "nested_files": nested[row["目录"]],
                 "schema_errors": unresolved[row["目录"]], "inventory_status": "verified",
                 "label_status": "awaiting_dataset_specific_normalization"} for row in sources]
    write_csv(out / "archive_inventory.csv", inventory)
    write_csv(out / "dataset_manifest.csv", manifest)
    write_json(out / "archive_receipt.json", {"sha256": expected, "bytes": source.stat().st_size,
               "dataset_count": len(manifest), "outer_files": sum(directories.values()),
               "nested_files": sum(nested.values()), "copy_verified": True})
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=INPUT)
    parser.add_argument("--output", type=Path, default=ROOT / "results/phase3_ablation_final")
    args = parser.parse_args()
    for row in run(args.archive, args.output):
        print(row["dataset_id"], row["files"], row["nested_files"], row["schema_errors"], flush=True)


if __name__ == "__main__":
    main()
