"""Check data archives, result exports, and training partitions."""

import argparse
import csv
import sqlite3
from collections import Counter
from pathlib import Path

from .pipeline import load_fasta, read_json
from .sources import RAW, ROOT, digest, write_json


def verify_case(folder):
    result = read_json(folder / "result.json")
    candidates = {
        (step["id"], row["accession"]): row
        for step in result["steps"] for row in step["candidates"]
    }
    with (folder / "candidates.csv").open(encoding="utf-8-sig", newline="") as handle:
        table = list(csv.DictReader(handle))
    fasta = load_fasta(folder / "candidates.fasta")
    with sqlite3.connect(folder / "evidence.sqlite") as db:
        sql_ids = set(db.execute("SELECT step, accession FROM candidates"))
    if len(table) != len(candidates) or len(fasta) != len(candidates) or sql_ids != candidates.keys():
        raise ValueError(f"{folder.name} 导出行数或编号不一致。")
    for item in table:
        row = candidates.pop((item["step"], item["accession"]))
        accession = f"{item['step']}|{item['accession']}|{item['evidence']}"
        if fasta.get(accession) != row["sequence"] or int(item["rank"]) != row["rank"]:
            raise ValueError(f"{folder.name} 的序列或排名与 JSON 不一致。")
        if "Viruses" in row.get("lineage", []):
            raise ValueError(f"{folder.name} 存在与案例范围不一致的来源。")
    for step in result["steps"]:
        rows = step["candidates"]
        if step["role"] == "chemical" and rows:
            raise ValueError("自发化学步骤存在酶候选。")
        if [row["rank"] for row in rows] != list(range(1, len(rows) + 1)) or len(rows) > result["limit"]:
            raise ValueError(f"{step['id']} 候选上限或排名不一致。")
    return {
        "candidate_rows": len(table), "evidence": dict(Counter(row["evidence"] for row in table)),
        "ncbi_exact_matches": sum(bool(row["ncbi_exact_sequence"]) for row in table),
        "steps": len(result["steps"]), "reference_benchmark": result["benchmark"],
    }


def verify_models(results):
    output = {}
    for folder in sorted((results / "models").glob("*")):
        if not folder.is_dir() or not (folder / "metrics.json").exists():
            continue
        metrics = read_json(folder / "metrics.json")
        if metrics.get("artifact_sha256") != digest(folder / "model.joblib"):
            raise ValueError(f"{folder.name} 的模型文件校验值不符。")
        if any(digest(RAW / name) != checksum for name, checksum in metrics["sources"].items()):
            raise ValueError(f"{folder.name} 的训练或测试数据与模型记录不一致。")
        with (folder / "split.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        by_split = {
            split: {row["sequence_sha256"] for row in rows if row["split"] == split}
            for split in ("train", "validation", "test")
        }
        if (
            by_split["train"] & by_split["test"]
            or by_split["validation"] & by_split["test"]
            or by_split["train"] & by_split["validation"]
        ):
            raise ValueError(f"{folder.name} 存在跨集合的精确序列重叠。")
        with (folder / "test_predictions.csv").open(encoding="utf-8", newline="") as handle:
            predictions = list(csv.DictReader(handle))
        counts = dict(Counter(row["split"] for row in rows))
        if (
            any(counts.get(split, 0) != metrics[f"n_{split}"] for split in by_split)
            or len(predictions) != metrics["n_test"]
            or {row["sequence_sha256"] for row in predictions} != by_split["test"]
        ):
            raise ValueError(f"{folder.name} 测试集条数与预测文件不一致。")
        output[folder.name] = {"rows": counts, "exact_overlap": 0, "artifact_checksum": "verified"}
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    manifest = read_json(args.out / "data_manifest.json")
    for source in manifest["sources"]:
        if digest(RAW / source["file"]) != source["sha256"]:
            raise ValueError(f"{source['file']} 的数据校验失败。")
    cases = {
        path.name: verify_case(path)
        for path in args.out.iterdir() if path.is_dir() and (path / "result.json").is_file()
    }
    validation = {
        "checksummed_archives": len(manifest["sources"]), "cases": cases,
        "models": verify_models(args.out), "status": "passed",
    }
    write_json(args.out / "verification.json", validation)
    print(f"Verified {len(cases)} case exports and {len(manifest['sources'])} source files.")


if __name__ == "__main__":
    main()
