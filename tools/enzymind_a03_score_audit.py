"""Audit recorded A03 EzHit scores without loading a model."""

import argparse
import csv
from collections import defaultdict
import gzip
from hashlib import sha256
import io
import json
from itertools import groupby
from math import exp
from pathlib import Path
from statistics import correlation, mean, median
import tarfile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "results/phase3_ablation_final/fixed_a03_li"
NATIVE = ROOT / "results/ezhit_agent_runs/phase3-assay-a03-li-transaminase"
PREP = ROOT / "benchmark/table2/runs/gpu_preparation/R4/A03"
R4 = ROOT / "benchmark/table2/runs/gpu_formal/R4/A03"
OUT = ROOT / "results/EnzyMind_minimum_loop/model_integration"
QUERIES = {1: "l_alanine_transamination", 2: "l_valine_transamination", 14: "l_aspartate_transamination"}


def checked(condition, description):
    if not condition:
        raise ValueError(description)


def digest(data):
    return sha256(data).hexdigest()


def csv_rows(data, delimiter=","):
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter=delimiter)


def ranks(values):
    result = [0] * len(values)
    position = 0
    for _, entries in groupby(sorted(enumerate(values), key=lambda item: item[1]), key=lambda item: item[1]):
        tied = list(entries)
        for index, _ in tied:
            result[index] = position + (len(tied) + 1) / 2
        position += len(tied)
    return result


def differences(first, second):
    deltas = [abs(x - y) for x, y in zip(first, second, strict=True)]
    return {"mae": mean(deltas), "max_abs_difference": max(deltas),
            "spearman": correlation(ranks(first), ranks(second))}


def checked_assets(archive, expected):
    names = {Path(key).name: value for key, value in expected.items()
             if key in {"predict.py", "kan.py"} or key.startswith("checkpoints/")}
    found = {}
    with tarfile.open(archive, "r|gz", bufsize=1024 * 1024) as stream:
        for member in stream:
            name = Path(member.name).name
            if member.isfile() and name in names and (
                "/source/EzHit-HEAD/" in member.name or "/weights/" in member.name
            ):
                checked(name not in found, f"Duplicate packaged asset: {name}")
                found[name] = digest(stream.extractfile(member).read())
                checked(found[name] == names[name], f"Packaged asset differs: {name}")
            if found.keys() == names.keys():
                break
    checked(found.keys() == names.keys(), "Missing packaged source or checkpoint")
    return found


def join_enzymind(wide, observations):
    anchor = {(int(row["workbook_column"]) - 3, row["accession"]): row for row in csv_rows(observations)}
    checked(len(anchor) == 75, "Expected 75 original observations")
    result = defaultdict(dict)
    for row in csv_rows(gzip.decompress(wide)):
        group = int(row["group"])
        if row["subtask"] != "binary_activity" or group not in QUERIES:
            continue
        original = anchor[group, row["sample_id"].split(":")[2]]
        full = original["sequence_sha256"]
        label = int(float(row["label_binary"]))
        matched = result[QUERIES[group]]
        checked(original["assay_id"] == QUERIES[group] and full.startswith(row["sequence_hash"])
                and label == int(original["goldman_binary"]) and full not in matched,
                f"A03 observation identity differs: {row['sample_id']}")
        matched[full] = float(row["EzHit"]), label
    checked(result.keys() == set(QUERIES.values()) and all(len(group) == 25 for group in result.values()),
            "Expected three 25-candidate groups")
    return result


def table2(config):
    input_contract = (R4 / "input_contract.json").read_bytes()
    contract = json.loads(input_contract)
    names = ("proteins.json.gz", "queries.json.gz", "pools.json.gz")
    inputs = [(PREP / name).read_bytes() for name in names]
    checked(all(digest(item) == contract[name] for name, item in zip(names, inputs, strict=True)),
            "Table 2 archived input digest differs")
    checked(all(config["assets"][name] == value for name, value in contract["checkpoints"].items())
            and config["assets"]["prott5/pytorch_model.bin"] == contract["encoder"],
            "Table 2 model weights differ")
    proteins, queries, pools = (json.loads(gzip.decompress(item)) for item in inputs)
    checked({row["query"]: row["reaction"] for row in queries}
            == {row["id"]: row["reaction_smiles"] for row in config["queries"]},
            "Table 2 directed reaction differs")
    score_file = (R4 / "pair_scores.npy").read_bytes()
    scores = np.load(io.BytesIO(score_file), allow_pickle=False).tolist()
    keys = [(row["query"], digest(proteins[i][1].encode("ascii")))
            for row in queries for i in pools[row["pool"]]]
    checked(len(set(keys)) == len(keys) == len(scores) == 75, "Table 2 item identity differs")
    return dict(zip(keys, scores, strict=True)), {
        "input_contract_sha256": digest(input_contract), "scores_sha256": digest(score_file),
        "same_directed_reactions": True, "device": contract["device"],
        "sequence_length_min": min(len(row[1]) for row in proteins),
        "sequence_length_max": max(len(row[1]) for row in proteins),
    }


def audit(release, model_archive):
    with tarfile.open(release, "r:gz") as stream:
        wide = stream.extractfile("EnzLoop/release/official/results/benchmark1/A03.csv.gz").read()
        wrapper = stream.extractfile("EnzLoop/release/official/models/ab/ezhit.py").read()
    observations = (PANEL / "source_assays.csv").read_bytes()
    checked(digest(observations) == json.loads((PANEL / "input_receipt.json").read_bytes())["observation_sha256"],
            "Observation digest differs")
    config = (NATIVE / "run_config.json").read_bytes()
    config_values = json.loads(config)
    assets = checked_assets(model_archive, config_values["assets"])
    fusion = (NATIVE / "fusion.tsv").read_bytes()
    checkpoints = (NATIVE / "checkpoints.tsv").read_bytes()
    status = json.loads((NATIVE / "status.json").read_bytes())
    checked(status["complete"] and status["files_sha256"]["fusion.tsv"] == digest(fusion)
            and status["files_sha256"]["checkpoints.tsv"] == digest(checkpoints), "Native output digest differs")
    native = {(row["reaction"], row["sequence_sha256"]): float(row["probability"])
              for row in csv_rows(fusion, "\t")}
    seeds = defaultdict(list)
    for row in csv_rows(checkpoints, "\t"):
        key = row["reaction"], row["sequence_sha256"]
        seeds[key].append((float(row["logit"]), float(row["probability"])))
    checked(seeds.keys() == native.keys() and all(len(rows) == 5 for rows in seeds.values()),
            "Incomplete native seed records")
    enzymind = join_enzymind(wide, observations)
    r4, r4_receipt = table2(config_values)
    checked(native.keys() == r4.keys() == {(query, seq) for query, rows in enzymind.items() for seq in rows},
            "The three sources have different candidate identities")
    result = {}
    for query, rows in enzymind.items():
        keys = sorted(rows)
        legacy = {key: rows[key][0] for key in keys}
        current = {key: native[query, key] for key in keys}
        top = [set(sorted(keys, key=lambda key: (-source[key], key))[:5]) for source in (legacy, current)]
        first, second = list(legacy.values()), list(current.values())
        third = [r4[query, key] for key in keys]
        alternative = [1 / (1 + exp(-mean(logit for logit, _ in seeds[query, key]))) for key in keys]
        result[query] = {
            "matched": len(keys), "top5_hits_enzymind_native": [sum(rows[key][1] for key in group) for group in top],
            "top5_overlap": len(top[0] & top[1]), "score_medians_enzymind_native": [median(first), median(second)],
            "enzymind_vs_native": differences(first, second), "r4_vs_native": differences(third, second),
            "r4_vs_enzymind": differences(third, first),
            "enzymind_vs_native_sigmoid_mean_logit": differences(first, alternative),
            "enzymind_vs_native_complement": differences(first, [1 - value for value in second]),
            "enzymind_vs_other_native_queries": {
                other: differences(first, [native[other, key] for key in keys])
                for other in enzymind if other != query
            },
        }
    return {
        "inputs": {
            "release_archive": release.name, "model_archive": model_archive.name,
            "a03_wide_sha256": digest(wide), "original_observation_sha256": digest(observations),
            "release_wrapper_sha256": digest(wrapper), "native_run_config_sha256": digest(config),
            "native_fusion_sha256": digest(fusion), "native_checkpoints_tsv_sha256": digest(checkpoints),
        },
        "identical_packaged_assets_sha256": assets,
        "native_mean_sigmoid_max_residual": max(
            abs(native[k] - mean(p for _, p in values)) for k, values in seeds.items()
        ),
        "table2_r4_receipt": r4_receipt,
        "queries": result,
        "documented_recipes": {
            "native": "Full-sequence FP32 ProtT5, author DRFP/Morgan and ensemble, CPU classifier heads",
            "enzymind_wrapper": "Author CLI capped at 1022 residues. FP32 on CPU, BF16 on recent CUDA, FP16 on older CUDA.",
            "pending": "Original A03 directed inputs, actual resource/feature hash manifest and operative runtime",
        },
    }


def write_reports(receipt, output):
    output.mkdir(parents=True, exist_ok=True)
    (output / "a03_score_audit.json").write_text(
        json.dumps(receipt, ensure_ascii=False, sort_keys=True, indent=2) + "\n", encoding="utf-8",
    )
    lines = [
        "# A03 EzHit 归档分数对照", "",
        "三组各 25 条，均属开发集。先按分组和 accession 连接实验原表，核验序列哈希前缀和二分类标签，"
        "再按定向查询和全长序列哈希连接模型得分。", "",
        "| 查询 | Top5 阳性 EnzyMind / 主工程 | Top5 交集 | 两者 MAE | 最大绝对差 | Spearman | 表2 R4 对主工程 MAE |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    names = {"l_alanine_transamination": "丙氨酸", "l_aspartate_transamination": "天冬氨酸",
             "l_valine_transamination": "缬氨酸"}
    for query, row in sorted(receipt["queries"].items()):
        metric = row["enzymind_vs_native"]
        wide, native = row["top5_hits_enzymind_native"]
        lines.append(f"| {names[query]} | {wide} / {native} | {row['top5_overlap']} | {metric['mae']:.6f} | "
                     f"{metric['max_abs_difference']:.6f} | {metric['spearman']:.6f} | {row['r4_vs_native']['mae']:.6f} |")
    lines.extend([
        "", "## 已核对", "",
        "- EnzyMind 随附 predict.py、kan.py 与五个实际检查点文件的 SHA-256 均和主工程运行配置一致。"
        "两套封存配方均开启反应标准化、去电荷和带电单原子过滤，采用作者默认的 DRFP 方向选项。",
        "- 主工程使用全长 FP32 ProtT5 和 CPU 分类头。EnzyMind 包装脚本保留作者 CLI 默认值，"
        "上限 1,022 残基，精度按设备选择。A03 序列 302–476 残基，未触及默认长度限制。",
        f"- 主工程融合值与五个已保存 sigmoid 概率的均值最大偏差为 {receipt['native_mean_sigmoid_max_residual']:.2e}。"
        "平均 logit 后再取 sigmoid、对原概率取补数或互换查询，仍无法对齐 EnzyMind。"
        "表 2 R4 与主工程拥有相同候选、定向反应、检查点及 ProtT5 权重。",
        "", "## 定位边界", "",
        "冻结宽表缺少与这些记录逐项绑定的原始定向 SMILES、运行凭据和特征摘要。"
        "原 EnzyMind 运行使用的 ProtT5 实际文件、设备与精度仍需核对。"
        "首轮回放沿用 EnzyMind 冻结分数，主工程分数单列。", "",
        "完整哈希和逐查询统计见 a03_score_audit.json。运行 python tools/enzymind_a03_score_audit.py "
        "<01-release 分卷> <03-01_EzHit 分卷> 可重算本表。",
    ])
    (output / "a03_score_audit.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("model_archive", type=Path)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    write_reports(audit(args.release, args.model_archive), args.output)
    print(args.output / "a03_score_audit.json")


if __name__ == "__main__":
    main()
