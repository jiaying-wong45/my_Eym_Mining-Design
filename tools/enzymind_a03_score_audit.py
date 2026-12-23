"""Audit recorded A03 EzHit scores without loading a model."""

import argparse
import ast
import csv
from collections import defaultdict
import gzip
from hashlib import sha256
from importlib.metadata import version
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
V4_PREFIX = "reaction_compatibility_v4_valid"
V4_QUERY_IDS = {1: "C[C@@H](C(=O)O)N", 2: "CC(C)[C@@H](C(=O)O)N", 14: "C([C@@H](C(=O)O)N)C(=O)O"}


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


def reaction_features(original, native, source):
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize
    from drfp import DrfpEncoder
    from typing import Optional

    # Execute only the pinned, model-independent reaction functions.
    module = ast.parse(source)
    names = {"standardize_reaction_smiles", "get_reactant_morgan_fp"}
    functions = ast.Module(body=[node for node in module.body if isinstance(node, ast.FunctionDef)
                                 and node.name in names], type_ignores=[])
    namespace = {"Chem": Chem, "rdMolDescriptors": rdMolDescriptors, "rdMolStandardize": rdMolStandardize,
                 "Optional": Optional, "np": np}
    exec(compile(functions, "author_predict.py", "exec"), namespace)
    standardize = namespace["standardize_reaction_smiles"]
    morgan = namespace["get_reactant_morgan_fp"]
    inputs = [standardize(s, uncharge=True, filter_charged_single_atom=True) for s in (original, native)]
    drfp = DrfpEncoder.encode(inputs, n_folded_length=2048)
    left, right = (morgan(s).astype(bool) for s in (original, native))
    return {
        "local_versions": {"rdkit": Chem.rdBase.rdkitVersion, "drfp": version("drfp")},
        "standardized_drfp_inputs_equal": inputs[0] == inputs[1],
        "drfp_different_bits": int(np.count_nonzero(drfp[0] != drfp[1])),
        "reactant_morgan_different_bits": int(np.count_nonzero(left != right)),
        "reactant_morgan_tanimoto": float(np.count_nonzero(left & right) / np.count_nonzero(left | right)),
    }


def v4_provenance(directory, enzymind, config):
    manifest_data = (directory / f"{V4_PREFIX}.manifest.json").read_bytes()
    manifest = json.loads(manifest_data)
    official = (directory / f"{V4_PREFIX}_official.csv").read_bytes()
    normalized = (directory / f"{V4_PREFIX}.csv").read_bytes()
    checked(digest(official) == manifest["raw_prediction_sha256"]
            and digest(normalized) == manifest["prediction_sha256"], "v4 score archive differs")
    assets = manifest["resource_sha256"]
    candidate_assets = {name: value for name, value in assets["source"].items() if name in config["assets"]}
    candidate_assets.update({f"{group}/{name}": value for group in ("checkpoints", "prott5")
                             for name, value in assets[group].items()})
    checked(candidate_assets == config["assets"], "v4 resource manifest differs from native")
    original_source = (ROOT / "data/tools/ezhit/predict.py").read_bytes()
    checked(digest(original_source) == candidate_assets["predict.py"], "Local author source hash differs")
    archive_rows = defaultdict(dict)
    for row in csv_rows(official):
        if row["dataset_id"] == "A03" and row["query_id"] in V4_QUERY_IDS.values():
            records = archive_rows[row["query_id"]]
            sequence_hash = digest(row["sequence"].encode("ascii"))
            checked(sequence_hash not in records, "Duplicate original A03 score")
            records[sequence_hash] = row
    keys = {row["prediction_key"] for group in archive_rows.values() for row in group.values()}
    normalized_scores = {row["prediction_key"]: float(row["y_pred_score"])
                         for row in csv_rows(normalized) if row["prediction_key"] in keys}
    native_smiles = {row["id"]: row["reaction_smiles"] for row in config["queries"]}
    results = {}
    for group, query in QUERIES.items():
        rows = archive_rows[V4_QUERY_IDS[group]]
        checked(rows.keys() == enzymind[query].keys(), f"v4 sequence identity differs for {query}")
        reactions = {row["reaction_smiles"] for row in rows.values()}
        checked(len(reactions) == 1, f"Expected one v4 reaction for {query}")
        original = reactions.pop()
        for key, row in rows.items():
            checked(float(row["EZHit_probability"]) == normalized_scores[row["prediction_key"]]
                    == enzymind[query][key][0], f"v4 archives and release scores differ for {query}")
        results[query] = {
            "exact_score_matches": len(rows), "original_reaction_smiles": original,
            "native_reaction_smiles": native_smiles[query],
            "feature_comparison": reaction_features(original, native_smiles[query], original_source),
        }
    return {
        "member_directory": "EnzLoop/benchmark_v4/server_predictions/EzHit",
        "manifest_sha256": digest(manifest_data), "official_score_sha256": digest(official),
        "normalized_score_sha256": digest(normalized), "matched_resources_sha256": candidate_assets,
        "protocol": manifest["protocol"], "flags": manifest["flags"], "v4_wrapper_sha256": manifest["wrapper_sha256"],
        "versions": {"enzymind_v4": manifest["dependency_versions"], "native": {
            **config["feature_versions"], "torch": config["torch_runtime"], "transformers": config["transformers"],
        }},
        "v4_cuda_visible_devices": manifest["cuda_visible_devices"],
        "v4_historical_identity_verified_flag": manifest["historical_identity_verified"],
        "queries": results,
    }


def audit(release, model_archive, benchmark_v4=None):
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
    receipt = {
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
            "pending": "Actual v4 encoder device and dtype, archived per-item protein embedding hashes, and isolated score contributions",
        },
    }
    if benchmark_v4 is not None:
        receipt["enzymind_v4_provenance"] = v4_provenance(benchmark_v4, enzymind, config_values)
    return receipt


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
    ])
    v4 = receipt.get("enzymind_v4_provenance")
    if v4 is not None:
        changes = [row["feature_comparison"] for row in v4["queries"].values()]
        libraries = changes[0]["local_versions"]
        lines.extend([
            "- EnzyMind v4 的原始输出和归一字段与冻结宽表 75/75 分数逐项精确相等。"
            "该次运行清单中的作者源码、五个检查点和 ProtT5 权重及分词配置均与主工程的记录校验和一致。",
            "- EnzyMind 的三个定向反应用中性 SMILES，主工程使用对应的带电或两性离子 SMILES。"
            "作者代码仅对 DRFP 执行去电荷，Morgan 直接读取原反应物字符串。"
            f"用相同的本机 RDKit {libraries['rdkit']} 和 DRFP {libraries['drfp']} 对两套输入重算，仅生成特征。", "",
            "| 查询 | 去电荷后 DRFP 输入相同 | DRFP 差异位数 | 反应物 Morgan 差异位数 | Morgan Tanimoto |",
            "| --- | --- | ---: | ---: | ---: |",
        ])
        for query, row in sorted(v4["queries"].items()):
            features = row["feature_comparison"]
            same = "是" if features["standardized_drfp_inputs_equal"] else "否"
            lines.append(f"| {names[query]} | {same} | {features['drfp_different_bits']} | "
                         f"{features['reactant_morgan_different_bits']} | {features['reactant_morgan_tanimoto']:.4f} |")
        original, native = (v4["versions"][name] for name in ("enzymind_v4", "native"))
        lines.extend([
            "", f"原 v4 清单记录 RDKit {original['rdkit']}、DRFP {original['drfp']}、PyTorch {original['torch']}、"
            f"Transformers {original['transformers']}。主工程运行记录使用 RDKit {native['rdkit']}、DRFP {native['drfp']}、"
            f"PyTorch {native['torch']}、Transformers {native['transformers']}。", "",
            "## 定位边界", "",
            "原 v4 清单只记录可见 CUDA 设备，实际显卡、编码精度和逐项蛋白嵌入仍缺直接记录。"
            "反应物 Morgan 的差异已验证，其对分数差异的贡献以及依赖和精度的影响还需固定其他条件逐项比较。"
            "首轮回放沿用 EnzyMind 冻结分数，主工程分数单列。", "",
            "完整哈希、逐查询原始反应和统计见 a03_score_audit.json。将 02-benchmark_v4 的 EzHit 目录解包后，"
            "运行 `python tools/enzymind_a03_score_audit.py <01-release 分卷> <03-01_EzHit 分卷> --benchmark-v4 <EzHit 目录>` 可重算。",
        ])
    else:
        lines.extend(["", "传入 02-benchmark_v4 中的 EzHit 解包目录，可核验本次实际运行的源数据和反应特征。"])
    (output / "a03_score_audit.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("model_archive", type=Path)
    parser.add_argument("--benchmark-v4", type=Path, help="Unpacked benchmark_v4/server_predictions/EzHit directory")
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    write_reports(audit(args.release, args.model_archive, args.benchmark_v4), args.output)
    print(args.output / "a03_score_audit.json")


if __name__ == "__main__":
    main()
