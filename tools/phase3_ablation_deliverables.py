"""Build the audit workbook inputs, figures, and combined experimental report."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import mean
import sys

from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import write_csv
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context


def read(root, name):
    with (root / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def number(value):
    return float(value) if value not in ("", None) else None


def checks(root):
    rates = read(root, "experimental_hit_rate.csv")
    for row in rates:
        if sum(int(row[k]) for k in ("detected", "not_detected", "unlabelled")) != int(row["candidates"]):
            raise ValueError("Experimental counts do not reconcile")
        if int(row["eligible_positives"]) == 0 and row["recall"]:
            raise ValueError("Recall was computed without search-space positives")
    precision = read(root, "precision_at_k.csv")
    for row in precision:
        if row["precision_at_k"] and (int(row["unlabelled"]) or row["candidates"] != row["k"]):
            raise ValueError("Precision has incomplete Top-K assay labels or a short shortlist")
    dataset_count = len(read(root, "testset_audit/dataset_manifest.csv"))
    if dataset_count != 20:
        raise ValueError("Incomplete dataset inventory")
    checkpoints = read(root, "ezhit_checkpoint_ablation.csv")
    overlap_cols = ("rhea", "scope", "left", "right", "top_k", "left_n", "right_n", "intersection", "left_only", "right_only", "jaccard")
    write_csv(root / "ezhit_checkpoint_overlap.csv", [{key: row[key] for key in overlap_cols} for row in checkpoints])
    pairs, leave = read(root, "pairwise_assay_evidence.csv"), read(root, "leave_one_out_assay_evidence.csv")
    for name, info, key in (("pairwise_ablation.csv", pairs, "pair"), ("leave_one_out.csv", leave, "ablation")):
        by_key = {(row["rhea"], row[key]): row for row in info}
        extra = ["detected", "not_detected", "unlabelled", "label_coverage", "assayed_positive_fraction"]
        extra += ["detected_shared", "detected_left_only", "detected_right_only"] if key == "pair" else ["lost_detected"]
        rows = [{**row, **{col: by_key[row["rhea"], row[key]][col] for col in extra}} for row in read(root, name)]
        write_csv(root / name, rows)
    independent = read(root, "independent_channel_results.csv")
    by_method = {(row["rhea"], row["method"]): row for row in rates if row["mode"] == "open"}
    for row in independent:
        observed = by_method.get((row["rhea"], row["channel"]))
        if observed:
            row.update({col: observed[col] for col in ("detected", "not_detected", "unlabelled", "label_coverage", "assayed_positive_fraction")})
    write_csv(root / "independent_channel_results.csv", independent)
    return rates, precision


def additional_tables(root):
    audit = root / "testset_audit"
    library, _ = library_context(CURRENT_LIBRARY)
    positives, missing = defaultdict(set), defaultdict(int)
    with (audit / "observations.jsonl").open(encoding="utf-8") as source:
        for line in source:
            row = json.loads(line)
            if row["status"] != "detected":
                continue
            if row["sequence_sha256"]:
                positives[row["dataset_id"]].add(row["sequence_sha256"])
            else:
                missing[row["dataset_id"]] += 1
    coverage = []
    for row in read(root, "testset_audit/dataset_manifest.csv"):
        dataset = row["dataset_id"]
        all_seq = positives[dataset]
        present = all_seq & library["proteins"].keys()
        coverage.append({"dataset_id": dataset, "detected_unique_sequences_with_full_sequence": len(all_seq),
            "covered_sequences": len(present), "outside_frozen_search_space": len(all_seq-present),
            "reported_detected_rows_without_sequence": missing[dataset], "coverage": len(present)/len(all_seq) if all_seq else None,
            "interpretation": "database representation; target/assay alignment assessed separately"})
    write_csv(root / "positive_search_space_coverage.csv", coverage)
    by_m = defaultdict(list)
    for row in read(root, "recall_macro.csv"):
        by_m[row["mode"],row["method"],row["k"]].append((row["dataset_id"], float(row["macro_recall"])))
    write_csv(root / "overall_dataset_macro.csv", [{"mode": mode, "method": method, "top_k": k,
        "datasets": ";".join(ds for ds,_ in rows), "dataset_count": len(rows),
        "equal_weight_dataset_macro_recall": mean(value for _,value in rows)} for (mode,method,k),rows in sorted(by_m.items())])


def workbook_data(root):
    tables = [
        ("实验命中", "experimental_hit_rate.csv", ("mode", "rhea", "dataset_id", "assay_id", "method", "candidates", "detected", "not_detected", "unlabelled", "label_coverage", "assayed_positive_fraction", "eligible_positives", "recall")),
        ("数据审计", "testset_audit/dataset_manifest.csv", ("dataset_id", "name", "files", "nested_files", "observation_rows", "independent_sequences", "detected", "not_detected", "unmeasured", "ambiguous", "full_reaction_rows", "label_status")),
        ("独立与重叠", "independent_channel_results.csv", ("rhea", "scope", "channel", "candidates", "unique", "shared", "direct_annotation", "related_family_evidence", "retrieval_wall_seconds", "detected", "not_detected", "unlabelled")),
        ("移除通道", "leave_one_out.csv", ("rhea", "scope", "ablation", "retained_candidates", "lost_candidates", "detected", "not_detected", "unlabelled", "known_positive_recall")),
        ("TopK评价", "precision_at_k.csv", ("mode", "dataset_id", "rhea", "assay_id", "method", "k", "candidates", "detected", "label_coverage", "recall", "precision_at_k", "precision_status")),
        ("家族", "family_generalization.csv", ("rhea", "protocol", "family", "method", "candidates", "eligible_positives", "detected", "recall", "remaining_references")),
        ("检查点", "ezhit_checkpoint_overlap.csv", ("rhea", "left", "right", "top_k", "left_n", "right_n", "intersection", "jaccard")),
    ]
    numeric = {"candidates", "detected", "not_detected", "unlabelled", "label_coverage", "assayed_positive_fraction", "eligible_positives",
               "recall", "files", "nested_files", "observation_rows", "independent_sequences", "unmeasured", "ambiguous", "full_reaction_rows",
               "unique", "shared", "direct_annotation", "related_family_evidence", "retrieval_wall_seconds", "retained_candidates", "lost_candidates",
               "known_positive_recall", "k", "precision_at_k", "top_k", "left_n", "right_n", "intersection", "jaccard"}
    return [{"sheet": name, "headers": list(fields), "rows": [[number(row.get(field)) if field in numeric else row.get(field) or None
             for field in fields] for row in read(root, file)]} for name,file,fields in tables]


def plots(root, rates, precision):
    deps = ROOT / "data/tools/phase3_ablation_plot"
    if deps.is_dir():
        sys.path.append(str(deps))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    selected = [row for row in rates if row["mode"] == "open" and row["method"] in {"R0", "R2", "R3", "Full"}]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    for rhea, axis in zip(("30680","58149","14202","10441"), axes.flat, strict=True):
        rows = [r for r in selected if r["rhea"] == rhea]
        labels = [r["method"] for r in rows]
        bottom = [0]*len(rows)
        for field, text, color in (("detected", "Detected", "#247a5e"), ("not_detected", "Assay non-detection", "#984b33"),
                                   ("unlabelled", "No matching assay label", "#a9b7c6")):
            values = [int(row[field])/int(row["candidates"]) if int(row["candidates"]) else 0 for row in rows]
            axis.bar(labels, values, bottom=bottom, color=color, label=text)
            bottom = [a+b for a,b in zip(bottom, values)]
        for i, row in enumerate(rows):
            axis.text(i, 1.01, f"n={int(row['candidates']):,}", ha="center", fontsize=8)
        axis.set(ylim=(0,1.13), title=f"RHEA:{rhea}", ylabel="Share of candidates")
    handles, labels = axes[0,0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=3)
    fig.suptitle("Open retrieval · candidate outcome and label coverage")
    fig.savefig(root / "experimental_hit_rate.png", dpi=165)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.6), layout="constrained", sharey=True)
    for (mode, rhea), column in zip((("open", "30680"), ("fixed", "58149")), axes.T, strict=True):
        for field, axis in zip(("recall", "precision_at_k"),column,strict=True):
            for method in ("R2a", "R2b", "R3"):
                rows = [r for r in precision if r["mode"] == mode and r["rhea"] == rhea and r["method"] == method and r[field]]
                if rows:
                    axis.plot([int(r["k"]) for r in rows], [float(r[field]) for r in rows], marker="o", label=method)
            if axis.lines:
                axis.legend()
            else:
                axis.text(.5,.5,"Not estimable", transform=axis.transAxes,ha="center", color="#46576a")
            axis.set(title=f"{mode.title()} · RHEA:{rhea}", xlabel="Candidate budget K", ylabel=field.replace("_"," ").title(), ylim=(-.05,1.05))
    fig.savefig(root / "recall_precision_at_k.png", dpi=165)
    plt.close(fig)
    rows = read(root, "family_generalization.csv")
    fig, axis = plt.subplots(figsize=(7.5,4.5), layout="constrained")
    for i, method in enumerate(("R0", "R2", "R3", "R2 holdout")):
        counts = []
        for family in ("GH1","GH3"):
            target = next(r for r in rows if r["family"]==family and r["method"] == method.split()[0]
                          and (r["protocol"].startswith("archived") if i==3 else r["protocol"] == "observed_family_coverage"))
            counts.append(int(target["detected"]))
        axis.bar([x + (i-1.5)*.19 for x in range(2)], counts, width=.17, label=method)
    axis.set_xticks((0,1), ("GH1", "GH3"))
    axis.set(ylabel="Known assay positives recovered", title="Cellobiose · one measured positive per family", ylim=(0,1.2))
    axis.legend(ncols=2)
    fig.savefig(root / "family_coverage.png", dpi=165)
    plt.close(fig)


def report(root, rates):
    path = root / "ablation_summary.md"
    current = path.read_text(encoding="utf-8").split("\n## 实测评价与数据审计\n", 1)[0]
    training = json.loads((root / "testset_audit/training_receipt.json").read_bytes())
    archive = json.loads((root / "testset_audit/archive_receipt.json").read_bytes())
    data = read(root, "testset_audit/dataset_manifest.csv")
    current = current.replace("训练数据重叠仍未核实。", "训练暴露核验见下文。")
    current = current.replace("能互为替补。R0 补充的是注释证据，R2 还提供独立可审计的序列比对与结构域位置。",
        "能互为替补。两条阳性在 R0 由相关功能和编号映射证据进入，归档中的目标反应精确注释标记均为否。R2 提供序列比对与结构域位置。")
    out = ["", "## 实测评价与数据审计", "",
        f"原始压缩包 SHA-256 为 `{archive['sha256']}`。清点了 {archive['dataset_count']} 个来源、{archive['nested_files']} 个嵌套文件，ZIP 保留在本地审计目录。原始来源、文件格式、路径、表头、工作表或标签规则记录在审计表中。", "",
        f"从包内数据标准化了 {sum(int(row['observation_rows'] or 0) for row in data):,} 行源观察。它们包含同一条件下的重复读数、阈值未确定的数值记录和无法完成配对的观察。B02 归入 A05/A06 的同源研究，A09/A10 保留原表等级和空白，无法区分的零值保留为含义未定。A01 的零值与空白分别表示实验未检出和未测量，A02 采用原吸光度阈值 0.2 并保留 0.03 阈值不确定性。", "",
        f"EzHit 训练和验证成员合计 {sum(training['rows_per_member'].values()):,} 行。与 {training['audited_sequence_keys']:,} 条可核对序列比较，{training['unique_exact_sequence_hits']} 条发现精确重合。已核验子面板沿用既有规范化反应和同源性收据，扩展记录的反应、底物及配对重合按原字符串匹配。没有足够证据确认新的完全独立外部子集。", "",
        "### 开放模式的实际命中", "", "| Rhea | 方法 | 候选 | 实验检出 | 实验未检出 | 无对应标签 | 标签覆盖 | 已测中的阳性比例 | 召回 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    pct = lambda value: f"{float(value):.1%}" if value not in ("",None) else "不可估计"
    for row in rates:
        if row["mode"] != "open":
            continue
        out.append("| " + " | ".join([row[k] for k in ("rhea", "method", "candidates", "detected", "not_detected", "unlabelled")]
                   + [pct(row[k]) for k in ("label_coverage", "assayed_positive_fraction", "recall")]) + " |")
    out.extend(["", "精确匹配按完整序列及当前反应与来源条件进行。同源匹配单独留作审计，不进入命中率。乙酸乙酯的 8 条历史阳性在冻结库外，该反应的开放召回不可评价。其余两个开放反应缺少对应独立实验面板。", "",
        "### 固定面板", "", "A00 和 A01 使用已保存的原始 EzHit 排序。纤维二糖与乙酸乙酯另外核对了历史完整注释检索与固定面板的精确交集，并在固定序列上实际执行了 R2 的参考序列与参考 Pfam 检索。A02 的五种糖磷酸任务新增 CCI EzHit 实际评分，使用 214 条已冻结全长序列。A02 的评价属于回顾性。R1 对纤维二糖采用覆盖完整面板的原冻结检索；其余固定任务缺少完整面板关联证据。A02 的 R0/R2 缺少对应验证运行。", "",
        "| 乙酸乙酯固定面板，Top-5 | 实验检出 | 实验未检出 | 标签覆盖 | Precision@5 |",
        "| --- | ---: | ---: | ---: | ---: |"])
    for row in read(root, "precision_at_k.csv"):
        if row["mode"] == "fixed" and row["rhea"] == "58149" and row["k"] == "5" and row["method"] in {"R2a", "R2b", "R3"}:
            out.append("| " + " | ".join([row[k] for k in ("method", "detected", "not_detected")]
                       + [pct(row[k]) for k in ("label_coverage", "precision_at_k")]) + " |")
    phosphates = [row for row in rates if row.get("dataset_id") == "A02" and row["method"] == "R3_threshold_0.5"]
    if phosphates:
        out.extend(["", f"固定的 0.5 模型阈值在 A02 五项任务共返回 {sum(int(r['candidates']) for r in phosphates)} 条候选。每项任务的排序与标签匹配仍可从 Top-K 表核对。"])
    out.extend(["", "训练暴露过滤表保留原始结果以供对照。乙酸乙酯的同反应训练暴露使该任务退出严格评估。其余可开展的过滤敏感性只剔除已观测到的暴露，残余暴露状态仍为未知。",
        "", "[暴露过滤敏感性](exposure_filtered_sensitivity.csv) · [固定面板可用范围](fixed_panel_availability.csv)", "",
        "Top-K 表同时给出覆盖率与已测阳性比例。标准 Precision@K 仅在达到 K 条且标签完整时提供。首个检出之前已有未测记录时，MRR 记为不可估计。连续活性统计只在同一底物、同一实验端点内计算。", "",
        "### 家族与推荐边界", "", "在纤维二糖的两个已知阳性上，R2 的完整结果覆盖 GH1 与 GH3。对已封存证据逐家族去掉同家族参考后，两个留出家族分别失去各自的唯一阳性命中。该样本检验的是参考家族依赖。对候选进行湿实验优先级判断时，R0 和 R2 可提供可追溯的现有支撑，R1 提供反应化学依据，R3 独有候选需要独立实验验证。", "",
        "[训练暴露收据](testset_audit/training_receipt.json) · [来源审计](testset_audit/dataset_manifest.csv) · [搜索空间阳性覆盖](positive_search_space_coverage.csv) · [实测命中率](experimental_hit_rate.csv) · [预算召回](recall_at_k.csv) · [预算精确率](precision_at_k.csv) · [数据集等权宏平均](overall_dataset_macro.csv) · [家族覆盖](family_generalization.csv) · [结果工作簿](ablation_results.xlsx)", "",
        "原始试验来源可核对 Gao 与 Wakarchuk 2014 和 Martínez-Martínez 等 2018。 [Gao 2014](https://pubmed.ncbi.nlm.nih.gov/25225266/) · [Esterase 2018](https://pubmed.ncbi.nlm.nih.gov/29182315/)", "",
        "### 复现顺序", "",
        "使用 Python 已安装 NumPy、SciPy、Matplotlib、openpyxl 与 xlrd 的分析环境。默认输出均为 `results/phase3_ablation_final`。A02 已完成评分可直接从和本次报告同仓库发布的归档载入。", "",
        "```text", "python -m tools.audit_phase3_testset", "python -m tools.phase3_assay_labels",
        "python -m tools.phase3_assay_exposure", "python -m tools.phase3_ablation --output results/phase3_ablation_final",
        "python -m tools.phase3_assay_evaluation", "python -m tools.phase3_ablation_deliverables", "```", ""])
    path.write_text(current.rstrip()+"\n"+"\n".join(out),encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/phase3_ablation_final")
    args = parser.parse_args()
    rates, precision = checks(args.output)
    additional_tables(args.output)
    plots(args.output, rates, precision)
    report(args.output, rates)
    write_json(args.output / "workbook_tables.json", workbook_data(args.output))
    write_json(args.output / "delivery_verification.json", {"experimental_rows": len(rates), "precision_rows": len(precision),
        "source_receipt_sha256": digest(args.output / "assay_evaluation_receipt.json"), "checks_passed": True})


if __name__ == "__main__":
    main()
