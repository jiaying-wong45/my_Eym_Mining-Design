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
    manifest_path = audit / "dataset_manifest.csv"
    datasets = read(audit, manifest_path.name)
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
    for row in datasets:
        dataset = row["dataset_id"]
        all_seq = positives[dataset]
        present = all_seq & library["proteins"].keys()
        coverage.append({"dataset_id": dataset, "detected_unique_sequences_with_full_sequence": len(all_seq),
            "covered_sequences": len(present), "outside_frozen_search_space": len(all_seq-present),
            "reported_detected_rows_without_sequence": missing[dataset], "coverage": len(present)/len(all_seq) if all_seq else None,
            "interpretation": "database representation; target/assay alignment assessed separately"})
    write_csv(root / "positive_search_space_coverage.csv", coverage)
    yang_path = audit / "yang_acceptor_label_receipt.json"
    if yang_path.is_file():
        yang = json.loads(yang_path.read_bytes())
        eligibility = json.loads((audit / "benchmark_eligibility_receipt.json").read_bytes())
        if eligibility["acceptor_label_overlay_sha256"] != yang["overlay_sha256"]:
            raise ValueError("The eligibility table does not reflect the verified GAR labels")
        acceptor = next(row for row in datasets if row["dataset_id"] == "A10")
        if sum(yang["counts_with_overlay"].values()) != int(acceptor["observation_rows"]):
            raise ValueError("The GAR label counts do not reconcile with the original panel")
        for key in ("detected", "not_detected", "unmeasured", "ambiguous", "proposed", "invalid"):
            acceptor[key] = yang["counts_with_overlay"].get(key, 0)
        acceptor.update(label_status="source_observations_with_original_gar_overlay",
                        label_overlay_sha256=yang["overlay_sha256"])
        write_csv(manifest_path, datasets)
    by_m = defaultdict(list)
    for row in read(root, "recall_macro.csv"):
        by_m[row["mode"],row["method"],row["k"]].append((row["dataset_id"], float(row["macro_recall"])))
    li_dir = root / "fixed_a03_li"
    li_receipt = li_dir / "evaluation_receipt.json"
    for mode, directory in (("fixed", li_dir), ("open", li_dir / "open_frozen_v2")):
        receipt = directory / "evaluation_receipt.json"
        if not receipt.is_file():
            continue
        li = json.loads(receipt.read_bytes())
        li_recall = "recall_at_k.csv"
        if digest(directory / li_recall) != li["files"][li_recall]:
            raise ValueError("A03 Top-K results differ from the corresponding assay receipt")
        by_method = defaultdict(list)
        for row in read(directory, li_recall):
            if (mode == "open" or row["scope"] == "historical_purified_AT_panel") and row["recall"]:
                by_method[row["method"], row["k"]].append(float(row["recall"]))
        for (method, k), values in by_method.items():
            by_m[mode, method, k].append(("A03", mean(values)))
    a02_open = root / "fixed_a02/open_frozen_v2"
    if (a02_open / "evaluation_receipt.json").is_file():
        receipt = json.loads((a02_open / "evaluation_receipt.json").read_bytes())
        recall_name = "recall_at_k.csv"
        if digest(a02_open / recall_name) != receipt["files"][recall_name]:
            raise ValueError("A02 open Top-K results differ from the assay receipt")
        by_method = defaultdict(list)
        for row in read(a02_open, recall_name):
            if row["recall"]:
                by_method[row["method"], row["k"]].append(float(row["recall"]))
        for (method, k), values in by_method.items():
            by_m["open", method, k].append(("A02", mean(values)))
    write_csv(root / "overall_dataset_macro.csv", [{"mode": mode, "method": method, "top_k": k,
        "datasets": ";".join(ds for ds,_ in rows), "dataset_count": len(rows),
        "equal_weight_dataset_macro_recall": mean(value for _,value in rows)} for (mode,method,k),rows in sorted(by_m.items())])
    inventory = audit / "eligible_benchmark_matrix.csv"
    matrix = read(audit, inventory.name)
    fixed = read(root, "fixed_panel_availability.csv")
    for row in matrix:
        if row["dataset_id"] == "A00":
            gao_path = root / "fixed_a00_references/receipt.json"
            if gao_path.is_file():
                assays = json.loads(gao_path.read_bytes())["assays"]
                done = sum(task["status"] == "complete" for task in assays.values())
                row["fixed_panel_status"] = (
                    f"Development panel; R3 historical ranking; cellobiose R0/R2 and {done} additional "
                    f"R2 assays; R1 curated replay and documented R0 chemistry gaps"
                )
        if row["dataset_id"] == "A02":
            counts = defaultdict(int)
            for item in fixed:
                if item["dataset_id"] == "A02":
                    counts[item["method"], item["status"]] += 1
            row["fixed_panel_status"] = (
                "R3 scored five sugar-phosphate assays; "
                f"R0 Rhea/UniProt/NCBI linked replay for {counts['R0', 'accession_linked_scope']} assays; "
                f"R1 structure searched for {counts['R1', 'structure_searched_no_fixed_roster_protein_export']} assays "
                "with no fixed-roster protein export; "
                f"R2 both engines completed for {counts['R2', 'complete']} assays"
            )
            if (a02_open / "evaluation_receipt.json").is_file():
                row["open_retrieval_existing_runs"] = (
                    "Five frozen open assays with exact-matched labels; R0 and R2 availability depends on assay"
                )
        if row["dataset_id"] == "A01" and (root / "fixed_a01_ncbi/receipt.json").is_file():
            a01 = json.loads((root / "fixed_a01_ncbi/receipt.json").read_bytes())
            row["fixed_panel_status"] = (
                "R3 historical scores; R0/R2 replay for ethyl acetate; R1 curated structure search; "
                f"NCBI annotation audit on {len(a01['exact_mapped_sequences'])}/{a01['roster_count']} linked sequences"
            )
        if row["dataset_id"] == "A03" and li_receipt.is_file():
            row["fixed_panel_status"] = (
                "Three Li 2020 substrate assays with native R0, R2 and R3; R1 off-target curated projection; "
                "reaction-level EzHit exposure confirmed for all three"
            )
            if (li_dir / "open_frozen_v2/evaluation_receipt.json").is_file():
                row["open_retrieval_existing_runs"] = "Three frozen open replays; see method scopes in A03 open results"
        if row["dataset_id"] == "B01" and (root / "fixed_b01_ppest/evaluation_receipt.json").is_file():
            row["fixed_panel_status"] = (
                "R2 and native R3 scored three fixed PpEST substrate panels against quantitative author mean MaxV; "
                "R0 exact mapping unavailable, R1 structural lookup, binary detection rule unavailable"
            )
    write_csv(inventory, matrix)


def workbook_data(root):
    tables = [
        ("实验命中", "experimental_hit_rate.csv", ("mode", "rhea", "dataset_id", "assay_id", "method", "candidates", "detected", "not_detected", "unlabelled", "label_coverage", "assayed_positive_fraction", "eligible_positives", "recall")),
        ("数据审计", "testset_audit/dataset_manifest.csv", ("dataset_id", "name", "files", "nested_files", "observation_rows", "independent_sequences", "detected", "not_detected", "unmeasured", "ambiguous", "full_reaction_rows", "label_status")),
        ("独立与重叠", "independent_channel_results.csv", ("rhea", "scope", "channel", "candidates", "unique", "shared", "direct_annotation", "related_family_evidence", "retrieval_wall_seconds", "detected", "not_detected", "unlabelled")),
        ("移除通道", "leave_one_out.csv", ("rhea", "scope", "ablation", "retained_candidates", "lost_candidates", "detected", "not_detected", "unlabelled", "known_positive_recall")),
        ("TopK评价", "precision_at_k.csv", ("mode", "dataset_id", "rhea", "assay_id", "method", "k", "candidates", "detected", "label_coverage", "recall", "precision_at_k", "precision_status")),
        ("家族", "family_generalization.csv", ("rhea", "dataset_id", "assay_id", "protocol", "family", "method", "candidates", "eligible_positives", "before_detected", "detected", "recall", "remaining_references")),
        ("检查点", "ezhit_checkpoint_overlap.csv", ("rhea", "left", "right", "top_k", "left_n", "right_n", "intersection", "jaccard")),
    ]
    numeric = {"candidates", "detected", "not_detected", "unlabelled", "label_coverage", "assayed_positive_fraction", "eligible_positives",
               "recall", "files", "nested_files", "observation_rows", "independent_sequences", "unmeasured", "ambiguous", "full_reaction_rows",
               "unique", "shared", "direct_annotation", "related_family_evidence", "retrieval_wall_seconds", "retained_candidates", "lost_candidates",
               "known_positive_recall", "k", "precision_at_k", "top_k", "left_n", "right_n", "intersection", "jaccard", "before_detected"}
    ppest = "fixed_b01_ppest/quantitative_correlations.csv"
    if (root / ppest).is_file():
        tables.append(("B01 定量", ppest, ("assay_id", "method", "scope", "author_round", "measured_eligible",
                                            "paired_records", "spearman", "kendall", "status")))
        numeric.update({"measured_eligible", "paired_records", "spearman", "kendall"})
    if (root / "fixed_b01_ppest/checkpoint_rank_agreement.csv").is_file():
        tables.append(("B01 检查点", "fixed_b01_ppest/checkpoint_rank_agreement.csv",
                       ("assay_id", "scope", "left", "right", "top_k", "spearman", "left_n", "right_n",
                        "intersection", "jaccard", "left_exclusive_all_checkpoint_lists")))
        numeric.update({"spearman", "left_exclusive_all_checkpoint_lists"})
    if (root / "fixed_panel_pairwise.csv").is_file():
        tables.extend([
            ("固定面板两两组合", "fixed_panel_pairwise.csv",
             ("dataset_id", "assay_id", "pair", "status", "observed_channels", "candidates", "detected", "not_detected",
              "unlabelled", "label_coverage", "recall", "detected_shared", "detected_left_only", "detected_right_only")),
            ("固定面板移除通道", "fixed_panel_leave_one_out.csv",
             ("dataset_id", "assay_id", "removed_channel", "status", "observed_channels", "unavailable_channels",
              "candidates", "detected", "lost_candidates", "lost_detected", "lost_positive_families")),
        ])
        numeric.update({"lost_detected", "detected_shared", "detected_left_only", "detected_right_only"})
    if (root / "fixed_a03_li/evaluation_receipt.json").is_file():
        tables.extend([
            ("A03 固定面板", "fixed_a03_li/experimental_hit_rate.csv",
             ("assay_id", "rhea", "method", "candidates", "detected", "not_detected", "label_coverage",
              "assayed_positive_fraction", "eligible_positives", "recall")),
            ("A03 等额候选", "fixed_a03_li/precision_at_k.csv",
             ("assay_id", "scope", "method", "k", "candidates", "detected", "label_coverage", "recall",
              "precision_at_k", "precision_status")),
        ])
    open_a03 = "fixed_a03_li/open_frozen_v2/"
    if (root / (open_a03 + "evaluation_receipt.json")).is_file():
        tables.extend([
            ("A03 开放式命中", open_a03 + "experimental_hit_rate.csv",
             ("assay_id", "rhea", "method", "candidates", "detected", "not_detected", "unlabelled",
              "label_coverage", "eligible_positives", "recall", "unique_candidates", "unique_detected")),
            ("A03 开放阳性覆盖", open_a03 + "assay_search_space_audit.csv",
             ("assay_id", "rhea", "frozen_proteins", "experiment_sequences", "experiment_sequences_in_library",
              "experiment_positives", "positive_in_library", "positive_outside_library", "positive_coverage")),
        ])
        numeric.update({"unique_candidates", "unique_detected", "frozen_proteins", "experiment_sequences",
                        "experiment_sequences_in_library", "experiment_positives", "positive_in_library",
                        "positive_outside_library", "positive_coverage"})
    open_a02 = "fixed_a02/open_frozen_v2/"
    if (root / (open_a02 + "evaluation_receipt.json")).is_file():
        tables.extend([
            ("A02 开放式命中", open_a02 + "experimental_hit_rate.csv",
             ("assay_id", "rhea", "method", "candidates", "detected", "not_detected", "unlabelled",
              "label_coverage", "eligible_positives", "recall", "unique_candidates", "unique_detected")),
            ("A02 开放阳性覆盖", open_a02 + "assay_search_space_audit.csv",
             ("assay_id", "rhea", "scope_proteins", "measured_in_library", "historical_positives",
              "positive_in_library", "positive_outside_library")),
        ])
        numeric.update({"unique_candidates", "unique_detected", "scope_proteins", "measured_in_library",
                        "historical_positives", "positive_in_library", "positive_outside_library"})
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
            axis.set_xscale("log")
            ticks = (5, 10, 20, 50, 100, 500) if mode == "open" else (5, 10, 20, 50, 100)
            axis.set_xticks(ticks, [str(k) for k in ticks])
    fig.savefig(root / "recall_precision_at_k.png", dpi=165)
    plt.close(fig)
    rows = read(root, "family_generalization.csv")
    esterase_holdout = [row for row in rows if row["protocol"] == "reference_family_IV_holdout"]
    fig, axes = plt.subplots(1, 2 if esterase_holdout else 1,
                             figsize=(11,4.5) if esterase_holdout else (7.5,4.5), layout="constrained", squeeze=False)
    axis = axes[0,0]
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
    if esterase_holdout:
        holdout = axes[0,1]
        xs = list(range(len(esterase_holdout)))
        baseline = holdout.bar([i-.18 for i in xs], [int(r["before_detected"]) for r in esterase_holdout],
                               width=.33, color="#ef8528", label="All reference enzymes")
        ablated = holdout.bar([i+.18 for i in xs], [int(r["detected"]) for r in esterase_holdout],
                              width=.33, color="#c33d47", label="Family IV reference removed")
        holdout.bar_label(baseline, padding=3)
        holdout.bar_label(ablated, padding=3)
        holdout.set_xticks(xs, [r["method"] for r in esterase_holdout])
        holdout.set(ylabel="Known assay positives recovered", title="Ethyl acetate · Family IV fixed panel",
                    ylim=(0,max(1, max(int(r["eligible_positives"]) for r in esterase_holdout))*1.36))
        holdout.legend(loc="upper right")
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
        f"从包内数据标准化了 {sum(int(row['observation_rows'] or 0) for row in data):,} 行源观察。它们包含同一条件下的重复读数、阈值未确定的数值记录和无法完成配对的观察。B02 归入 A05/A06 的同源研究，糖基转移酶保留原表等级、有证据的未测位置和仍无法判定的记录。A01 的零值与空白分别表示实验未检出和未测量，A02 采用原吸光度阈值 0.2 并保留 0.03 阈值不确定性。", "",
        f"EzHit 训练和验证成员合计 {sum(training['rows_per_member'].values()):,} 行。与 {training['audited_sequence_keys']:,} 条可核对序列比较，{training['unique_exact_sequence_hits']} 条发现精确重合。已核验子面板沿用既有规范化反应收据，扩展记录的反应、底物及配对重合按原字符串匹配。没有足够证据确认新的完全独立外部子集。", ""]
    homology_receipt = root / "testset_audit/training_homology_receipt.json"
    if homology_receipt.is_file():
        homology = json.loads(homology_receipt.read_bytes())
        out.extend([f"MMseqs2 将 {homology['assay_sequences']:,} 条测试序列与合计 {homology['archive_unique_sequences']:,} 条归档序列比较。"
            f"至少 40% 一致性且双向覆盖至少 80% 的比对覆盖 {homology['assay_sequences_with_hit']:,} 条测试序列，包含已核对的精确重合。"
            "过滤敏感性已剔除这些序列。未发现达到阈值的比对仍标记为残余暴露未明。"
            " [同源暴露分数据集统计](testset_audit/training_homology_by_dataset.csv) · [运行收据](testset_audit/training_homology_receipt.json)", ""])
    eligibility = root / "testset_audit/benchmark_eligibility_receipt.json"
    if eligibility.is_file():
        proof = json.loads(eligibility.read_bytes())
        out.extend([f"按来源和原始试验划分了 {proof['unique_tasks']} 个任务组，覆盖 {proof['datasets_represented']} 个数据来源。"
            f"其中 {proof['task_with_label_sequence_reaction']} 个任务组至少有一条记录同时具备明确标签、完整序列和有方向的反应式，"
            f"{proof['historical_fixed_tasks']} 个任务组属于历史固定面板。条件签名和检索状态分别登记。"
            " [逐任务适用性](testset_audit/benchmark_eligibility_by_task.csv) · [核验收据](testset_audit/benchmark_eligibility_receipt.json)", ""])
    yang_path = root / "testset_audit/yang_acceptor_label_receipt.json"
    if yang_path.is_file():
        yang = json.loads(yang_path.read_bytes())
        counts = yang["native_verified_state_counts"]
        out.extend([f"糖基转移酶受体面板按酶编号和底物编号及名称核对了 Oxford 原始 GAR 工作表。"
            f"{yang['exact_linked_cells']:,}/{yang['total_entries']:,} 个位置获得原表支持，"
            f"其中 {counts['unmeasured']} 个零值对应无填色的空白，{counts['not_detected']:,} 个红色位置表示实验未检出。"
            f"剩余 {yang['unresolved_enzyme_entries']} 个位置缺少可核对的原表酶编号。"
            "供体工作表的酶顺序未获得明确的编号映射，供体记录沿用原有保守判定。"
            "这些原表标签属于底物筛选，缺少可链接的完整有向产物结构，暂未纳入四通道反应命中率。"
            " [逐单元格核对表](testset_audit/yang_acceptor_label_overlay.csv) · [原表收据](testset_audit/yang_acceptor_label_receipt.json)"
            f" · [原作者档案]({yang['source']}) · [论文实验方法]({yang['paper']})", ""])
    out.extend(["### 开放模式的实际命中", "",
        "| Rhea | 方法 | 候选 | 实验检出 | 实验未检出 | 无对应标签 | 标签覆盖 | 已测中的阳性比例 | 召回 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"])
    pct = lambda value: f"{float(value):.1%}" if value not in ("",None) else "不可估计"
    for row in rates:
        if row["mode"] != "open":
            continue
        out.append("| " + " | ".join([row[k] for k in ("rhea", "method", "candidates", "detected", "not_detected", "unlabelled")]
                   + [pct(row[k]) for k in ("label_coverage", "assayed_positive_fraction", "recall")]) + " |")
    out.extend(["", "精确匹配按完整序列及当前反应与来源条件进行。同源匹配单独留作审计。D-来苏糖和葡糖酸内酯没有对应的独立实验面板。", ""])
    ethyl_reference = [row for row in read(root, "positive_recall_audit.csv") if row["rhea"] == "58149"]
    ethyl_measured = [row for row in read(root, "assay_search_space_audit.csv")
                      if row["rhea"] == "58149" and row["status"] == "detected"]
    reference_keys = {row["sequence_sha256"] for row in ethyl_reference}
    additional = [row["enzyme_id"] for row in ethyl_measured if row["sequence_sha256"] not in reference_keys]
    if ethyl_reference and additional and all(row["availability"] == "not_in_search_space" for row in ethyl_measured):
        out.extend([f"乙酸乙酯的原召回审计包含 {len(ethyl_reference)} 条阳性。实验全表另包含 {', '.join(additional)}，"
            f"阳性合计 {len(ethyl_measured)} 条。两种范围中的阳性均在冻结库外，开放召回不可估计。"
            " [原召回名单](positive_recall_audit.csv) · [实验全表入库审计](assay_search_space_audit.csv)", ""])
    out.extend([
        "### 固定面板", "", "A00 和 A01 使用已保存的原始 EzHit 排序。纤维二糖与乙酸乙酯另外核对了历史完整注释检索与固定面板的精确交集，并在固定序列上实际执行了 R2 的参考序列与参考 Pfam 检索。A02 的五种糖磷酸任务使用 CCI 上已完成的 214 条全长序列 EzHit 评分，属于回顾性评价。", "",
        "| 乙酸乙酯固定面板，Top-5 | 实验检出 | 实验未检出 | 标签覆盖 | Precision@5 |",
        "| --- | ---: | ---: | ---: | ---: |"])
    for row in read(root, "precision_at_k.csv"):
        if row["mode"] == "fixed" and row["rhea"] == "58149" and row["k"] == "5" and row["method"] in {"R2a", "R2b", "R3"}:
            out.append("| " + " | ".join([row[k] for k in ("method", "detected", "not_detected")]
                       + [pct(row[k]) for k in ("label_coverage", "precision_at_k")]) + " |")
    phosphates = [row for row in rates if row.get("dataset_id") == "A02" and row["method"] == "R3_threshold_0.5"]
    if phosphates:
        out.extend(["", f"固定的 0.5 模型阈值在 A02 五项任务共返回 {sum(int(r['candidates']) for r in phosphates)} 条候选。每项任务的排序与标签匹配仍可从 Top-K 表核对。"])
    if (root / "fixed_panel_pairwise.csv").is_file():
        pairs = read(root, "fixed_panel_pairwise.csv")
        leave = read(root, "fixed_panel_leave_one_out.csv")
        full_tasks = [row for row in leave if not row["removed_channel"] and row["status"] == "estimable"]
        losses = [row for row in leave if row["dataset_id"] == "A02" and row["removed_channel"] == "R2"
                  and row["status"] == "observed_channels_only" and int(row["lost_detected"]) > 0]
        out.extend(["", f"逐任务固定面板对照列出 {len(pairs)} 项两两组合，其中 "
                    f"{sum(row['status'] == 'estimable' for row in pairs)} 项有两侧的可比候选结果。"
                    f"共有 {len(full_tasks)} 项任务具备四条通道的候选结果。"
                    "其余移除对照只描述已拿到候选结果的通道，缺失候选导出的位置保留不可估计。"])
        if losses:
            out.append("在 Huang 面板有 R2 输出的四项糖磷酸水解任务，"
                       "以已输出候选的 R0、R2 和阈值版 R3 为比较范围，移除 R2 分别失去 "
                       + "、".join(row["lost_detected"] for row in losses) + " 条实测阳性。")
        out.extend(["", "[固定面板两两组合](fixed_panel_pairwise.csv) · [固定面板移除通道](fixed_panel_leave_one_out.csv)", ""])
    gao_path = root / "fixed_a00_references/receipt.json"
    if gao_path.is_file():
        gao = json.loads(gao_path.read_bytes())
        gao_rates = {row["assay_id"]: row for row in rates if row.get("dataset_id") == "A00" and row["method"] == "R2"}
        holds = [row for row in read(root, "family_generalization.csv")
                 if row["protocol"] == "gao_substrate_reference_family_holdout" and row["method"] == "R2"]
        out.extend(["", "#### Gao 固定面板补充参考检索", "",
            f"按确切底物选择具有独立论文依据的野生型参考，使用原有阈值在 {len(gao['panel_sha256s'])} 条冻结测试序列上运行 MMseqs2 和 Pfam。"
            f"测试序列全部保留在原 *Cellulomonas fimi* 视图，视图规模为 {gao['species_scope_size']:,}。这些结果属于开发面板。",
            "", "| 反应 | R2 候选 | 实验检出 / 已知阳性 | 移除同家族参考后的命中 | 精确 Rhea 方向匹配 |",
            "| --- | ---: | ---: | ---: | ---: |"])
        names = {"sophorose_hydrolysis": "槐糖水解", "laminaribiose_hydrolysis": "昆布二糖水解",
                 "pnp_beta_glucoside_hydrolysis": "pNP-β-D-葡糖苷水解", "xylobiose_hydrolysis": "木二糖水解"}
        for assay, result in gao["assays"].items():
            row = gao_rates[assay]
            subsets = [item for item in holds if item["assay_id"] == assay and item["reran_without_held_family"] == "True"]
            ablated = str(sum(int(i["detected"]) for i in subsets)) if subsets else "原参考均为家族外"
            out.append(f"| {names[assay]} | {row['candidates']} | {row['detected']} / {row['eligible_positives']} "
                       f"| {ablated} | {len(result['exact_rhea_records'])} |")
        out.extend(["", f"同一套精确方向和立体化学规则核对了 {gao['catalogue_directional_records']:,} 条冻结 Rhea 结构记录。"
            "缺少精确对应的任务没有生成 R0 命中率。Pfam 的模型训练成员未单独审计。"
            " [检索、参考证据和家族留出收据](fixed_a00_references/receipt.json)", ""])
    r1_path = root / "fixed_r1_receipt.json"
    if r1_path.is_file():
        replay = json.loads(r1_path.read_bytes())["panels"]
        gao, esterase = replay["A00"], replay["A01"]
        out.extend(["", "#### Gao 和 Esterase 的 DRFP 对照", "",
            f"Gao 的 {gao['panel_in_scope']}/{gao['panel_size']} 条固定面板序列位于 {gao['scope_size']:,} 条蛋白的 *Cellulomonas fimi* 视图。",
            f"Esterase 的 {esterase['panel_size']} 条历史序列中，有 {esterase['panel_in_scope']} 条位于正式的 {esterase['scope_size']:,} 条多物种冻结库。"
            "固定面板分析按实际库覆盖范围计算。 [逐反应 DRFP 收据](fixed_r1_receipt.json)", "",
            "| 面板 | 反应 | 结构近邻 | 可查蛋白关联的来源反应 | 面板候选数 |",
            "| --- | --- | ---: | ---: | ---: |"])
        for name, panel in replay.items():
            for assay, row in panel["assays"].items():
                available = row["status"] in {"complete_in_curated_scope", "no_structural_matches"}
                candidates = str(len(row["full_curated_panel_hits"])) if available else "不可估计"
                out.append(f"| {name} | {assay} | {row['structural_matches']} | {row['curated_matches']} | {candidates} |")
    a01_path = root / "fixed_a01_ncbi/receipt.json"
    a01_results = root / "fixed_a01_ncbi_associations.csv"
    if a01_path.is_file() and a01_results.is_file():
        linked = json.loads(a01_path.read_bytes())
        estimates = [r for r in read(root, a01_results.name) if r["status"] == "linked_subset_only"]
        out.extend(["", f"Esterase 固定面板另外按论文登记的编号核对 NCBI Protein/CDS 和 UniParc。"
            f"{len(linked['exact_mapped_sequences'])}/{linked['roster_count']} 条序列获得确切的公开档案关联。"
            f"在该已关联子集，已开展的 {len(estimates)} 项目标或相似反应注释对照合计返回 {sum(int(r['candidates']) for r in estimates)} 条候选。"
            "子集以外的历史序列没有纳入这组命中率分母，原始历史标签仍保留。"
            " [Esterase 序列关联](fixed_a01_ncbi/mapping.csv) · [按条件分组的注释对照](fixed_a01_ncbi_associations.csv)"])
    ppest_dir = root / "fixed_b01_ppest"
    if (ppest_dir / "evaluation_receipt.json").is_file():
        proof = json.loads((ppest_dir / "evaluation_receipt.json").read_bytes())
        available = json.loads((ppest_dir / "channel_receipt.json").read_bytes())
        native = json.loads((ppest_dir / "input_receipt.json").read_bytes())
        data = read(ppest_dir, "quantitative_correlations.csv")
        out.extend(["", "#### PpEST 固定面板连续活性对照", "",
            f"该面板包含 {proof['candidate_count']:,} 条 PpEST 类 SGNH 水解酶序列。三个任务均使用作者原始平均 MaxV，"
            "排除了 60℃ 和 90℃ 预处理任务。EzHit 完成五检查点全量评分，MMseqs2 和 Pfam 使用事先按底物归档的独立文献参考。",
            f"同源过滤排除了 {proof['archive_homology_removed']:,} 条与公开 EzHit 训练或验证成员达到预设同源阈值的序列。"
            "三个有方向的完整反应均未在已核验归档发现精确重合。序列相关背景可能仍有残余暴露。",
            "", "| 原实验底物 | 实测序列 | MMseqs2 Spearman | Pfam Spearman | EzHit Spearman | 同源过滤后 EzHit Spearman |",
            "| --- | ---: | ---: | ---: | ---: | ---: |"])
        names = {"pnp_acetate_hydrolysis": "pNP-乙酸酯", "pnp_butyrate_hydrolysis": "pNP-丁酸酯",
                 "pnp_octanoate_hydrolysis": "pNP-辛酸酯"}
        coefficients = {(r["assay_id"],r["method"],r["scope"]):r["spearman"] for r in data if r["author_round"] == "all"}
        for assay, item in native["native_quantitative_assays"].items():
            values = [coefficients[assay, method, scope] for method,scope in
                      (("R2a", "all"), ("R2b", "all"), ("R3", "all"), ("R3", "archive_homology_filtered"))]
            metrics = " | ".join(f"{float(value):.3f}" if value else "不可估计" for value in values)
            out.append(f"| {names[assay]} | {sum(item['measured_by_cohort'].values()):,} | {metrics} |")
        out.extend(["", "表内各方法按自身具有分数且已测量的序列计算。相同候选子集的系数、各轮次统计、Top-K 实测覆盖和中位 MaxV 均另附。"
            "原始表未提供可核实的二元检测规则，应用评价限于连续读数排序。"
            f"该面板有 {available['fixed_candidates_in_frozen_open_library']} 条精确序列位于现行开放冻结库。",
            " [相关系数](fixed_b01_ppest/quantitative_correlations.csv) · [预算覆盖](fixed_b01_ppest/quantitative_topk.csv)"
            " · [各通道核验](fixed_b01_ppest/channel_receipt.json)"
            f" · [作者试验与数据来源]({native['paper']})"])
        if (ppest_dir / "checkpoint_rank_agreement.csv").is_file():
            top = [row for row in read(ppest_dir, "checkpoint_rank_agreement.csv")
                   if row["scope"] == "all" and row["left"] == "fusion" and row["right"] != "fusion" and row["top_k"] == "10"]
            top_intersections = [int(row["intersection"]) for row in top]
            ranks = [float(row["spearman"]) for row in top]
            out.extend(["", f"三个底物上，融合排序和任一单检查点的 Top-10 交集为 "
                        f"{min(top_intersections)}–{max(top_intersections)} 条，完整排序的 Spearman 相关为 "
                        f"{min(ranks):.3f}–{max(ranks):.3f}。"
                        "汇总同时保留训练同源过滤前后的检查点重叠，模型间一致性尚无概率校准依据。"
                        " [五个检查点排名对照](fixed_b01_ppest/checkpoint_rank_agreement.csv)", ""])
    a02_path = root / "fixed_a02/receipt.json"
    if a02_path.is_file():
        a02 = json.loads(a02_path.read_bytes())
        r2 = {row["assay_id"]: row for row in rates if row.get("dataset_id") == "A02" and row["method"] == "R2"}
        ncbi_path = root / "fixed_a02/ncbi_annotation_receipt.json"
        mapping = (f"UniProt {a02['uniprot_pages'][0]['release']} 与 {a02['roster_count']} 条面板序列中的 "
                   f"{a02['exact_uniprot_mappings']} 条精确匹配。")
        if ncbi_path.is_file():
            ncbi = json.loads(ncbi_path.read_bytes())
            found = sum(len(a["candidates"]) for a in ncbi["assays"].values())
            assessed = sum(a["status"] == "accession_linked_scope" for a in ncbi["assays"].values())
            mapping += (
                f"经 UniProt 和 UniParc 的公开 accession 链接，核对了 {ncbi['resolved_requested_accessions']:,} 个 NCBI 蛋白编号，"
                f"{ncbi['panel_with_exact_annotation_records']} 条面板序列拥有精确匹配的 NCBI 版本。"
                f"{assessed} 个有映射的目标在这些 NCBI 版本内共找到 {found} 条方向性 Rhea 或完整 EC 注释候选。"
                "对照范围为已验证的 accession 关联。NCBI 记录级文献没有被当作特定实验的直接证据。"
                " [序列映射](fixed_a02/ncbi_mapping.csv) · [注释收据](fixed_a02/ncbi_annotation_receipt.json)")
        out.extend(["", "#### Huang 2015 固定面板补充检索", "",
            mapping,
            "R2 参考酶来自面板以外的直接实验注释，排除了与面板完全相同的序列和已识别的同研究来源。MMseqs2 和 Pfam 使用原阈值处理所有 214 条历史全长序列。R2 表中的实测比例按各底物分别计算。",
            "", "| 底物水解 | R2 候选 | 实验检出 | 实验未检出 | 可评价阳性 | DRFP 结构相似反应数（去掉目标本身） |",
            "| --- | ---: | ---: | ---: | ---: | ---: |"])
        substrates = {"d_ribose_5_phosphate_hydrolysis": "D-核糖-5-磷酸", "d_galactose_6_phosphate_hydrolysis": "D-半乳糖-6-磷酸",
                      "d_glucose_6_phosphate_hydrolysis": "D-葡萄糖-6-磷酸", "d_mannose_6_phosphate_hydrolysis": "D-甘露糖-6-磷酸",
                      "d_fructose_6_phosphate_hydrolysis": "D-果糖-6-磷酸"}
        for assay, item in a02["assays"].items():
            row = r2.get(assay)
            metrics = [row[k] for k in ("candidates", "detected", "not_detected", "eligible_positives")] if row else ["不可估计"]*4
            out.append("| " + " | ".join([substrates[assay], *metrics, str(item["drfp"]["strict_structural_matches"])]) + " |")
        out.extend(["", "A02 的 DRFP 结构匹配没有落入现有具备蛋白检索支撑的反应范围，因此 R1 的固定面板蛋白命中率不可估计。D-半乳糖-6-磷酸缺少精确 Rhea 对应及符合要求的参考。各 SFLD 亚组结果为观察到的覆盖，当前没有该面板的亚组留出检索结果。", "",
            "[固定面板运行收据](fixed_a02/receipt.json) · [参考酶排查](fixed_a02/reference_audit.csv) · [UniProt 序列映射](fixed_a02/uniprot_mapping.csv) · [通道并集对照](fixed_a02_pairwise.csv) · [各 EzHit 检查点排序重叠](fixed_a02_ezhit_checkpoint_ablation.csv) · [实验阳性的检查点排名](fixed_a02_positive_ezhit_ranks.csv) · [Huang 2015](https://pubmed.ncbi.nlm.nih.gov/25848029/) · [独立拟南芥参考酶研究](https://pubmed.ncbi.nlm.nih.gov/23179445/)"])
        at_ten = {(row["assay_id"], row["method"]): row for row in read(root, "precision_at_k.csv")
                  if row["dataset_id"] == "A02" and row["k"] == "10" and row["precision_status"] == "estimable"}
        out.extend(["", "| 底物水解 | MMseqs2 Top-10 检出 | Pfam Top-10 检出 | EzHit Top-10 检出 |",
                    "| --- | ---: | ---: | ---: |"])
        for assay in a02["assays"]:
            detected = [at_ten.get((assay, code), {}).get("detected", "不可估计") for code in ("R2a", "R2b", "R3")]
            out.append("| " + " | ".join([substrates[assay], *detected]) + " |")
    strict_path = root / "r1_strict_sensitivity.csv"
    if strict_path.is_file():
        strict = next(row for row in read(root, strict_path.name) if row["rhea"] == "58149")
        out.extend(["", f"乙酸乙酯开放检索在排除同一反应和同研究来源的 R1 敏感性分析中保留 {strict['candidates']} 条候选，历史阳性仍在冻结库外。 [R1 来源敏感性](r1_strict_sensitivity.csv)"])
    li_dir = root / "fixed_a03_li"
    if (li_dir / "evaluation_receipt.json").is_file():
        proof = json.loads((li_dir / "evaluation_receipt.json").read_bytes())
        source = json.loads((li_dir / "input_receipt.json").read_bytes())
        retrieved = json.loads((li_dir / "retrieval_receipt.json").read_bytes())
        fixed_rates = {(row["assay_id"], row["method"]): row for row in read(li_dir, "experimental_hit_rate.csv")}
        at_five = {(row["assay_id"], row["method"]): row for row in read(li_dir, "precision_at_k.csv")
                   if row["scope"] == "historical_purified_AT_panel" and row["k"] == "5"}
        mapping = retrieved["R0_mapping"]
        out.extend(["", "#### Li 2020 转氨酶固定面板", "",
            f"原始工作表与 Goldman 发布的连续、二分类表逐条核对，共 {source['raw_pairs_verified']} 个配对。"
            f"对三个具有精确正向 Rhea 对应的底物使用相同的 {proof['full_length_final_scored']} 条全长序列。"
            f"UniProt 精确命中 {mapping['uniprot_exact']} 条序列，关联 NCBI Protein 精确命中 {mapping['ncbi_exact']} 条。"
            "R2 的参考酶来自独立研究。R1 在完整 Rhea 结构索引中检索，蛋白关联只回查预定的三个氨基酸底物反应，"
            "并排除目标反应本身和缺少试验前明确文献的关联。", "",
            "| 反应 | 可评价阳性 | R0 检出 | R2 并集检出 | EzHit Top-5 检出 | 训练归档正向完全重合行 |",
            "| --- | ---: | ---: | ---: | ---: | ---: |"])
        names = {"Ala": "L-丙氨酸", "Asp": "L-天冬氨酸", "Val": "L-缬氨酸"}
        for name, item in source["assays"].items():
            exposed = sum(row["forward_exact"] for row in proof["reaction_exposure"] if row["assay_id"] == name)
            out.append(f"| {names[item['substrate']]} | {item['native_labels']['detected']} | "
                       f"{fixed_rates[name, 'R0']['detected']} | {fixed_rates[name, 'R2']['detected']} | "
                       f"{at_five[name, 'R3']['detected']} | {exposed} |")
        pairs = {row["assay_id"]: row for row in read(li_dir, "fixed_panel_pairwise.csv") if row["pair"] == "R0+R2"}
        bounds = [pairs[name]["detected_right_only"] for name in source["assays"]]
        families = [row for row in read(li_dir, "family_generalization.csv")
                    if row["method"] == "R2" and row["eligible_positives"] != "0" and row["detected"] == "0"]
        out.extend(["", "按表内顺序，R2 相比 R0 分别补回 " + "、".join(bounds) + " 条实测阳性。"
                    "这三项的 R0 阳性均已包含在 R2 结果中。"
                    f"R2 在 {len(families)} 个有实测阳性的底物–类群组合中没有召回阳性。"
                    "每项反应只有一个独立参考类群，参考类群移除后缺少剩余种子，无法评价严格家族留出。"
                    " [两两组合](fixed_a03_li/fixed_panel_pairwise.csv) · [按类群分组](fixed_a03_li/family_generalization.csv)"])
        out.extend(["", f"训练或验证归档发现 {proof['exact_archive_sequence_hits']} 条精确序列重合，按同源阈值共剔除 "
            f"{proof['archive_homology_removed']} 条。三个反应都有正向训练暴露，过滤后的结果属于敏感性分析。"
            f"现行开放库覆盖该固定面板的 {source['panel_in_frozen_library']} 条序列。"
            "二分类沿用 Goldman 原处理规则。原始筛选的温度、pH 和读数单位仍待核对。"
            " [A03 固定面板命中](fixed_a03_li/experimental_hit_rate.csv) · [Top-K](fixed_a03_li/precision_at_k.csv)"
            " · [逐对暴露](fixed_a03_li/sequence_reaction_exposure.csv) · [移除通道](fixed_a03_li/fixed_panel_leave_one_out.csv)"
            " · [检索收据](fixed_a03_li/retrieval_receipt.json)"
            f" · [Li 2020]({source['paper']})", ""])
    open_a02 = root / "fixed_a02/open_frozen_v2"
    if (open_a02 / "evaluation_receipt.json").is_file():
        proof = json.loads((open_a02 / "evaluation_receipt.json").read_bytes())
        space = read(open_a02, "assay_search_space_audit.csv")
        hit_rates = {(row["assay_id"], row["method"]): row for row in read(open_a02, "experimental_hit_rate.csv")}
        leave = read(open_a02, "fixed_panel_leave_one_out.csv")
        names = {"d_ribose_5_phosphate_hydrolysis": "D-核糖-5-磷酸",
                 "d_galactose_6_phosphate_hydrolysis": "D-半乳糖-6-磷酸",
                 "d_glucose_6_phosphate_hydrolysis": "D-葡萄糖-6-磷酸",
                 "d_mannose_6_phosphate_hydrolysis": "D-甘露糖-6-磷酸",
                 "d_fructose_6_phosphate_hydrolysis": "D-果糖-6-磷酸"}
        out.extend(["", "#### Huang 2015 糖磷酸开放式回测", "",
            f"五个反应使用同一 {proof['database']['sequences']:,} 条冻结库。"
            f"逐序列和反应核对复用了 {proof['exact_score_reuse_sequences']} 条固定面板的原生 EzHit 输出。",
            "", "| 反应 | 实验阳性在库 / 全部 | R0 候选 / 检出 | R1 候选 / 检出 | R2 候选 / 检出 | R3 候选 / 检出 |",
            "| --- | ---: | ---: | ---: | ---: | ---: |"])
        for row in space:
            assay = row["assay_id"]
            cells = []
            for method in ("R0", "R1", "R2", "R3"):
                group = hit_rates.get((assay, method))
                cells.append(f"{group['candidates']} / {group['detected']}" if group else "不可估计")
            out.append(f"| {names[assay]} | {row['positive_in_library']} / {row['historical_positives']} | "
                       + " | ".join(cells) + " |")
        full = [row for row in leave if not row["removed_channel"] and not row["unavailable_channels"]]
        detected = sum(int(row["detected"]) for row in full)
        eligible = sum(int(row["eligible_positives"]) for row in full)
        out.extend(["", f"完整四通道可比的 {len(full)} 个反应共召回 {detected}/{eligible} 个库内实测阳性配对。"
            "半乳糖-6-磷酸有完整反应式，缺少精确 Rhea 映射与独立参考酶，仅评价 R1 化学检索和 R3。"
            "R0 的数据范围为冻结库已有注释。"
            " [开放命中](fixed_a02/open_frozen_v2/experimental_hit_rate.csv)"
            " · [通道状态](fixed_a02/open_frozen_v2/channel_completion.csv)"
            " · [移除通道](fixed_a02/open_frozen_v2/fixed_panel_leave_one_out.csv)"
            " · [训练暴露敏感性](fixed_a02/open_frozen_v2/training_exposure_sensitivity.csv)", ""])
        replay_path = open_a02 / "offline_replay_validation.json"
        recovery_path = open_a02 / "recovery_receipt.json"
        if replay_path.is_file() and recovery_path.is_file():
            replay = json.loads(replay_path.read_bytes())
            recovery = json.loads(recovery_path.read_bytes())
            out.extend([f"CCI 中断后从原评分库续跑，对已回传的 {recovery['verified_checkpoint_score_records']:,} 条断点记录逐条比对。"
                f"独立目录逐字节重建了 {len(replay['verified_files'])} 个评价文件。"
                " [断点核验](fixed_a02/open_frozen_v2/recovery_receipt.json)"
                " · [离线复验](fixed_a02/open_frozen_v2/offline_replay_validation.json)", ""])
    open_a03 = li_dir / "open_frozen_v2"
    if (open_a03 / "evaluation_receipt.json").is_file():
        proof = json.loads((open_a03 / "evaluation_receipt.json").read_bytes())
        space = read(open_a03, "assay_search_space_audit.csv")
        rates_by_assay = {(row["assay_id"], row["method"]): row for row in read(open_a03, "experimental_hit_rate.csv")}
        providers = {row["assay_id"]: row for row in read(open_a03, "channel_completion.csv")
                     if row["method"] == "R0_live_provider_replay"}
        uniprot = {row["assay_id"]: row for row in read(open_a03, "channel_completion.csv")
                   if row["method"] == "R0_live_uniprot"}
        names = {"l_alanine_transamination": "L-丙氨酸", "l_aspartate_transamination": "L-天冬氨酸",
                 "l_valine_transamination": "L-缬氨酸"}
        out.extend(["", "#### Li 2020 转氨酶开放式对照", "",
            f"三个反应使用同一 {proof['database']['sequences']:,} 条冻结库。"
            f"EzHit 在 CCI 完成 {proof['sequence_scores']:,} 条全长序列的五检查点评分，"
            f"其中 {proof['reused_fixed_sequences']} 条和固定面板的既有评分逐项一致。"
            "R2 使用同一蛋白库的 MMseqs2 和已核验的全 Pfam-A 扫描。", "",
            "| 反应 | 实验阳性在库 / 全部 | R0 候选 / 检出 | R1 候选 / 检出 | R2 候选 / 检出 | R3 候选 / 检出 |",
            "| --- | ---: | ---: | ---: | ---: | ---: |"])
        for row in space:
            name = row["assay_id"]
            r0 = next(code for code, complete in (
                ("R0_live_provider_replay", providers[name]["complete"]),
                ("R0_live_uniprot", uniprot[name]["complete"]), ("R0_frozen", "True")) if complete == "True")
            cells = []
            for code in (r0, "R1", "R2", "R3"):
                method = rates_by_assay.get((name, code))
                cells.append(f"{method['candidates']} / {method['detected']}" if method else "不可估计")
            out.append(f"| {names[name]} | {row['positive_in_library']} / {row['experiment_positives']} | "
                       + " | ".join(cells) + " |")
        complete_live = sum(row["complete"] == "True" for row in providers.values())
        complete_uniprot = sum(row["complete"] == "True" for row in uniprot.values())
        leave = read(open_a03, "leave_one_out.csv")
        union_counts = {row["assay_id"]: int(row["detected"]) for row in leave if not row["removed_channel"]}
        eligible = sum(int(row["positive_in_library"]) for row in space)
        detected = sum(union_counts.values())
        out.extend(["", f"三项普通入口的在线注释返回不可用，预先指定 Rhea–EC 后单独调用原生在线流程，"
            f"UniProt 和 NCBI 均完成的收据覆盖 {complete_live}/{len(providers)} 项，"
            f"独立核验到完整 UniProt 分页 {complete_uniprot}/{len(uniprot)} 项。"
            "R0 使用相应的完整双库结果、完整 UniProt 结果，或冻结库中已有的 Rhea 与完整 EC 记录。"
            "入库阳性用于召回分母，未入库的阳性和无对应试验记录的候选保留各自状态。"
            " [开放式命中表](fixed_a03_li/open_frozen_v2/experimental_hit_rate.csv) · [范围审计](fixed_a03_li/open_frozen_v2/assay_search_space_audit.csv)"
            " · [通道状态](fixed_a03_li/open_frozen_v2/channel_completion.csv) · [阳性原生排名](fixed_a03_li/open_frozen_v2/in_scope_lab_assays.csv)", "",
            f"按酶–反应配对计算，四通道并集召回了 {detected}/{eligible} 个库内实测阳性。"
            "同一序列可在不同反应中有不同标签。两两组合和逐一移除均按反应分别计算。"
            " [两两组合](fixed_a03_li/open_frozen_v2/pairwise.csv) · [逐一移除](fixed_a03_li/open_frozen_v2/leave_one_out.csv)", ""])
        ncbi_probe = open_a03 / "ncbi_provider_counts.json"
        if ncbi_probe.is_file():
            ncbi_queries = json.loads(ncbi_probe.read_bytes())["searches"]
            totals = [row["provider_reported_count"] for row in ncbi_queries
                      if row["route"] == "ec" and row.get("provider_reported_count") is not None]
            if len(totals) == len(space):
                out.extend([f"NCBI 的三项 EC 查询分别报告 {', '.join(f'{value:,}' for value in totals)} 个上游匹配。"
                    "这些计数用于诊断下载规模，未纳入候选池或评估分母。"
                    " [NCBI 查询收据](fixed_a03_li/open_frozen_v2/ncbi_provider_counts.json)", ""])
        if (open_a03 / "offline_replay_validation.json").is_file():
            replay = json.loads((open_a03 / "offline_replay_validation.json").read_bytes())
            out.extend([f"独立目录用冻结输入与评分归档逐字节重建了 {len(replay['verified_files'])} 个评价文件。"
                " [离线复验收据](fixed_a03_li/open_frozen_v2/offline_replay_validation.json)", ""])
    out.extend(["", "训练暴露过滤表保留原始结果以供对照。乙酸乙酯的同反应训练暴露使该任务退出严格评估。其余可开展的过滤敏感性只剔除已观测到的暴露，残余暴露状态仍为未知。",
        "", "[暴露过滤敏感性](exposure_filtered_sensitivity.csv) · [固定面板可用范围](fixed_panel_availability.csv)", "",
        "Top-K 表同时给出覆盖率与已测阳性比例。标准 Precision@K 仅在达到 K 条且标签完整时提供。首个检出之前已有未测记录时，MRR 记为不可估计。连续活性统计只在同一底物、同一实验端点内计算。", "",
        "### 家族与推荐边界", "", "在纤维二糖的两个已知阳性上，R2 的完整结果覆盖 GH1 与 GH3。对已封存证据逐家族去掉同家族参考后，两个留出家族分别失去各自的唯一阳性命中。该样本检验的是参考家族依赖。固定面板表也按原始家族标签分别统计 Gao 和 Esterase，按 SFLD 亚组分别统计 Huang。固定面板的分组指标表示观察到的覆盖。", ""])
    held = [row for row in read(root, "family_generalization.csv") if row["protocol"] == "reference_family_IV_holdout"]
    if held:
        fold = {row["method"]: row for row in held}
        mmseqs, hmmer = fold["R2a"], fold["R2b"]
        out.extend([f"乙酸乙酯固定面板按原实验的 Family IV 标签留出，并实际重跑 MMseqs2 和 Pfam。对该家族的 {mmseqs['eligible_positives']} 条历史阳性，"
            f"移除 Family IV 参考酶 Q8KQK1 后，MMseqs2 的命中由 {mmseqs['before_detected']} 降至 {mmseqs['detected']}，"
            f"仅使用保留参考酶关联 Pfam 的命中由 {hmmer['before_detected']} 变为 {hmmer['detected']}。"
            "本对照验证参考酶与关联 Pfam 的移除，剩余 Pfam 的训练成员未独立审计。"
            " [Family IV 来源](https://www.brenda-enzymes.org/enzyme.php?OrganismID=5092&UniProtAcc=Q8KQK1&ecno=3.1.1.113)"
            " · [保留参考酶的结构分类](https://pubmed.ncbi.nlm.nih.gov/26787467/)"
            " · [实际重跑收据](fixed_r2/58149_FIV/receipt.json)", ""])
    out.extend(["对候选进行湿实验优先级判断时，R0 和 R2 可提供可追溯的现有支撑，R1 提供反应化学依据，R3 独有候选需要独立实验验证。", "",
        "[训练暴露收据](testset_audit/training_receipt.json) · [来源审计](testset_audit/dataset_manifest.csv) · [搜索空间阳性覆盖](positive_search_space_coverage.csv) · [实测命中率](experimental_hit_rate.csv) · [预算召回](recall_at_k.csv) · [预算精确率](precision_at_k.csv) · [数据集等权宏平均](overall_dataset_macro.csv) · [家族覆盖](family_generalization.csv) · [结果工作簿](ablation_results.xlsx)", "",
        "原始试验来源可核对 Gao 与 Wakarchuk 2014 和 Martínez-Martínez 等 2018。 [Gao 2014](https://pubmed.ncbi.nlm.nih.gov/25225266/) · [Esterase 2018](https://pubmed.ncbi.nlm.nih.gov/29182315/)", "",
        "### 复现顺序", "",
        "使用 Python 已安装 NumPy、SciPy、Matplotlib、openpyxl 与 xlrd 的分析环境。默认输出均为 `results/phase3_ablation_final`。A02 已完成评分可直接从和本次报告同仓库发布的归档载入。", "",
        "```text", "python -m tools.audit_phase3_testset", "python -m tools.phase3_assay_labels",
        "python -m tools.phase3_assay_exposure", "python -m tools.phase3_training_homology",
        "python -m tools.phase3_ablation --output results/phase3_ablation_final",
        "python -m tools.phase3_a02_retrieval --online", "python -m tools.phase3_a02_ncbi --online",
        "python -m tools.phase3_fixed_similarity", "python -m tools.phase3_a01_annotation --online",
        "python -m tools.phase3_gao_references --online", "python -m tools.phase3_assay_evaluation",
        "python -m tools.phase3_ppest_panel", "python -m tools.phase3_ppest_compare references --online",
        "python -m tools.phase3_ppest_compare exposure", "python -m tools.phase3_ppest_compare evaluate",
        "python -m tools.phase3_li_panel",
        "python -m tools.phase3_li_compare retrieve --online",
        "python -m tools.phase3_li_compare exposure", "python -m tools.phase3_li_compare evaluate",
        "python -m tools.phase3_li_open retrieve",
        "python -m tools.phase3_li_open live-uniprot",
        "python -m tools.phase3_li_open live-providers",
        "python -m tools.phase3_li_open probe-ncbi",
        "python -m tools.phase3_li_open evaluate",
        "python -m tools.phase3_yang_labels <Oxford GTPredict_All_Data.zip 或原始受体 XLS>",
        "python -m tools.phase3_benchmark_eligibility", "python -m tools.phase3_ablation_deliverables", "```", ""])
    core_replay = root / "core_offline_replay_validation.json"
    if core_replay.is_file():
        replay = json.loads(core_replay.read_bytes())
        out.extend([f"独立目录复验了 {len(replay['verified_tables'])} 张基础消融结果表的原生字段。"
            "输入使用已发布的冻结检索归档和按哈希核对的历史实验面板。"
            " [基础消融复验收据](core_offline_replay_validation.json) · [冻结实验输入](core_assay_inputs.zip)", "",
            "在独立的发布检出目录解包冻结实验输入，并从该目录执行以下两条命令即可重算基础消融表。"
            "现有发布目录已包含纤维二糖物种过滤前的核验快照。", "",
            "```text",
            "python -m zipfile -e results/phase3_ablation_final/core_assay_inputs.zip .",
            "python -m tools.phase3_ablation --output results/phase3_ablation_final",
            "```", ""])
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
