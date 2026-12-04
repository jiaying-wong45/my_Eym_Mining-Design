"""Write the result analysis from the actual archived data and run metrics."""

import re

from .discovery import DISCOVERY_LABELS
from .pipeline import read_json
from .esmfold import ESMFOLD_STATUS_LABELS
from .residues import (
    LITERATURE_STATUS_LABELS, REFERENCE_BASIS_LABELS, SITE_USE_LABELS, literature_links, paper_url,
    residue_label, site_screen_summary, structure_site_label,
)
from .review import METRIC_LABELS, prediction_gaps
from .sources import RAW, digest, write_json
from .structures import PDBE_STATUS_LABELS
from .template_model import TEMPLATE_STATUS_LABELS


def archives():
    sources = []
    receipts = sorted(RAW.glob("*.meta.json"))
    for folder in ("esmfold", "template_models"):
        receipts.extend(sorted((RAW / folder).glob("*.pdb.meta.json")))
    for path in receipts:
        actual = path.with_name(path.name.removesuffix(".meta.json"))
        row = read_json(path, {})
        checksum = row.get("sha256")
        sources.append({**row, "file": actual.relative_to(RAW).as_posix(),
                        "verified": bool(checksum and actual.is_file() and digest(actual) == checksum)})
    verified = {row["file"] for row in sources if row["verified"]}
    errors = [
        read_json(path) for path in sorted(RAW.glob("*.error.json"))
        if path.name.removesuffix(".error.json") not in verified
    ]
    return {"sources": sources, "errors": errors}


def known(value):
    return value if value is not None else "缺"


def report_case(result):
    steps = result["steps"]
    counts = {grade: sum(s["evidence_counts"].get(grade, 0) for s in steps) for grade in "ABC"}
    reference = ""
    if result["doi"]:
        reference = f" [案例论文](https://doi.org/{result['doi']})"
    elif steps[0].get("rhea_url"):
        reference = f" [Rhea 反应记录]({steps[0]['rhea_url']})"
    lines = [
        f"## {result['title']}", "",
        f"输入为 **{result['target_reaction']}**。输出 {sum(counts.values())} 条候选记录，"
        f"其中 A 级 {counts['A']} 条、B 级 {counts['B']} 条、C 级 {counts['C']} 条。"
        f"每步最多导出 {result['limit']} 条，序列去冗余阈值为 {result['similarity_threshold']:.0%}。"
        + reference, "",
    ]
    for event in result.get("tool_trace", ()):
        if event["tool"] == "match_seed_reaction" and event["status"] in {"unavailable", "unmatched"}:
            lines.append(f"- 示例酶 {event['submitted']}。{event['message']}")
    if ranking := result.get("combination_ranking"):
        pooled = sum(len(rows) for rows in result["candidate_pool"].values())
        category = "多步组合" if len(ranking["groups"]) > 1 else "排序条目"
        lines.extend([f"完整候选池含 {pooled} 条去冗余记录，生成 {ranking['count']} 项{category}。", ""])
    if result["route_source"] == "rhea_match":
        step = steps[0]
        lines.extend([f"数据库方程式为 {step['equation']}。", ""])
        if step["unprovided_participants"]:
            lines.extend([f"输入省略了方程式中的 {step['unprovided_participants']} 个参与物。", ""])
    lines += [
        "| 步骤 | 角色 | Rhea 映射的 EC | 检索记录 审核/未审核 | 去冗余组 | 候选 A/B/C | InterPro 覆盖 | RefSeq 序列一致 |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    roles = {"core": "核心酶", "auxiliary": "辅助酶", "chemical": "自发反应"}
    for step in steps:
        rows, coverage = step["candidates"], step["query_rows"]
        counts = "/".join(str(step["evidence_counts"].get(grade, 0)) for grade in "ABC")
        families = sum(bool(row["interpro"]) for row in rows)
        matches = sum(bool(row["ncbi_exact_sequence"]) for row in rows)
        lines.append(
            f"| {step['label']} | {roles[step['role']]} | {', '.join(step['ec_rhea_snapshot']) or '—'} | "
            f"{known(coverage.get('reviewed'))}/{known(coverage.get('unreviewed'))} | {step['unique_clusters']} | "
            f"{counts} | {families}/{len(rows)} | {matches}/{len(rows)} |"
        )
    lines += ["", "### 结果分析", ""]
    if (summary := result.get("llm_summary")) and summary["status"] == "ok":
        plain = " ".join(summary["summary"].split())
        plain = re.sub(r"([\\`*_{}\[\]<>])", r"\\\1", plain)
        lines.extend([f"**DeepSeek 统计摘要**  {plain}", ""])
    if result["applied_exploratory_models"]:
        endpoints = "、".join(model["endpoint"] for model in result["applied_exploratory_models"].values())
        lines.extend([
            f"本次候选排序使用探索性预测目标 {endpoints}。约束条件和家族上的校准仍缺失。", "",
        ])
    if result.get("selection_priority") == "predicted_performance" and "solubility" in result["weights"]:
        host = result.get("requested_expression_host", result.get("expression_host"))
        solubility = result["applied_exploratory_models"].get("solubility", {})
        if host:
            lines.append(f"本次选择的表达宿主为 {host}。")
        model_name = solubility.get("model_name")
        model_label = f"{model_name} 模型" if model_name else "模型"
        if solubility.get("fallback"):
            lines.append(f"本次使用 {solubility['expression_host']} 的后备{model_label}，可溶表达分按该宿主解释。")
        elif solubility:
            lines.append(f"本次使用 {solubility['expression_host']} 的 {model_label}预测可溶表达。")
        else:
            lines.append("本次缺少可用的可溶表达预测，所选目标的综合分留空。")
        lines.append("")
    for step in steps:
        for note in [*step.get("seed_warnings", ()), step.get("candidate_source_issue")]:
            if note:
                lines.append(f"- **{step['label']}** {note}")
        if source := step.get("chemical_source"):
            lines.append(f"- **{step['label']}** 按自发反应记录。 [原始研究]({source})")
        if step["role"] == "chemical":
            continue
        rows = step["candidates"]
        if method := DISCOVERY_LABELS.get(step.get("discovery_method")):
            links = []
            if url := step.get("rhea_url"):
                links.append(f"[Rhea 反应记录]({url})")
            if doi := step.get("doi"):
                links.append(f"[原始论文](https://doi.org/{doi})")
            lines.append(f"- **{step['label']}** 采用{method}。 {' '.join(links)}".rstrip())
            if error := step.get("resolution_error"):
                lines.append(f"  {error}")
            if analogues := step.get("analogy_evidence"):
                references = "、".join(f"[RHEA:{row['rhea']}](https://www.rhea-db.org/rhea/{row['rhea']})"
                                       for row in analogues)
                lines.append(f"  依据同类转化扩展，目标反应的活性待验证。 {references}")
        if mining := step.get("seed_mining"):
            seeds = "、".join(f"{row['name']}（{row['accession']}）" for row in mining["seeds"])
            lines.append(
                f"- **{step['label']}** 用 {seeds or '待核验的参考序列'} 扩展检索。"
                f"比对和证据筛选后保留 {mining['precluster_hits']} 条记录，再进行去冗余与排名。"
            )
        if screen := step.get("literature_site_screen"):
            excluded = result.get("combination_ranking", {}).get("excluded_by_sites", {}).get(step["id"], ())
            lines.append(f"- **{step['label']} 关键位点筛选** {site_screen_summary(step, len(excluded))}。")
            counts = screen["counts"]
            if counts:
                if counts.get("priority_review"):
                    lines.append(f"- **{step['label']} 位点排序** {counts.get('priority_supported', 0)} 条候选获得排序支持，"
                                 f"{counts.get('priority_caution', 0)} 条候选降低优先级。")
                lines.append(f"- **{step['label']} 文献位点结构复核** 核查 {counts.get('checked', 0)} 条候选记录。"
                             f"结构支持保留必需位点 {counts.get('matched', 0)} 条，"
                             f"结构对应残基不同 {counts.get('different', 0)} 条，"
                             f"必需位点结构证据待补 {counts.get('pending', 0)} 条。")
                if advisory := counts.get("advisory"):
                    lines.append(f"  其中 {advisory} 条记录执行辅助位点比较，局部对应及证据状态见结果 JSON。")
                lines.append("  - 使用参考酶的实验结构比对候选的实验或预测结构。"
                             "整体采用双向 TM-score 较小值 ≥ 0.50 且双向覆盖率 ≥ 70%。"
                             "局部要求对应位点和其前后三位中至少两个邻近残基的 Cα 叠合距离小于 5 Å。"
                             "预测结构与实验参考共享模板时，结果仅作参考。")
                lines.append("  - 保留文献位点是对参考酶机制的结构支持。Cα 比对无法验证侧链构型、辅因子配位或催化活性。")
            else:
                lines.append(f"- **{step['label']} 公开文献检索**")
            metrics = {"kcat": "活性", "tm": "热稳定性", "solubility": "可溶性"}
            for entry in screen["references"]:
                goal = metrics[entry["metric"]]
                search = entry["literature"]
                basis = REFERENCE_BASIS_LABELS.get(entry.get("reference_basis"), "历史记录")
                identity = f"{entry['seed']}（{entry['accession']}，{basis}）"
                if search["status"] == "ok":
                    lines.append(f"  - {identity}的{goal}检索返回 {len(search['papers'])} 篇文献。"
                                 f"快照为 `{search['snapshot']}`。")
                elif label := LITERATURE_STATUS_LABELS.get(search["status"]):
                    lines.append(f"  - {identity}的{goal}文献。{label}。")
                if not entry["sites"]:
                    lines.append(f"  - {identity}的{goal}暂无经过核验的位点筛选条件。")
                for site in entry["sites"]:
                    use = SITE_USE_LABELS[site["mode"]]
                    citation = f" [原论文]({url})" if (url := paper_url(site)) else ""
                    lines.append(f"  - {identity}的 {site['reference']}{site['position']}作为{use}。"
                                 f"{site['evidence']}{citation}")
            papers = list(literature_links(screen))
            if papers:
                lines.append(f"  - 共整理 {len(papers)} 条去重后的公开文献线索，完整索引见 result.json。")
                for paper in papers[:6]:
                    link = f" [论文记录]({paper['url']})" if paper["url"] else ""
                    lines.append(f"    - {paper['title']}（{paper['provider']}）。{link}")
            if disagreements := screen.get("sequence_disagreements"):
                lines.append(f"  - 序列位点不同的 {len(disagreements)} 条候选也进入结构复核。")
                for candidate in disagreements:
                    alignment = candidate["structure_alignment"]
                    detail = ""
                    if alignment:
                        model = alignment["candidate_structure"]
                        ref = alignment["reference_structure"]["id"]
                        detail = f" 参考 {ref}，候选采用 {model['type']}（{model['id']}），TM-score {alignment['tm_score']:.3f}。"
                    for site in candidate["sites"]:
                        lines.append(
                            f"    - {candidate['accession']} · {site['reference']}{site['position']}，"
                            f"序列对应 {residue_label(site)}，结构对应 {residue_label(site['structure'])}。"
                            f"{structure_site_label(site)}。{detail}"
                        )
        for check in (step.get("structure_search") or {}).get("reference_sources", ()):
            if label := PDBE_STATUS_LABELS.get(check.get("pdbe")):
                lines.append(f"- **{step['label']}** 为 {check['accession']} 补查 PDBe。{label}。")
        if rows:
            families = len({signature for row in rows if (signature := tuple(sorted(row["pfam"])))})
            structure = step.get("structure_search")
            prediction = step.get("performance_prediction")
            lines.append(f"- **{step['label']}** 去冗余后有 {step['unique_clusters']} 条候选。"
                         f"已导出的阶段记录包含 {families} 种 Pfam 注释组合。")
            if prediction:
                lines.append(f"  - 共 {prediction['complete_scores']}/{prediction['candidate_count']} 条候选有完整预测评分。")
                for metric, reason, count in prediction_gaps(step, result["candidate_pool"][step["id"]]):
                    lines.append(f"  - {METRIC_LABELS[metric]}有 {count} 条候选缺少预测值。{reason}。")
                if context := prediction.get("activity_context"):
                    if context["substrate"]:
                        names = "、".join(row["name"] for row in context["reactants"])
                        lines.append(f"  - 活性预测输入的反应物为 {names}。")
            if structure:
                pool = result.get("candidate_pool", {}).get(step["id"], rows)
                with_coordinates = sum(bool(row.get("coordinate_source") or
                                            (row.get("structure_alignment") or {}).get("candidate_structure"))
                                       for row in pool)
                eligible = sum(row.get("structure_status") == "eligible" for row in pool)
                partial = sum(row.get("structure_status") == "partial_alignment" for row in pool)
                lines.append(f"  - 去冗余后的 {len(pool)} 条候选中，{with_coordinates} 条有三维坐标，"
                             f"{eligible} 条通过整体结构比对阈值，{partial} 条只有局部结构比对结果。")
                if with_coordinates < len(pool) and structure.get("af3") in {"not_configured", "missing_dependencies"}:
                    lines.append(f"  - 另有 {len(pool) - with_coordinates} 条候选缺少三维坐标。"
                                 "AlphaFold 3 本地推理环境尚未配置完整。")
                if swiss := structure.get("swiss_model"):
                    lines.append(f"  - SWISS-MODEL 提供了 {swiss.get('repository', 0)} 份公开仓库模型和 "
                                 f"{swiss.get('modeled', 0)} 份提交建模获得的模型。")
                if alternatives := structure.get("fallback_models"):
                    esm = alternatives["esmfold"].get("modeled", 0)
                    local = alternatives["template"].get("modeled", 0)
                    lines.append(f"  - 备选建模获得 {esm} 份 ESMFold 结构和 {local} 份本地模板重建坐标。")
                    if regional := alternatives.get("regional_template", {}).get("modeled"):
                        lines.append(f"  - 本地同源模板另补齐 {regional} 份局部主链模型，覆盖率按完整序列计算。")
                    for method, labels in (("esmfold", ESMFOLD_STATUS_LABELS), ("template", TEMPLATE_STATUS_LABELS),
                                           ("regional_template", TEMPLATE_STATUS_LABELS)):
                        for status, label in labels.items():
                            if count := alternatives.get(method, {}).get(status):
                                lines.append(f"    - {count} 条序列。{label}。")
                    if local:
                        lines.append("  - 模板重建坐标通过全序列和主链连续性校验，结构比对仅供参考。")
                if gaps := structure.get("structure_gaps"):
                    lines.append(f"  - 核查到 {len(gaps)} 条待补坐标的参考或候选记录，逐条状态见 result.json。")
                    if missing_token := sum(gap["status"] == "token_missing" for gap in gaps):
                        lines.append(f"  - 待补坐标的序列中，有 {missing_token} 条缺少 SWISS-MODEL 提交令牌。")
        else:
            status = step.get("resolution_error", "在本次快照中没有通过过滤的序列候选。")
            lines.append(f"- **{step['label']}** {status}")
        if step.get("doi"):
            lines.append(f"- **{step['label']}** 的实验依据来自[本步原始论文](https://doi.org/{step['doi']})。")
    compatible = result["compatibility"]
    if ranking := result.get("combination_ranking"):
        group_counts = " × ".join(str(len(group["members"])) for group in ranking["groups"])
        lines.extend(["", "### 组合排序", "",
                      f"候选组数量为 {group_counts or '0'}，共 {ranking['count']:,} 项。"
                      "依据活性、可溶性、热稳定性、来源及合格结构比对分数排序，联合表现仍待实测。"
                      "每个成员的原始性能、来源和结构证据保存在 result.json。"])
        if len(ranking["groups"]) == 2:
            lines.append("完整两两排序见 combinations.csv。每个组合附各成员的原始数值、组内评分范围、"
                         "指标权重、得分贡献和计分依据。")
        for link in ranking["links"]:
            intermediates = "、".join(link["intermediates"]) or "待核对"
            lines.append(f"- {link['from']} → {link['to']}，中间体 {intermediates}。")
    if compatible:
        external = ", ".join(compatible["cofactors"]) or "无"
        windows = sum(
            comparison["status"] != "unknown"
            for step in steps for row in step["candidates"] for comparison in row["stage_optimum_alignment"]
        )
        lines += [
            "", "### 级联检查", "",
            f"程序从整理的步骤识别出 {len(compatible['links'])} 条代谢物衔接，"
            f"有 {len(compatible['unavailable_reactants'])} 项主链输入未闭合。"
            f"外部辅因子及再生相关底物包括 {external}。条件检查为**{compatible['stage_status']}**。"
            f"候选清单中可判定 {windows} 项最适条件比较，完整兼容性仍为未知。",
            "",
        ]
        for caution in compatible["cautions"]:
            lines.append(f"- {caution}。")
    if result["route_source"] in {"rhea_match", "explicit_chain", "literature_match", "seed_query", "open_reaction"}:
        return [*lines, ""]
    benchmark = result["benchmark"]
    lines += ["", "### 文献基准", ""]
    for observation in result["literature_observations"]:
        lines.append(f"- {observation['name']} **{observation['value']} {observation['unit']}**（{observation['context']}）。")
    if result["literature_activity"]:
        lines += [
            "", "CTP 论文表 1 的六项比活性由本地正文 XML 提取，测定条件各异。", "",
            "| 酶 | 来源 | 比活性 U/mg |", "|---|---|---:|",
        ]
        lines += [
            f"| {record['name']} | {record['organism']} | {record['value']} ± {record['error']} |"
            for record in result["literature_activity"]
        ]
    if benchmark["eligible"]:
        k = benchmark["k"]
        lines += [
            "",
            f"依据能定位同一构建体的文献参考，Recall@{k} 为 "
            f"{benchmark['hits']}/{benchmark['eligible']}，MRR 为 {benchmark['mrr']:.3f}。"
            "回测使用固定快照，参考编号未加入候选下载查询。",
        ]
    else:
        lines += ["", "本次没有可用于精确召回评估的参考构建体，Recall@K 和 MRR 留空。"]
    for reference in benchmark["references"]:
        if reference["rank"]:
            rank = f"第 {reference['rank']} 名"
        elif reference.get("accession") or reference.get("sha256"):
            rank = "未命中"
        else:
            rank = "未纳入分母"
        lines.append(f"- {reference['name']}（{reference['step']}）{rank}。{reference.get('note', '')}")
    return [*lines, ""]


def make_report(results, out):
    manifest = archives()
    write_json(out / "data_manifest.json", manifest)
    number = sum(len(step["candidates"]) for item in results for step in item["steps"])
    scores = sum(
        row["performance_score"] is not None
        for item in results for step in item["steps"] for row in step["candidates"]
    )
    lines = [
        "# 酶挖掘计算验证报告", "",
        f"本次使用公开数据库快照完成 {len(results)} 项分析，导出 {number} 条候选记录。"
        f"其中 {scores} 条具有本次权重所要求的全部可比性能值，"
        "其余条目依据可用的结构和功能证据排序。案例论文的实验指标作为外部基准记录。",
        "",
        "反应检索使用 Rhea、已核验的论文与参考酶记录，以及受支持的相似反应。"
        "相似反应只提供待验证候选。UniProt 检索记录审核状态、分页覆盖及下载完成状态。"
        "工业案例分析保留细胞生物来源的条目。相似性聚类使用匹配块比例，并保留完全相同序列的交叉编号。"
        "A 级依据可追溯的直接实验记录，B 级依据人工审核的匹配或近缘反应，"
        "C 级表示仍需核验的数据库条目。", "",
    ]
    for result in results:
        lines.extend(report_case(result))
    lines += ["## 性能模型基线", ""]
    model_cards = sorted((out / "models").glob("*/metrics.json"))
    applied = {metric: model for result in results for metric, model in result["applied_exploratory_models"].items()}
    if not model_cards and applied:
        for model in applied.values():
            test = model.get("test_metrics", {})
            metrics = "，".join(f"{key.upper()} {test[key]:.3f}" for key in ("mae", "rmse", "auroc") if key in test)
            if metrics:
                lines.append(f"- {model['endpoint']} 在 {model['n_test']} 条外部测试记录上的结果为 {metrics}。")
        lines += ["", "模型尚未针对本案例独立校准。", ""]
    elif not model_cards:
        lines += ["当前运行没有已完成的性能模型基准。", ""]
    lines += [
        "| 目标 | 训练/校准/测试 | 测试主要指标 | 常数对照 |",
        "|---|---:|---|---|",
    ] if model_cards else []
    for path in model_cards:
        card = read_json(path)
        metrics, baseline = card["metrics"], card["constant_baseline"]
        sample = f"{card['n_train']}/{card['n_validation']}/{card['n_test']}"
        if card["kind"] == "solubility":
            comparison = f"AUROC {metrics['auroc']:.3f}，AUPRC {metrics['auprc']:.3f}"
            control = f"AUROC {baseline['auroc']:.3f}，AUPRC {baseline['auprc']:.3f}"
        else:
            comparison = f"MAE {metrics['mae']:.3f}，RMSE {metrics['rmse']:.3f}"
            control = f"MAE {baseline['mae']:.3f}"
        lines.append(f"| {card['target']} | {sample} | {comparison} | {control} |")
    if model_cards:
        has_predictions = any(result["applied_exploratory_models"] for result in results)
        lines += [
            "",
            "基线模型使用氨基酸组成和二肽特征。活性模型还使用反应物 SMILES 特征及可获得的温度和 pH。"
            "训练与测试移除了完全相同序列之间的重叠。模型仍缺少案例域的独立校准。"
            + ("候选预测值用于探索性比较。" if has_predictions else "默认候选清单中缺少直接依据的性能值留空。"),
            "",
        ]
    for path in model_cards:
        card = read_json(path)
        lines.append(
            f"- {card['target']} 的划分依据为 {card['grouping']}。"
            f" [模型卡和详细指标](models/{path.parent.name}/metrics.json)"
        )
    failed = read_json(out / "models" / "run_status.json", {}).get("failed", {})
    if failed:
        lines.extend(["", *[f"- 未完成 {key} 基线，原因是 {value}" for key, value in failed.items()]])
    sensitivity_path = out / "exploratory_screening" / "weight_sensitivity.json"
    sensitivity = read_json(sensitivity_path)
    if sensitivity:
        total = len(sensitivity["per_step"])
        changed = sensitivity["changed_first_hits"]
        shared = sum(row["common_in_top10"] for row in sensitivity["per_step"]) / total
        lines += [
            "",
            f"CTP 探索性实验把 Tm 权重从 0.5 提至 0.8，并将可溶表达权重从 0.5 降至 0.2。"
            f"有 {changed}/{total} 个步骤的首位候选改变，前十名名单平均重合 {shared:.1f} 条。"
            "这些变化反映模型和权重对排序的影响。"
            " [权重敏感性结果](exploratory_screening/weight_sensitivity.json)",
        ]
    lines += [
        "", "## 数据及复现", "",
        f"校验通过的来源存档有 {sum(row['verified'] for row in manifest['sources'])} 份。"
        "各文件的 URL、获取日期、发布版本和 SHA-256 见[数据来源清单](data_manifest.json)。",
    ]
    if manifest["errors"]:
        lines.append(
            "尚未直接取得的请求文件包括 "
            + "、".join(row["file"] for row in manifest["errors"]) + "。"
        )
    lines += [
        "", "## 研究边界", "",
        "- CTP 和青霉素 G 路线来自论文。通用入口识别 Rhea 已收录的单步反应，尚无独立反应集上的 EC 泛化成绩。",
        "- 每个序列的 InterPro 和 Pfam 条目是数据库注释。跨家族泛化仍需家族分组的独立测试集。",
        "- Pfam 注释组合体现标注多样性，须进一步核对每个家族的催化机制和目标底物证据。",
        "- 存档规模与证据质量限制各步候选数量。级联条件及变体优势需要相应实验数据支持。",
        "",
    ]
    (out / "analysis_report.md").write_text("\n".join(lines), encoding="utf-8")
