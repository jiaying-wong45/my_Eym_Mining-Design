"""Local Streamlit entry point for the same agent used by the CLI."""

import json
import sqlite3
import subprocess
from collections import Counter
from datetime import datetime
from math import isfinite
from pathlib import Path
from time import time
from urllib.parse import urlencode

import streamlit as st

from tools.cci_job import project_path
from tools.ezhit_gpu_config import DEFAULT_RUNTIME, public_key, save_profile
from combination_view import show_combination_results
from enzyme_miner.agent import is_cascade_request
from enzyme_miner.checkpoints import input_signature
from enzyme_miner.compound_names import review_compound_aliases
from enzyme_miner.discovery import DISCOVERY_LABELS
from enzyme_miner.esmfold import ESMFOLD_STATUS_LABELS
from enzyme_miner.history import SHANGHAI, confirmed_compound_aliases, list_searches, load_search, search_status
from enzyme_miner.literature_review import REVIEW_LABELS, SUBMISSION_LIMIT, pending_literature, validate_literature_text
from enzyme_miner.models import host_key, solubility_model_hosts, solubility_prediction_model
from enzyme_miner.prediction_materials import prediction_material_requests, structure_material
from enzyme_miner.site_comparison import chinese_site_evidence, inspect_selected_sites
from enzyme_miner.seeds import examples as submitted_examples, submitted_sequence
from enzyme_miner.residues import (
    LITERATURE_STATUS_LABELS, REFERENCE_BASIS_LABELS, SITE_USE_LABELS, literature_links, paper_url,
    residue_label, site_screen_summary, structure_site_label,
)
from enzyme_miner.review import (
    METRIC_LABELS, REACTION_EVIDENCE_LABELS, coverage_counts, participating_sites,
    predicted_value, prediction_gaps, prediction_missing_reason,
)
from enzyme_miner.sources import QUERY_ONLY, ROOT, write_json
from enzyme_miner.workbench_tasks import (
    ACTIVE, RESUMABLE, estimate_completion, latest_task, past_completion_times, result_structure_pending,
    recheck_saved_literature, request_task_stop, saved_cascade_homology, start_structure_retry, start_task, submit_task, task_cascade_result,
    task_inputs, task_status,
)
from enzyme_miner.structures import MIN_COVERAGE, PDBE_STATUS_LABELS, full_length_structure_score
from enzyme_miner.swiss import SWISS_STATUS_LABELS
from enzyme_miner.template_model import TEMPLATE_STATUS_LABELS
from page_scrollbars import show_page_scrollbars

PAGE_TITLE = "Eym-Mining Agent"
ASSETS = Path(__file__).parent / "assets"
RESULTS = ASSETS.parent / "results"
HISTORICAL_REPLAY = RESULTS / "EnzyMind_minimum_loop" / "per_query_results" / "web_panels.json"
DECISION_METHODS = {
    "V3": "V3 固定融合", "V4": "V4 自适应调用",
    "V5": "V5 自适应排序", "V6": "V6 联合决策",
}
VIEWS = {"task": "挖酶任务", "results": "候选结果", "evidence": "证据与日志", "history": "历史记录"}
MINING_CHANNELS = {"annotation": "精确注释（Rhea / UniProt / NCBI）", "reaction_similarity": "相似反应（DRFP）",
                   "homology": "序列与家族（MMseqs2 / HMMER）", "ezhit": "模型检索（EzHit）"}

TASK_EXAMPLES = (
    ("葡萄糖磷酸化", "D-glucose + ATP → D-glucose 6-phosphate + ADP", "P04807"),
    ("甘油 → 甘油酸 → 丙酮酸", "甘油 → 甘油酸 → 丙酮酸", "QKN69540.1, WP_132585145.1"),
    ("胞苷 → CTP", "胞苷 → CTP", ""),
    ("D-lactate + NAD(+) → pyruvate + NADH", "D-lactate + NAD(+) → pyruvate + NADH", ""),
    ("Ethyl acetate + water → ethanol + acetate", "Ethyl acetate + water → ethanol + acetate", ""),
    ("5-Aminopentanal → 5-aminovalerate", "5-Aminopentanal → 5-aminovalerate", "NP_415903.4"),
)

SCREENING_GOALS = {
    "活性": ("kcat",),
    "可溶性": ("solubility",),
    "热稳定性": ("tm",),
    "活性 + 可溶性": ("kcat", "solubility"),
    "活性 + 热稳定性": ("kcat", "tm"),
    "活性 + 可溶性 + 热稳定性": ("kcat", "solubility", "tm"),
}

PREDICTION_LABELS = {
    "kcat": "预测 kcat（s⁻¹）",
    "solubility": "可溶表达预测值（0–1）",
    "tm": "预测 Tm（°C）",
}

SITE_GOALS = {"kcat": "活性", "tm": "热稳定性", "solubility": "可溶性"}
SPECIES_OPTIONS = {
    "": "不限物种",
    "Escherichia coli": "大肠杆菌（Escherichia coli）",
    "Bacillus subtilis": "枯草芽孢杆菌（Bacillus subtilis）",
    "Saccharomyces cerevisiae": "酿酒酵母（Saccharomyces cerevisiae）",
    "Arabidopsis thaliana": "拟南芥（Arabidopsis thaliana）",
    "Oryza sativa": "水稻（Oryza sativa）",
    "其他": "其他",
}

STRUCTURE_STATUS = {
    "eligible": "参与结构排序",
    "below_threshold": "低于结构排序阈值",
    "shared_template": "与参考共享建模模板",
    "template_dependent": "模板重建结构，比对供参考",
    "partial_alignment": "已比较对应结构片段，供参考",
    "no_structure": "缺少可用结构",
    "alignment_failed": "结构比对未完成",
    "below_fragment_minimum": "比对已执行，片段过短",
    "insufficient_common_coordinates": "共同坐标不足，无法比对",
    "structure_lookup_failed": "结构查询中断",
    "reference": "本步结构参考",
    "not_aligned": "已取得结构，待比对",
}


def structure_outcome(row):
    """Explain legacy no-score rows using recorded pair outcomes, leaving exports untouched."""
    status = row.get("structure_status")
    if status != "alignment_failed":
        return status
    outcomes = {pair.get("status") for pair in row.get("structure_pairs") or ()}
    if outcomes and outcomes <= {"below_fragment_minimum", "insufficient_common_coordinates"}:
        return "below_fragment_minimum" if "below_fragment_minimum" in outcomes else "insufficient_common_coordinates"
    return status


def structure_lookup_notes(lookup, *, compact=False):
    labels = {
        "source_unavailable": "查询失败，未取得可核验响应",
        "no_records": "未查到结构记录",
        "not_cached": "无可用的本地缓存",
        "no_uniprot_id": "缺少可核验的 UniProt 编号",
        "no_matching_model": "返回的模型中没有序列一致的单链结构",
        "no_coordinate_file": "有模型记录，坐标文件不可用",
        "invalid_response": "返回格式无效",
        "invalid_snapshot": "映射记录无法核验",
        "no_coordinates": "结构文件中没有可读的 Cα 坐标",
        "hits": "已找到序列命中，坐标仍需核验",
        "unsupported_sequence": "序列长度不支持该查询",
        "sequence_mismatch": "坐标链与候选序列不匹配",
        "below_threshold": f"有结构映射，覆盖率低于 {MIN_COVERAGE:.0%}",
    }
    notes = []
    for entry in lookup.get("attempts", ()):
        status = entry.get("status")
        if status == "matched":
            continue
        if status == "low_confidence":
            usable, length = entry["usable_residues"], entry["sequence_length"]
            if compact:
                reason = (f"可信坐标不足（{usable}/{length}）" if usable
                          else f"置信度不足（最高 {entry['max_plddt']:.2f}）")
            else:
                reason = (f"{usable}/{length} 个残基达到 pLDDT ≥ {entry['minimum_plddt']}，"
                          f"最高 {entry['max_plddt']:.2f}，至少需要 {entry['required_residues']} 个可用残基")
        elif status == "insufficient_coverage":
            counts = f"{entry['usable_residues']}/{entry['sequence_length']}"
            reason = (f"坐标覆盖不足（{counts}）" if compact
                      else f"只有 {counts} 个可用残基，至少需要 {entry['required_residues']} 个")
        else:
            reason = labels.get(status, "查询结果无法确认")
        source = entry["source"]
        identifier = entry.get("model_id") or entry.get("id")
        if identifier and not compact:
            source += f" {identifier}"
        priority = (0 if status in {"low_confidence", "insufficient_coverage", "sequence_mismatch",
                                    "no_matching_model", "no_coordinate_file", "below_threshold"}
                    else 1 if status == "source_unavailable" else 2)
        note = reason if compact and status in {"low_confidence", "insufficient_coverage"} else f"{source} · {reason}"
        notes.append((priority, note))
    if compact and notes and all(priority == 2 for priority, _ in notes):
        absent = {entry["source"] for entry in lookup.get("attempts", ()) if entry.get("status") == "no_records"}
        if {"PDBe", "AlphaFold DB"} <= absent:
            return ["实验和预测库均无匹配"]
    reasons = list(dict.fromkeys(note for _, note in sorted(notes, key=lambda pair: pair[0])))
    if lookup and not lookup.get("online") and (not compact or not reasons):
        reasons.insert(0, "本次只查询本地结构缓存")
    return reasons


def show_structure_alignment(alignment):
    if reference := alignment.get("reference_accession"):
        st.write(f"比对对象为本步参考酶 {reference}。")
    scope = "局部" if alignment.get("partial") else "整体"
    score = f"US-align {scope} TM-score 为 {alignment['tm_score']:.3f}"
    if alignment.get("tm_reference") is not None and alignment.get("tm_candidate") is not None:
        score += (f"（参考链归一化 {alignment['tm_reference']:.3f}，"
                  f"候选链归一化 {alignment['tm_candidate']:.3f}，取较小值）")
    st.write(f"{score}。"
             f"参考与候选覆盖率分别为 {alignment['reference_coverage']:.1%} 和 {alignment['candidate_coverage']:.1%}，"
             f"RMSD 为 {alignment['rmsd_A']:.2f} Å。")
    if alignment.get("partial"):
        st.caption(f"两条序列共有 {alignment['aligned_residues']:,} 个对应残基纳入比对。"
                   "覆盖率以各自的完整序列为分母，局部 TM-score 供参考。")
    for label, key in (("参考结构", "reference_structure"), ("候选结构", "candidate_structure")):
        structure = alignment[key]
        identifier = structure["id"]
        detail = f"{structure['type']}，链 {structure['chain']}"
        if structure.get("partial"):
            detail += f"，可用坐标范围 {structure['residue_start']}–{structure['residue_end']}"
        if "mean_plddt" in structure:
            detail += f"，纳入比对残基的平均 pLDDT 为 {structure['mean_plddt']:.1f}"
        if "qmean_disco" in structure:
            detail += f"，QMEANDisCo 为 {structure['qmean_disco']:.3f}"
            if structure.get("template"):
                detail += f"，模板为 {structure['template']}"
        if url := structure.get("url"):
            identifier = f"[{identifier}]({url})"
        st.markdown(f"{label}采用 {detail}。 {identifier}")


def show_combination_member(label, row, step):
    name = row.get("name") or next((record.get("protein_name") or record.get("name")
                                    for group in row.get("source_records", {}).values() for record in group
                                    if record.get("protein_name") or record.get("name")), row["accession"])
    organism = row.get("organism", "")
    if isinstance(organism, list):
        organism = "、".join(organism)
    st.markdown(f"**{label} · {name}（{row['accession']}）**")
    grade = row["evidence"]
    st.write(f"{organism}。{grade} 级 · {REACTION_EVIDENCE_LABELS[grade]}。{row['reason']}")
    missing_structure = row.get("structure_status") == "no_structure"
    if missing_structure:
        gap = next((item for item in step.get("structure_search", {}).get("structure_gaps", ())
                    if item["accession"] == row["accession"]), {})
        fallbacks = gap.get("fallbacks", {})
        reasons = [
            SWISS_STATUS_LABELS.get(gap.get("status", row.get("modeling_status"))),
            ESMFOLD_STATUS_LABELS.get(fallbacks.get("esmfold")),
            TEMPLATE_STATUS_LABELS.get(fallbacks.get("template")),
            TEMPLATE_STATUS_LABELS.get(fallbacks.get("regional_template")),
            *structure_lookup_notes(row.get("structure_lookup") or gap.get("lookup") or {}),
        ]
        detail = "；".join(dict.fromkeys(reason for reason in reasons if reason))
        st.caption(f"{row['accession']} 缺少可用的三维坐标。{detail}" if detail
                   else f"{row['accession']} 缺少可用的三维坐标，本次记录未保存建模详情。")
    estimates = []
    for metric, label in PREDICTION_LABELS.items():
        value = row["performance"].get(metric)
        evidence = row.get("performance_evidence", {}).get(metric) or {}
        host = f" · 宿主 {evidence['expression_host']}" if evidence.get("expression_host") else ""
        origin = "待补" if value is None else "探索性预测" if evidence.get("origin") == "exploratory_baseline" else "实测"
        estimates.append({
            "指标": label, "值": value, "来源": origin + host,
            "预测缺失原因": prediction_missing_reason(step, row, metric)
            if predicted_value(row, metric) is None else "",
        })
    st.dataframe(estimates, hide_index=True, alt="候选酶的性能数值、来源和缺失原因")
    if alignment := row.get("structure_alignment"):
        show_structure_alignment(alignment)
    status = STRUCTURE_STATUS.get(structure_outcome(row), "暂缺结构比对")
    if not missing_structure:
        st.write(status)
    if model := row.get("coordinate_source"):
        st.caption(f"{model['type']} · {model['file']} · 序列覆盖率 {model['coordinate_coverage']:.1%}。")
        if model.get("confidence_filtered_fragment"):
            st.caption("仅保留 pLDDT ≥ 70 的坐标。局部比对覆盖率以候选全序列计算。")
        if model.get("backbone_only"):
            if model.get("partial"):
                st.caption("此同源模型提供局部主链坐标。侧链构象需要独立模型或实验结构。")
            else:
                st.caption("此同源模型提供全序列主链坐标，可用于整体结构叠合。侧链构象需要独立模型或实验结构。")
        if model.get("template_dependent"):
            template = model["template"]
            if template_accession := model.get("template_accession"):
                template = f"{template_accession} · {template}"
            if url := model.get("template_url"):
                template = f"[{template}]({url})"
            coverage_label = "所建片段的模板主链覆盖" if model.get("partial") else "初始模板主链覆盖"
            st.caption(f"模板序列一致性 {model['template_sequence_identity']:.1%}，"
                       f"{coverage_label} {model['template_backbone_coverage']:.1%}。{template}")
    if screen := row.get("residue_screen"):
        sites = [
            {"关键位点": f"{site['reference']}{site['position']}",
             "候选结构对应": residue_label(site["structure"]), "复核结果": structure_site_label(site),
             "用法": SITE_USE_LABELS[site["mode"]],
             "参考资料": paper_url(site)}
            for site in screen["sites"]
        ]
        if sites:
            st.dataframe(sites, hide_index=True, column_config={"参考资料": st.column_config.LinkColumn()})
    if not row.get("residue_screen", {}).get("sites"):
        st.caption("暂无已核验的候选关键位点对应关系。")
    links = [f"[蛋白记录]({row['source']})"]
    if row.get("literature_source"):
        links.append(f"[反应实验论文]({row['literature_source']})")
    links.extend(f"[PubMed {pmid}](https://pubmed.ncbi.nlm.nih.gov/{pmid}/)" for pmid in row.get("pubmed", ()))
    st.markdown(" · ".join(links))


def show_prediction_summary(step, proteins):
    prediction = step["performance_prediction"]
    total = prediction["candidate_count"]
    scored = prediction["complete_scores"]
    if not total:
        return
    st.caption(f"{total} 条候选中有 {scored} 条获得所选目标的完整评分。")
    for metric, reason, count in prediction_gaps(step, proteins):
        st.caption(f"{METRIC_LABELS[metric]} · {count} 条缺少预测值。{reason}。")
    if context := prediction.get("activity_context"):
        if context["substrate"]:
            compounds = "、".join(row["name"] for row in context["reactants"])
            temperature, ph = context["conditions"]
            st.caption(f"活性预测反应物为 {compounds}。"
                       f"温度 {f'{temperature:g} °C' if temperature is not None else '未知'}，"
                       f"pH {f'{ph:g}' if ph is not None else '未知'}。")


def show_literature_sites(screen, *, manual=False):
    verified = []
    pending = []
    references = []
    for entry in sorted(screen["references"], key=lambda item: item.get("reference_basis") != "structure"):
        metric = SITE_GOALS[entry["metric"]]
        identity = {"文献参考酶": f"{entry['seed']}（{entry['accession']}）",
                    "参考来源": REFERENCE_BASIS_LABELS.get(entry.get("reference_basis"), "历史记录"), "目标": metric}
        references.append({**identity, "核验位点数": len(entry["sites"])})
        for site in entry["sites"]:
            verified.append({
                **identity,
                "参考位点": f"{site['reference']}{site['position']}",
                "论文变体残基": site.get("reported_residue") or site.get("adverse") or "未注明",
                "用法": "供选择比对" if manual else SITE_USE_LABELS[site["mode"]],
                "实验依据": " · ".join(filter(None, (chinese_site_evidence(site), site.get("direction_check")))),
                "论文": paper_url(site),
            })
        for site in entry.get("pending_sites", ()):
            pending.append({**identity, "参考位点": f"{site['reference']}{site['position']}",
                            "论文变体残基": site.get("reported_residue") or site.get("adverse") or "未注明",
                            "实验依据": chinese_site_evidence(site), "待核对原因": REVIEW_LABELS[site["review_status"]],
                            "论文": paper_url(site)})
    if references:
        st.dataframe(references, hide_index=True, height=min(306, 36 * (len(references) + 1)))
    if verified:
        st.markdown("**已核验的参考位点**")
        st.dataframe(verified, hide_index=True, column_config={"论文": st.column_config.LinkColumn()})
        checks = {} if manual else screen["counts"]
        if checks.get("priority_review"):
            st.caption(f"{checks['priority_review']} 条候选完成位点结构核查流程。"
                       f"其中 {checks.get('priority_supported', 0)} 条获得排序支持，"
                       f"{checks.get('priority_caution', 0)} 条因论文已证实的不利残基降低优先级。"
                       "局部结构证据不足的候选沿用原有排序依据。")
        if checks.get("matched") or checks.get("different") or checks.get("pending"):
            st.caption(f"核查 {checks['checked']} 条候选。"
                       f"整体和局部结构比对支持保留必需位点的有 {checks.get('matched', 0)} 条，"
                       f"必需位点结构对应残基不同的有 {checks.get('different', 0)} 条，"
                       f"必需位点结构证据待补的有 {checks.get('pending', 0)} 条。")
        elif not manual and not checks.get("checked"):
            st.caption("已核对论文位点及参考序列，本次结果暂未逐条复核候选酶的对应位点。")
        if advisory := checks.get("advisory"):
            st.caption(f"其中 {advisory} 条候选执行辅助位点比较，局部对应与证据状态见候选详情。")
        if checks.get("checked"):
            st.caption("序列位点出现差异时继续做结构复核。"
                       "用参考酶的实验结构叠合候选结构，核对关键位点及其邻近 Cα。")
        if checks.get("direct_evidence_exception"):
            st.caption(f"{checks['direct_evidence_exception']} 条候选有目标反应的直接实验依据，照常参与排序。")
    if pending:
        st.markdown("**已找到证据、待核对的位点**")
        st.caption("可选择几何对照。文献证据仍待核对。" if manual else "这些位点留作辅助查阅。完成核验后才能参与候选筛选。")
        st.dataframe(pending, hide_index=True, column_config={"论文": st.column_config.LinkColumn()})
    reviews = screen.get("paper_review") or []
    if screen.get("online") == QUERY_ONLY:
        reviews = [row for row in reviews
                   if row.get("rechecked") or row.get("provider") in {"J-STAGE", "用户提交"}
                   or row["status"] not in {"reference_missing", "reaction_missing", "organism_only_lead"}]
    if reviews:
        reported = [
            {"参考酶": row["accession"], "参考位点": f"{site['reference']}{site['position']}",
             "论文变体残基": site["reported_residue"], "原文链接": paper_url(row)}
            for row in reviews for site in row.get("reported_sites", ())
        ]
        if reported:
            st.markdown("**公开文献报道的变体位点**")
            st.caption("这些位点的参考残基与参考序列吻合，供后续复核。")
            st.dataframe(reported, hide_index=True, column_config={"原文链接": st.column_config.LinkColumn()})
        st.markdown("**文献核验记录**")
        st.dataframe([
            {"参考酶": row["accession"], "论文": row["title"], "核验材料": row["source"] or "未取得文本",
             "来源": row.get("provider"), "反应方向": row.get("direction_check", "—"),
             "核验结论": REVIEW_LABELS[row["status"]], "原文链接": paper_url(row)}
            for row in reviews
        ], hide_index=True, height=min(285, 37 * (len(reviews) + 1)), alt="逐篇核验参考酶、反应方向和关键位点的结果",
            column_config={"原文链接": st.column_config.LinkColumn()})
    elif screen.get("online") != QUERY_ONLY and (papers := list(literature_links(screen))):
        st.markdown("**可查阅的文献线索**")
        st.dataframe([
            {"参考酶": f"{item['seed']}（{item['accession']}）", "论文": item["title"],
             "索引": item["provider"], "原文链接": item["url"]}
            for item in papers
        ], hide_index=True, height=238, column_config={"原文链接": st.column_config.LinkColumn()})
    if disagreements := screen.get("sequence_disagreements"):
        st.markdown(f"**序列位点差异的结构复核（{len(disagreements)} 条候选）**")
        rows = []
        for candidate in disagreements:
            alignment = candidate["structure_alignment"]
            source = alignment["candidate_structure"] if alignment else None
            for site in candidate["sites"]:
                rows.append({
                    "蛋白编号": candidate["accession"],
                    "参考位点": f"{site['reference']}{site['position']}",
                    "序列对应位点": residue_label(site),
                    "结构对应位点": residue_label(site["structure"]),
                    "参考结构": alignment["reference_structure"]["id"] if alignment else None,
                    "候选结构来源": f"{source['type']} · {source['id']}" if source else None,
                    "TM-score": round(alignment["tm_score"], 3) if alignment else None,
                    "局部结构判断": structure_site_label(site),
                })
        st.dataframe(rows, hide_index=True)


def site_summary(screen):
    return "、".join(
        f"{site['reference']}{site['position']} → {residue_label(site['structure'])}"
        f"（{structure_site_label(site)}）"
        for site in screen["sites"]
    ) or "暂无适用位点"


def show_excluded_reaction_directions(excluded):
    for item in excluded:
        opposite = item["opposite_rhea_id"]
        st.caption(f"RHEA:{item['rhea_id']} · 人工审核的催化注释仅支持相反方向。"
                   f" [查看已有证据的 Rhea 方向](https://www.rhea-db.org/rhea/{opposite})")


def show_step_sources(step, proteins):
    st.write(step["equation"])
    if (submitted := step.get("input_equation")) and submitted != step["equation"]:
        st.caption(f"输入方程式 · {submitted}")
    if method := DISCOVERY_LABELS.get(step.get("discovery_method")):
        st.caption(f"检索依据 · {method}")
    if source := step.get("chemical_source"):
        st.caption(f"[查看自发反应依据]({source})")
    if source := step.get("kegg_url"):
        st.caption(f"[查看 KEGG 反应记录]({source})")
    for note in step.get("seed_warnings", ()):
        st.warning(note)
    if note := step.get("candidate_source_issue"):
        st.warning(note)
    if analogues := step.get("analogy_evidence"):
        st.info("这些候选来自同类化学转化。目标底物上的活性仍需验证。")
        for reference in analogues:
            identifier = reference["rhea"]
            st.caption(f"{reference['equation']} · [RHEA:{identifier}](https://www.rhea-db.org/rhea/{identifier})")
    if publications := step.get("reaction_publications"):
        detail = LITERATURE_STATUS_LABELS.get(publications["status"], f"找到 {len(publications['papers'])} 篇待核验论文")
        st.caption(f"论文线索 · {detail}")
        for paper in publications["papers"]:
            url = (f"https://doi.org/{paper['doi']}" if paper.get("doi") else
                   f"https://pubmed.ncbi.nlm.nih.gov/{paper['pmid']}/" if paper.get("pmid") else None)
            st.caption(f"[{paper['title']}]({url})" if url else paper["title"])
        if publications["papers"]:
            st.caption("论文与目标反应及蛋白的对应关系待核验。")
    show_excluded_reaction_directions(step.get("excluded_reaction_directions", ()))
    if step.get("resolution_error"):
        st.warning(step["resolution_error"])
        if site_screen := step.get("literature_site_screen"):
            show_literature_sites(site_screen, manual=bool(step.get("site_inspection_references")))
        return
    if step.get("experiments"):
        st.caption(f"[查看本步的实验论文](https://doi.org/{step['doi']})")
    if mining := step.get("seed_mining"):
        if mining["seeds"]:
            seeds = "、".join(f"{seed['name']}（{seed['accession']}）" for seed in mining["seeds"])
            st.caption(f"参考酶为 {seeds}。")
        else:
            st.warning("未核验到参考酶的完整序列，请启用联网获取。")
    if step.get("rhea_url"):
        omitted = step["unprovided_participants"]
        note = f"输入省略了 {omitted} 个参与物，完整方程式如上。 " if omitted else ""
        st.caption(f"{note}[查看 Rhea 反应记录]({step['rhea_url']})")
        if accessions := step.get("direction_evidence", {}).get("accessions"):
            links = "、".join(f"[{protein}](https://www.uniprot.org/uniprotkb/{protein}/entry)"
                            for protein in accessions[:3])
            st.caption(f"该方向有 {len(accessions)} 条人工审核的酶注释。{links}")
        if step["query_rows"].get("species_fallback_to_global"):
            st.caption("部分物种结果来自本地候选快照，启用联网可按物种补充查询。")
    if site_screen := step.get("literature_site_screen"):
        show_literature_sites(site_screen)
    if structure := step.get("structure_search"):
        for reference in structure["references"]:
            if reference.get("selection") == "reviewed_reaction_annotation":
                st.caption(f"自动采用 {reference['accession']} 的结构作为参考。"
                           "该酶有人工审核的反应注释，当前方向的实验依据仍待核验。")
        for check in structure.get("reference_sources", ()):
            if mapped := check.get("uniparc_accessions"):
                st.caption(f"{check['accession']} · UniParc 全序列核对通过 {', '.join(mapped)}。")
            if label := PDBE_STATUS_LABELS.get(check.get("pdbe")):
                st.caption(f"{check['accession']} · PDBe 补查。{label}。")
        aligned = structure["statuses"].get("eligible", 0)
        compared = sum(structure["statuses"].get(label, 0)
                       for label in ("eligible", "below_threshold", "template_dependent", "shared_template", "partial_alignment"))
        if "candidates_with_coordinates" in structure:
            st.caption(f"{structure['candidates_with_coordinates']}/{structure['candidates']} 个候选已取得可用三维结构，"
                       f"其中 {compared} 个完成比对，{aligned} 个达到结构计分条件。")
        if structure["statuses"].get("shared_template"):
            st.caption("共享模板可使比对分数偏高，这类分数列作参考。")
        if partial := structure["statuses"].get("partial_alignment"):
            st.caption(f"{partial} 个候选完成局部结构比对，覆盖率和局部 TM-score 供参考。")
        if structure["status"] == "no_reference":
            st.caption("本步缺少结构参考酶，可填写已知示例酶。")
        elif structure["status"] == "no_reference_structure":
            st.caption("本步暂缺可用的参考酶三维结构。")
        elif structure["status"] == "aligner_unavailable":
            st.caption("当前环境未检测到 US-align。")
        if structure.get("af3") in {"not_configured", "missing_dependencies"}:
            st.caption("部分序列缺少可下载的合格结构。AlphaFold 3 本地推理环境尚未配置完整。")
        elif structure.get("af3") == "prediction_failed":
            st.caption("AlphaFold 3 预测运行未完整完成，已生成的合格结构仍可参与比对。")
        if swiss := structure.get("swiss_model"):
            st.caption(f"SWISS-MODEL 补充了 {swiss.get('repository', 0)} 份公开仓库模型，"
                       f"提交建模取得 {swiss.get('modeled', 0)} 份模型，"
                       f"保留了 {swiss.get('partial_model', 0)} 份可核验的局部模型。")
        if alternatives := structure.get("fallback_models"):
            esm = alternatives["esmfold"].get("modeled", 0)
            rebuilt = alternatives["template"].get("modeled", 0)
            if esm or rebuilt:
                st.caption(f"备选建模获得 {esm} 份 ESMFold 结构和 {rebuilt} 份本地模板重建坐标。"
                           "模板重建比对仅供参考。")
            if regional := alternatives.get("regional_template", {}).get("modeled"):
                st.caption(f"另有 {regional} 份局部主链由本地同源模板建模获得，覆盖率供参考。")
        if gaps := structure.get("structure_gaps"):
            st.dataframe([
                {"待补结构的蛋白编号": row["accession"],
                 "SWISS-MODEL": SWISS_STATUS_LABELS.get(row["status"], "尚缺可用结构"),
                 "ESMFold": ESMFOLD_STATUS_LABELS.get(row.get("fallbacks", {}).get("esmfold")),
                 "本地模板重建": TEMPLATE_STATUS_LABELS.get(row.get("fallbacks", {}).get("template")),
                 "局部模板建模": TEMPLATE_STATUS_LABELS.get(row.get("fallbacks", {}).get("regional_template"))}
                for row in gaps
            ], hide_index=True, height=min(258, 40 + 35 * len(gaps)))
    if step.get("performance_prediction"):
        show_prediction_summary(step, proteins)



def show_evidence(result, run_number):
    steps = result["steps"]
    if steps:
        with st.container(border=True):
            selected_step = st.selectbox(
                "查看反应步骤", range(len(steps)), format_func=lambda index: steps[index]["label"],
                key=f"evidence_step_{run_number}", persist_state="session",
            )
            step = steps[selected_step]
            show_step_sources(step, result["candidate_pool"].get(step["id"], ()))

def set_task_example(reaction, examples):
    st.session_state.task_request = reaction
    st.session_state.task_examples = examples


def show_task_settings():
    if "task_request_update" in st.session_state:
        st.session_state.task_request = st.session_state.pop("task_request_update")
    settings, context = st.columns((3, 2), gap="medium")
    with settings, st.container(border=True, key="reaction_workspace", height="stretch"):
        st.subheader("反应与筛选条件")
        request = st.text_area(
            "目标反应", height=96, key="task_request", persist_state="session", placeholder="例如 胞苷 → CTP",
        )
        with st.expander("目标反应填写说明", type="compact"):
            st.caption(
                "- **简式**可填 `底物 → 产物`，多步反应依次写出中间产物。\n"
                "- **完整反应式**按反应顺序每行填一条，程序会识别相邻两步共有的中间体。\n"
                "- **化合物名称**支持中文全称、英文全称和 ChEBI 编号。\n"
                "- **四通道检索**也支持常见反应名称、Rhea 编号或完整反应 SMILES。"
            )
        examples = st.text_area(
            "示例酶（可选）", height=88, key="task_examples", persist_state="session",
            placeholder="例如 P04807、WP_132585145.1，或粘贴氨基酸序列",
            help="支持蛋白编号、已登记酶简称、原始氨基酸序列和 FASTA。",
        )
        with st.expander("示例酶填写说明", type="compact"):
            st.caption(
                "- **UniProt 蛋白编号**可填 `P04807`，末位缺失时可联网核对。\n"
                "- **NCBI 蛋白编号**可填 `BAB21578.1`，也可省略版本号或填较长的编号前缀。\n"
                "- **NCBI 核酸编号**通过 CDS 注释查找唯一对应的蛋白编号。\n"
                "- **蛋白序列**可直接粘贴。多条序列可按 FASTA 格式粘贴，编号列表用逗号分隔。\n"
                "- **多步反应**示例酶可少填或乱序输入。智能体按反应证据对应，空缺步骤自动检索参考酶。"
            )
        screening_goal = st.selectbox(
            "主要筛选目标", tuple(SCREENING_GOALS), key="task_goal", persist_state="session",
        )
        with st.expander("筛选与排序说明", type="compact"):
            st.caption(
                "- **性能指标**数据具备时，评估活性、可溶性和热稳定性。\n"
                "- **排序权重**所选性质指标按双倍权重计入综合分数。"
            )
        source_field, host_field = st.columns(2, gap="small")
        with source_field:
            species = st.selectbox(
                "来源物种", SPECIES_OPTIONS, format_func=SPECIES_OPTIONS.__getitem__,
                key="task_species", persist_state="session", help="按候选酶的来源学名筛选。",
            )
            custom_species = species == "其他"
            if custom_species:
                species = st.text_input("来源物种学名", placeholder="例如 Penicillium rubens",
                                        key="task_custom_species", persist_state="session").strip()
        with host_field:
            host_options = {
                "": f"跟随来源物种（{species}）" if species else "请选择表达宿主",
                **{host: label for host, label in SPECIES_OPTIONS.items() if host not in {"", "其他"}},
                "Komagataella phaffii": "毕赤酵母（Komagataella phaffii）",
            }
            common_host_keys = {host_key(host) for host in host_options}
            host_options.update({host: host for host in solubility_model_hosts() if host_key(host) not in common_host_keys})
            host_options["其他"] = "其他"
            selected_host = st.selectbox(
                "表达宿主", host_options, format_func=host_options.__getitem__,
                key="expression_host_option", persist_state="session",
                help="- 选择计划用来表达候选酶的生物。\n- 可溶表达模型按所选宿主匹配。",
            )
            if selected_host == "其他":
                expression_host = st.text_input(
                    "表达宿主学名", placeholder="例如 Corynebacterium glutamicum",
                    key="task_custom_host", persist_state="session",
                ).strip()
            else:
                expression_host = selected_host or species
    context_cards = context.container(height="stretch")
    with context_cards, st.container(border=True, key="workflow_card"):
        st.subheader("运行前检查")
        with st.expander("数据来源与联网说明", type="compact"):
            st.caption(
                "候选使用冻结库中的序列。在线查询可补反应注释和指定的示例酶记录。\n\n"
                "优先使用本地索引和已核验记录。缺少反应注释或示例酶序列时，自动联网补查。"
            )
        if custom_species and not species:
            with st.expander("可溶表达模型 · 待填写物种", type="compact"):
                st.caption("填写来源物种后可核对将使用的模型。")
        else:
            model = solubility_prediction_model(expression_host)
            if model is None:
                with st.expander("可溶表达模型 · 暂不可用", type="compact"):
                    st.warning("目前缺少可用的可溶表达模型，结果中会标明该项缺失。")
            else:
                _, card = model
                actual_host = card["expression_host"]
                model_name = card["model_name"]
                if host_key(expression_host) == host_key(actual_host):
                    with st.expander("可溶表达模型 · 已匹配", type="compact"):
                        st.caption(f"将使用 {actual_host} 的 {model_name} 模型预测可溶表达。")
                else:
                    reason = f"当前缺少适用于 {expression_host} 的可溶表达模型" if expression_host else "当前未选择表达宿主"
                    with st.expander("可溶表达模型 · 使用后备模型", type="compact"):
                        st.warning(
                            f"- **使用后备模型的原因** {reason}。\n"
                            f"- **实际使用的模型** 大肠杆菌的 {model_name}，预测值按大肠杆菌宿主解释。"
                        )
    with context_cards, st.container(border=True, key="task_examples_card", height="stretch",
                                     vertical_alignment="distribute", gap="xsmall"):
        st.subheader("反应示例", help="点击可填入反应和示例酶，提交前可编辑。")
        for index, (label, reaction, accessions) in enumerate(TASK_EXAMPLES):
            st.button(label, key=f"fill_example_{index}", width="stretch", wrap=True, icon=":material/arrow_left_alt:",
                      on_click=set_task_example, args=(reaction, accessions))

    emphasis = SCREENING_GOALS[screening_goal]
    return {
        "request": request, "species": species,
        "weights": {metric: 2 if metric in emphasis else 1 for metric in PREDICTION_LABELS},
        "sync": False, "reaction_lookup_online": True, "seed_examples": examples, "exploratory_models": True,
        "protein_lookup_online": True, "candidate_lookup_online": True, "expression_host": expression_host, "workflow": "auto",
    }, custom_species and not species


def show_reference_mappings(events):
    for event in events:
        if event["tool"] == "resolve_nucleotide_seed":
            st.caption(f"示例酶编号已转换 · {event['nucleotide']} → {event['protein']}")
        elif event["tool"] == "resolve_protein_version":
            st.caption(f"示例酶版本已核验 · {event['submitted']} → {event['protein']}")
        elif event["tool"] == "resolve_protein_completion":
            st.caption(f"示例酶编号已补全 · {event['submitted']} → {event['protein']}")
        elif event["tool"] == "resolve_seed_crossref":
            st.caption(f"示例酶对应 UniProt 条目 · {event['protein']} → {event['uniprot']}")
        elif event["tool"] == "match_seed_reaction":
            if event["status"] == "ok":
                st.caption(f"{event['submitted']} → {event['label']} · {event['accession']} · {event['basis']}")
            else:
                st.warning(f"{event['submitted']} · {event['message']}")


def show_manual_site_review(mining, rows, screen, *, key):
    sites = {}
    for entry in screen.get("references", ()):
        for field in ("sites", "pending_sites"):
            for site in entry.get(field, ()):
                identity = (entry["accession"], site["position"], site["reference"])
                if identity not in sites or (field == "sites" and sites[identity]["pending"]):
                    sites[identity] = {**site, "accession": entry["accession"], "pending": field == "pending_sites"}
    if not sites or not rows:
        return
    key = input_signature([key, list(sites), [
        (row["accession"], row.get("sequence_id") or row.get("sequence"), (row.get("coordinate_source") or {}).get("sha256"))
        for row in rows
    ]])[:24]

    def site_label(identity):
        accession, position, reference = identity
        label = f"{accession} {reference}{position}"
        return label + "（文献待核对）" if sites[identity]["pending"] else label

    with st.expander("选择文献位点和候选酶进行结构对照", expanded=True):
        st.caption("优先使用原来的结构比对记录。需要复查时，页面会标明所用的结构版本。")
        with st.form(f"manual_site_comparison_{key}"):
            selected_sites = st.multiselect("文献位点", tuple(sites), format_func=site_label)
            selected_rows = st.multiselect("候选酶", range(len(rows)),
                                           format_func=lambda i: f"{rows[i].get('overall_rank', i + 1)} · {rows[i]['accession']}")
            submitted = st.form_submit_button("比对所选位点")
        if submitted:
            if not selected_sites or not selected_rows:
                st.warning("请至少选择一个文献位点和一条候选酶。")
            else:
                bar = st.progress(0.0, text="核对已保存的参考酶和候选酶结构来源")
                try:
                    observations = inspect_selected_sites(
                        mining, [rows[i] for i in selected_rows], [sites[identity] for identity in selected_sites],
                        progress=lambda done, total: bar.progress(done / total, text=f"已核对 {done}/{total} 条候选酶"),
                    )
                except (OSError, ValueError) as error:
                    st.warning(f"这次未能完成位点对照 · {error}")
                else:
                    st.session_state.site_comparison = (key, observations)
                finally:
                    bar.empty()
        result_key, observations = st.session_state.get("site_comparison", (None, ()))
        if result_key == key and observations:
            table, revised_table = [], []
            version_changes = {}
            for item in observations:
                site = item["site"]
                position = item.get("candidate_position")
                row = {
                    "候选酶": item["accession"],
                    "示例酶位点": f"{site['accession']} {site['reference']}{site['position']}",
                    "候选酶对应位点": f"{item['candidate_residue']}{position}" if position is not None else "—",
                    "结构对照": item["status"],
                    "文献状态": "待核对" if site["pending"] else "已核对",
                }
                if item.get("revised"):
                    revised_table.append(row)
                    version_changes.setdefault(item["accession"], set()).add(item["version_change"])
                else:
                    table.append({**row, "比对依据": item.get("basis", "—")})
            if table:
                st.dataframe(table, hide_index=True, alt="所选示例位点与候选酶在三维结构上的对应位置")
            if revised_table:
                st.markdown("**新版结构复查**")
                st.dataframe(revised_table, hide_index=True, alt="使用新版结构复查的位点对应关系")
                for accession, changes in version_changes.items():
                    for change in sorted(changes):
                        st.caption(f"{accession} · {change}")
            st.caption("局部重合表示两处 Cα 距离小于 5 Å，且前后三位中至少有两处邻近残基贴合。"
                       "它描述的是位置关系，催化表现仍要结合实验判断。")


def show_historical_replay():
    if not HISTORICAL_REPLAY.is_file():
        return
    st.subheader("历史实验回放")
    try:
        rows = json.loads(HISTORICAL_REPLAY.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        st.warning(f"历史回放记录读取失败 · {error}")
        return
    panels = {}
    for row in rows:
        key = row["dataset"], row["query_id"], row["k"], row["rounds"]
        panels.setdefault(key, {})[row["method"]] = row
    if not panels:
        st.caption("当前没有可查阅的历史回放记录。")
        return
    st.caption("A00 与 A03 开发集 · 归档分数回放 · 阳性命中按已保存的历史实测标签核对")
    panel = st.selectbox(
        "历史查询", sorted(panels), key="enzymind_replay_panel",
        format_func=lambda key: f"{key[0]} · {key[1]} · Top {key[2]} · {key[3]} 轮",
    )
    method = st.selectbox("回放方法", tuple(panels[panel]), format_func=DECISION_METHODS.__getitem__,
                          key="enzymind_replay_method")
    row = panels[panel][method]
    if row.get("reaction"):
        st.caption(row["reaction"])
    counts = [f"候选 {row['n']} 条"]
    if row.get("logical_calls") is not None:
        counts.append(f"逻辑模型请求 {row['logical_calls']} 次")
    if row.get("hits") is not None:
        counts.append(f"历史阳性命中 {row['hits']} / {row['k']}")
    if row.get("p_at_k") is not None:
        counts.append(f"P@{row['k']} {row['p_at_k']:.1%}")
    st.caption(" · ".join(counts))
    if row.get("top"):
        st.dataframe([{"名次": rank, "候选标识": candidate} for rank, candidate in enumerate(row["top"], 1)],
                     hide_index=True, alt="归档候选的历史回放顺序")
    else:
        st.caption("本次回放无可排序的候选。")


def show_decision_preview(decision, candidates, *, key, mining=None):
    if mining and mining.get("p0_decision_input") and "candidate_ids" in decision:
        return show_live_decision_preview(decision, candidates, key=key, mining=mining)
    with st.expander("联合决策排名"):
        if decision.get("status") == "insufficient_candidates":
            st.caption(f"当前只有 {len(candidates)} 条候选，少于 Top {decision['k']} 所需数量。")
            return
        evidence = {name: item for name, item in (decision.get("model_evidence") or {}).items()
                    if name != "EZSpecificity" or item.get("successful_predictions")}
        if evidence:
            sources = {"live": "实际推理", "archive": "归档或缓存",
                       "existing_workbench_scores": "读取工作台已有分数",
                       "unavailable": "无可用分数", "not_requested": "未调用"}
            reasons = {"no_exact_model_cache": "缺少匹配分数", "no_scores_for_requested_candidates": "候选暂无匹配分数",
                       "prepared_features_unavailable": "缺少已核验的输入特征", "worker_failed": "模型运行失败",
                       "invalid_worker_response": "预测结果未通过校验", "not_requested": "未调用"}
            st.dataframe([
                {"模型": model,
                 "分数来源": sources.get(row["source"], row["source"]) if row["successful_predictions"]
                 else "未调用" if row["source"] == "not_requested" else "无可用分数",
                 "已评分": f"{row['successful_predictions']:,} / {row['candidate_count']:,}",
                 "本次联合决策实际推理": row["actual_predictions"],
                 "状态": "" if model == "EZSpecificity" else reasons.get(row.get("reason"), "")}
                for model, row in evidence.items()
            ], hide_index=True, alt="参与决策的模型与分数来源")
            if computed := evidence.get("EzHit", {}).get("retrieval_predictions_this_run"):
                st.caption(f"EzHit 在前面的检索阶段实际推理 {computed:,} 条。")
        rankings = decision.get("rankings", {})
        methods = [method for method in DECISION_METHODS if rankings.get(method)]
        if not methods:
            st.caption(decision.get("reason") or "当前没有可用于联合决策的专家分数。")
            return
        st.caption("使用当前结果中可核对的模型分数。综合排名仍在上方单独展示。")
        if missing := decision.get("missing_models"):
            st.caption(f"当前缺少模型分数 · {'、'.join(missing)}")
        method = st.selectbox("决策方法", methods, index=len(methods) - 1, format_func=DECISION_METHODS.__getitem__,
                              key=f"{key}_decision_method")
        top = rankings[method][:decision["k"]]
        st.caption(f"可评分候选 {len(rankings[method]):,} / {decision.get('candidate_count', len(candidates)):,} 条")
        if len(top) < decision["k"]:
            st.caption(f"候选名单少于 Top {decision['k']} 条。")
        st.dataframe([{"名次": rank, "酶编号": candidates.get(candidate, {}).get("accession") or candidate}
                      for rank, candidate in enumerate(top, 1)],
                     hide_index=True, alt="当前结果的联合决策候选顺序")


def show_live_decision_preview(decision, candidates, *, key, mining):
    from enzyme_miner.enzymind_p0 import workbench_p0_decision
    from enzyme_miner.enzymind_decision import AUX_POLICY, PRIMARY
    from enzyme_miner.enzymind_p0_report import scoring_models, auxiliary_scores
    from enzyme_miner.enzymind_p0_report import (TRACK, decision_coverage, decision_rows, decision_sets,
                                                 compare_orders, cross_family, family_counts, reason_label, reference_family_groups, rows_csv)
    from enzyme_miner.compatibility.inputs import read_json
    from enzyme_miner.sources import ROOT, write_json
    from tools.cci_job import lock

    artifact = ROOT / mining["artifact_directory"] / "decision_ranking.json"
    with st.container():
        score_file = mining["p0_decision_input"].get("score_file")
        is_current = decision.get("policy") == AUX_POLICY
        writable = bool(is_current and score_file and (ROOT / score_file).is_file() and decision.get("reaction_identity"))
        if artifact.is_file():
            try:
                saved = read_json(artifact)
                if (saved.get("policy") == decision.get("policy") and decision.get("reaction_identity")
                        and saved.get("candidate_ids") == decision.get("candidate_ids")
                        and saved.get("k") == decision.get("k") and saved.get("rounds") == decision.get("rounds")
                        and saved.get("reaction_identity") == decision.get("reaction_identity")):
                    decision = saved
                else:
                    writable = False
            except (OSError, ValueError, AttributeError):
                writable = False
        if not writable:
            st.caption("当前记录只读，显示任务保存时的结果。")
        if not is_current:
            st.caption("历史联合决策，保留原有计算依据和名次。")
        heading = st.empty()
        reaction = mining["reaction"]
        st.text(reaction.get("original_input") or reaction.get("input") or reaction.get("equation", ""))
        st.caption(" · ".join(str(item) for item in (reaction.get("equation"), reaction.get("direction"),
                   f"已确认 RHEA:{reaction['confirmed_rhea']}" if reaction.get("confirmed_rhea") else
                   "已提交反应结构" if reaction.get("structure_source") == "user_supplied" else None) if item))
        method = st.selectbox("决策方法", tuple(DECISION_METHODS), index=list(DECISION_METHODS).index("V6"),
                              format_func=DECISION_METHODS.__getitem__, key=f"{key}_decision_method")
        if decision.get("status") == "insufficient_candidates":
            st.caption(f"决策池只有 {len(decision['candidate_ids'])} 条候选，少于 Top {decision['k']} 所需数量。")
        else:
            evaluated = method in decision.get("rankings", {})
            has_gaps = any(item.get("failed_candidates") and item["model"] in PRIMARY for item in decision.get("model_requests", {}).get(TRACK[method], ()))
            label = "补算当前方法缺项" if evaluated else "计算当前方法"
            if writable and (has_gaps or not evaluated) and st.button(label, key=f"{key}_calculate_{method}"):
                with st.spinner("计算当前轨迹所需的模型分数"):
                    with lock(artifact.with_suffix(".lock"), wait=True):
                        previous = read_json(artifact) if artifact.is_file() else decision
                        decision = workbench_p0_decision(mining, method, previous=previous, refill_missing=evaluated)
                        write_json(artifact, decision)
        sets = decision_sets(candidates, decision, method)
        overall = [row["sequence_id"] for row in (mining.get("overall_ranking") or {}).get("ranking", ())]
        ranks = decision.get("rankings", {}).get(method)
        heading.subheader(f"候选酶推荐 Top{decision['k']} · 联合决策 {method}" if sets["T"] else "联合推荐暂不可用")
        st.caption(f"检索 {len(candidates)} 条 · 筛选保留 {len(overall)} 条 · 联合评分范围 {len(sets['D'])} 条 · "
                   f"本次返回 {len(sets['T'])} 条。V6 是默认展示方法，尚无证据证明它效果最优。")
        if result_structure_pending({"multichannel": mining}):
            st.caption("结构比对待补，当前显示已保存的结果。")
        family_rows = []
        for name, ids in sets.items():
            summary = family_counts(candidates, ids)
            family_rows.append({"集合": {"U": "检索池 U", "D": "决策池 D", "T": "推荐名单 T"}[name],
                                "序列数": summary["sequences"], "已确认序列": summary["confirmed_sequences"],
                                "确认家族数": str(summary["family_count"]) if summary["family_count"] is not None else "按体系分别统计",
                                "确认跨家族": "是" if cross_family(summary) else "否",
                                "家族分布": "、".join(f"{family} {count}" for family, count in summary["families"].items()),
                                "未知": summary["unknown"], "待确定": summary["ambiguous"]})
        st.dataframe(family_rows, hide_index=True, alt="检索、决策与推荐名单的家族分布")
        aux = auxiliary_scores(decision)
        if aux:
            with st.expander("查看候选详情 · 底物特异性参考"):
                st.caption("EZSpecificity 原始 logit 仅供参考，未用于排名。")
                for sid in sets["D"]:
                    if sid in aux:
                        label = candidates[sid].get("accession") or sid
                        st.text(f"{label} · 底物特异性参考 · EZSpecificity · {aux[sid]} logit")
        if ranks is None:
            st.caption("该方法尚未运行或没有返回排名，可查看下方综合榜。")
            return method, None
        coverage = decision_coverage(candidates, decision, method)
        displayed_models = [m for m in scoring_models(decision)
                            if m != "EZSpecificity" or coverage["effective"][m]]
        if is_current:
            st.caption(f"三项排名模型共同覆盖 {coverage['common']}/{len(sets['D'])}")
        st.caption(f"推荐名单仅 EzHit {coverage['only_ezhit']}/{coverage['top']} · "
                   f"至少两个模型参与 {coverage['two_or_more']}/{coverage['top']}")
        request_rows = {row["model"]: row for row in decision.get("model_requests", {}).get(TRACK[method], ())}
        participating = decision.get("participating_models", {}).get(method, ())
        st.dataframe([{"模型": name, "本次实推": row.get("actual_predictions", 0),
                       "缓存或检索复用": row.get("cache_hits", 0), "有效评分": coverage["effective"][name],
                       "参与候选数": coverage["used"][name], "前列参与数": coverage["used_top"][name],
                       "参与排序": name in participating,
                       "状态": ("" if name == "EZSpecificity" else "未调用" if not row else "分数无区分度" if row.get("successful_predictions") and name not in participating
                              else "、".join(f"{reason_label(reason)} {count}" for reason, count in row.get("failure_reasons", {}).items()))}
                      for name in displayed_models for row in (request_rows.get(name, {}),)], hide_index=True,
                     alt="当前决策轨迹的模型覆盖和评分来源")
        if len(participating) == 1:
            st.caption(f"仅 {participating[0]} 参与")
        references = reference_family_groups(candidates, mining.get("reference_selection", {}))
        rows = decision_rows(candidates, decision, method, reference_groups=references, overall=overall)
        if not rows:
            st.caption("当前没有可用于该方法的模型分数，请查看下方综合榜。")
            return method, []
        if len(rows) < decision["k"]:
            st.caption(f"{len(rows)} 条候选有可用于该方法的分数，少于 Top {decision['k']}。")
        st.dataframe(rows, hide_index=True, alt="当前结果的联合决策候选顺序",
                     column_order=("rank", "accession", "family_display", "participating_models", "overall_rank", "ranking_basis",
                                   "rank_score", "votes", "family_source", "reference_family_relation", "organism", "channels",
                                   *displayed_models, *(f"{name}_status_label" for name in PRIMARY), "sequence_id"),
                     column_config={"rank": f"{method} 名次", "overall_rank": "原综合名次", "accession": "蛋白编号",
                                    "organism": "物种", "family_display": "家族或未知原因",
                                    "family_source": "家族依据", "channels": "检索来源", "CatPred": "CatPred log10(kcat / s⁻¹)",
                                    "reference_family_relation": "与已确认参考家族比较" if references else None,
                                    "ranking_basis": "本候选排序依据", "participating_count": "本候选参与模型数",
                                    "participating_models": "本候选参与模型", "rank_score": "排序分", "votes": "投票数",
                                    **{f"{name}_status_label": f"{name} 状态" for name in PRIMARY},
                                    **{f"{name}_reason": None for name in PRIMARY}})
        st.download_button("下载当前联合排名 CSV", rows_csv(rows), file_name=f"decision_ranking_{method}.csv",
                           mime="text/csv", key=f"{key}_decision_download_{method}")
        if overall and set(sets["D"]) <= set(overall):
            comparison = compare_orders(overall, sets["D"], ranks, decision["k"])
            st.caption(f"综合前 {comparison['overall_returned']} 条有 {comparison['eligible']} 条进入联合评分范围，"
                       f"与 {method} 前 {len(rows)} 条共有 {comparison['overlap']} 条。"
                       f"联合榜只对 {len(sets['D'])} 条候选排序，综合榜覆盖 {len(overall)} 条。")
        return method, ranks


def show_multichannel(mining, *, username, options):
    reaction = mining["reaction"]
    if reaction.get("equation"):
        st.subheader(reaction["equation"])
    identity = [f"RHEA:{reaction['rhea_direction']}"] if reaction.get("rhea_direction") else []
    identity.extend(f"EC {number}" for number in reaction.get("ec") or ())
    if identity:
        st.caption(" · ".join(identity))
    if confirmation := reaction.get("confirmation"):
        st.caption(f"具体反应 · {confirmation['specific_equation']} · "
                   f"[KEGG {confirmation['kegg_id']}]({confirmation['kegg_url']})")
    if reaction.get("smiles"):
        with st.expander("查看完整反应 SMILES"):
            if reaction.get("structure_source") == "user_supplied":
                st.caption("结构由用户提交。")
            elif reaction.get("structure_source") == "rhea_chebi_query":
                st.caption("反应结构按有向 Rhea 记录及 ChEBI 参与物补齐。")
            elif reaction.get("structure_source") == "mcsa_verified_hydrolysis" and reaction.get("source"):
                st.link_button("查看 M‑CSA 反应与参与物", reaction["source"])
            st.code(reaction["smiles"], language=None)
    if reaction.get("structure_issue"):
        st.warning(reaction["structure_issue"])
        if st.button("补充反应结构并继续分析"):
            step = {"scope": "structure", "step": "reaction", "issue": reaction["structure_issue"],
                    "channels": ["reaction_similarity", "ezhit"], "equation": reaction.get("equation"),
                    "rhea_direction": reaction.get("rhea_direction")}
            show_followup(username, options, "pending_reactions", [step], None, mining["run_id"])

    ezhit = mining.get("channels", {}).get("ezhit", {})
    if error := ezhit.get("error"):
        if "CCI_SSH_AUTHORIZATION_REQUIRED" in error and "permission denied" in error.casefold():
            st.warning("EzHit 的 CCI 服务器拒绝了当前 SSH 凭据。请在 CCI 账号上授权本机公钥后重试。")
        else:
            st.warning(f"EzHit · {error}")
    if ezhit.get("exploratory_candidate_count"):
        st.caption("EzHit 保留了一条低于分数阈值的探索性候选。")
    if url := ezhit.get("publication_url"):
        st.link_button("查看已核验的 EzHit 评分", url)

    submitted = mining.get("submitted_reference_review") or {}
    for item in submitted.get("unresolved", ()):
        st.warning(f"示例酶 {item['submitted']} · {item['reason']}")
    if submitted.get("reason"):
        st.warning(submitted["reason"])

    reference_selection = mining.get("reference_selection") or {}
    candidates = {row["sequence_id"]: row for row in mining["union"]}
    decision = mining.get("decision_ranking") or {}
    selected = None
    if (mining.get("p0_decision_input") and mining.get("artifact_directory")
            and "candidate_ids" in decision and "k" in decision and decision.get("status") not in {"error", "failed", "unavailable"}):
        current = {**mining, "reaction": {"original_input": options.get("request", reaction.get("input", "")),
                                         "confirmed_rhea": options.get("confirmed_rhea"), **reaction}}
        try:
            selected = show_decision_preview(decision, candidates, key=f"{username}_{mining['run_id']}", mining=current)
        except (OSError, ValueError, KeyError) as error:
            st.warning(f"联合推荐暂不可用 · {error}")
    else:
        st.info("联合推荐暂不可用 · " + str(decision.get("error") or decision.get("reason") or "此记录缺少可核对的联合评分结果。"))
    st.subheader("全部保留候选 · 综合排名与证据")
    st.caption("综合榜展示反应证据、性质和结构。按性质排序只改变本表视图，原综合名次与联合推荐保持不变。")
    overall = mining.get("overall_ranking")
    if overall is None:
        st.caption("这份历史结果保存了检索排名。重新运行可生成结构、文献和性质均纳入的综合结果。")
        entries = (mining.get("r7_ranking") or {}).get("ranking", ())
    else:
        entries = overall["ranking"]
        weights = overall.get("weights", {})
        st.caption(f"去重候选 {len(candidates):,} 条 · 筛选保留 {len(entries):,} 条 · "
                   f"三项性质齐全 {overall.get('complete_scores', 0):,} 条")
        if not mining.get("complete"):
            st.caption("部分检索证据暂缺，排名基于本次取得的候选和可核对的证据。")
        priority = ("综合排名优先看反应证据和性能，结构分在这些条件相同时辅助排序。"
                    if overall.get("manual_site_review") else "此历史结果保留任务完成时的综合排序。")
        st.caption(priority + "综合性质分按已选性质权重计算。"
                   + " · ".join(f"{PREDICTION_LABELS[key]} {weight:.0%}" for key, weight in weights.items()))
    screening = mining.get("screening", {})
    pending_structure = result_structure_pending({"multichannel": mining})
    if pending_structure:
        st.warning("结构比对待补。当前仍可查看已保存的候选和性质预测。")
        for gap in screening.get("structure_gaps", ()):
            if any(source["accession"] == gap["accession"] for source in screening.get("reference_sources", ())):
                notes = structure_lookup_notes(gap.get("lookup", {}))
                if notes:
                    st.caption(f"示例酶 {gap['accession']} · {'；'.join(notes)}")
        owner, saved_id = st.session_state.get("mining_task", (None, None))
        if saved_id is not None and owner == username:
            if st.button("仅重试结构比对", key=f"retry_structure_{saved_id}"):
                try:
                    start_structure_retry(username, saved_id)
                except (OSError, sqlite3.Error, ValueError) as error:
                    st.error(str(error))
                else:
                    watch_task(username, saved_id)
    structure_notes = {
        "no_reference": "提供示例酶后可进行结构和文献位点对照。",
        "no_reference_structure": "尚未取得与示例酶序列相符的结构，结构比对待补。",
        "aligner_unavailable": "US-align 当前不可用，结构比对待补。",
        "no_eligible_alignment": "现有结构比对未达到筛选要求。",
        "partial_alignment": "本次获得部分结构比对。",
    }
    if note := screening.get("reason") or structure_notes.get(screening.get("status")):
        st.caption(note)
    recheck = screening.get("literature_recheck") or {}
    if recheck:
        st.caption("示例酶文献证据已复查，此次历史结果保留原有候选比对和名次。")
    elif screening.get("literature_status") == "no_verified_sites":
        st.caption("已核验的材料尚未提供可用于本次比较的关键位点。")
    if screen := recheck.get("literature") or screening.get("literature"):
        with st.expander("查看文献依据与关键位点", expanded=True):
            show_literature_sites(screen, manual=True)
            show_saved_literature_choices(mining, screen, username,
                                          mining["reaction"].get("equation") or options.get("request", "目标反应"))
    rows = [candidates[item["sequence_id"]] for item in entries]
    examples = submitted.get("examples") or reference_selection.get("proteins", ())
    show_mining_candidate_details(mining, rows, examples, literature=screen,
                                  comparison_key=f"{username}_{mining['run_id']}", joint=selected)
    try:
        from enzyme_miner.enzymind_p2_ui import show_p2
        show_p2(mining, username)
    except Exception as error:
        st.warning(f"独立 kcat 工具暂不可用 · {error}")
    if not rows:
        st.caption("当前没有可排名的候选酶。")
        return
    exported_ranking = [{**entry, "structure_similarity": full_length_structure_score(row.get("structure_alignment"))}
                        for entry, row in zip(entries, rows, strict=True)]
    st.download_button("下载综合排名及证据", data=json.dumps({"ranking": exported_ranking, "candidates": rows,
                       "reference_selection": reference_selection, "screening": screening}, ensure_ascii=False),
                       file_name="candidate_overall_ranking.json", mime="application/json")


def show_mining_candidate_table(records, property_columns, *, key):
    metric_key = f"{key}_candidate_sort_metric"
    order_key = f"{key}_candidate_sort_order"
    revision_key = f"{key}_candidate_table_revision"
    metrics = ("综合性质分", "结构相似度", *property_columns)

    def refresh_table():
        st.session_state[revision_key] = st.session_state.get(revision_key, 0) + 1

    def restore_best_order():
        st.session_state[metric_key] = None
        st.session_state[order_key] = "降序"
        refresh_table()

    if (stored_metric := st.session_state.get(metric_key)) is not None and stored_metric not in metrics:
        restore_best_order()

    with st.container(horizontal=True, vertical_alignment="bottom", gap="small"):
        metric = st.selectbox("排序指标", metrics, index=None, placeholder="选择排序指标", key=metric_key,
                              on_change=refresh_table, width=245)
        order = st.radio("排序方向", ("降序", "升序"), key=order_key, horizontal=True,
                         disabled=metric is None, on_change=refresh_table, width="content")
        st.button("最优候选酶排序", key=f"{key}_restore_candidate_order", icon=":material/restart_alt:",
                  on_click=restore_best_order, help="恢复分析完成时的原始排名。")

    if metric is None:
        table = [detail for _, detail in records]
    else:
        sortable, missing = [], []
        for similarity, detail in records:
            value = similarity if metric == "结构相似度" else detail.get(metric)
            if not isinstance(value, (int, float)) or isinstance(value, bool) or not isfinite(value):
                value = None
            if value is None:
                missing.append(detail)
            else:
                sortable.append((value, detail))
        sortable.sort(key=lambda entry: entry[0], reverse=order == "降序")
        table = [detail for _, detail in sortable] + missing

    # Remount the grid so sorting applied through its column headers is cleared too.
    with st.container(key=f"{revision_key}_{st.session_state.get(revision_key, 0)}"):
        st.dataframe(table, hide_index=True, column_config={
            "名次": st.column_config.NumberColumn(help="分析完成时的原始名次。"),
            "结构相似度": st.column_config.TextColumn(width="medium"),
        }, alt="候选综合排名、结构相似度和性质预测")


def show_mining_candidate_details(mining, rows, examples, *, literature, comparison_key, joint=None):
    from enzyme_miner.enzymind_p0_report import candidate_family, family_profiles
    profiles = family_profiles()
    method, order = joint or ("联合", None)
    positions = {key: str(i) for i, key in enumerate(order or (), 1)}
    pool = set((mining.get("p0_decision_input") or {}).get("candidate_ids", ()))
    predictions = mining.get("property_prediction")
    properties = {"kcat": "预测 kcat (s⁻¹)", "tm": "预测 Tm (°C)", "solubility": "预测可溶性 (%)"}
    comparisons = {
        "eligible": "通过", "reference": "与示例序列相同", "no_structure": "暂无可用候选结构",
        "not_aligned": "待比对", "partial_alignment": "部分比对", "below_threshold": "低于结构阈值",
        "shared_template": "共享模板", "template_dependent": "依赖模板", "alignment_failed": "比对不可用",
        "below_fragment_minimum": STRUCTURE_STATUS["below_fragment_minimum"],
        "insufficient_common_coordinates": STRUCTURE_STATUS["insufficient_common_coordinates"],
    }
    def display_values(row, *, prediction_only=False):
        result = {}
        for kind, label in properties.items():
            value = predicted_value(row, kind) if prediction_only else row.get("performance", {}).get(kind)
            if value is not None and kind == "solubility":
                value *= 100
            result[label] = value
        return result

    if predictions:
        st.caption("性质为探索性模型估计。" + ("kcat 的温度和 pH 未指定，按模型的缺失条件处理。"
                                         if predictions.get("activity_context") else ""))
        if host := predictions.get("models", {}).get("solubility", {}).get("expression_host"):
            st.caption(f"可溶性模型的表达宿主 · {host}")
        if reason := predictions.get("reason"):
            st.warning(reason)
        for metric, reason in predictions.get("missing_reasons", {}).items():
            st.caption(f"{properties[metric]} · {reason}")
    if examples:
        sources = {"frozen_library": "本地蛋白库", "local_cache": "已核验缓存", "public_lookup": "在线数据库",
                   "user_supplied": "用户提交"}
        reference_rows = []
        automatic = (mining.get("reference_selection") or {}).get("basis") == "database"
        for example in examples:
            metadata = {"序列来源": sources.get(example.get("source"), ""),
                        "一致的在线记录": sum(item.get("matches_selected_sequence", False)
                                               for item in example["sequence_lookups"])
                        if example.get("sequence_lookups") else None}
            if automatic:
                metadata = {"蛋白名称": example.get("name"), "物种": example.get("organism"),
                            "反应证据": "实验支持" if example.get("evidence") == "A" else "人工审核注释",
                            "序列版本": (example.get("version") or {}).get("sequenceVersion"),
                            "家族": ", ".join(example.get("reference_families") or ())}
            reference_rows.append({"示例酶": example["accession"], "序列长度": example.get("length"), **metadata,
                                   **(display_values(example, prediction_only=True) if predictions else {})})
        st.dataframe(reference_rows, hide_index=True, alt="示例酶的性质预测基准")
        for example in examples:
            if any(item["status"] == "verified" and not item["matches_selected_sequence"]
                   for item in example.get("sequence_lookups", ())):
                st.caption(f"示例酶 {example['accession']} 的部分在线记录序列不同，本次保留所填编号的序列。")
            if predictions:
                details = {"performance_prediction": predictions}
                for kind in properties:
                    if predicted_value(example, kind) is None:
                        reason = prediction_missing_reason(details, example, kind)
                        st.caption(f"{example['accession']} · {properties[kind]} · {reason}")
    if not rows:
        return
    records = []
    screening = (mining.get("screening") or {}).get("status")
    for position, row in enumerate(rows, 1):
        structure = row.get("structure_alignment") or {}
        similarity = full_length_structure_score(structure)
        status = structure_outcome(row)
        if similarity is not None:
            similarity_display = f"{similarity:.4f}"
        elif status == "no_structure":
            recheck = row.get("structure_lookup_recheck")
            reasons = structure_lookup_notes(recheck or row.get("structure_lookup") or {}, compact=True)
            if recheck and recheck.get("available_structure"):
                similarity_display = "复查找到结构，待比对"
            else:
                similarity_display = (("复查 · " if recheck else "") + reasons[0]
                                      if reasons else "历史结果缺查询记录")
        elif structure:
            similarity_display = "缺少原比对长度"
        else:
            similarity_display = {
                "no_reference": "缺少可用示例酶",
                "no_reference_structure": "缺少示例酶结构",
                "aligner_unavailable": "比对程序不可用",
            }.get(screening, comparisons.get(status, "本次未执行结构比对"))
        detail = {"名次": row.get("overall_rank", position), "蛋白编号": row["accession"],
                  "序列长度": row["length"], "综合性质分": row.get("performance_score"),
                  "结构相似度": similarity_display,
                  "结构参考酶": structure.get("reference_accession")}
        family = candidate_family(row, profiles)
        detail.update({"家族或未知原因": family["family_display"], "家族依据": family["family_source"]})
        if joint:
            sid = row["sequence_id"]
            reason = "该方法尚未运行" if order is None else "未进入短名单" if sid not in pool else "未获得可用分数"
            detail[f"{method} 名次"] = positions.get(sid, reason)
        if any(hit.get("below_minimum_probability") for hit in row.get("channel_evidence", {}).get("ezhit", ())):
            detail["EzHit"] = "低于阈值 · 探索性候选"
        if predictions:
            detail.update(display_values(row))
        records.append((similarity, detail))
    st.caption("**结构相似度为 0–1，越接近 1，全长结构越像示例酶。** "
               "两侧分别计算 TM-score ×（送入比对的残基坐标数 ÷ 完整序列长度），取较低值。"
               "无法评分时，同一格显示原因。")
    show_mining_candidate_table(records, tuple(properties.values()) if predictions else (), key=comparison_key)
    if literature:
        show_manual_site_review(mining, rows, literature, key=comparison_key)
    evidence = [row for row in rows if row.get("structure_alignment") or row.get("structure_pairs")
                or row.get("structure_status") == "no_structure"]
    if evidence:
        with st.expander("查看候选结构比对明细"):
            index = st.selectbox("候选蛋白", range(len(evidence)), format_func=lambda i: evidence[i]["accession"])
            row = evidence[index]
            if status := comparisons.get(structure_outcome(row)):
                st.caption(f"结构比对状态 · {status}")
            for pair in row.get("structure_pairs") or ():
                outcome = pair.get("status")
                if outcome == "aligned":
                    continue
                count = pair.get("common") if outcome == "insufficient_common_coordinates" else pair.get("aligned_residues")
                detail = f" · {count} 个残基" if count is not None else ""
                st.caption(f"参考酶 {pair.get('reference_accession', '')} · {STRUCTURE_STATUS.get(outcome, '待核实')}{detail}")
            if row.get("structure_status") == "no_structure":
                recheck = row.get("structure_lookup_recheck")
                if recheck:
                    st.caption(f"结构来源复查 · {recheck['checked_at']}。原运行未保存分项原因。")
                    if found := recheck.get("available_structure"):
                        st.caption(f"复查已取得 {found['type']} {found['id']}，待结构比对。")
                reasons = structure_lookup_notes(recheck or row.get("structure_lookup") or {})
                if reasons:
                    for reason in reasons:
                        st.text(reason)
                else:
                    st.caption("本次结果未记录分项原因。")
            if alignment := row.get("structure_alignment"):
                show_structure_alignment(alignment)


def show_result_summary(result, options):
    data_mode = ("本地优先，按需查询公开数据库" if options.get("candidate_lookup_online") or options.get("sync")
                 else "本地快照与模型")
    st.caption(f"本次候选与结构数据 · {data_mode}。")
    if result.get("literature_online"):
        st.caption("本次文献核验已启用自动联网回查。")
    trace = result.get("tool_trace", ())
    show_reference_mappings(trace)
    name_statuses = {
        "ok": "已核验", "source_unavailable": "名称数据库暂不可用", "not_cached": "本地暂无名称记录",
        "no_exact_name": "暂无精确对应", "no_chebi_identifier": "缺少 ChEBI 编号",
        "ambiguous": "存在多个对应", "unverified_chebi_identifier": "ChEBI 记录待核验",
    }
    name_mappings = [
        {"输入名称": event["input_name"], "标准英文名": event.get("english_name"), "ChEBI": event.get("chebi"),
         "匹配状态": name_statuses[event["status"]]}
        for event in trace if event["tool"] == "resolve_compound_name"
    ]
    if name_mappings:
        st.dataframe(name_mappings, hide_index=True, alt="输入化合物的中文名称、标准英文名和核验状态")
    if solubility := result["applied_exploratory_models"].get("solubility"):
        host = solubility.get("expression_host")
        model_name = solubility.get("model_name")
        model_label = f"{model_name} 模型" if model_name else "模型"
        if solubility.get("fallback"):
            st.warning(f"本次使用大肠杆菌（{host}）的后备{model_label}，可溶表达分按该宿主解释。")
        elif host:
            st.caption(f"本次使用 {host} 的 {model_label}预测可溶表达。")
    if result["species_filter"]:
        st.caption(f"本次结果按来源物种「{result['species_filter']}」筛选。")
    steps, candidates, combinations = st.columns(3, gap="small")
    candidate_count = sum(len(rows) for rows in result["candidate_pool"].values())
    steps.metric("反应步骤", len(result["steps"]), border=True)
    candidates.metric("候选条目", candidate_count, border=True)
    combinations.metric("排序条目", result["combination_ranking"]["count"], border=True)
    if not candidate_count:
        st.info("本次没有取得候选酶序列，尚未进入性能预测。下方列出了各步骤的检索状态。")
    excluded = result["combination_ranking"].get("excluded_by_sites", {})
    applied_sites = participating_sites(result)
    discovery = []
    for step in result["steps"]:
        method = "chemical" if step["role"] == "chemical" else step.get("discovery_method")
        references = (step.get("structure_search") or {}).get("references", [])
        if method in DISCOVERY_LABELS:
            lookup = step.get("reference_selection", {})
            selection = {"provided": "示例酶", "literature": "文献参考", "database": "自动检索"}.get(lookup.get("basis"))
            lookup_ids = "、".join(item["accession"] for item in lookup.get("proteins", ()))
            reference_origin = f"{selection} · {lookup_ids or '暂无匹配'}" if selection else "—"
            if step.get("resolution_error") and not lookup_ids:
                reference_origin = "反应未匹配，尚未检索参考酶"
            reference_labels = [
                f"{ref['accession']}（自动）" if ref.get("selection") in {"direct_evidence", "reviewed_reaction_annotation"}
                else ref["accession"] for ref in references
            ]
            discovery.append({
                "反应步骤": step["label"], "检索依据": DISCOVERY_LABELS[method],
                "去冗余候选": len(result["candidate_pool"].get(step["id"], ())),
                "参考酶来源": reference_origin,
                "本步结构参考酶": "、".join(reference_labels) or "—",
                "参与筛选的位点": "、".join(
                    f"{accession} {residue}{position}" + (f"（{SITE_GOALS[metric]}）" if metric in SITE_GOALS else "")
                    for accession, position, residue, metric in applied_sites.get(step["id"], ())
                ) or "—",
                "关键位点筛选": site_screen_summary(step, len(excluded.get(step["id"], ()))),
            })
    if discovery:
        if result.get("manual_site_review"):
            for row in discovery:
                row.pop("参与筛选的位点", None)
                row.pop("关键位点筛选", None)
        st.dataframe(
            discovery, hide_index=True,
            column_config={
                "参与筛选的位点": st.column_config.TextColumn(
                    help="参考酶编号、参考序列中的残基位置及筛选目标。仅列出实际用于候选过滤或排序的位点。"
                ),
            },
            alt="各反应步骤的候选数量和结构参考酶",
        )
    unmatched = [{"反应步骤": step["label"], "原因": step["resolution_error"]}
                 for step in result["steps"] if step.get("resolution_error")]
    if unmatched:
        st.warning(f"有 {len(unmatched)} 个反应步骤未匹配，无法生成包含这些步骤的完整酶组合。")
        st.dataframe(unmatched, hide_index=True, alt="未匹配到反应记录的步骤及原因")
    query_issues = [{"反应步骤": step["label"], "检索备注": note}
                    for step in result["steps"]
                    for note in [*step.get("seed_warnings", ()), step.get("candidate_source_issue")] if note]
    if query_issues:
        st.dataframe(query_issues, hide_index=True, alt="各步骤的示例酶和候选数据库检索备注")
    gaps = [
        {"反应步骤": step["label"], "指标": PREDICTION_LABELS[metric], "缺值候选数": count, "原因": reason}
        for step in result["steps"]
        for metric, reason, count in prediction_gaps(step, result["candidate_pool"].get(step["id"], ()))
    ]
    if gaps:
        st.markdown("**预测值缺失原因**")
        st.dataframe(gaps, hide_index=True, alt="各反应步骤缺少预测值的具体原因")
    structures = [
        {"反应步骤": step["label"], "反应物": reactant["name"], "来源": reactant["source"]}
        for step in result["steps"]
        for reactant in ((step.get("performance_prediction") or {}).get("activity_context") or {}).get("reactants", ())
        if reactant.get("provided_by_user")
    ]
    if structures:
        with st.expander("查看本次补充的反应物结构来源"):
            st.dataframe(structures, hide_index=True, alt="用户补充的反应物、所属反应步骤和来源")
    coverage = []
    for step, counts in coverage_counts(result):
        activity = (step.get("performance_prediction") or {}).get("activity_context") or {}
        missing = "、".join(activity.get("missing_reactants", ()))
        count = counts["total"]
        coverage.append({
            "反应步骤": step["label"],
            "已有活性值": f"{counts['activity']}/{count}",
            "缺少可用化学结构的反应物": missing or "—",
            "可用三维坐标": f"{counts['coordinates']}/{count}",
            "已完成结构比对": f"{counts['compared']}/{count}",
            "结构比对可计分": f"{counts['alignment']}/{count}",
        })
    if coverage:
        with st.expander("查看各步骤活性与结构覆盖", icon=":material/analytics:"):
            st.dataframe(coverage, hide_index=True, alt="各步骤活性预测和三维结构的覆盖情况")
            st.caption("三维坐标取得后仍需与同一步参考酶比对，达到相似度和覆盖率要求才计分。"
                       "参考酶本身参与选酶排序，结构列跳过自比对。"
                       "详细建模状态可在「证据与日志」查看。")


def show_workbench_validation(username):
    index = max(RESULTS.glob("workbench_literature_validation_*/workbench_runs.json"), default=None)
    if index is None:
        return
    fit_path = index.with_name("reaction_text_fit.json")
    try:
        validation = json.loads(index.read_text(encoding="utf-8"))
        source = json.loads(index.with_name("source_manifest.json").read_text(encoding="utf-8"))
        fit_data = fit_path.read_bytes()
        fit = json.loads(fit_data)
    except (OSError, ValueError):
        st.warning("本机验证与训练报告暂时无法读取。")
        return

    with st.container(border=True):
        st.subheader("验证与训练记录")
        st.caption("检索验证由 Streamlit 页面测试入口提交。训练在本地 Python 进程中运行。")
        st.dataframe([
            {"历史记录": f"{row['run_date']} #{row['daily_number']}",
             "提交时间（北京时间）": row["created_at"][11:19],
             "状态": "已完成", "候选数": row["candidates"], "组合数": row["combinations"]}
            for row in validation["runs"]
        ], hide_index=True, alt="已保存的页面测试运行")
        if username != validation["username"]:
            st.button("打开页面测试历史", key="open_workbench_validation", on_click=set_history_username,
                      args=(validation["username"],))
        st.markdown("**反应式文本匹配训练**")
        st.write(f"{source['reactions']} 个反应。按实验酶和论文分组做五折验证，逻辑回归正确 "
                 f"{fit['totals']['learned_correct']}/{fit['count']} 条，字符相似度对照正确 "
                 f"{fit['totals']['edit_baseline_correct']}/{fit['count']} 条。")
        st.caption("训练任务是识别同一反应式的不同写法。结果仅用于本机比较。")
        st.download_button("下载训练与验证结果", fit_data, file_name=fit_path.name, mime="application/json")


def set_history_username(username):
    st.session_state["history_username"] = username
    st.session_state.pop("history_search", None)


def show_search_history(username, run_number):
    st.title("历史记录")
    show_workbench_validation(username)
    st.subheader("按用户名查看检索记录")
    st.caption(f"用户名 · {username}")
    try:
        records = list_searches(username)
        if not records:
            st.info("这个用户名下还没有检索记录。")
            return
        counts = Counter(record["run_date"] for record in records)
        status_labels = {
            "completed": "已完成", "partial": "部分结果", "empty": "无候选",
            "failed": "失败", "interrupted": "已中断", "unsaved": "暂无结果",
            "awaiting_reactions": "待选反应路径", "awaiting_literature": "待补充文献",
            "awaiting_prediction": "待确认预测缺项",
        }
        labels = {}
        for record in records:
            date = record["run_date"]
            if counts[date] > 1:
                date += f" #{record['daily_number']}"
            preview = " ".join(record["request"].split())
            if len(preview) > 68:
                preview = preview[:68] + "…"
            label = status_labels[record["status"]]
            if record["status"] == "unsaved" and (status := task_status(record["id"])):
                label = {"interrupted": "可从检查点继续", "compute_pending": "等待算力", "paused": "已停止，可继续",
                         "cancelled": "已停止，检查点已清除", "stopping": "正在停止"}.get(status["status"], label)
                if status["status"] in ACTIVE - {"stopping"}:
                    label = "后台运行中"
            labels[record["id"]] = f"{date} · {label} · {preview or '空反应式'}"
        chosen = st.selectbox("检索记录", tuple(labels), index=None, format_func=labels.__getitem__, key="history_search")
        if chosen is None:
            return
        saved = load_search(username, chosen)
    except (OSError, sqlite3.Error, ValueError):
        st.error("无法读取本机历史记录。")
        return
    if saved is None:
        return
    options = saved["options"]
    info = next(record for record in records if record["id"] == chosen)
    st.caption(f"提交时间 · {info['created_at'][:10]} {info['created_at'][11:19]}")
    st.text(options.get("request", info["request"]) or "空反应式")
    example_labels = ["氨基酸序列" if submitted_sequence(entry) is not None else entry
                      for entry in submitted_examples("", options.get("seed_examples", ""))]
    st.caption(f"示例酶 · {'、'.join(example_labels) or '未填写'}。"
               f"来源物种 · {options.get('species') or '不限物种'}。"
               f"表达宿主 · {options.get('expression_host') or '未指定'}。")
    prioritized = [metric for metric, weight in options.get("weights", {}).items() if weight > 1]
    if prioritized:
        st.caption(f"主要筛选目标 · {' + '.join(SITE_GOALS.get(metric, metric) for metric in prioritized)}。")
    previous = saved["result"]
    if previous is None:
        followups = {"pending_reactions": "继续核对反应", "pending_literature": "继续分析并自动查找文献",
                     "pending_prediction": "继续处理预测缺项"}
        if kind := next((key for key in followups if key in options), None):
            if st.button(followups[kind], type="primary", key=f"resume_history_{chosen}"):
                items = options.pop(kind)
                checkpoint = options.pop("prediction_checkpoint", None)
                current = st.session_state.get("analysis_followup", {})
                materials = current.get("materials") if current.get("history_id") == chosen else task_inputs(chosen).get("materials")
                show_followup(username, options, kind, items, chosen, chosen, materials,
                              retry_literature=kind == "pending_literature", prediction_checkpoint=checkpoint)
        elif saved["error"]:
            st.error(saved["error"])
        elif task_status(chosen):
            if st.button("查看进度或继续", type="primary", key=f"watch_history_{chosen}"):
                watch_task(username, chosen)
        else:
            st.info("这次检索的提交信息已保存，暂无分析结果。")
        return
    count = sum(map(len, previous["candidate_pool"].values()))
    if previous.get("workflow") == "multichannel":
        st.caption(f"四通道检索 · {count:,} 条候选")
    else:
        st.caption(f"{count:,} 条候选 · {previous['combination_ranking']['count']:,} 条排序结果")
    if any(step.get("resolution_error") and step.get("reaction_ambiguous") for step in previous["steps"]):
        if st.button("重新解析并选择反应路径"):
            st.session_state.reaction_retry_options = options
            st.session_state.workbench_next_view = "task"
            st.rerun()
    if st.button("打开这次结果", key="open_history_result", type="primary", icon=":material/arrow_forward:"):
        open_saved_task(saved, run_number, username, chosen)


def show_compound_alias_review(request):
    names = sorted({name for step in request["items"] for name in step.get("alias_review_names", ())})
    if not names:
        return None
    key = request["key"]
    st.markdown("**核对中文化合物名称**")
    if not (review := request.get("compound_alias_review")):
        options = {name: choices for step in request["items"] for name, choices in step.get("alias_suggestions", {}).items()}
        with st.form(f"review_compound_aliases_{key}"):
            submitted = {}
            for index, name in enumerate(names):
                selected = None
                if choices := options.get(name):
                    labels = [f"CHEBI:{item['chebi']} · RHEA:{item['rhea_id']} · {item['equation']}" for item in choices]
                    selected = st.selectbox(f"「{name}」可能对应的化合物", range(len(choices)), index=None,
                                            format_func=labels.__getitem__, key=f"alias_hint_{key}_{index}")
                value = st.text_input(f"「{name}」的 ChEBI 编号", placeholder="例如 CHEBI:15361", max_chars=24,
                                      key=f"alias_number_{key}_{index}")
                if value.strip():
                    submitted[name] = value
                elif selected is not None:
                    submitted[name] = str(choices[selected]["chebi"])
            checked = st.form_submit_button("核对化合物编号")
        if checked:
            if not submitted:
                st.warning("请先选择建议或填写至少一个 ChEBI 编号。")
            else:
                try:
                    request["compound_alias_review"] = review_compound_aliases(submitted, QUERY_ONLY)
                except ValueError as error:
                    st.warning(str(error))
                else:
                    st.rerun()
        return None

    for name, compound in review.items():
        st.text(f"{name} → {compound['name']} (CHEBI:{compound['number']})")
    remember = st.checkbox("以后复用已确认的具体化合物名称", value=True, key=f"remember_aliases_{key}",
                          disabled=not any(compound["specific"] for compound in review.values()))
    if st.button("确认这些对应关系并重新核对反应", type="primary", key=f"confirm_aliases_{key}"):
        mappings = {name: compound["number"] for name, compound in review.items()}
        if remember:
            reusable = {name: compound["number"] for name, compound in review.items() if compound["specific"]}
            try:
                confirmed_compound_aliases(request["username"], reusable)
            except (OSError, sqlite3.Error) as error:
                st.error(f"无法保存已确认的名称 · {error}")
                return None
        return {"compound_aliases": {**request["options"].get("compound_aliases", {}), **mappings}}
    if st.button("修改编号", key=f"edit_compound_aliases_{key}"):
        request.pop("compound_alias_review", None)
        st.rerun()
    return None


def show_reaction_choices(request):
    items = request["items"]
    if all(step.get("scope") == "structure" for step in items):
        step = items[0]
        st.subheader("补充反应结构")
        st.warning(step["issue"])
        if equation := step.get("equation"):
            st.caption(equation)
        if step.get("channels"):
            st.caption("受影响通道 · " + "、".join(MINING_CHANNELS[name] for name in step["channels"]))
        with st.form(f"reaction_structure_{request['key']}"):
            smiles = st.text_area("完整反应 SMILES", placeholder="底物1.底物2>>产物", max_chars=12000,
                                  key=f"supplement_structure_{request['key']}")
            st.caption("请按已核对的反应方向填写具体分子，并保留立体构型。")
            submit = st.form_submit_button("提交结构并继续分析", type="primary")
            partial = step.get("can_continue_partial") and st.form_submit_button("先用可用通道检索")
        if submit:
            if smiles.strip():
                has_identity = step.get("preserve_request") or step.get("rhea_direction") or any(
                    request["options"].get(key) for key in ("confirmed_rhea", "reaction_structure")
                )
                field = "reaction_structure" if has_identity else "request"
                return None, {field: smiles.strip(), "allow_partial_structure": False}
            st.warning("请填写完整反应 SMILES。")
        if partial:
            return None, {"reaction_structure": None, "allow_partial_structure": True}
        return None, None

    st.subheader("核对反应路径")
    cascade = is_cascade_request(request["options"]["request"])
    if cascade:
        if st.button("重新核对级联反应", key=f"retry_cascade_{request['key']}"):
            return None, {}
    multichannel = any(step.get("resume_multichannel") for step in request["items"])
    choice_items = [step for step in items if step.get("choices")]
    if choice_items:
        st.caption("请核对底物、产物、构型和方向。" + ("确认后继续四通道检索。" if multichannel else ""))
    selected = {}
    if choice_items and (cascade or len(choice_items) == len(items)):
        with st.form(f"reaction_choices_{request['key']}"):
            for step in choice_items:
                labels = {}
                for option in step["choices"]:
                    rhea_id = option["rhea_id"]
                    evidence = option.get("direction_evidence", {})
                    support = " · 有人工审核的同方向酶注释" if evidence.get("accessions") else (
                        " · 当前只有反向酶注释" if evidence.get("status") == "opposite_only" else "")
                    record = option["record"]
                    ec = f" · EC {', '.join(record['ec'])}" if record.get("ec") else ""
                    scope = " · 通用反应" if option.get("confirmation_scope") == "generic_rhea" else ""
                    labels[rhea_id] = f"RHEA:{rhea_id}{scope} · {record['equation']}{ec}{support}"
                    if omitted := record.get("unprovided_participant_labels"):
                        st.caption(f"RHEA:{rhea_id} 对照记录另有 · " + "、".join(omitted))
                    forms = [f"{item['input']} 对应到 CHEBI:{item['chebi']}" for item in option.get("compound_matches", ())
                             if item["relationship"] == "is_a"]
                    if forms:
                        st.caption(f"RHEA:{rhea_id} 的具体分子 · " + "、".join(forms))
                    if scope:
                        st.caption(f"具体反应 · {option['specific_equation']} · [KEGG {option['kegg_id']}]({option['kegg_url']})")
                key = f"reaction_choice_{request['key']}_{step['step']}"
                select = st.radio if len(labels) <= 5 else st.selectbox
                selected[step["step"]] = select(step["label"], tuple(labels), index=None, format_func=labels.__getitem__, key=key)
                show_excluded_reaction_directions(step.get("excluded", ()))
            confirmed = st.form_submit_button("确认反应并继续分析", type="primary")
        if confirmed:
            if all(value is not None for value in selected.values()):
                return selected, None
            st.warning("请为每个待确认的反应步骤选择一条路径。")
    if len(choice_items) != len(items):
        for step in (item for item in items if not cascade or not item.get("choices")):
            st.warning(step.get("issue") or step["equation"])
            if names := step.get("names_to_check"):
                st.caption("请核对这些名称 · " + "、".join(names))
        if changes := show_compound_alias_review(request):
            return None, changes
    with st.form(f"correct_reaction_{request['key']}"):
        revised = st.text_area("补充或修正反应", value=request["options"]["request"],
                               key=f"supplement_reaction_{request['key']}", height=100)
        st.caption("可补充标准名称、ChEBI 编号、立体构型或缺少的参与物，也可填写有向 Rhea 编号或完整反应 SMILES。")
        if st.form_submit_button("提交补充并重新核对"):
            if revised.strip() and revised.strip() != request["options"]["request"].strip():
                return None, {"request": revised.strip()}
            st.warning("请先补充或修正反应信息。")
    return None, None


def show_literature_list(papers):
    st.dataframe([
        {"题名": paper["title"], "反应步骤": " / ".join(paper["steps"]),
         "参考酶": " / ".join(paper["references"]), "DOI": paper.get("doi"), "PMID": paper.get("pmid"),
         "取文结果": paper.get("access_note") or "未取得可核验文本",
         "文献入口": paper_url(paper) or "https://www.google.com/search?" + urlencode({"q": f'"{paper["title"]}"'})}
        for paper in papers
    ], hide_index=True, alt="待补充文献的题名、标识符和查阅链接",
        column_config={"文献入口": st.column_config.LinkColumn(display_text="打开文献入口")})


def uploaded_literature_text(upload):
    if upload.size > 10 * 1024 * 1024:
        raise ValueError("文件限 10 MB，也可粘贴摘要或有关正文段落。")
    if upload.name.casefold().endswith(".txt"):
        try:
            return upload.getvalue().decode("utf-8-sig")
        except UnicodeError as exc:
            raise ValueError("请使用 UTF-8 编码的 TXT 文件，或直接粘贴文字。") from exc

    try:
        from pypdf import PdfReader

        reader = PdfReader(upload)
        if len(reader.pages) > 60:
            raise ValueError("请上传不超过 60 页的 PDF，或粘贴摘要与正文段落。")
        text = "\n".join(page.extract_text() or "" for page in reader.pages).strip()
    except ValueError:
        raise
    except ImportError as exc:
        raise ValueError("当前运行环境缺少 PDF 读取依赖，可上传 TXT 或直接粘贴正文。") from exc
    except Exception as exc:
        raise ValueError("无法读取此 PDF，请粘贴摘要或有关正文段落。") from exc
    if not text:
        raise ValueError("PDF 没有可提取的文字，请粘贴摘要或正文段落。")
    return text


def show_saved_literature_choices(mining, screen, username, reaction):
    mining_id = mining["run_id"]
    if (notice := st.session_state.get("literature_review_notice")) and notice[0] == mining_id:
        st.session_state.pop("literature_review_notice")
        st.success(notice[1])
    papers = pending_literature([{"label": reaction, "literature_site_screen": screen}], allow_resubmission=True)
    if not papers:
        return
    st.markdown("**补充文献**")
    st.caption("优先自动重新查找。仍缺材料时，可以上传 PDF、TXT 或粘贴摘要和相关正文。")
    owner, run_id = st.session_state.get("mining_task", (None, None))
    if owner != username or run_id is None:
        st.caption("从历史记录打开这次结果，即可重新查找或补充。")
        return
    by_key = {paper["key"]: paper for paper in papers}
    paper_key = st.selectbox("选择要复核的论文", list(by_key), format_func=lambda key: by_key[key]["title"],
                             key=f"literature_paper_{mining_id}")
    automatic = st.button("自动重新查找", type="primary", key=f"literature_auto_{mining_id}")
    with st.form(f"literature_supplement_{mining_id}_{paper_key}"):
        text = st.text_area("粘贴摘要或正文", max_chars=SUBMISSION_LIMIT,
                            help="请在开头保留论文标题或 DOI。")
        upload = st.file_uploader("上传 PDF 或 TXT", type=["pdf", "txt"], max_upload_size=10)
        submitted = st.form_submit_button("提交材料并核验")
    if not (automatic or submitted):
        return
    try:
        material = None
        if submitted:
            material = text.strip() or (uploaded_literature_text(upload) if upload else "")
            if not material:
                st.warning("请上传文件或粘贴摘要、正文。")
                return
        with st.spinner("正在自动查找论文并核验" if automatic else "正在核对补充材料"):
            result = recheck_saved_literature(username, run_id, mining_id, paper_key, text=material)
    except (OSError, sqlite3.Error, ValueError) as error:
        st.error(str(error))
        return
    updated = result["multichannel"]["screening"]["literature_recheck"]["literature"]
    outstanding = pending_literature([{"label": reaction, "literature_site_screen": updated}])
    message = ("自动查找已结束。仍缺可核验文本，可以补充手头材料。"
               if automatic and any(paper["key"] == paper_key for paper in outstanding)
               else "文献核验已保存，更新后的结论见上表。")
    st.session_state.mining_result = result
    st.session_state.literature_review_notice = (mining_id, message)
    st.rerun()


def show_literature_choices(request):
    st.subheader("可选补充文献")
    st.caption("智能体会自动核对公开摘要和正文。你也可以附上手头的材料。")
    show_literature_list(request["items"])
    if st.button("自动查询并继续筛选", key=f"retry_literature_{request['key']}"):
        return {}, False
    inputs = []
    with st.form(f"literature_followup_{request['key']}"):
        st.caption("若要补充材料，请在摘要或正文开头保留标题或 DOI。")
        for paper in request["items"]:
            key = f"{request['key']}_{paper['key']}"
            with st.expander(paper["title"]):
                excerpt = st.text_area("粘贴摘要或正文", key=f"literature_text_{key}", max_chars=SUBMISSION_LIMIT)
                upload = st.file_uploader("上传 PDF 或 TXT", type=["pdf", "txt"], key=f"literature_file_{key}")
                inputs.append((paper, excerpt.strip(), upload))
        send = st.form_submit_button("提交材料并继续筛选", type="primary")
        skip = st.form_submit_button("继续筛选")
    if skip:
        return {}, True
    if not send:
        return None
    submitted = {}
    invalid = False
    for paper, excerpt, upload in inputs:
        if excerpt or upload is not None:
            try:
                text = excerpt or uploaded_literature_text(upload)
                submitted[paper["key"]] = validate_literature_text(paper, text)
            except ValueError as error:
                st.error(f"{paper['title']} · {error}")
                invalid = True
    if invalid:
        return None
    if not submitted:
        st.warning("请粘贴或上传至少一篇文献的摘要或正文，也可选择直接继续筛选。")
        return None
    return submitted, False


def show_prediction_choices(request):
    st.subheader("处理预测值缺项")
    st.caption("本次分析已暂停。补充材料或选择直接继续后，才会生成本次排名。")
    st.dataframe([
        {"反应步骤": item["label"], "指标": PREDICTION_LABELS[item["metric"]],
         "缺值候选数": item["count"], "原因": item["reason"],
         "可补充材料": "反应物的 ChEBI 编号或有出处的 SMILES" if item["structures"] else "本项可直接跳过"}
        for item in request["items"]
    ], hide_index=True, alt="等待确认的预测缺项及可补充材料")
    compounds = {(item["step"], issue["position"]): (item["label"], issue)
                 for item in request["items"] for issue in item["structures"]}
    key = request["key"]
    if not compounds:
        return {} if st.button("直接继续筛选", key=f"skip_prediction_{key}", type="primary") else None
    inputs = []
    with st.form(f"prediction_followup_{key}"):
        st.caption("可先补充已查到的结构。请核对结构对应本步反应物，填写 SMILES 时需注明出处。")
        for (step_id, position), (label, issue) in compounds.items():
            material_key = f"{key}_{step_id}_{position}"
            with st.expander(f"{label} · {issue['name']}", expanded=True):
                if identifier := issue.get("chebi"):
                    st.caption(f"本步反应物对应 {identifier}。")
                value = st.text_input("ChEBI 编号或 SMILES", key=f"reactant_{material_key}", max_chars=4096)
                source = st.text_input("SMILES 的出处", key=f"reactant_source_{material_key}", max_chars=500)
                inputs.append((step_id, position, issue, value, source))
        send = st.form_submit_button("提交材料并继续筛选", type="primary")
        skip = st.form_submit_button("直接继续筛选")
    if skip:
        return {}
    if not send:
        return None
    submitted = {}
    invalid = False
    for step_id, position, issue, value, source in inputs:
        if value.strip():
            try:
                record = structure_material(value, source, issue, request["options"]["sync"])
            except ValueError as error:
                st.error(f"{issue['name']} · {error}")
                invalid = True
            else:
                submitted.setdefault(step_id, {})[str(position)] = record
    if invalid:
        return None
    if not submitted:
        st.warning("请填写至少一种反应物的结构资料，也可直接继续筛选。")
        return None
    return submitted


def show_followup(username, options, kind, items, history_id, key, materials=None, *,
                  retry_literature=False, prediction_checkpoint=None):
    st.session_state.task_request_update = options["request"]
    st.session_state.analysis_followup = {
        "username": username, "options": options, "kind": kind, "items": items,
        "history_id": history_id, "key": key, "materials": materials or {}, "retry_literature": retry_literature,
        "prediction_checkpoint": prediction_checkpoint,
    }
    st.session_state.workbench_next_view = "task"
    st.rerun()


def watch_task(username, run_id):
    followup = st.session_state.get("analysis_followup") or {}
    if (followup.get("username"), followup.get("history_id")) != (username, run_id):
        st.session_state.pop("analysis_followup", None)
    st.session_state.watched_task = (username, run_id)
    st.session_state.workbench_next_view = "task"
    st.rerun()


def open_saved_task(saved, run_number, username, run_id):
    st.session_state.mining_result = saved["result"]
    st.session_state.mining_options = saved["options"]
    st.session_state.mining_task = (username, run_id)
    st.session_state.combination_run = run_number + 1
    st.session_state.workbench_next_view = "results"
    st.rerun()


@st.cache_data(ttl=30, max_entries=64, show_spinner=False)
def completion_samples(username, run_id):
    return past_completion_times(username, run_id)


def show_candidate_progress(username, run_id, state):
    now = time()
    current_time = datetime.fromtimestamp(now, SHANGHAI).strftime("%H:%M:%S")
    minutes, seconds = divmod(max(0, int(now - state["started"])), 60)
    st.caption(f"后台正在运行 · 已用 {minutes} 分 {seconds:02d} 秒 · 页面更新于 {current_time}")
    if state.get("waiting_memory"):
        st.caption("等待内存释放，恢复评分后会重新估算完成时间。")
        return
    count = state.get("candidate_progress")
    if not count:
        st.caption("当前阶段暂无逐条进度 · 预计完成时间待估")
        return
    phase, completed, total = count["phase"], count["completed"], count["total"]
    local_end, task_end = estimate_completion(count, now, completion_samples(username, run_id).get(phase, ()))
    eta = "本阶段预计完成时间估算中"
    if completed == total:
        eta = "本阶段已处理完毕"
    elif local_end is not None:
        eta = f"本阶段预计 {datetime.fromtimestamp(local_end, SHANGHAI):%m-%d %H:%M:%S} 完成"
    st.progress(completed / total, text=f"{phase} · 已处理 {completed:,} / {total:,} 条 · {eta}")
    if task_end is not None:
        st.caption(f"整项任务预计 {datetime.fromtimestamp(task_end, SHANGHAI):%m-%d %H:%M:%S} 完成 · 按相近任务估计")
    else:
        st.caption("整项任务预计完成时间待估，后续阶段暂缺可比的运行记录。")


def show_gpu_settings(username, run_id, state):
    manifest = state.get("cci_manifest")
    if not manifest:
        return
    path = project_path(ROOT, Path(manifest).as_posix())
    if path.name != "cci_job.json" or not path.is_file():
        return
    with st.expander("接入备用 AutoDL GPU", expanded=state.get("status") == "compute_pending"):
        st.caption("填入已开机实例的 SSH 登录指令或本机 SSH 别名。若需要认证，请在 AutoDL 登记本机公钥。")
        if st.button("查看或生成 SSH 公钥", key=f"ezhit_ssh_key_{run_id}"):
            try:
                st.session_state.ezhit_autodl_public_key = public_key(ROOT)
            except (OSError, subprocess.SubprocessError) as error:
                st.error(f"无法读取或生成 SSH 公钥 · {error}")
        if key := st.session_state.get("ezhit_autodl_public_key"):
            st.code(key, language="text")
        with st.form(f"ezhit_gpu_{run_id}"):
            login = st.text_input("SSH 登录指令或别名", placeholder="ssh -p 12345 root@connect.example.com")
            runtime = st.text_input("远端 EzHit 环境目录", value=DEFAULT_RUNTIME,
                                    help="使用含 runtime、model 和 fp32 的目录。可以放在共享存储中。")
            initialize = st.checkbox("缺少环境时，在这台实例上准备 EzHit")
            submitted = st.form_submit_button("保存备用 GPU 并接续")
        if submitted:
            try:
                save_profile(ROOT, login, runtime, initialize=initialize)
                if state.get("ezhit_backend") == "本机 CPU" and state["status"] in ACTIVE:
                    (path.parent / "request_gpu").touch()
                    st.success("已提交切换请求。本机会先保存当前批次。")
                elif state["status"] in RESUMABLE:
                    start_task(username, run_id)
                    watch_task(username, run_id)
                else:
                    st.success("已登记备用 GPU。当前任务会继续跟踪已提交的实例。")
            except (OSError, ValueError) as error:
                st.error(str(error))
        if (route := state.get("ezhit_route", {})).get("disconnected"):
            lease_key = input_signature(route)[:10]
            confirmed = st.checkbox("我已确认旧实例关机或释放", key=f"gpu_retired_{run_id}_{lease_key}")
            if st.button("从最近同步的检查点换机", key=f"gpu_switch_{run_id}", disabled=not confirmed):
                write_json(path.parent / "retired_gpu.json", {key: route[key] for key in ("host", "remote")})
                st.success("已请求换机。任务会沿用最近同步的评分。")


def show_available_channels(state, run_id):
    complete = {channel: result for channel, result in state.get("channel_progress", {}).items()
                if result["complete"]}
    if not complete:
        return
    with st.expander("查看已完成的检索通道", key=f"completed_channels_{run_id}", on_change="rerun") as details:
        if not details.open:
            return
        stage = Path(state["artifact_directory"]).resolve()
        for channel, result in complete.items():
            st.caption(f"{MINING_CHANNELS.get(channel, channel)} · {result['candidate_count']:,} 条候选")
            if raw := result.get("candidate_file"):
                path = project_path(ROOT, raw)
                if path.is_relative_to(stage) and path.is_file():
                    rows = json.loads(path.read_text(encoding="utf-8"))
                    if rows:
                        st.dataframe([{"蛋白编号": row["accession"], "序列长度": row.get("length")}
                                      for row in rows[:50]], hide_index=True, alt="已完成通道的候选酶")
                        if len(rows) > 50:
                            st.caption("预览前 50 条候选。")


def show_stop_controls(username, run_id, state):
    with st.popover("停止分析", icon=":material/stop_circle:"):
        keep_progress = True
        if state.get("structure_retry_user"):
            st.caption("停止结构补跑并保留已保存的结果。")
        else:
            choice = st.radio("已有进度", ("保留检查点", "放弃本次进度"), key=f"stop_mode_{run_id}_{state['ticket']}")
            keep_progress = choice == "保留检查点"
            if not keep_progress:
                st.warning("停止后会清除本次分析的阶段检查点。")
        if st.button("确认停止", key=f"confirm_stop_{run_id}_{state['ticket']}"):
            if request_task_stop(username, run_id, ticket=state["ticket"], keep_progress=keep_progress):
                st.rerun()
            st.info("任务状态已变化，请查看最新进度。")


CASCADE_DISCOVERY_LABELS = {"not_run": "未运行", "complete": "已完成", "partial": "部分完成",
                            "no_reference": "缺少参考酶，未运行", "unrecorded": "旧记录未保存状态"}
CASCADE_CANDIDATE_SOURCES = {"literature_reference": "文献验证参考酶", "homolog": "同源候选"}


@st.cache_data(ttl=30, max_entries=32, show_spinner=False)
def legacy_cascade_step_evidence(run_id, step_id, rhea, source_id, saved_homologs):
    return saved_cascade_homology(run_id, {"id": step_id, "rhea_direction_id": rhea,
                                           "cascade_reused_from": source_id, "cascade_engine": "multichannel",
                                           "candidates": [{"sequence_id": key, "channels": ["homology"]}
                                                          for key in saved_homologs]})


def show_cascade_results(result, *, run_id=None):
    st.subheader("级联反应与逐步候选")
    if original := result.get("cascade", {}).get("rerun_of"):
        st.caption(f"任务 {original} 的重跑结果")
    states = {"ready": "已有候选", "partial": "已有候选，证据待补", "pending": "待确认反应",
              "empty": "暂无候选", "chemical": "非酶步骤"}
    summary = []
    evidence_by_step = {}
    for step in result["steps"]:
        row = {"步骤": step["label"], "角色": {"regeneration": "辅因子再生", "chemical": "非酶步骤"}.get(
            step["cascade_role"], "主反应"), "状态": states[step["cascade_status"]], "候选数": len(step["candidates"])}
        if step["candidates"]:
            aligned = sum(bool(candidate.get("structure_alignment")) for candidate in step["candidates"])
            without_reference = (step.get("structure_search") or {}).get("status") in {"no_reference", "no_reference_structure"}
            row["结构比对"] = f"{aligned:,} 条已比对" if aligned else "缺少可用参考结构" if without_reference else "暂无比对结果"
        evidence = step
        if (run_id is not None and step.get("cascade_engine") == "multichannel"
                and step.get("cascade_discovery_status") is None):
            homologs = tuple(sorted(row["sequence_id"] for row in step["candidates"]
                                    if row.get("sequence_id") and "homology" in row.get("channels", ())))
            evidence = legacy_cascade_step_evidence(run_id, step["id"], step.get("rhea_direction_id"),
                                                    step.get("cascade_reused_from"), homologs)
        evidence_by_step[step["id"]] = evidence
        if status := evidence.get("cascade_discovery_status"):
            row.update({"文献验证参考酶": sum(candidate.get("cascade_candidate_source") == "literature_reference"
                                           for candidate in step["candidates"]),
                        "同源候选": evidence.get("cascade_new_candidate_count"),
                        "同源检索状态": CASCADE_DISCOVERY_LABELS.get(status)})
        summary.append(row)
    st.dataframe(summary, hide_index=True, alt="级联步骤、候选数量和同源检索状态")
    for step in result["steps"]:
        if step.get("doi"):
            st.link_button(f"查看 {step['label']} 的反应文献", f"https://doi.org/{step['doi']}")
        if step["candidates"]:
            with st.expander(f"{step['label']} · {len(step['candidates']):,} 条候选"):
                evidence = evidence_by_step[step["id"]]
                refresh = evidence.get("cascade_reference_refresh", {})
                seeds = (evidence.get("reference_seeds") or
                         list(refresh.get("seeds", {})) or
                         (evidence.get("cascade_homology") or {}).get("seeds", []))
                if seeds:
                    st.caption(f"同源检索参考酶 {'、'.join(seeds)}")
                if refresh.get("status") == "complete":
                    st.caption(f"本次文献参考酶检索命中 {refresh['candidate_count']:,} 条同源序列。")
                candidates = []
                for candidate in step["candidates"]:
                    alignment = candidate.get("structure_alignment") or {}
                    row = {"酶编号": candidate["accession"], "名称": candidate.get("name"),
                           "反应证据": candidate.get("evidence")}
                    kind = candidate.get("cascade_candidate_source")
                    if not kind and "homology" in candidate.get("channels", ()):
                        kind = "homolog"
                    if source := CASCADE_CANDIDATE_SOURCES.get(kind):
                        row["候选来源"] = source
                    row.update({label: (candidate.get("performance") or {}).get(metric)
                                for metric, label in PREDICTION_LABELS.items()})
                    row.update({"结构相似度（TM-score）": alignment.get("tm_score"),
                                "结构覆盖率": alignment.get("candidate_coverage"),
                                "实际比对参考酶": alignment.get("reference_accession"),
                                "结构状态": STRUCTURE_STATUS.get(structure_outcome(candidate), "暂无比对结果")})
                    if not alignment and candidate.get("structure_status") != "reference":
                        reasons = structure_lookup_notes(candidate.get("structure_lookup", {}), compact=True)
                        row["结构缺失原因"] = "、".join(reasons[:2]) or None
                    candidates.append(row)
                st.dataframe(candidates, hide_index=True, alt="该步骤的候选酶、预测和结构比对证据",
                             column_config={"结构相似度（TM-score）": st.column_config.NumberColumn(format="%.4f"),
                                            "结构覆盖率": st.column_config.NumberColumn(format="percent")})
    if result["cascade"]["pending_reactions"]:
        st.info("待核实步骤确认后即可生成完整组合。已取得的候选可先查看。")
    elif not result["cascade"].get("main_route_connected"):
        st.warning("目前的主反应步骤缺少可核对的中间体连接，请核对各步方程式。")
    if result["cascade"]["recycling"]:
        names = {step["id"]: step["label"] for step in result["steps"]}
        with st.expander("辅因子与回用关系"):
            st.dataframe([{"来源": names[link["from"]], "去向": names[link["to"]],
                           "回用物": "、".join(link["compounds"])} for link in result["cascade"]["recycling"]],
                         hide_index=True, alt="级联内部的辅因子与回用关系")


@st.fragment(run_every=2)
def show_task_progress(username, run_id, run_number):
    try:
        state = task_status(run_id)
        record = search_status(username, run_id)
        if state is None or record is None:
            return
        watched = st.session_state.get("watched_task") == (username, run_id)
        st.caption(f"本次任务 · {record['request']}")
        if state["status"] == "cancelled":
            st.info(state["message"])
            return
        if state["status"] == "stopping":
            st.progress(state["progress"], text=state["message"])
            if url := state.get("monitor_url"):
                st.link_button("打开任务实时进度", url)
            return
        if state.get("structure_retry_user") and state["status"] in ACTIVE:
            st.session_state.watched_task = (username, run_id)
            st.progress(state["progress"], text=state["message"])
            show_candidate_progress(username, run_id, state)
            show_stop_controls(username, run_id, state)
            return
        if record["complete"]:
            if state["status"] == "structure_pending":
                st.caption(state["message"])
            elif state.get("structure_retry_user") and state["status"] == "interrupted":
                st.warning(state.get("notice") or "结构补跑中断。可从结果页重新补跑。")
            if watched or st.button("查看本次结果", key=f"task_result_{run_id}"):
                st.session_state.pop("watched_task", None)
                open_saved_task(load_search(username, run_id), run_number, username, run_id)
            return
        if record["error"]:
            st.error(record["error"])
            return
        if state["status"] in (ACTIVE | RESUMABLE):
            st.progress(state["progress"], text=state["message"])
        if state["status"] in ACTIVE:
            st.session_state.watched_task = (username, run_id)
            show_candidate_progress(username, run_id, state)
            if url := state.get("monitor_url"):
                st.link_button("打开任务实时进度", url)
            show_stop_controls(username, run_id, state)
            cascade_progress = []
            for item in state.get("cascade_steps", {}).values():
                if discovery := CASCADE_DISCOVERY_LABELS.get(item.get("cascade_discovery_status")):
                    counts = [f"{label} {item[key]:,} 条" for key, label in (
                        ("cascade_reference_count", "文献验证参考酶"), ("cascade_new_candidate_count", "同源候选")
                    ) if item.get(key) is not None]
                    cascade_progress.append(" · ".join([item["label"], *counts, f"同源检索{discovery}"]))
                elif item["candidate_count"]:
                    cascade_progress.append(f"{item['label']} {item['candidate_count']:,} 条候选")
            for step_progress in cascade_progress:
                st.caption(step_progress)
        if state.get("cci_task_id"):
            st.caption(f"计算任务编号 · {state['cci_task_id']}")
        if backend := state.get("ezhit_backend"):
            st.caption(f"EzHit 算力 · {backend}")
        if "ezhit_checkpoint" in state:
            st.caption(f"本地检查点已保存 · {state['ezhit_checkpoint']:,} 条评分")
        if notice := state.get("notice"):
            st.warning(notice)
        if state["status"] in (ACTIVE | RESUMABLE):
            show_gpu_settings(username, run_id, state)
            show_available_channels(state, run_id)
        if state["status"] in RESUMABLE:
            if st.button("从检查点继续", type="primary", key=f"continue_task_{run_id}"):
                start_task(username, run_id)
                watch_task(username, run_id)
        elif state["status"] == "waiting":
            if partial := task_cascade_result(run_id):
                show_cascade_results(partial, run_id=run_id)
            followup = st.session_state.get("analysis_followup") or {}
            if followup.get("history_id") != run_id and (watched or st.button(
                    "查看并继续", type="primary", key=f"continue_pending_{run_id}")):
                options = load_search(username, run_id)["options"]
                kinds = ("pending_reactions", "pending_literature", "pending_prediction")
                if kind := next((key for key in kinds if key in options), None):
                    items = options.pop(kind)
                    prediction = options.pop("prediction_checkpoint", None)
                    show_followup(username, options, kind, items, run_id, run_id, task_inputs(run_id).get("materials"),
                                  prediction_checkpoint=prediction)
    except (OSError, sqlite3.Error, ValueError) as error:
        st.warning(f"读取或恢复分析任务时出错 · {error}")


def set_view(view):
    st.session_state["workbench_view"] = view


st.set_page_config(page_title=PAGE_TITLE, page_icon=":material/biotech:", layout="wide", initial_sidebar_state="expanded")
st.html(ASSETS / "workbench.css")
if (next_view := st.session_state.pop("workbench_next_view", None)) in VIEWS:
    set_view(next_view)
elif st.session_state.get("workbench_view") not in VIEWS:
    set_view("task")
result = st.session_state.get("mining_result")
result_options = st.session_state.get("mining_options", {})
run_number = st.session_state.get("combination_run", 0)

with st.sidebar:
    with st.container(key="workbench_sidebar", gap="medium"):
        st.subheader("酶工程工作台")
        view = st.radio("工作台导航", tuple(VIEWS), format_func=VIEWS.__getitem__, key="workbench_view",
                        label_visibility="collapsed", width="stretch")
        st.session_state.setdefault("history_username", "本地用户")
        username_value = st.text_input("用户名", value=None, key="history_username", max_chars=80,
                                       help="检索记录按用户名保存在本机。", persist_state="session")
        username = (username_value or "").strip() or "本地用户"
        try:
            watched_user, watched_id = st.session_state.get("watched_task", (None, None))
            active_task = watched_id if watched_user == username else latest_task(username)
            active_status = task_status(active_task) if active_task is not None else None
        except (OSError, sqlite3.Error, ValueError):
            active_task = active_status = None
        followup = st.session_state.get("analysis_followup")
        if followup and followup["username"] != username:
            followup = None
        with st.container(border=True, key="workbench_sidebar_status", gap="small"):
            st.markdown("**当前任务**")
            if followup:
                label = {"pending_reactions": "待核对反应", "pending_literature": "待补充文献",
                         "pending_prediction": "待确认预测缺项"}[followup["kind"]]
                st.badge(label, color="orange")
                st.caption(f"上次提交 · {followup['options']['request']}")
            elif active_status and active_status["status"] in (ACTIVE | RESUMABLE | {"cancelled"}):
                label = {"interrupted": "分析中断，可继续", "compute_pending": "等待算力", "paused": "已停止，可继续",
                         "stopping": "正在停止", "cancelled": "已停止"}.get(active_status["status"], "后台分析中")
                st.badge(label, color="orange" if active_status["status"] in RESUMABLE else "blue")
            elif result:
                if result.get("workflow") == "multichannel":
                    complete = result["multichannel"]["complete"]
                    st.badge("四通道检索完成" if complete else "部分通道完成", color="green" if complete else "orange")
                    if result_structure_pending(result):
                        st.badge("结构比对待补", color="orange")
                elif result["combination_ranking"]["count"]:
                    st.badge("分析完成", icon=":material/check_circle:", color="green")
                else:
                    st.badge("尚无排序结果", color="gray")
                st.caption(result["target_reaction"])
            else:
                st.badge("等待分析", color="gray")

if view == "task":
    with st.container(key="workbench_hero"):
        introduction, artwork = st.columns((3, 1), vertical_alignment="center")
        with introduction:
            st.markdown("**酶工程研究工作台**")
            st.title(PAGE_TITLE)
            st.write("从目标反应出发，筛选最优候选酶。")
        with artwork:
            image = ASSETS / "scaldo-2vfr.webp"
            if image.is_file():
                st.image(image, width="stretch", alt="根据 ScAldO 实验结构 2VFR 的 A 链坐标绘制的蛋白主链示意")
    options, missing_species = show_task_settings()
    with st.container(border=True, key="task_activity"):
        summary, controls = st.columns((3, 2), gap="small", vertical_alignment="center")
        with summary, st.container(gap="xsmall"):
            st.subheader("运行与结果")
            if result:
                candidates = sum(len(rows) for rows in result["candidate_pool"].values())
                st.caption(f"最近一次分析 · {result['target_reaction']} · {candidates:,} 条候选")
            else:
                st.caption("提交后可在此查看实时进度，完成后进入候选结果。")
        with controls, st.container(horizontal=True, horizontal_alignment="right", gap="xsmall"):
            if result:
                st.button("查看已完成的结果", key="open_previous_result", icon=":material/arrow_forward:",
                          on_click=set_view, args=("results",))
            submitted = st.button("运行分析", type="primary", icon=":material/play_arrow:")
        if submitted and not options["request"].strip():
            st.warning("请输入目标反应，或选择一个反应示例。")
            submitted = False
        selected = reaction_changes = supplied = prediction_structures = None
        if followup and options["request"].strip() != followup["options"]["request"].strip():
            st.info("目标反应已编辑。点击「运行分析」提交当前输入。")
        elif followup:
            if followup["kind"] == "pending_reactions":
                selected, reaction_changes = show_reaction_choices(followup)
            elif followup["kind"] == "pending_prediction":
                prediction_structures = show_prediction_choices(followup)
            elif followup.pop("retry_literature", False):
                supplied = {}, False
            else:
                supplied = show_literature_choices(followup)
        retry_options = st.session_state.pop("reaction_retry_options", None)
        confirming = any(value is not None for value in (selected, reaction_changes, supplied, prediction_structures))
        if submitted or confirming or retry_options is not None:
            materials = {}
            prediction_checkpoint = None
            if confirming:
                options = dict(followup["options"])
                materials = dict(followup["materials"])
                if reaction_changes is not None:
                    if "request" in reaction_changes:
                        for field in ("confirmed_rhea", "reaction_choices", "reaction_structure", "allow_partial_structure",
                                      "compound_aliases"):
                            options.pop(field, None)
                        st.session_state.task_request_update = reaction_changes["request"]
                    options.update(reaction_changes)
                elif selected is not None:
                    if any(step.get("resume_multichannel") for step in followup["items"]):
                        options["confirmed_rhea"] = selected["reaction"]
                    else:
                        options["reaction_choices"] = {**(options.get("reaction_choices") or {}), **selected}
                elif supplied is not None:
                    attachments, skip = supplied
                    materials.update(attachments)
                    options["skip_literature"] = skip
                else:
                    prediction_checkpoint = followup["prediction_checkpoint"]
            elif retry_options is not None:
                options = retry_options
            invalid_species = submitted and missing_species and not (confirming or retry_options)
            if invalid_species:
                st.warning("请输入来源物种学名，或选择「不限物种」。")
            else:
                try:
                    history_id = submit_task(username, options, history_id=followup["history_id"] if confirming else None,
                                             materials=materials, prediction=prediction_checkpoint, structures=prediction_structures)
                except (OSError, sqlite3.Error, TypeError, ValueError) as error:
                    st.error(f"分析任务无法启动 · {error}")
                else:
                    st.session_state.pop("analysis_followup", None)
                    watch_task(username, history_id)
        if active_task is not None and (followup is None or (active_status or {}).get("cascade_steps")):
            show_task_progress(username, active_task, run_number)
elif view == "history":
    show_search_history(username, run_number)
else:
    st.title(VIEWS[view])
    if view == "evidence":
        show_historical_replay()
    if not result:
        st.info("运行一次挖酶分析后，这里会显示本次任务的数据。")
        st.button("前往挖酶任务", on_click=set_view, args=("task",))
    else:
        st.caption(result["target_reaction"])
        if result.get("workflow") == "cascade":
            history_user, history_id = st.session_state.get("mining_task", (None, None))
            show_cascade_results(result, run_id=history_id if history_user == username else None)
            if view == "results" and result["cascade"].get("main_route_connected"):
                show_combination_results(result, run_number, show_combination_member)
            st.download_button("下载级联候选和 Top-K 组合", data=json.dumps(result, ensure_ascii=False),
                               file_name="cascade_results.json", mime="application/json")
        elif result.get("workflow") == "multichannel":
            if view in {"results", "evidence"}:
                show_multichannel(result["multichannel"], username=username, options=result_options)
            else:
                st.info("本次工作流的结果是候选检索与来源证据。")
        elif view == "results":
            show_result_summary(result, result_options)
            if gaps := prediction_material_requests(result):
                if st.button("补充底物结构并更新活性预测"):
                    checkpoint = {"result": result, "requested_weights": result_options.get("weights"),
                                  "online_summary": False}
                    show_followup(username, result_options, "pending_prediction", gaps, None,
                                  f"prediction_{run_number}", prediction_checkpoint=checkpoint)
            if papers := pending_literature(result["steps"]):
                with st.expander(f"仍缺公开文本的相关文献（{len(papers)} 篇）"):
                    show_literature_list(papers)
                    retry = st.button("自动重新查找文献并筛选")
                    if retry or st.button("补充手头文献"):
                        options = {key: value for key, value in result_options.items() if key != "skip_literature"}
                        show_followup(username, options, "pending_literature", papers, None, f"result_{run_number}",
                                      retry_literature=retry)
            show_combination_results(result, run_number, show_combination_member)
            for step in result["steps"]:
                if screen := step.get("literature_site_screen"):
                    with st.expander(f"文献位点 · {step['label']}"):
                        show_literature_sites(screen, manual=True)
                    show_manual_site_review(
                        {"screening": step.get("structure_search"), "site_inspection_references":
                         step.get("site_inspection_references", ())},
                        result["candidate_pool"].get(step["id"], ()), screen,
                        key=f"{username}_{run_number}_{step['id']}",
                    )
        else:
            show_evidence(result, run_number)

show_page_scrollbars()
