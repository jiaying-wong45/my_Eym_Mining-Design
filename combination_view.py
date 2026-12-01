"""Streamlit combination results and draft design selections."""

from collections import Counter
from itertools import islice
from statistics import median

import streamlit as st

from enzyme_miner.residues import site_ranking_signals
from enzyme_miner.review import (
    METRICS, METRIC_LABELS, REACTION_EVIDENCE_LABELS, combination_count, predicted_value,
    prediction_missing_reason, ranked_combinations,
)
from enzyme_miner.structures import MIN_COVERAGE, MIN_TM_SCORE


PAGE_SIZE = 50
CHECK = "勾选"
PREDICTION_COLUMNS = {
    "kcat": ("活性预测 kcat（s⁻¹）", ".4g"),
    "solubility": ("可溶性预测（%）", ".1%"),
    "tm": ("热稳定性预测 Tm（°C）", ".2f"),
}
PREDICTION_UNITS = {"kcat": " s⁻¹", "solubility": "", "tm": " °C"}


def selection_state(prefix):
    return st.session_state.setdefault(
        f"{prefix}_selection", {"all": (), "included": set(), "excluded": set(), "revision": 0},
    )


def in_selected_scope(state, pair):
    return bool(state["all"]) and all(
        accession in pool for accession, pool in zip(pair, state["all"], strict=True)
    )


def update_selection(state, pairs, editor_key):
    for index, edit in st.session_state[editor_key]["edited_rows"].items():
        if CHECK in edit:
            pair = pairs[int(index)]
            if in_selected_scope(state, pair):
                change = state["excluded"].discard if edit[CHECK] else state["excluded"].add
            else:
                change = state["included"].add if edit[CHECK] else state["included"].discard
            change(pair)
    state["revision"] += 1


def selected_proteins(state):
    picked = {accession for pair in state["included"] for accession in pair}
    pool_sizes = [len(pool) for pool in state["all"]]
    total = combination_count(state["all"])
    if total:
        excluded_counts = Counter((group, accession) for pair in state["excluded"]
                                  for group, accession in enumerate(pair))
        for group, pool in enumerate(state["all"]):
            combinations_per_protein = total // pool_sizes[group]
            picked.update(accession for accession in pool
                          if excluded_counts[group, accession] < combinations_per_protein)
    return picked


def show_design_entry(prefix, state, evidence):
    selected = sorted(selected_proteins(state).intersection(evidence))

    def continue_to_design():
        if st.session_state.get(f"{prefix}_design_targets") != selected:
            st.session_state[f"{prefix}_design_targets"] = selected
            st.session_state[f"{prefix}_plan_targets"] = selected
        st.session_state.workbench_next_view = "design"

    with st.container(horizontal=True, vertical_alignment="center"):
        st.button("需要进行下一步突变,请继续", disabled=not selected, key=f"{prefix}_design_button",
                  on_click=continue_to_design, icon=":material/arrow_forward:")
        st.caption(f"已勾选 {len(selected)} 个不同的蛋白" if selected else "勾选表格中的结果后可继续制定突变计划。")


def show_design_plan(result, run_number):
    prefix = f"combination_{run_number}"
    evidence = {row["accession"]: row for rows in result["candidate_pool"].values() for row in rows}
    targets = [accession for accession in st.session_state.get(f"{prefix}_design_targets", ())
               if accession in evidence]
    plan = result.get("mutation_design_plan")
    order_text = {1: "单点突变", 2: "二点突变", 3: "三点突变"}
    if targets:
        target_key = f"{prefix}_plan_targets"
        with st.form(f"{prefix}_plan"):
            st.markdown("**突变设计计划**")
            st.caption(f"已带入 {len(targets)} 个蛋白。设计模型待接入，当前可以记录设计目标和阶段。")
            proteins = st.multiselect(
                "选定要设计的蛋白", targets, key=target_key,
                default=targets if target_key not in st.session_state else None,
                format_func=lambda accession: f"{accession} · {evidence[accession]['name']}", persist_state="session",
            )
            goal = st.selectbox("突变设计的主要目标", ("三者综合", "活性", "可溶性", "热稳定性"),
                                key=f"{prefix}_plan_goal", persist_state="session")
            order = st.selectbox("计划执行到的阶段", tuple(order_text), format_func=order_text.__getitem__,
                                 key=f"{prefix}_plan_order", persist_state="session")
            if st.form_submit_button("记录设计计划", type="primary"):
                if proteins:
                    plan = result["mutation_design_plan"] = {
                        "accessions": proteins, "goal": goal,
                        "stages": [{"order": n, "status": "awaiting_model"} for n in range(1, order + 1)],
                    }
                else:
                    st.warning("请至少选择一个蛋白。")
    elif not plan:
        st.info("在候选结果的表格里勾选，再点击「需要进行下一步突变,请继续」。")
    if plan:
        stages = " → ".join(order_text[item["order"]] for item in plan["stages"])
        st.success(f"已记录 {len(plan['accessions'])} 个蛋白的设计计划。{plan['goal']} · {stages}。")


def structure_coverage(protein):
    alignment = protein.get("structure_alignment") or {}
    candidate = alignment.get("candidate_coverage")
    if candidate is None:
        return "—"
    return f"{candidate:.1%}"


def comparison_reference(protein):
    if accession := (protein.get("structure_alignment") or {}).get("reference_accession"):
        return accession
    labels = {
        "reference": "与参考序列相同",
        "no_structure": "缺少坐标",
        "alignment_failed": "比对未完成",
        "not_aligned": "暂无比对",
    }
    return labels.get(protein.get("structure_status"), "暂无比对")


def raw_prediction(protein, metric, number_format):
    value = predicted_value(protein, metric)
    return format(value, number_format) if value is not None else "—"


def prediction_medians(proteins):
    medians = {}
    for metric in PREDICTION_COLUMNS:
        values = [value for protein in proteins if (value := predicted_value(protein, metric)) is not None]
        if len(values) > 1:
            medians[metric] = median(values)
    return medians


def prediction_comparisons(step, protein, medians):
    comparisons = []
    for metric, (_, number_format) in PREDICTION_COLUMNS.items():
        label = METRIC_LABELS[metric]
        value = predicted_value(protein, metric)
        if value is None:
            comparisons.append(f"{label}缺少预测值，{prediction_missing_reason(step, protein, metric)}")
            continue
        unit = PREDICTION_UNITS[metric]
        actual = f"{value:{number_format}}{unit}"
        if metric not in medians:
            comparisons.append(f"{label} {actual}，组内仅此成员有预测值")
            continue
        midpoint = medians[metric]
        baseline = f"{midpoint:{number_format}}{unit}"
        if actual == baseline:
            relation = "等于同组中位数" if value == midpoint else "接近同组中位数"
        else:
            relation = "高于同组中位数" if value > midpoint else "低于同组中位数"
        comparisons.append(f"{label} {actual}，{relation} {baseline}")
    return comparisons


def show_combination_results(result, run_number, show_details):
    ranking = result["combination_ranking"]
    groups = ranking["groups"]
    steps = {step["id"]: step for step in result["steps"]}
    group_steps = [steps[group["step"]] for group in groups]
    multiple_members = len(groups) > 1
    reason_label = "组合理由" if multiple_members else "理由"
    evidence_label = "查看组合证据" if multiple_members else "查看候选证据"
    prefix = f"combination_{run_number}"
    per_group = [
        {row["accession"]: row for row in result["candidate_pool"][group["step"]]}
        for group in groups
    ]
    baselines = [prediction_medians([rows[member["accession"]] for member in group["members"]])
                 for group, rows in zip(groups, per_group, strict=True)]
    evidence = {accession: row for rows in per_group for accession, row in rows.items()}
    st.subheader("酶组合排序" if multiple_members else "候选酶排序")
    st.caption(f"本次检索并去冗余后共 {ranking['count']:,} 项。" +
               ("组合得分用于筛选，联合表现仍待实测。" if multiple_members else "综合分用于筛选候选酶。"))
    excluded = sum(len(rows) for rows in ranking.get("excluded_by_sites", {}).values())
    if excluded:
        st.caption(f"结构复核确认 {excluded} 条候选不符合该步必需位点条件。详见「证据与日志」。")
    if multiple_members:
        st.caption("。".join(f"成员 {index} 对应 {group['label']}" for index, group in enumerate(groups, 1)) + "。")
    if ranking["same_reaction"]:
        st.caption("这是同一反应的两个参考酶组配对，适用于比较候选。")
    if links := ranking["links"]:
        st.dataframe(
            [{"上游": row["from"], "下游": row["to"], "中间体": "、".join(row["intermediates"]),
              "状态": row["status"]} for row in links], hide_index=True,
        )
    compatibility = result.get("compatibility") or {}
    if missing := compatibility.get("unavailable_reactants"):
        names = "、".join(dict.fromkeys(item["metabolite"] for item in missing))
        st.warning(f"路线还有待补的反应物来源。{names}。")
    if stage_status := compatibility.get("stage_status"):
        st.caption(f"原案例的阶段条件检查为「{stage_status}」。")
    if not ranking["count"]:
        missing = "、".join(group["label"] for group in groups if not group["members"])
        st.warning(f"暂无完整组合。缺少候选的步骤或参考组包括 {missing}。" if missing else "暂无可排序的候选。")
        return

    grade_labels = {grade: f"{grade} 级 · {label}" for grade, label in REACTION_EVIDENCE_LABELS.items()}
    st.caption(f"{reason_label}按原始预测值与同组候选的中位数比较。A、B、C 表示目标反应的证据等级。")
    if multiple_members:
        st.caption("每步显示候选酶的结构覆盖率，多个步骤用 / 分隔。")
    with st.expander("评分与证据说明", icon=":material/info:"):
        st.markdown(
            "**来源证据分**衡量现有资料对候选酶催化目标反应的支持程度。"
            "每个成员按 A=1、B=⅔、C=⅓ 计入来源证据项。\n\n"
            f"- **{grade_labels['A']}**。已有文献或数据库实验记录直接支持目标反应。\n"
            f"- **{grade_labels['B']}**。有人工审核的反应注释或相关反应实验，目标反应仍需直接核验。\n"
            f"- **{grade_labels['C']}**。有数据库记录、序列或结构比对等线索，仍需实验确认目标底物和产物。"
            "C 级候选也可能有很高的结构相似度或性能预测分。"
        )
        st.markdown(
            "**TM-score** 来自 US-align 对候选酶与本步参考酶三维主链的叠合。"
            "优先使用示例酶或已收录的文献参考酶。未指定参考时，从有直接实验依据或人工审核匹配注释的"
            "条目中选取具有可用三维坐标的参考。参考结构优先用 PDB 实验坐标，也可用预测结构。"
            "若有多个参考，优先采用满足计分条件且 TM-score 最高的比对。"
        )
        st.caption(
            "分别按参考链和候选链归一化，取两个 TM-score 中较小的值。"
            f"较小值达到 {MIN_TM_SCORE:.2f}，且双方序列的比对覆盖率均达到 {MIN_COVERAGE:.0%}，"
            "才有资格计分。共享建模模板或依赖模板重建时，实算 TM-score 供参考。"
            f"打开「{evidence_label}」可查实际使用的参考蛋白、结构编号及模型来源。"
        )
        weights = "、".join(f"{METRIC_LABELS[metric]} {ranking['weights'][metric]:.0%}" for metric in METRICS)
        st.caption(f"本次权重为 {weights}。三项性能在各组内归一化。"
                   "每个成员的计分值乘上本项权重，再对组合成员取平均。"
                   "综合分以全部成员为分母，缺项不贡献分数。评分覆盖率显示已计入的权重。")

    page_key = f"{prefix}_page"

    def reset_page():
        st.session_state[page_key] = 0

    with st.expander("筛选组合" if multiple_members else "筛选候选", icon=":material/filter_list:"):
        grades = st.multiselect("每个成员的目标反应证据等级", tuple(grade_labels), default=tuple(grade_labels),
                                format_func=grade_labels.__getitem__, key=f"{prefix}_grades", on_change=reset_page,
                                persist_state="session")
        require_structure = st.checkbox("每个成员都有通过阈值的独立结构比对", key=f"{prefix}_structure",
                                        on_change=reset_page, persist_state="session")
        specified = [
            st.multiselect(
                f"{group['label']}的候选编号", [row["accession"] for row in group["members"]],
                key=f"{prefix}_group_{index}", placeholder="不限编号", on_change=reset_page, persist_state="session",
            )
            for index, group in enumerate(groups)
        ]
    pools = []
    for group, rows, allowed in zip(groups, per_group, specified, strict=True):
        chosen = set(allowed)
        pools.append([row for row in group["members"]
                      if (not chosen or row["accession"] in chosen)
                      and rows[row["accession"]]["evidence"] in grades
                      and (not require_structure or row["scores"]["structure"] is not None)])
    state = selection_state(prefix)
    count = combination_count(pools)
    if not count:
        st.info("当前筛选条件下没有匹配结果。")
        show_design_entry(prefix, state, evidence)
        return

    page_count = (count - 1) // PAGE_SIZE + 1
    page = min(st.session_state.get(page_key, 0), page_count - 1)
    with st.container(horizontal=True, vertical_alignment="center"):
        if st.button("全选当前筛选结果", key=f"{prefix}_all"):
            state["all"] = tuple(frozenset(row["accession"] for row in pool) for pool in pools)
            state["included"].clear()
            state["excluded"].clear()
            state["revision"] += 1
        if st.button("清空勾选", key=f"{prefix}_clear"):
            state["all"] = ()
            state["included"].clear()
            state["excluded"].clear()
            state["revision"] += 1
        if st.button("上一页", disabled=page == 0, key=f"{prefix}_prev"):
            page -= 1
        if st.button("下一页", disabled=page + 1 == page_count, key=f"{prefix}_next"):
            page += 1
        st.caption(f"筛选后 {count:,} 项 · 第 {page + 1:,}/{page_count:,} 页")
    st.session_state[page_key] = page
    start = page * PAGE_SIZE
    visible = list(islice(ranked_combinations(pools), start, start + PAGE_SIZE))
    pairs = [row["accessions"] for row in visible]
    reasons = {}
    intermediates = list(dict.fromkeys(name for link in ranking["links"] for name in link["intermediates"]))
    table = []
    for index, (row, pair) in enumerate(zip(visible, pairs, strict=True), 1):
        proteins = [group[accession] for group, accession in zip(per_group, pair, strict=True)]
        comparisons = []
        for step, protein, medians, member in zip(group_steps, proteins, baselines, row["members"], strict=True):
            lines = prediction_comparisons(step, protein, medians)
            if member.get("site_adjustment"):
                for metric, direction in site_ranking_signals(protein).items():
                    label = METRIC_LABELS[metric]
                    lines.append(f"{label}关键位点的结构证据支持排序" if direction > 0
                                 else f"{label}位点命中论文已证实的不利残基，降低优先级")
            comparisons.append(lines)
        reasons[pair] = comparisons
        summary = "。".join(f"{accession} 的{'、'.join(lines)}" for accession, lines in zip(pair, comparisons, strict=True))
        if intermediates:
            summary = f"经{'、'.join(intermediates)}衔接。{summary}"
        table.append({
            CHECK: (pair in state["included"] or (in_selected_scope(state, pair) and pair not in state["excluded"])),
            "排名": start + index,
            **{f"成员 {number}": accession for number, accession in enumerate(pair, 1)},
            "综合分": round(row["score"] * 100, 3),
            "结构覆盖率": " / ".join(map(structure_coverage, proteins)),
            "实际比对参考酶": " / ".join(map(comparison_reference, proteins)),
            **{
                label: " / ".join(raw_prediction(protein, metric, number_format) for protein in proteins)
                for metric, (label, number_format) in PREDICTION_COLUMNS.items()
            },
            "目标反应证据": " / ".join(grade_labels[protein["evidence"]] for protein in proteins),
            reason_label: summary + "。",
        })
    editor_key = f"{prefix}_table_{state['revision']}"
    st.data_editor(
        table, hide_index=True, height=420,
        disabled=[column for column in table[0] if column != CHECK],
        column_config={
            CHECK: st.column_config.CheckboxColumn("勾选", default=False, pinned=True),
            "排名": st.column_config.NumberColumn(pinned=True),
            "结构覆盖率": st.column_config.TextColumn(
                help="每步用参与结构比对的候选酶残基数除以该候选酶的完整序列长度。"
                     "横杠表示当前缺少可计算覆盖率的比对。"
            ),
            "实际比对参考酶": st.column_config.TextColumn(help="按成员顺序列出实际比对的参考酶编号或当前比对状态。"),
            **{label: st.column_config.TextColumn(help="— 表示该成员缺少预测值。原因见上方「预测值缺失原因」或该成员的详情。")
               for label, _ in PREDICTION_COLUMNS.values()},
            "目标反应证据": st.column_config.TextColumn(width="large", help="按成员顺序显示实验与数据库证据。"),
            reason_label: st.column_config.TextColumn(width=570, help=f"打开「{evidence_label}」可按成员查看原始预测值的对比。"),
        },
        key=editor_key, on_change=update_selection, args=(state, pairs, editor_key),
        alt="按综合分排序并可勾选的候选酶组合" if multiple_members else "按综合分排序并可勾选的候选酶",
    )
    show_design_entry(prefix, state, evidence)
    labels = {" + ".join(pair): pair for pair in pairs}
    if detail := st.selectbox(evidence_label, tuple(labels), index=None, key=f"{prefix}_details",
                              help="选择当前页的一条结果，查看性能对比和资料来源。"):
        pair = labels[detail]
        st.markdown(f"**{reason_label}**")
        if intermediates:
            st.caption(f"组合经{'、'.join(intermediates)}衔接。")
        for accession, group, step, rows, lines in zip(pair, groups, group_steps, per_group, reasons[pair], strict=True):
            with st.container(border=True):
                show_details(group["label"], rows[accession], step)
                st.markdown("\n".join(f"- {line}。" for line in lines))
