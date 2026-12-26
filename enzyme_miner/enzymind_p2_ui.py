"""Independent workbench actions. No model or structure lookup on opening a task."""

import streamlit as st

from .enzymind_p2 import MODELS, csv_bytes, directed_input, substrate_options
from .enzymind_p2_tasks import context, directory, history, state, submit

LABELS = {
    "ok": "全长",
    "incomplete_input": "输入覆盖未通过",
    "truncated": "原版裁剪",
    "structure_missing": "缺匹配结构",
    "input_pending": "输入待确认",
    "invalid_input": "输入不合要求",
    "failed": "模型未输出",
    "unconfigured": "缺少配置",
    "invalid_output": "输出无效",
    "length_limit": "超出模型长度",
    "execution_error": "执行失败",
}
SOURCES = {
    "exact_cache": "精确复用",
    "live": "本次实推",
    "receipt": "已核验的计算记录",
    "not_submitted": "未提交",
    "interrupted": "执行中断",
}


def explanation(row):
    if row["status"] != "structure_missing":
        return row.get("reason", "")
    status = row.get("structure_status", "")
    if "unavailable" in status or "http_5" in status:
        return "结构来源暂不可用，可重试"
    if "partial_chain" in status:
        return "仅取得片段，缺完整链"
    if "sequence_mismatch" in status:
        return "结构链与候选序列不一致"
    return "未取得与候选全长一致的可用结构"


def display(folder, choices):
    records = history(folder)
    if not records:
        return
    by_ticket = {r["ticket"]: r["rows"] for r in records}
    if len(by_ticket) > 1:
        ticket = st.selectbox(
            "查看计算记录",
            list(by_ticket),
            format_func=lambda k: f"{k[:10]} · {len(by_ticket[k])} 条",
            key="p2_record_" + folder.name + "_" + records[0]["ticket"],
        )
    else:
        ticket = records[0]["ticket"]
    rows = by_ticket[ticket]
    if not all(r["sequence_id"] in choices for r in rows):
        st.warning("这份记录的候选与当前任务不一致，已暂停展示。")
        return
    st.caption(f"记录 {ticket[:10]} · {len(rows)} 条 · 原版裁剪结果单列标记，不计入全长成功数。")
    st.dataframe(
        [
            {
                "候选": r["accession"],
                "模型": r["model"],
                "kcat (s⁻¹)": r.get("kcat"),
                "状态": "实验扩展" if r.get("experimental") else LABELS.get(r["status"], r["status"]),
                "输入方法": {"whole":"整链一次推理","residue_windows":"全位置分窗融合"}.get(r.get("method"),""),
                "成功窗口": r.get("successful_windows"),
                "底物 SMILES": r.get("substrate_smiles"),
                "权重来源": r.get("weight_source"),
                "来源": SOURCES.get(r["source"], r["source"]),
                "说明": explanation(r),
                "版本": r.get("version"),
                "原始值": r.get("raw"),
                "尺度": r.get("raw_scale"),
                "全长": r.get("original_length"),
                "编码长度": r.get("encoded_length"),
                "序列 ID": r["sequence_id"],
                "计算 ID": r.get("calculation"),
            }
            for r in rows
        ],
        hide_index=True,
        width="stretch",
        column_config={"kcat (s⁻¹)": st.column_config.NumberColumn(format="%.8g")},
    )
    st.download_button(
        "下载本次 kcat 结果",
        data=csv_bytes(rows),
        file_name="p2_kcat.csv",
        mime="text/csv",
        key="p2_download_" + ticket,
    )


def show_p2(mining, username):
    owner, task_id = st.session_state.get("mining_task", (None, None))
    if not task_id or owner != username or not mining.get("union"):
        return
    ctx = context(owner, task_id)
    folder = directory(ctx, mining)
    key = folder.name
    current = state(folder)
    busy = current.get("status") in ("starting", "running")
    with st.expander("按需预测 kcat", expanded=busy):
        st.caption(
            "选择候选与模型后提交。预测只保存在当前任务的独立记录中，不改变两个榜单。DEKP 使用项目复现版。"
        )
        choices = {r["sequence_id"]: r for r in mining["union"]}
        reaction = mining["reaction"]
        options = substrate_options(reaction)
        target = directed_input(reaction)
        if target:
            st.text("目标底物 SMILES  " + target)
        elif options:
            target = st.selectbox("请确认反应物中的目标底物", options, index=None, key="p2_target_" + key)
        else:
            st.info("当前任务缺少可核对的有向反应，请先确认反应。")
        defaults = (mining.get("p0_decision_input") or {}).get("candidate_ids", ())

        def label(sid):
            row = choices[sid]
            return f"{row.get('accession') or sid[:12]} · {len(row.get('sequence') or '')} aa · {sid[:10]}"

        ids = st.multiselect(
            "待预测候选",
            list(choices),
            default=[k for k in defaults if k in choices],
            format_func=label,
            key="p2_candidates_" + key,
        )
        models = st.multiselect("动力学模型", MODELS, default=list(MODELS), key="p2_models_" + key)
        if st.button(
            "运行 kcat 预测", key="p2_submit_" + key, disabled=busy or not (ids and models and target)
        ):
            submit(mining, ctx, ids, models, target)
            current = state(folder)
            busy = True
        if busy:
            st.info(f"后台计算中 · {current.get('model', '准备输入')}。可离开页面，稍后重新打开本任务查看。")
            st.button("刷新 kcat 进度", key="p2_refresh_" + key)
        if current.get("notice"):
            st.warning(current["notice"])
        display(folder, choices)
