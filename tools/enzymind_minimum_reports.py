"""Export EnzyMind minimum-loop results from recorded evaluations."""

import csv
from collections import Counter, defaultdict
from math import isfinite
from pathlib import Path
from statistics import mean


MODELS = ("EzHit", "EnzymeCAGE", "EZSpecificity", "DLKcat", "UniKP", "DEKP",
          "CatPred", "TmProt", "NetSolP")
METHODS = {
    "V0": "R7 Adaptive",
    "V1": "Current Agent",
    "V3": "Fixed Fusion",
    "V4": "Adaptive Model Selection",
    "V5": "Adaptive Ranking",
    "V6": "Full Agent",
}
CORE = ("V3", "V4", "V5", "V6")
TABLE_3A = ("V0", "V1", *MODELS, *CORE)
TABLE_3B = ("V0", "V1", "EzHit", "EnzymeCAGE", "EZSpecificity", "CatPred", *CORE)
TABLE_4 = ("V0", "V1", "EzHit", "EnzymeCAGE", *CORE)
TABLE_5 = ("V0", "V1", "V3", "All Models", "V4", "V5", "V6")
DATASETS = ("A00", "A01", "A02", "A03")
SPLITS = {"development": "开发", "diagnostic": "诊断", "independent": "独立"}
PARADIGMS = {"cache_replay": "缓存回放", "actual_inference": "实际推理"}
ABLATIONS = (
    ("Full Agent", "V6", "四列预算完整方法"),
    ("w/o Adaptive Model Selection", "V5", "策略消融，对照 V6"),
    ("w/o Adaptive Ranking", "V4", "策略消融，对照 V6"),
    ("w/o Reaction Specificity", "w/o Reaction Specificity", "全取分后移除 E+C，对照 V5"),
    ("w/o Substrate Specificity", "w/o Substrate Specificity", "全取分后移除 S，对照 V5"),
    ("w/o Kinetics", "w/o Kinetics", "全取分后移除 T，对照 V5"),
    ("w/o Stability", "w/o Stability", "首版未用该信号"),
    ("w/o Solubility", "w/o Solubility", "首版未用该信号"),
)
METHOD_IDS = {name: key for key, name in METHODS.items()}


def measured(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and isfinite(value)


def average_values(values):
    known = [value for value in values if measured(value)]
    return mean(known) if known else None


def average(records, field):
    return average_values(row.get(field) for row in records)


def select(records, **conditions):
    return [row for row in records if all(row.get(key) == value for key, value in conditions.items())]


def common_query_ids(records):
    """Use the shared precision-evaluable set for the four decision methods."""
    valid = defaultdict(set)
    for row in records:
        if row["method"] in CORE and measured(row.get("p_at_k")):
            valid[row["method"]].add(row["query_id"])
    if all(method in valid for method in CORE):
        return set.intersection(*(valid[method] for method in CORE))
    if all(any(row["method"] == method for row in records) for method in CORE):
        return set()
    # Scopes with isolated methods, such as validation-only runs, stand alone.
    return {row["query_id"] for row in records if measured(row.get("p_at_k"))}


def comparable(records, common):
    return [row for row in records if row["query_id"] in common and measured(row.get("p_at_k"))]


def count_if_run(records, count):
    return count if records else None


def table(title, columns, rows, note, sheet):
    return {"title": title, "columns": columns, "rows": rows, "note": note, "sheet": sheet}


def final_results(records, split):
    relevant = ("A01", "A02", "A03") if split == "development" else ("A01", "A02")
    panels = {
        dataset: select(records, dataset=dataset, split=split, k=5, rounds=4, paradigm="cache_replay")
        for dataset in relevant
    }
    common = {dataset: common_query_ids(rows) for dataset, rows in panels.items()}
    rows = []
    for method in TABLE_3A:
        all_rows = []
        summaries = defaultdict(list)
        counts = []
        for dataset in ("A01", "A02", "A03"):
            method_rows = select(panels.get(dataset, ()), method=method)
            picked = comparable(method_rows, common.get(dataset, ()))
            all_rows.extend(method_rows)
            counts.append(count_if_run(method_rows, len(picked)))
            for metric in ("p_at_k", "mrr", "recall_at_k"):
                summaries[metric].append(average(picked, metric))
        dataset_precision = summaries["p_at_k"]
        macro = [average_values(summaries[field]) for field in ("p_at_k", "mrr", "recall_at_k")]
        rows.append([METHODS.get(method, method), *dataset_precision, *macro,
                     *counts, count_if_run(all_rows, sum(count or 0 for count in counts))])
    name = SPLITS[split]
    return table(
        f"表 3A　智能体最终推荐效果（{name}）",
        ["方法", "A01 P@5", "A02 P@5", "A03 P@5", "Macro P@5", "MRR", "Recall@5",
         "A01 有效查询数", "A02 有效查询数", "A03 有效查询数", "有效查询数"],
        rows, "四轮预算。先对查询等权，再对可用数据集等权。按 V3–V6 的共同可评查询汇总。诊断回放不计入本表。",
        f"表3A {name}",
    )


def small_panel(records):
    panels = {k: select(records, dataset="A00", split="development", k=k, rounds=4,
                        paradigm="cache_replay") for k in (1, 2)}
    common = {k: common_query_ids(rows) for k, rows in panels.items()}
    rows = []
    for method in TABLE_3B:
        scopes = [select(panels[k], method=method) for k in (1, 2)]
        k1 = comparable(scopes[0], common[1])
        k2 = comparable(scopes[1], common[2])
        rows.append([METHODS.get(method, method), average(k1, "p_at_k"), average(k2, "p_at_k"),
                     average(k2, "mrr"), count_if_run(scopes[0], len(k1)), count_if_run(scopes[1], len(k2))])
    return table("表 3B　小规模历史实验面板",
                 ["方法", "A00 P@1", "A00 P@2", "A00 MRR", "Top1 有效查询数", "Top2 有效查询数"],
                 rows, "开发回放，四轮预算。Top1 和 Top2 分开运行。MRR 使用 Top2 对应的完整可评分排名。",
                 "表3B A00")


def holdout_results(records):
    rows = []
    scopes = {kind: select(records, split="independent", holdout=kind, k=5, rounds=4,
                           paradigm="cache_replay") for kind in ("study", "family")}
    for method in TABLE_4:
        eligible = [[] for _ in scopes]
        counts = []
        for index, records_in_scope in enumerate(scopes.values()):
            attempts = select(records_in_scope, method=method)
            picked = [row for row in attempts if measured(row.get("p_at_k"))]
            eligible[index].extend(picked)
            counts.append(count_if_run(attempts, len(picked)))
        unique = {(row["dataset"], row["query_id"]) for group in eligible for row in group}
        rows.append([METHODS.get(method, method), *(average(group, metric)
                     for group in eligible for metric in ("p_at_k", "mrr")),
                     len(unique) if any(count is not None for count in counts) else None, *counts])
    return table("表 4　跨研究与跨家族泛化",
                 ["方法", "跨研究 P@5", "跨研究 MRR", "跨家族 P@5", "跨家族 MRR", "有效查询数",
                  "跨研究有效查询数", "跨家族有效查询数"], rows,
                 "只收录明确认定为独立且具备相应留出依据的查询。整组留空表示独立留出条件尚未验收。",
                 "表4 泛化")


def grouped(records, *fields):
    groups = defaultdict(list)
    for row in records:
        groups[tuple(row[field] for field in fields)].append(row)
    return groups


def cost_results(records):
    rows = []
    groups = grouped(records, "dataset", "split", "k", "rounds", "paradigm")
    # Preserve the expected strata when independent evaluation is unavailable.
    for dataset in DATASETS:
        split = "development" if dataset in {"A00", "A03"} else "independent"
        for k in ((1, 2) if dataset == "A00" else (5, 10)):
            for rounds in (2, 3, 4):
                groups.setdefault((dataset, split, k, rounds, "cache_replay"), [])
    for (dataset, split, k, rounds, paradigm), group in sorted(groups.items()):
        common = common_query_ids(group)
        for method in TABLE_5:
            attempts = select(group, method=method)
            costs = [row for row in attempts if row["query_id"] in common]
            picked = comparable(attempts, common)
            cost_cohort = costs if len(costs) == len(common) else []
            effect_cohort = picked if len(picked) == len(common) else []
            known = count_if_run(attempts, len(picked))
            rows.append([
                dataset, SPLITS.get(split, split), k, rounds, PARADIGMS.get(paradigm, paradigm),
                METHODS.get(method, method),
                average(cost_cohort, "logical_calls"), average(cost_cohort, "logical_requests"),
                average(cost_cohort, "actual_predictions"),
                average(cost_cohort, "successful_predictions"), average(cost_cohort, "cache_hits"),
                average(cost_cohort, "replay_seconds") if paradigm == "cache_replay" else None,
                average(cost_cohort, "actual_seconds") if paradigm == "actual_inference" else None,
                average(effect_cohort, "hits"), average(effect_cohort, "p_at_k"), average(effect_cohort, "mrr"),
                known, len(common) if group else None,
            ])
    return table("表 5　计算成本与决策收益",
                 ["数据集", "划分", "K", "轮数上限", "运行方式", "方法", "平均模型调用量", "平均候选级逻辑请求量",
                  "平均实际预测量", "平均成功预测量", "平均缓存命中量", "平均回放耗时（秒）", "平均实推耗时（秒）",
                  "Top-K 平均阳性数", "P@K", "MRR", "有效查询数", "共同查询数"], rows,
                 "按同一数据集、划分、K、预算和运行方式分组。方法覆盖整个共同查询集合时才计算对应均值。"
                 "缓存回放与实际推理分别计时。九模型全调用单独提供成本参照。", "表5 成本")


def ablation_results(records):
    rows = []
    appropriate = [row for row in records if row["k"] in (5, 10) and row["rounds"] == 4]
    groups = grouped(appropriate, "dataset", "split", "paradigm")
    for dataset, split, paradigm in (("A01", "independent", "cache_replay"),
                                     ("A02", "independent", "cache_replay"),
                                     ("A03", "development", "cache_replay")):
        groups.setdefault((dataset, split, paradigm), [])
    for (dataset, split, paradigm), group in sorted(groups.items()):
        common_p5 = common_query_ids(select(group, k=5))
        common_p10 = common_query_ids(select(group, k=10))
        for label, method, evidence in ABLATIONS:
            attempts5 = select(group, method=method, k=5)
            attempts10 = select(group, method=method, k=10)
            p5 = comparable(attempts5, common_p5)
            p10 = comparable(attempts10, common_p10)
            rows.append([
                dataset, SPLITS.get(split, split), PARADIGMS.get(paradigm, paradigm), label, evidence,
                average(p5, "p_at_k"), average(p10, "p_at_k"), average(p5, "mrr"),
                average(p5, "logical_calls"),
                average(p5, "replay_seconds") if paradigm == "cache_replay" else None,
                average(p5, "actual_seconds") if paradigm == "actual_inference" else None,
                count_if_run(attempts5, len(p5)), count_if_run(attempts10, len(p10)),
            ])
    return table("表 6　方法消融实验",
                 ["数据集", "划分", "运行方式", "方法", "对照口径", "P@5", "P@10", "MRR", "平均调用量",
                  "平均回放耗时（秒）", "平均实推耗时（秒）", "Top5 有效查询数", "Top10 有效查询数"],
                 rows, "四轮预算。MRR 和成本用 Top5 轨迹。固定证据消融与策略消融各自标明参照方法。",
                 "表6 消融")


def web_results(evidence):
    columns = ["测试案例", "反应识别", "候选读取", "专业模型调用", "最终排名", "历史结果验证",
               "总耗时（秒）", "运行方式", "原因"]
    fields = ("reaction_identification", "candidate_reading", "model_call", "final_ranking",
              "historical_validation", "total_seconds", "paradigm", "reason")
    cases = evidence.get("web_validation", {})
    rows = [[dataset, *(cases.get(dataset, {}).get(field) for field in fields)] for dataset in DATASETS]
    return table("表 7　智能体工程验证", columns, rows,
                 "网页操作的实测记录。未执行的步骤留空；缓存回放和实际推理按运行方式标出。",
                 "表7 工程")


def coverage_results(records):
    rows = []
    groups = grouped(records, "dataset", "split", "k", "rounds", "paradigm", "method")
    for (dataset, split, k, rounds, paradigm, method), group in sorted(groups.items()):
        failures = Counter(str(row.get("reason") or row.get("status") or "指标缺失")
                           for row in group if not measured(row.get("p_at_k")))
        valid = sum(measured(row.get("p_at_k")) for row in group)
        rows.append([dataset, SPLITS.get(split, split), k, rounds, PARADIGMS.get(paradigm, paradigm),
                     METHODS.get(method, method), len(group), valid, len(group) - valid,
                     average(group, "scored"), average(group, "candidate_count"),
                     "，".join(f"{reason} ×{count}" for reason, count in sorted(failures.items()))])
    return table("各方法的查询覆盖与缺项",
                 ["数据集", "划分", "K", "轮数上限", "运行方式", "方法", "查询数", "有效查询数",
                  "无 P@K 查询数", "平均可评分候选数", "平均候选数", "无 P@K 原因"], rows,
                 "统计实际送入评价器的查询。数据划分和未送入的查询以配置及运行日志为准。",
                 "查询覆盖")


def markdown_cell(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.8g}"
    return str(value).replace("|", "\\|").replace("\n", " ")


def write_text_tables(folder, tables):
    for slug, spec in tables.items():
        with (folder / f"{slug}.csv").open("w", encoding="utf-8-sig", newline="") as file:
            writer = csv.writer(file)
            writer.writerow(spec["columns"])
            writer.writerows(spec["rows"])
        lines = [f"# {spec['title']}", "", spec["note"], "",
                 "| " + " | ".join(spec["columns"]) + " |",
                 "| " + " | ".join("---" for _ in spec["columns"]) + " |"]
        lines.extend("| " + " | ".join(map(markdown_cell, row)) + " |" for row in spec["rows"])
        (folder / f"{slug}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_excel(folder, tables):
    from openpyxl import Workbook, load_workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    workbook = Workbook()
    workbook.remove(workbook.active)
    for spec in tables.values():
        worksheet = workbook.create_sheet(spec["sheet"])
        worksheet.append([spec["title"]])
        worksheet["A1"].font = Font(name="Microsoft YaHei", size=14, bold=True, color="18334C")
        worksheet.append([spec["note"]])
        worksheet.merge_cells(start_row=2, start_column=1, end_row=2, end_column=len(spec["columns"]))
        worksheet["A2"].alignment = Alignment(wrap_text=True, vertical="center")
        worksheet.row_dimensions[2].height = 29
        worksheet.append(spec["columns"])
        for row in spec["rows"]:
            worksheet.append(row)
        worksheet.freeze_panes = "B4"
        worksheet.auto_filter.ref = f"A3:{get_column_letter(len(spec['columns']))}{worksheet.max_row}"
        worksheet.sheet_view.showGridLines = False
        for index, name in enumerate(spec["columns"], 1):
            letter = get_column_letter(index)
            cell = worksheet.cell(3, index)
            cell.fill = PatternFill("solid", fgColor="17334D")
            cell.font = Font(name="Microsoft YaHei", size=10, bold=True, color="FFFFFF")
            cell.alignment = Alignment(horizontal="center", vertical="center")
            texts = [str(row[index - 1]) for row in spec["rows"] if isinstance(row[index - 1], str)]
            width = max([len(name) * 1.6 + 4, 13, *(len(value) + 3 for value in texts)])
            worksheet.column_dimensions[letter].width = min(58, width)
            for row_index in range(4, worksheet.max_row + 1):
                entry = worksheet.cell(row_index, index)
                if isinstance(entry.value, float):
                    entry.number_format = "0.0000" if "回放耗时" not in name else "0.000000"
                entry.alignment = Alignment(vertical="center", wrap_text=isinstance(entry.value, str))
                if row_index % 2 == 1:
                    entry.fill = PatternFill("solid", fgColor="F3F7FA")
    path = folder / "EnzyMind_minimum_loop.xlsx"
    workbook.save(path)
    verified = load_workbook(path, read_only=False, data_only=True)
    try:
        if verified.sheetnames != [spec["sheet"] for spec in tables.values()]:
            raise ValueError("Excel sheet names differ from the exported tables")
        for spec in tables.values():
            sheet = verified[spec["sheet"]]
            if [cell.value for cell in sheet[3]] != spec["columns"] or sheet.max_row != 3 + len(spec["rows"]):
                raise ValueError(f"Excel table verification failed: {spec['sheet']}")
    finally:
        verified.close()


def write_tables(out: Path, records: list[dict], evidence: dict | None = None) -> dict:
    """Write the tables under the requested result root and return their values."""
    standard = [{
        **row,
        "method": METHOD_IDS.get(row["method"], row["method"]),
        "paradigm": row.get("paradigm") or "cache_replay",
    } for row in records]
    tables = {
        "table3a_development": final_results(standard, "development"),
        "table3a_independent": final_results(standard, "independent"),
        "table3b": small_panel(standard),
        "table4": holdout_results(standard),
        "table5": cost_results(standard),
        "table6": ablation_results(standard),
        "table7": web_results(evidence or {}),
        "query_coverage": coverage_results(standard),
    }
    folder = Path(out) / "tables"
    folder.mkdir(parents=True, exist_ok=True)
    write_text_tables(folder, tables)
    write_excel(folder, tables)
    return tables
