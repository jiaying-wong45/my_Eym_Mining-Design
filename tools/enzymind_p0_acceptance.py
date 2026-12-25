"""Run the live P0 acceptance and write its two result files."""

import json
import os
from statistics import mean
from unittest.mock import patch

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.enzymind_experts import workbench_decision
from enzyme_miner.enzymind_p0 import (build_p0_providers, ezhit_fusion, ezspecificity_inputs, launch_job, native_profile,
                                     read_config, with_substrate)
from enzyme_miner.enzymind_p0_panels import a03_ezspec_panel, fixed_panels
from enzyme_miner.enzymind_p0_report import (METHODS, MODELS, TRACK, candidate_family, decision_rows,
                                             decision_sets, display_values, family_counts, rows_csv)
from enzyme_miner.enzymind_runtime import ExactScoreCache, RuntimeExperts
from enzyme_miner.mining_ezhit_cache import reuse_full_scores
from enzyme_miner.mining_ranking import load_ezhit_scores
from enzyme_miner.sources import ROOT, write_json
from tools.enzymind_p0_workbench import button, configure, refresh, run_workbench, xylobiose_supplement
from tools.run_enzymind_p0 import prepare_panel_ezhit


PANELS = {"A · 纤维二糖": "cellobiose_hydrolysis", "A · 木二糖": "xylobiose_hydrolysis",
          "B · A03 丙氨酸": "l_alanine_transamination"}


def run_fixed(output, panels):
    manifests = prepare_panel_ezhit(output)
    bundles = [path.parent / "cci_result" for path in manifests]
    for manifest, bundle in zip(manifests, bundles, strict=True):
        if not (bundle / "status.json").is_file():
            print(f"Monitoring: {manifest.parent / 'monitor.html'}", flush=True)
            launch_job(manifest)
    config = read_config()
    suffix = "_with_ezspec" if native_profile(config, "EZSpecificity") else ""
    cache = ExactScoreCache(output / f"fixed_scores{suffix}.sqlite3")
    fixed_path = output / f"fixed_decisions{suffix}.json"
    results = read_json(fixed_path) if fixed_path.is_file() else {}
    for scenario, name in (*PANELS.items(), ("A · 木二糖重复", "xylobiose_hydrolysis")):
        if scenario in results:
            continue
        panel = panels[name]
        mining = {"reaction": panel["reaction"], "union": panel["candidates"], "channels": {}, "structure_review": {}}
        score_file = output / "fixed" / name / "scores.json"
        providers = build_p0_providers(mining, score_file, output / "native", config=config, prepared_ezhit=bundles, allow_archive=False)
        decision = workbench_decision(mining, score_file, k=panel["k"], rounds=4, score_cache=cache, model_providers=providers)
        results[scenario] = {"task_id": name + ("_repeat" if scenario.endswith("重复") else ""), "decision": decision}
        write_json(fixed_path, results)
        print(scenario, len(panel["candidates"]), decision.get("participating_models", {}), flush=True)
    original, repeat = (results[name]["decision"] for name in ("A · 木二糖", "A · 木二糖重复"))
    if original["rankings"] != repeat["rankings"]:
        raise ValueError("The identical run changed ranks after exact cache reuse")
    for row in repeat["model_requests"]["fixed"]:
        if row["successful_predictions"] != row.get("persistent_cache_hits", 0) or row.get("actual_predictions", 0):
            raise ValueError("The repeated panel did not reuse its successful predictions")
    return results, bundles


def compare_ezhit(output, bundle, panels):
    status = read_json(bundle / "status.json")
    query_rows = {row["id"]: row for row in status["queries"]}
    retrieval_cache = {}
    comparisons = {}
    for name, panel in panels.items():
        if panel["dataset"] != "A03":
            continue
        variants = {}
        candidates = {row["sequence_id"]: {**row, "length": len(row["sequence"])} for row in panel["candidates"]}
        for label, query in (("ionic", query_rows[name]), ("neutral", query_rows[name + "_historical_neutral"])):
            folder = output / "ezhit_a03" / "retrieval_path" / query["id"]
            receipt = reuse_full_scores({"proteins": candidates, "complete": True}, query, folder, bundle,
                                        retrieval_cache, 0, require_feature_versions=True)
            retrieved, source = load_ezhit_scores(folder / "scores.json", receipt)
            if source != "verified_score_artifact":
                raise ValueError("The workbench could not verify the A03 score artifact")
            standalone = ezhit_fusion(bundle, query["reaction_smiles"])
            if standalone != {key: row["probability"] for key, row in retrieved.items()} or set(standalone) != set(candidates):
                raise ValueError("The EzHit standalone and workbench entries differ")
            variants[label] = standalone
        ionic, neutral = variants["ionic"], variants["neutral"]
        delta = [abs(ionic[key] - neutral[key]) for key in ionic]
        top = [set(sorted(values, key=lambda key: (-values[key], key))[:5]) for values in variants.values()]
        comparisons[name] = {"size": len(delta), "mae": mean(delta), "maximum": max(delta), "top5_overlap": len(top[0] & top[1]),
                             "entry_maximum_delta": 0}
    return comparisons


def verify_ezspec_swap(output, panel):
    config = read_config()
    if not native_profile(config, "EZSpecificity"):
        return None
    panel = a03_ezspec_panel(panel)
    candidates = {row["sequence_id"]: row for row in panel["candidates"]}
    providers = build_p0_providers({"reaction": panel["reaction"], "union": panel["candidates"]}, output / "scores.json",
                                   output / "native", config=config, allow_archive=False)
    experts = RuntimeExperts(panel["reaction"], panel["candidates"], providers)
    experts.fetch("EZSpecificity", candidates)
    trace, = experts.trace
    return {"trace": trace, "candidates": candidates, "predictions": experts.outcomes["EZSpecificity"]}


def same_directed_assay(current, historical):
    """Allow an explicit anomer only where the historical full molecule leaves it undefined."""
    from itertools import permutations
    from rdkit import Chem

    if not current or not historical:
        return False
    if current == historical:
        return True
    left, right = (tuple(tuple(Chem.MolFromSmiles(part) for part in side.split(".")) for side in smiles.split(">>"))
                   for smiles in (current, historical))
    if len(left) != 2 or len(right) != 2:
        return False

    def matches(molecule, assay):
        return (molecule is not None and assay is not None and molecule.GetNumAtoms() == assay.GetNumAtoms()
                and molecule.GetNumBonds() == assay.GetNumBonds()
                and molecule.HasSubstructMatch(assay, useChirality=True))

    return all(len(a) == len(b) and any(all(matches(x, y) for x, y in zip(order, b, strict=True))
               for order in permutations(a)) for a, b in zip(left, right, strict=True))


def history_labels(panel):
    return {row["sequence_id"]: {"historic_family": row.get("family", ""),
                                 "historic_status": panel["labels"].get(row["accession"], "")}
            for row in panel["candidates"]}


def historical_check(labels, sets, ranking):
    measured = {key for key, row in labels.items() if row["historic_status"] in {"detected", "not_detected"}}
    positives = {key: row["historic_family"] for key, row in labels.items() if row["historic_status"] == "detected"}
    counts = {name: {"measured": len(set(ids) & measured), "detected": len(set(ids) & positives.keys()),
                     "families": sorted({positives[key] for key in set(ids) & positives.keys() if positives[key]})} for name, ids in sets.items()}
    paths = {key: {"family": family, "outcome": "未检索到" if key not in sets["U"] else
                   "筛选后未进入决策池" if key not in sets["D"] else "分数不足未排名" if key not in ranking else
                   "已排名但未进入 Top-K" if key not in sets["T"] else "进入 Top-K"} for key, family in positives.items()}
    return counts, paths


def verify_ui(at, mining, method, *, exports=None, refill_missing=True, check_default=False):
    import pandas as pd
    import streamlit as st
    from enzyme_miner.enzymind_p0_report import reference_family_groups

    key = next((item.key for item in at.selectbox if (item.key or "").endswith("_decision_method")), None)
    if not key:
        at.session_state["workbench_next_view"] = "results"
        refresh(at)
        key = next((item.key for item in at.selectbox if (item.key or "").endswith("_decision_method")), None)
    artifact = ROOT / mining["artifact_directory"] / "decision_ranking.json"
    if not key:
        return {"download": False, "reason": "页面未显示联合决策方法"}, read_json(artifact)
    if check_default:
        if at.selectbox(key=key).value != method:
            raise ValueError("Unexpected initial method")
    else:
        at.selectbox(key=key).select(method)
        refresh(at)
    previous = read_json(artifact)
    if not check_default and (calculate := button(at, "计算当前方法")):
        calculate.click()
    elif refill_missing and method == "V3" and (refill := button(at, "补算当前方法缺项")):
        config = read_config()
        profile = native_profile(config, "EZSpecificity")
        old = next((row for row in previous["model_requests"]["fixed"] if row["model"] == "EZSpecificity"), {})
        candidate_ids = set(mining["p0_decision_input"]["candidate_ids"])
        candidates = [row for row in mining["union"] if row["sequence_id"] in candidate_ids]
        reaction = with_substrate(mining["reaction"])
        providers = build_p0_providers(mining, artifact, artifact.parent, config=config, allow_archive=False)
        if (profile and old.get("revision") != providers["EZSpecificity"].identity.revision
                and tuple(ezspecificity_inputs({"reaction": reaction, "candidates": candidates}, profile))):
            refill.click()
    downloads = {}
    original = st.download_button

    def capture(label, data, **options):
        if name := options.get("file_name"):
            downloads[name] = data
        return original(label, data, **options)

    with patch.object(st, "download_button", side_effect=capture):
        refresh(at)
    decision = read_json(artifact)
    if method == "V3" and previous["rankings"].get("V6") != decision["rankings"].get("V6"):
        raise ValueError("Switching to V3 changed the saved V6 trajectory")
    if method == "V3" and not refill_missing:
        if any(previous[field] != decision[field] for field in ("candidate_ids", "k")):
            raise ValueError("Switching to V3 changed the decision pool or Top-K")
        adaptive = decision.get("trajectory_predictions", {}).get("adaptive", {})
        fixed = decision.get("trajectory_predictions", {}).get("fixed", {})
        for model in adaptive.keys() & fixed.keys():
            for sequence_id in adaptive[model].keys() & fixed[model].keys():
                first, second = adaptive[model][sequence_id], fixed[model][sequence_id]
                if first.get("status") == second.get("status") == "ok" and first["score"] != second["score"]:
                    raise ValueError(f"V6 and V3 received different native {model} scores for the same candidate")
    candidates = {row["sequence_id"]: row for row in mining["union"]}
    references = reference_family_groups(candidates, mining.get("reference_selection", {}))
    overall = [item["sequence_id"] for item in (mining.get("overall_ranking") or {}).get("ranking", ())]
    expected = decision_rows(candidates, decision, method, reference_groups=references, overall=overall)
    if [row["sequence_id"] for row in expected] != decision["rankings"].get(method, [])[:decision["k"]]:
        raise ValueError("Decision presentation differs from saved ranking")
    tables = [frame.value for frame in at.dataframe if {"rank", "sequence_id", "rank_score"} <= set(frame.value.columns)]
    fname = f"decision_ranking_{method}.csv"
    data = downloads.get("candidate_overall_ranking.json")
    original_order = [item["sequence_id"] for item in json.loads(data)["ranking"]] if data else []
    old_download = bool(data and len(set(original_order)) == len(original_order) and original_order == overall)
    if not expected:
        return {"download": False, "reason": "当前方法无联合排名可供下载", "original_download": old_download}, decision
    checks = len(tables) == 1 and downloads.get(fname) == rows_csv(expected) and old_download
    if checks:
        checks = bool(pd.DataFrame(expected).equals(tables[0]))
        from enzyme_miner.enzymind_decision import AUX_POLICY
        from enzyme_miner.enzymind_p0_report import auxiliary_scores
        if decision.get("policy") == AUX_POLICY:
            aux = auxiliary_scores(decision)
            visible = "\n".join(str(item.value) for group in (at.text, at.caption, at.info, at.warning) for item in group)
            checks &= all(f"{candidates[sid].get('accession') or sid} · 底物特异性参考 · EZSpecificity · {v} logit"
                          in visible for sid, v in aux.items())
            if not aux:
                checks &= "EZSpecificity" not in visible
            checks &= all("EZSpecificity" not in str(frame.value["模型"].tolist()) for frame in at.dataframe
                          if "模型" in frame.value.columns and "参与排序" in frame.value.columns)
            checks &= all("EZSpecificity_reason" not in text and "EZSpecificity_status_label" not in text
                          for text in (downloads[fname], data))
            checks &= ("EZSpecificity_aux_logit" in downloads[fname]) == any(row["sequence_id"] in aux for row in expected)
        if not refill_missing:
            checks &= any(f"联合决策 {method}" in item.value for item in at.subheader)
            checks &= at.selectbox(key=key).value == method
    if exports and fname in downloads:
        exports.mkdir(parents=True, exist_ok=True)
        (exports / fname).write_text(downloads[fname], encoding="utf-8", newline="")
        if old_download:
            (exports / "candidate_overall_ranking.json").write_text(downloads["candidate_overall_ranking.json"], encoding="utf-8")
    return {"download": bool(checks), "original_download": old_download, "rows": len(expected),
            "reason": None if checks else "页面表格、候选名次或 CSV 与保存的排名不一致"}, decision


def open_cases(output):
    configure(output)
    cases = {}
    for scenario in ("C1", "C2"):
        try:
            at, record, result = run_workbench(output, scenario, supplement=xylobiose_supplement() if scenario == "C2" else None)
        except (OSError, RuntimeError, ValueError) as error:
            cases[scenario] = {"record": {"state": "failed", "issue": str(error)}, "methods": {}}
            continue
        case = cases[scenario] = {"record": record, "result": result, "methods": {}}
        if not result or result.get("workflow") != "multichannel":
            continue
        mining = result["multichannel"]
        for method in (("V6", "V3") if scenario == "C1" or not cases["C1"]["methods"] else ("V6",)):
            try:
                check, decision = verify_ui(at, mining, method)
            except (ValueError, OSError, RuntimeError) as error:
                check, decision = {"download": False, "reason": str(error)}, mining["decision_ranking"]
            case["methods"][method] = {"check": check, "decision": decision}
        candidates = {row["sequence_id"]: row for row in mining["union"]}
        write_json(output / scenario / "verified_rankings.json",
                   {method: {"sets": decision_sets(candidates, run["decision"], method), "check": run["check"]}
                    for method, run in case["methods"].items()})
        del at
    return cases


def report_candidates(scenario, task, candidates, decision, labels, excluded=None, *, reference_groups=None):
    from enzyme_miner.enzymind_p0_report import model_details, reference_family_relation

    selected = set(decision.get("candidate_ids", ()))
    ranks = {method: {key: rank for rank, key in enumerate(order, 1)} for method, order in decision.get("rankings", {}).items()}
    for key, candidate in candidates.items():
        family = candidate_family(candidate)
        row = {"scenario": scenario, "task_id": task, "sequence_id": key, **display_values(candidate),
               **family, "reference_family_relation": reference_family_relation(family, reference_groups),
               "decision_pool": key in selected, "exclusion": (excluded or {}).get(key, ""),
               **{f"{method}_rank": ranks.get(method, {}).get(key) for method in METHODS},
               **labels.get(key, {"historic_family": "", "historic_status": ""})}
        for track, method in (("fixed", "V3"), ("adaptive", "V6")):
            for name, data in model_details(decision, method, key, eligible=key in selected):
                for field in ("score", "unit", "source", "reason"):
                    row[f"{track}_{name}_{field}"] = data.get(field)
        yield row


def panel_summary(decision):
    fixed = {row["model"]: row for row in decision["model_requests"]["fixed"]}
    participating = decision["participating_models"]["V3"]
    model_rows = []
    for name in MODELS:
        row = fixed[name]
        missing = failure_summary(row)
        if row["successful_predictions"] and name not in participating:
            missing = (missing + "；" if missing else "") + "有效值不足两种"
        model_rows.append(f"| {name} | {row['actual_predictions']}/{row['logical_requests']} | {row['cache_hits']} | "
                          f"{row['successful_predictions']} | {'是' if name in participating else '否'} | {missing or '—'} |")
    predictions = decision["trajectory_predictions"]["fixed"]
    common = set.intersection(*({key for key, row in predictions.get(name, {}).items() if row["status"] == "ok"} for name in MODELS))
    live_values = {name: {row["score"] for row in predictions.get(name, {}).values()
                         if row["status"] == "ok" and row["source"] == "live"} for name in MODELS}
    return model_rows, len(common), all(name in participating and len(live_values[name]) >= 2 for name in MODELS)


def failure_summary(row):
    from enzyme_miner.enzymind_p0_report import reason_label

    return "、".join(f"{reason_label(reason)} {number} 条" for reason, number in row.get("failure_reasons", {}).items())


def format_family(summary):
    return "、".join([*(f"{name} {number}" for name, number in summary["families"].items()),
                     f"未知 {summary['unknown']}", f"待确定 {summary['ambiguous']}"])


def make_report(output, panels, fixed, checks, cases, swap=None):
    rows = []
    summaries = {name: panel_summary(fixed[name]["decision"]) for name in PANELS}
    first = next((name for name, summary in summaries.items() if summary[2]), next(iter(summaries)))
    initial, common, pass_all = summaries[first]
    first_panel = panels[PANELS[first]]
    stage1 = ["## 第一阶段结果", "", f"任务 `{PANELS[first]}`，{len(first_panel['candidates'])} 条，K={first_panel['k']}，四模型共同覆盖 {common} 条。"
              f"四模型同池验收{'通过' if pass_all else '部分完成'}。", "",
              "| 模型 | 本次原版实推数/请求数 | 复用数 | 有效评分条数 | 是否参与 V3 | 缺项或原因 |",
              "|---|---:|---:|---:|---|---|", *initial, ""]
    for scenario, item in fixed.items():
        name = PANELS.get(scenario, PANELS["A · 木二糖"])
        panel, decision = panels[name], item["decision"]
        candidates = {row["sequence_id"]: row for row in panel["candidates"]}
        labels = history_labels(panel)
        rows.extend(report_candidates(scenario, item["task_id"], candidates, decision, labels))
        rank = decision["rankings"]
        ez = decision["trajectory_predictions"]["fixed"].get("EzHit", {})
        ez_order = sorted((key for key, score in ez.items() if score["status"] == "ok"), key=lambda key: (-ez[key]["score"], key))
        positive = {key for key, row in labels.items() if row["historic_status"] == "detected"}
        matches = [len(set(order[:panel["k"]]) & positive) for order in (ez_order, rank["V3"], rank["V6"])]
        detail = "，".join(f"{row['model']} {row['actual_predictions']} 实推/{row['cache_hits']} 复用"
                           for row in decision["model_requests"]["fixed"])
        stage1.append(f"- {scenario}（{len(candidates)} 条，K={panel['k']}）{detail}。历史阳性命中 EzHit/V3/V6 为 {'/'.join(map(str, matches))}。")
        if scenario.startswith("B"):
            missing = "；".join(f"{row['model']} {failure_summary(row)}" for row in decision["model_requests"]["fixed"] if row["failed_candidates"])
            if missing:
                stage1.append(f"  A03 缺项为 {missing}。")
    stage1.extend(["", "A03 受控比较固定了权重、序列和 FP32 环境，切换历史中性与当前离子表示。", ""])
    for name, row in checks.items():
        stage1.append(f"- `{name}` 的 {row['size']} 条预测平均绝对差 {row['mae']:.6g}，最大差 {row['maximum']:.6g}，"
                      f"Top-5 重合 {row['top5_overlap']}/5。两入口回读同一制品的最大差 {row['entry_maximum_delta']}。")
    stage1.append("当前离子形式沿用主工程的有向反应输入。受控结果确认输入表示会改变分数与排名，旧运行的其余历史差异尚无完整对照。")
    if swap:
        trace = swap["trace"]
        stage1.extend(["", f"EZSpecificity 换序列核查使用 A03 的中性丙氨酸输入，原版实推 {trace['actual_predictions']}/{trace['logical_requests']} 条。"
                       f"{failure_summary(trace) or '匹配输入均已评分'}。该批次单列，未参与离子形式的 B 排名。"])
        observations = {"trajectory_predictions": {"fixed": {"EZSpecificity": swap["predictions"]}}}
        rows.extend(report_candidates("B · EZSpecificity 中性丙氨酸", "l_alanine_transamination_neutral_substrate",
                                      swap["candidates"], observations, {}))

    table = ["## 第二阶段结果", "", "| 请求与方法 | 解析及完成状态 | U | D | T | Top-K 家族分布 | 历史命中和阳性家族 | 下载一致 |",
             "|---|---|---:|---:|---:|---|---|---|"]
    details = []
    open_four = False
    for scenario, query in (("C1", "cellobiose_hydrolysis"), ("C2", "xylobiose_hydrolysis")):
        case = cases[scenario]
        record = case["record"]
        result = case.get("result")
        methods = case["methods"]
        if not methods:
            issue = record.get("issue") or next((item.get("issue") for item in record.get("pending", ()) if item.get("issue")), None) or record.get("state")
            for method in (("V6", "V3") if scenario == "C1" else ("V6",)):
                table.append(f"| {scenario} · {method} | 未完成 | | | | | 不可评 | 未验证 |")
            details.append(f"- {scenario}（任务 {record.get('task_id', '—')}）{issue or '没有取得工作台多通道结果'}。")
            continue
        mining = result["multichannel"]
        reaction = mining["reaction"]
        candidates = {row["sequence_id"]: row for row in mining["union"]}
        labels = history_labels(panels[query]) if same_directed_assay(reaction.get("smiles"), panels[query]["reaction"]["smiles"]) else {}
        complete = {"confirmed_reaction": "确认后完成", "supplied_verified_reaction_structure": "补充输入后完成"}
        status = next((complete[action] for action in record["actions"] if action in complete), "全自动")
        identity = f"RHEA:{reaction['rhea_direction']}" if reaction.get("rhea_direction") else "补充反应结构"
        states = {"complete": "完成", "no_hits": "无命中", "unavailable": "不可用", "incomplete": "部分覆盖"}
        channel_counts = "、".join(f"{name} {states.get(row.get('status'), row.get('status', '未调用'))} {len(row.get('candidates', []))} 条"
                                  for name, row in mining["channels"].items())
        details.append(f"- {scenario}（任务 {record['task_id']}）{channel_counts}。")
        lookup = mining["channels"].get("annotation", {}).get("lookup") or {}
        databases = [f"{label} {states.get(source['status'], source['status'])}" for key, label in (("uniprot", "UniProtKB"), ("ncbi", "NCBI"))
                     if (source := lookup.get(key)) and source.get("query") and source.get("status")]
        if databases:
            details.append(f"  公开注释查询记录为 {'、'.join(databases)}。")
        if scenario == "C2" and status == "补充输入后完成":
            details.append("  原句解析为木二糖水解，Rhea 未匹配到完整反应。在同一任务中提交 M-CSA 548 对应的反应结构后继续。"
                           "[M-CSA 548](https://www.ebi.ac.uk/thornton-srv/m-csa/entry/548/)")
        for method, run in methods.items():
            decision, check = run["decision"], run["check"]
            sets = decision_sets(candidates, decision, method)
            family = {name: family_counts(candidates, ids) for name, ids in sets.items()}
            counts, paths = historical_check(labels, sets, decision.get("rankings", {}).get(method, ()))
            pool = [f"{family[name]['sequences']} / {family[name]['family_count']}" for name in ("U", "D", "T")]
            historical = (f"{counts['T']['detected']} / {counts['T']['measured']}（{'、'.join(counts['T']['families']) or '—'}）"
                          if labels and counts["T"]["measured"] else "不可评")
            state = status if sets["T"] and check["download"] else "未完成"
            table.append(f"| {scenario} · {method} | {identity}，{state} | {' | '.join(pool)} | {format_family(family['T'])} "
                         f"| {historical} | {'是' if check['download'] else '未验证'} |")
            models = "、".join(decision.get("participating_models", {}).get(method, ())) or "无"
            open_four |= set(decision.get("participating_models", {}).get(method, ())) == set(MODELS)
            model_requests = decision.get("model_requests", {}).get(TRACK[method], ())
            ezhit = next((item for item in model_requests if item["model"] == "EzHit"), {})
            paths_line = "、".join(f"{next(row['accession'] for row in panels[query]['candidates'] if row['sequence_id'] == key)} "
                                   f"{item['family']} {item['outcome']}" for key, item in paths.items())
            counts_line = "、".join(f"{name} {row['detected']}/{row['measured']}" for name, row in counts.items()) if labels else "反应对应待核，历史不可评"
            details.append(f"- {scenario} {method} 参与模型 {models}。历史阳性/已测 {counts_line}。"
                           f"{paths_line + '。' if paths_line else ''}{check.get('reason') or ''}")
            if ezhit:
                details.append(f"  EzHit 联合决策实推 {ezhit['actual_predictions']} 条，复用 {ezhit['cache_hits']} 条。"
                               f"其中检索回读 {ezhit['retrieval_cache_hits']} 条。")
            missing = "；".join(f"{item['model']} {failure_summary(item)}" for item in model_requests if item["failed_candidates"])
            if missing:
                details.append(f"  该轨迹运行时的缺项为 {missing}。")
            coverage = "、".join(f"{name} {'含多个家族' if row['family_count'] > 1 else '含一个家族' if row['family_count'] else '家族证据不足'}"
                                  for name, row in family.items())
            positive_families = len(counts["T"]["families"])
            historical_scope = ("跨家族历史阳性命中" if positive_families > 1 else "名单内仅一个家族有历史阳性"
                                if positive_families == 1 else "名单内历史证据不足" if not counts["T"]["measured"] else "名单内历史阳性 0")
            details.append(f"  {coverage}。{historical_scope}。")
        if {"V6", "V3"} <= methods.keys():
            counts = {name: next((row["actual_predictions"] for row in methods[name]["decision"]["model_requests"][TRACK[name]]
                                  if row["model"] == "EZSpecificity"), 0) for name in ("V6", "V3")}
            if counts["V3"] > counts["V6"]:
                details.append(f"  保留首轮 V6 的评分记录。同一决策池切换到 V3 后，按新核验的复合物补算 EZSpecificity {counts['V3']} 条。")
        result = methods.get("V3", methods["V6"])["decision"]
        rows.extend(report_candidates(scenario, record["task_id"], candidates, result, labels, mining["p0_decision_input"]["excluded"]))
    details.extend(["", "开放检索四模型共同评分已达成。" if open_four else "开放检索四模型共同评分未达成。"])
    location = output.relative_to(ROOT).as_posix()
    text = ["# EnzyMind P0 验收", "", *stage1, "", *table, "", *details, "",
            "历史命中仅统计排名冻结后能按有向反应和全长序列匹配的公开实验记录。历史反应未指定的糖异头构型允许匹配同一分子骨架和已指定手性。"
            "GH1、GH3 依据候选的催化家族域统计。表 1、表 2 及旧实验产物保持原样。 "
            "[Pfam GH1](https://www.ebi.ac.uk/interpro/entry/pfam/PF00232/) [Pfam GH3](https://www.ebi.ac.uk/interpro/entry/pfam/PF00933/)", "",
            f"运行目录 `{location}`。测试需使用主工程 Python 环境。运行配置从 `ENZYME_MINER_P0_CONFIG` 或"
            " `results/EnzyMind_P0/resources/runtime.json` 读取，随代码提供 `tools/enzymind_p0_runtime.example.json`。", "", "```powershell",
            "python -m tools.run_enzymind_p0 --suite smoke --output-root results/EnzyMind_P0", "```", ""]
    (output / "SUMMARY.md").write_text("\n".join(text), encoding="utf-8")
    (output / "p0_results.csv").write_text(rows_csv(rows), encoding="utf-8-sig", newline="")


def run_smoke(output):
    output.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    panels = fixed_panels()
    fixed, bundles = run_fixed(output, panels)
    comparisons = compare_ezhit(output, bundles[1], panels)
    swap = verify_ezspec_swap(output, panels["l_alanine_transamination"])
    cases = open_cases(output / "workbench")
    make_report(output, panels, fixed, comparisons, cases, swap)
    print(f"Acceptance tables: {output / 'SUMMARY.md'}", flush=True)
