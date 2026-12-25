"""Run the third-round open retrieval acceptance against new workbench tasks."""

from collections import Counter, defaultdict
from hashlib import sha1
import json
import os
from zipfile import ZipFile

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.enzymind_p0_report import (MODELS, TRACK, candidate_family, cross_family, decision_coverage, decision_sets, family_counts,
                                             ranking_evidence, reference_family_groups, rows_csv, scored, candidate_scores)
from enzyme_miner.sources import ROOT, write_json
from tools.enzymind_p0_acceptance import (failure_summary, format_family, historical_check, report_candidates,
                                         same_directed_assay, verify_ui)
from tools.enzymind_p0_workbench import REQUESTS, configure, run_workbench, xylobiose_supplement


def labels_for(case, reaction, *, conflicts=None):
    from enzyme_miner.enzymind_p0_panels import fixed_panels

    query = {"C1": "cellobiose_hydrolysis", "C2": "xylobiose_hydrolysis", "C4": "l_alanine_transamination"}.get(case)
    if query:
        panel = fixed_panels()[query]
        if not same_directed_assay(reaction.get("smiles"), panel["reaction"]["smiles"]):
            return {}
        labels = {}
        for row in panel["candidates"]:
            key = row["sequence_id"]
            if key in labels and labels[key]["historic_status"] != panel["labels"].get(row["accession"], ""):
                if conflicts is not None:
                    conflicts.add(key)
                labels[key]["historic_status"] = "conflict"
                continue
            labels[key] = {"historic_family": row.get("family", ""),
                           "historic_status": panel["labels"].get(row["accession"], ""),
                           "historic_accession": row["accession"]}
        return {k: v for k, v in labels.items() if v["historic_status"] != "conflict"}
    if str(reaction.get("rhea_direction")) != "58149":
        return {}
    from tools.benchmark_data_completion import ASSAYS
    from tools.final_resource_esterase import MIRROR, SOURCE
    from tools.phase3_assay_labels import esterase

    records = defaultdict(list)
    with ZipFile(ASSAYS) as archive:
        workbook = archive.read(SOURCE)
        identity = sha1(f"blob {len(workbook)}\0".encode("ascii") + workbook).hexdigest()
        if identity != MIRROR.rsplit("/", 1)[-1]:
            raise ValueError("A01 的原始工作簿与已核验作者文件不一致")
        for row in esterase(archive, None):
            if row.get("rhea") == "58149" and row["sequence_sha256"] and row["status"] in {"detected", "not_detected"}:
                records[row["sequence_sha256"]].append(row)
    if conflicts is not None:
        conflicts.update(key for key, rows in records.items() if len({(r["status"], r.get("family")) for r in rows}) > 1)
    return {key: {"historic_family": str(rows[0].get("family") or ""), "historic_status": rows[0]["status"],
                  "historic_accession": rows[0].get("accession") or rows[0]["enzyme_id"]}
            for key, rows in records.items() if len({(row["status"], row.get("family")) for row in rows}) == 1}


def baseline():
    old = ROOT / "results/EnzyMind_P0/p0_v2/workbench"
    result = {}
    for case in ("C1", "C2"):
        path = old / case / "result.json"
        if not path.is_file():
            continue
        mining = read_json(path)["multichannel"]
        decision = mining["decision_ranking"]
        candidates = {row["sequence_id"]: row for row in mining["union"]}
        result[case] = {"coverage": decision_coverage(candidates, decision, "V6"), "decision_ids": decision["candidate_ids"]}
    expected = {"C1": 4, "C2": 5}
    for case, recorded in result.items():
        if recorded["coverage"]["only_ezhit"] != expected[case]:
            raise ValueError(f"Third-round baseline coverage differs for {case}")
    return result


def comparison(counts):
    if not counts["measured"]:
        return "不可评"
    return f"{counts['detected']}/{counts['measured']}（{'、'.join(counts['families']) or '无阳性家族'}）"


def isolated_case(work, case, *, attempt=None, original_only=False, switch_back=False):
    directory = work / (attempt or case)
    record_path = directory / "workbench.json"
    trace = {"request": REQUESTS[case], "actions": []}
    try:
        at, trace, result = run_workbench(work, case, attempt=attempt, original_only=original_only)
        if (not original_only and case == "C2" and (not attempt or switch_back) and not result and trace.get("state") == "waiting"
                and any(item.get("scope") == "structure" for item in trace.get("pending", ()))):
            if not (directory / "first_submission.json").exists():
                write_json(directory / "first_submission.json", trace)
            at, trace, result = run_workbench(work, case, attempt=attempt, supplement=xylobiose_supplement())
        if not result or result.get("workflow") != "multichannel":
            return trace, result, {}
        methods = {}
        for method in (("V6", "V3", "V6") if switch_back else ("V6", "V3")):
            check, decision = verify_ui(at, result["multichannel"], method, exports=directory / "exports",
                                        refill_missing=False, check_default=switch_back and not methods)
            if method in methods:
                first = methods[method]
                if first["decision"]["rankings"].get(method) != decision["rankings"].get(method):
                    raise ValueError("Returning to V6 changed the saved order")
                first["check"]["switch_back"] = check["download"]
                first["check"]["download"] &= check["download"]
                write_json(directory / "V6.json", first)
                continue
            methods[method] = {"check": check, "decision": decision}
            write_json(directory / f"{method}.json", methods[method])
        mining = result["multichannel"]
        candidates = {row["sequence_id"]: row for row in mining["union"]}
        write_json(directory / "verified_rankings.json", {method: {"check": value["check"],
            **({"task_id": trace["task_id"]} if switch_back else {}),
            "sets": decision_sets(candidates, value["decision"], method)} for method, value in methods.items()})
        return trace, result, methods
    except (OSError, RuntimeError, ValueError, KeyError) as error:
        saved = read_json(record_path) if record_path.is_file() else trace
        path = directory / "result.json"
        methods = {method: read_json(item) for method in ("V6", "V3") if (item := directory / f"{method}.json").is_file()}
        return {**saved, "issue": str(error), "state": "failed"}, read_json(path) if path.is_file() else None, methods


def reported_case(output, attempt):
    directory = output / "workbench" / attempt
    record = directory / "workbench.json"
    result = directory / "result.json"
    if not record.is_file() or not result.is_file():
        return None
    methods = {method: read_json(path) for method in ("V6", "V3") if (path := directory / f"{method}.json").is_file()}
    if not methods:
        return None
    return read_json(record), read_json(result), methods


def candidate_output(run_id, case, task_id, candidates, decision, labels, excluded, reference_selection):
    references = reference_family_groups(candidates, reference_selection)
    for row in report_candidates(case, task_id, candidates, decision, labels, excluded, reference_groups=references):
        row.update(run_id=run_id, in_U=True)
        for method in ("V6", "V3"):
            key = row["sequence_id"]
            row[f"{method}_in_T"] = key in decision.get("rankings", {}).get(method, ())[:decision["k"]]
            names = ranking_evidence(decision, method, key)
            row[f"{method}_used_models"] = "、".join(names)
            row[f"{method}_used_model_count"] = len(names)
        yield row


def native_evidence(work, mining):
    root = work / "models" / mining["run_id"] / "native"
    features = Counter()
    for path in (root / "CatPred").glob("*/result/receipt.json"):
        features.update(item.get("mode") for item in read_json(path)["inputs"])
    pockets = sum(item.get("native_protein_features", 0)
                  for path in (root / "EnzymeCAGE").glob("*/result/receipt.json") for item in read_json(path)["inputs"])
    notes = []
    if features:
        notes.append(f"CatPred 补算 {features['native_esm2_generated']} 份全长 ESM‑2，复用本轮特征 {features['generated_esm2_reuse']} 份，"
                     f"命中既有特征 {features['exact_esm2_features']} 份")
    if pockets:
        notes.append(f"EnzymeCAGE 为 {pockets} 条生成新的原版口袋和蛋白特征")
    return "，".join(notes)


def report(output, cases, prior, initial=None):
    header = "| 任务/方法 | 完成方式 | U/D/T | EzHit / CatPred / EnzymeCAGE / EZSpecificity | 共同覆盖 | Top5 仅 EzHit | Top5 家族 | 历史阳性/已测 | 导出一致 |"
    table = [header, "|---|---|---:|---:|---:|---:|---|---|---|"]
    details, rows = [], []
    any_auto_cross, any_four = False, False
    for case, (trace, result, methods) in cases.items():
        if not methods:
            for method in ("V6", "V3"):
                table.append(f"| {case} · {method} | 未完成 | | | | | | 不可评 | |")
            issue = trace.get("issue") or next((item.get("issue") for item in trace.get("pending", ()) if item.get("issue")), None)
            details.append(f"- {case} · {trace['request']} 实际路径 {(result or {}).get('workflow', '等待或中断')}。{issue or trace.get('state', '状态未返回')}。")
            continue
        mining = result["multichannel"]
        candidates = {row["sequence_id"]: row for row in mining["union"]}
        phase = "补充结构后完成" if "supplied_verified_reaction_structure" in trace["actions"] else (
            "确认后完成" if any(action != "submitted_original_text_in_app" for action in trace["actions"]) else "全自动")
        try:
            labels = labels_for(case, mining["reaction"])
        except (ImportError, OSError, KeyError, ValueError) as error:
            labels = {}
            details.append(f"- {case} 历史观测不可评。归档读取失败（{error}）。")
        counts_by_method, evidence_by_method, notes, blockers = {}, {}, [], set()
        for method in ("V6", "V3"):
            if not (run := methods.get(method)):
                table.append(f"| {case} · {method} | 未完成 | | | | | | 不可评 | |")
                continue
            decision, check = run["decision"], run["check"]
            sets = decision_sets(candidates, decision, method)
            coverage = decision_coverage(candidates, decision, method)
            families = {name: family_counts(candidates, ids) for name, ids in sets.items()}
            order = decision.get("rankings", {}).get(method, [])
            history, paths = historical_check(labels, sets, order)
            counts_by_method[method] = comparison(history["T"])
            active = set(decision.get("participating_models", {}).get(method, ()))
            any_auto_cross |= bool(phase == "全自动" and check["download"] and cross_family(families["T"]))
            distinct = {name: len({item["score"] for key in sets["D"] if scored(item := candidate_scores(decision, method, key)[name])})
                        for name in MODELS}
            any_four |= bool(method == "V3" and check["download"] and active == set(MODELS)
                             and min(distinct.values()) >= 2 and coverage["common"] >= 2)
            members = "/".join(str(len(sets[name])) for name in ("U", "D", "T"))
            used = "/".join(str(coverage["effective"][name]) for name in MODELS)
            phase_text = phase if check["download"] else "未完成"
            table.append(f"| {case} · {method} | {phase_text} | {members} | {used} | {coverage['common']} | "
                         f"{coverage['only_ezhit']}/{coverage['top']} | {format_family(families['T'])} | {counts_by_method[method]} | "
                         f"{'是' if check['download'] else '未验证'} |")
            excluded = mining["p0_decision_input"]["excluded"]
            historical_positives = {key: {**item, "accession": labels[key]["historic_accession"],
                                          "rank": order.index(key)+1 if key in order else None,
                                          "exclusion": excluded.get(key)} for key, item in paths.items()}
            evidence_by_method[method] = {"families": families, "historical": history, "positive_paths": historical_positives}
            ranked = [f"{item['accession']} 第 {item['rank']} 名" for item in historical_positives.values() if item["rank"] is not None]
            missed = Counter(item["exclusion"] or item["outcome"] for item in historical_positives.values() if item["rank"] is None)
            destination = [*ranked, *(f"{reason} {count} 条" for reason, count in missed.items())]
            family_text = "，".join(f"{key} 已确认 {item['confirmed_sequences']}/{item['sequences']}（{format_family(item)}）"
                                    for key, item in families.items() if key != "T")
            notes.append(f"{method} 多模型 {coverage['two_or_more']}/{coverage['top']}，四模型 {coverage['all_four']}/{coverage['top']}，"
                         f"{family_text + '，' if method == 'V6' else ''}"
                         f"跨家族历史阳性 {'是' if len(history['T']['families']) >= 2 else '未观察到'}"
                         + (f"，历史阳性去向 {'、'.join(destination)}" if destination else ""))
            for item in decision.get("model_requests", {}).get(TRACK[method], ()):
                if message := failure_summary(item):
                    blockers.add(f"{item['model']} {message}")
            if method == "V3" or method == "V6" and "V3" not in methods:
                rows.extend(candidate_output(output.name, case, trace["task_id"], candidates, decision, labels, excluded,
                                             mining.get("reference_selection", {})))
            if method == "V6" and case in prior:
                old = prior[case]
                before = "/".join(str(old["coverage"]["effective"][name]) for name in MODELS)
                same_pool = "候选一致" if set(old["decision_ids"]) == set(sets["D"]) else "候选有变化"
                notes.append(f"较上一轮 V6，D {len(old['decision_ids'])}→{len(sets['D'])}（{same_pool}），有效数 {before}→{used}，"
                             f"共同覆盖 {old['coverage']['common']}→{coverage['common']}，仅 EzHit {old['coverage']['only_ezhit']}→{coverage['only_ezhit']}")
        source = (methods.get("V3") or methods["V6"])["decision"]
        track = "V3" if "V3" in methods else "V6"
        ez = {key: candidate_scores(source, track, key)["EzHit"] for key in source.get("candidate_ids", ())}
        ez_top = sorted((key for key, item in ez.items() if scored(item)), key=lambda key: (-ez[key]["score"], key))[:source["k"]]
        ez_counts, _ = historical_check(labels, {"U": list(candidates), "D": source.get("candidate_ids", []), "T": ez_top}, ez_top)
        channels = "、".join(f"{name} {item.get('status', '未调用')}/{item.get('candidate_count', len(item.get('candidates', [])))}"
                            for name, item in mining["channels"].items())
        reaction = mining["reaction"]
        link = f" [识别来源]({reaction['source']})" if reaction.get("source") else ""
        target = f"，目标底物 `{reaction['substrate_smiles']}`" if reaction.get("substrate_smiles") else ""
        details.append(f"- {case} · {trace['request']} {phase}，识别为 {reaction.get('equation') or reaction['input']}"
                       f"（方向 {reaction.get('direction') or '见反应式'}{target}），通道 {channels}。同池 EzHit {comparison(ez_counts['T'])}、"
                       f"V3 {counts_by_method.get('V3', '未执行')}、V6 {counts_by_method.get('V6', '未执行')}。" + "。".join(notes) + "。")
        if link:
            details[-1] += link
        if note := native_evidence(output / "workbench", mining):
            details.append(f"  {note}。")
        if blockers:
            details.append("  模型缺项为 " + "；".join(sorted(blockers)) + "。")
        if case == "C2":
            reasons = Counter(candidate_family(row)["family_reason"] for row in candidates.values())
            if reasons["unmapped_domains"] or reasons["no_domain_hit"]:
                details.append(f"  检索池内 {reasons['unmapped_domains']} 条有结构域但当前映射无法确认家族，"
                               f"{reasons['no_domain_hit']} 条无结构域命中。")
        if trace.get("state") == "structure_pending":
            details.append("  原工作台还有候选结构比对待补，两个联合榜均已生成。")
        attempt = next((path.parent.name for path in (output / "workbench").glob(f"{case}*/workbench.json")
                        if read_json(path).get("task_id") == trace["task_id"]), case)
        write_json(output / "workbench" / attempt / "historical_matches.json", evidence_by_method)
    for case, (trace, result, methods) in (initial or {}).items():
        if not result or not methods:
            continue
        mining = result["multichannel"]
        candidates = {row["sequence_id"]: row for row in mining["union"]}
        method = "V3" if "V3" in methods else "V6"
        decision = methods[method]["decision"]
        labels = labels_for(case, mining["reaction"])
        rows.extend(candidate_output(output.name, case, trace["task_id"], candidates, decision, labels,
                                     mining["p0_decision_input"]["excluded"], mining.get("reference_selection", {})))
        before = decision_coverage(candidates, decision, method)
        counts = "/".join(str(before["effective"][name]) for name in MODELS)
        initial_action = "补充结构后完成" if "supplied_verified_reaction_structure" in trace["actions"] else "完成"
        first_notes = "首次未能从 Rhea 确认反应，提交公开记录对应的完整反应 SMILES 后续跑。" if case == "C2" and initial_action == "补充结构后完成" else ""
        resources = native_evidence(output / "workbench", mining)
        details.append(f"- {case} 首次任务 {trace['task_id']} {initial_action}，{method} 有效评分 {counts}。原始轨迹保存在 `workbench/{case}/`。"
                       f" {first_notes}{resources + '。' if resources else ''}主表采用独立复验任务 {cases[case][0]['task_id']}。")
    first = ("已观察到从中文原句全自动完成跨家族推荐" if any_auto_cross else "本轮尚未观察到仅凭原句自动完成跨家族推荐")
    fourth = "开放池四模型同池评分通过" if any_four else "开放池四模型同池评分尚未通过"
    command = f"python -m tools.run_enzymind_p0 --suite open-v3 --output-root results/EnzyMind_P0 --run-id {output.name}"
    location = output.relative_to(ROOT).as_posix()
    (output / "SUMMARY.md").write_text("\n".join(["# EnzyMind P0 第三轮验收", "", f"{first}，{fourth}。", "", *table,
        "", *details, "", "表 1、表 2 和旧实验结果未改动。", "", f"结果目录 `{location}`。", "", "```powershell",
        command, *(f"{command} --resume --retry-case {case}" for case in (initial or {})), f"{command} --resume", "```", "",
        "运行环境沿用 `resources/runtime.json`。本机的开放候选资源可在 `open_resources/runtime.json` 配置，"
        "`ENZYME_MINER_P0_CONFIG` 可指定完整配置。若木二糖等反应缺本地索引，可运行 `python -m tools.refresh_mcsa_chemistry` 恢复公开化学查询缓存。", ""]), encoding="utf-8")
    (output / "p0_results.csv").write_text(rows_csv(rows), encoding="utf-8-sig", newline="")


def run_open(output, retry_case=None):
    output.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    marker = output / "run.json"
    if marker.is_file():
        if read_json(marker).get("suite") != "open-v3":
            raise ValueError("Cannot resume a different P0 suite")
    else:
        write_json(marker, {"suite": "open-v3", "queries": REQUESTS})
    work = output / "workbench"
    configure(work)
    if retry_case:
        attempt = f"{retry_case}_recheck"
        trace, _, methods = isolated_case(work, retry_case, attempt=attempt)
        print(f"Open P0 recheck {retry_case}: {trace.get('state')}, verified methods: {', '.join(methods)}", flush=True)
        return
    prior = baseline()
    cases = {case: reported_case(output, case) or isolated_case(work, case) for case in REQUESTS}
    initial = {}
    for case in cases:
        if (recheck := reported_case(output, f"{case}_recheck")) and all(
                recheck[2].get(method, {}).get("check", {}).get("download") for method in ("V6", "V3")):
            initial[case] = cases[case]
            cases[case] = recheck
    report(output, cases, prior, initial)
    print(f"Open P0 acceptance: {output / 'SUMMARY.md'}", flush=True)
