"""Reproduce the frozen EnzyMind comparison without online requests."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import mean
from zipfile import ZIP_DEFLATED, ZipFile

from enzyme_miner.enzymind_experts import EXPERTS, valid_score
from enzyme_miner.enzymind_panels import load_panels
from .enzymind_minimum_reports import write_tables
from .enzymind_replay import decide_panel, evaluate, paired_effects


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results" / "EnzyMind_minimum_loop"
ARCHIVE = Path("F:/wjy/复现内容/EnzLoop-56ed3e9-01-release.tar.gz.part0001")
SOURCE = "EnzyMind frozen archive 56ed3e9"
MODULES = ("enzyme_miner/enzymind_decision.py", "enzyme_miner/enzymind_experts.py",
           "enzyme_miner/enzymind_panels.py", "tools/enzymind_replay.py", "tools/run_enzymind_minimum_loop.py")


def json_text(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, sort_keys=True, default=str)


def save_json(path, value):
    path.write_text(json_text(value) + "\n", encoding="utf-8")


def save_csv(path, records):
    fields = list(dict.fromkeys(key for row in records for key in row))
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(records)


def freeze_inputs(out, panels, metadata):
    predictions, source_rows, labels, a03_alternate = [], [], [], []
    for panel in panels:
        for row in panel["candidates"]:
            base = {"dataset": panel["dataset"], "query_id": panel["query_id"], "split": panel["split"],
                    "sample_id": row["sample_id"], "sequence_hash": row["sequence_hash"],
                    "reaction_id": row.get("reaction_id") or panel.get("reaction_id"), "id": row["id"]}
            predictions.append({**base, **{name: valid_score(row["scores"].get(name)) for name in EXPERTS}})
            labels.append({**base, **{key: row.get(key) for key in ("label_binary", "label_continuous")}})
            if panel["dataset"] == "A03":
                a03_alternate.append({
                    **base, "enzymind_ezhit": valid_score(row["scores"].get("EzHit")),
                    "main_ezhit": valid_score(row.get("main_ezhit_score")),
                    "policy_score_source": SOURCE,
                })
            for name, (priority, default_endpoint, default_unit) in EXPERTS.items():
                endpoint, unit = metadata.get("model_endpoints", {}).get(name, (default_endpoint, default_unit))
                value = valid_score(row["scores"].get(name))
                source_rows.append({
                    **base, "model": name, "priority": priority, "endpoint": endpoint,
                    "unit": unit, "value": value, "source": SOURCE, "version": "56ed3e9",
                    "origin": "archived_prediction" if value is not None else "unavailable",
                    "recorded_provenance": row.get("score_provenance", {}).get(name, ""),
                    "missing_reason": "" if value is not None else "no_numeric_score_in_frozen_view",
                })
    save_csv(out / "unified_predictions" / "predictions.csv.gz", predictions)
    save_csv(out / "unified_predictions" / "sample_mapping.csv", [
        {key: value for key, value in row.items() if key not in EXPERTS} for row in predictions
    ])
    save_csv(out / "unified_predictions" / "prediction_provenance.csv.gz", source_rows)
    save_csv(out / "unified_predictions" / "historical_labels.csv", labels)
    if a03_alternate:
        save_csv(out / "unified_predictions" / "a03_ezhit_alternate.csv", a03_alternate)
    save_json(out / "unified_predictions" / "source_metadata.json", metadata)
    return source_rows


def run_replay(out, panels, identity):
    rankings = out / "per_query_results" / "rankings.jsonl.gz"
    evaluated = out / "method_comparison" / "query_metrics.json"
    pair_file = out / "method_comparison" / "paired_effects.json"
    web_file = out / "per_query_results" / "web_panels.json"
    receipt = out / "configs" / "replay_receipt.json"
    artifacts = (rankings, evaluated, pair_file, web_file)
    if receipt.is_file() and all(path.is_file() for path in artifacts):
        old = json.loads(receipt.read_text(encoding="utf-8"))
        signatures = {path.name: sha256(path.read_bytes()).hexdigest() for path in artifacts}
        if old == {"identity": identity, "artifacts": signatures}:
            return json.loads(evaluated.read_text(encoding="utf-8")), json.loads(pair_file.read_text(encoding="utf-8"))

    groups = defaultdict(dict)
    assessments = defaultdict(dict)
    with gzip.open(rankings, "wt", encoding="utf-8", newline="\n") as handle:
        for panel in panels:
            blind_panel = {key: panel[key] for key in ("dataset", "split", "query_id")}
            blind_panel["candidates"] = [{"id": row["id"], "scores": row["scores"]} for row in panel["candidates"]]
            if panel.get("baselines"):
                blind_panel["baselines"] = panel["baselines"]
            for selection in decide_panel(blind_panel, SOURCE):
                key = tuple(selection[field] for field in ("dataset", "split", "query_id", "k", "rounds"))
                groups[key][selection["method"]] = selection
                handle.write(json_text(selection) + "\n")
    labels = {(panel["dataset"], panel["split"], panel["query_id"]): {
        row["id"]: {"label_binary": row.get("label_binary"), "label_continuous": row.get("label_continuous")}
        for row in panel["candidates"]
    } for panel in panels}
    records, web = [], []
    for key, methods in groups.items():
        for name, selection in methods.items():
            row = evaluate(selection, labels[key[:3]])
            assessments[key][name] = row
            records.append(row)
            if key[0] in {"A00", "A03"} and key[1] == "development" and key[4] == 4 and name in {"V3", "V4", "V5", "V6"}:
                fields = ("dataset", "query_id", "k", "rounds", "method", "n", "hits", "p_at_k", "logical_calls", "status")
                web.append({**{field: row[field] for field in fields}, "top": selection["top"], "source": SOURCE})
    paired = list(paired_effects(groups, assessments))
    save_json(evaluated, records)
    save_json(pair_file, paired)
    save_json(web_file, web)
    save_json(receipt, {"identity": identity, "artifacts": {path.name: sha256(path.read_bytes()).hexdigest() for path in artifacts}})
    return records, paired


def paired_summary(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["dataset"], row["split"], row["k"], row["rounds"], row["comparison"])].append(row)
    summaries = []
    for (dataset, split, k, rounds, comparison), entries in sorted(groups.items()):
        eligible = [row for row in entries if row["hits_delta"] is not None]
        direction = Counter(row["result"] for row in eligible)
        sums = {}
        for field in ("hits_delta", "p_at_k_delta", "mrr_delta", "recall_at_k_delta",
                      "logical_calls_delta", "logical_requests_delta", "replay_seconds_delta", "replacement_count"):
            values = [row[field] for row in eligible if row[field] is not None]
            sums[field] = mean(values) if values else None
        summaries.append({"dataset": dataset, "split": split, "k": k, "rounds": rounds, "comparison": comparison,
                          "total_queries": len(entries), "paired_queries": len(eligible),
                          "wins": direction["win"], "ties": direction["tie"], "losses": direction["loss"], **sums})
    return summaries


def model_status(out, sources):
    totals = Counter(row["model"] for row in sources)
    covered = Counter(row["model"] for row in sources if row["value"] is not None)
    report = [{
        "model": name, "priority": priority, "endpoint": endpoint, "interface": "ready_for_archived_batches",
        "cache_read": "verified" if covered[name] else "no_score", "live_inference_verified": "",
        "covered": covered[name], "total": totals[name],
        "reason": "本轮使用冻结预测。实际模型推理待独立验收。" if covered[name] else "核验面板没有该模型的有效分数。",
    } for name, (priority, endpoint, _) in EXPERTS.items()]
    save_csv(out / "model_integration" / "model_status.csv", report)
    return report


def crosscheck_reference(out, records):
    counts = {}
    for dataset, k, limit, expected in (
        ("A00", 1, 4, (3, 5, 3, 5, 100, 60)), ("A00", 2, 4, (6, 6, 5, 5, 100, 100)),
        ("A03", 5, 4, (12, 12, 10, 10, 300, 300)), ("A03", 10, 4, (20, 20, 20, 20, 300, 300)),
        ("A00", 1, 3, (4, 4, 4, 4, 75, 55)), ("A00", 2, 3, (7, 7, 6, 6, 75, 75)),
        ("A03", 5, 3, (13, 11, 13, 11, 225, 225)), ("A03", 10, 3, (23, 20, 21, 20, 225, 225)),
    ):
        scope = [row for row in records if (row["dataset"], row["split"], row["k"], row["rounds"]) ==
                 (dataset, "development", k, limit) and row["hits"] is not None]
        observed = []
        for field, names in (("hits", ("V3", "V4", "V5", "V6")), ("logical_requests", ("V3", "V4"))):
            for name in names:
                values = [row[field] for row in scope if row["method"] == name]
                observed.append(sum(values) if len(values) == (5 if dataset == "A00" else 3) else None)
        counts[f"{dataset}_{k}_{limit}"] = {"observed": observed, "reference": list(expected),
                                           "matches": tuple(observed) == expected}
    save_json(out / "logs" / "appendix_b_crosscheck.json", counts)
    return counts


def write_summary(out, models, comparisons, reference):
    def line(row):
        description = f"- {row['dataset']} Top{row['k']} · {row['rounds']} 轮 · {row['comparison']}"
        if not row["paired_queries"]:
            return description + "，无共同可评查询。"
        calls = row["logical_calls_delta"]
        cost = f"，每查询模型调用差 {calls:+.2f}" if calls is not None else ""
        return (description + f"，共同 {row['paired_queries']} 个查询，"
                f"P@K 差 {row['p_at_k_delta'] * 100:+.2f} 个百分点，"
                f"每查询命中差 {row['hits_delta']:+.3f}{cost}，胜／平／负 "
                f"{row['wins']}/{row['ties']}/{row['losses']}。")

    match = sum(value["matches"] for value in reference.values())
    lines = [
        "# EnzyMind 第一阶段结果", "",
        f"使用 56ed3e9 冻结预测。附录 B 八组开发回放中，{match} 组完全一致。"
        "本轮实推批次为 0，填入的时间为本机缓存回放。",
        "", "## 模型接入", "",
        *[f"- {row['model']} 缓存覆盖 {row['covered']}/{row['total']}。{row['reason']}" for row in models],
        "", "## 推荐名单与调用差异", "",
        *[line(row) for row in comparisons if row["rounds"] == 4
          and row["comparison"] in {"V6-V0", "V6-V1", "V6-V3", "V4-V3", "V5-V3"}],
        "", "配对明细包括 2、3、4 轮预算、胜平负和相同调用量的固定前缀回放。见 method_comparison/paired_summary.csv。",
        "", "## 输入版本与限制", "",
        "- A00、A03 为开发面板。样本映射、训练暴露和独立划分证据见 unified_predictions/source_metadata.json。",
        "- A03 策略统一使用 56ed3e9 宽表。两套 EzHit 分数的差异及待核验项见 model_integration/a03_versions.json。",
        "- V0、V1 缺少相同完整候选面板上的可核验排名时留空。跨研究、跨家族结果按对应独立协议填入。",
        "- 表 6 的稳定性和可溶表达消融留空。表 7 依据实际网页步骤记录。",
        "", "## 离线复现", "",
        f'    .\\.venv-test\\Scripts\\python.exe -m tools.run_enzymind_minimum_loop --archive "{ARCHIVE}"',
        "", "从工程根目录运行。新的 Python 环境先按 requirements-test.txt 准备依赖。"
        "可用 --archive 指定同一正式发布分卷，用 --output 指定结果目录。"
        "使用 --web-evidence 指向本交付的 logs/web_evidence.json，可复现表 7 的已核验记录。",
    ]
    (out / "RESULTS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def bundle(out):
    deliverable = out / "EnzyMind_minimum_loop.zip"
    assets = [*ROOT.glob("requirements*.txt"), *(ROOT / name for name in (
        "Start-Agent.cmd", "app.py", "run_agent.py", "combination_view.py", "page_scrollbars.py",
        "README.md", ".streamlit/config.toml",
    ))]
    assets.extend(path for path in (ROOT / "assets").glob("*") if path.is_file())
    assets.extend(path for path in (ROOT / "enzyme_miner").rglob("*")
                  if path.is_file() and path.suffix in {".py", ".json"} and "__pycache__" not in path.parts)
    assets.extend((ROOT / name) for name in (
        "tools/run_enzymind_minimum_loop.py", "tools/enzymind_replay.py", "tools/enzymind_minimum_reports.py",
        "tools/verify_enzymind_workbench.py",
        "tools/cci_job.py", "tools/publish_job_results.py", "tools/ezhit_dispatch.py",
        "tests/test_enzymind_decision.py", "tests/test_enzymind_panels.py",
    ))
    with ZipFile(deliverable, "w", ZIP_DEFLATED, compresslevel=6) as archive:
        for path in sorted(set(assets)):
            if path.is_file():
                archive.write(path, path.relative_to(ROOT))
        for path in sorted(out.rglob("*")):
            if path.is_file() and path != deliverable:
                archive.write(path, Path("results/EnzyMind_minimum_loop") / path.relative_to(out))
    with ZipFile(deliverable) as archive:
        required = {"tools/run_enzymind_minimum_loop.py", "enzyme_miner/enzymind_decision.py",
                    "results/EnzyMind_minimum_loop/RESULTS.md",
                    "results/EnzyMind_minimum_loop/per_query_results/rankings.jsonl.gz"}
        if archive.testzip() or not required.issubset(archive.namelist()):
            raise RuntimeError("The EnzyMind delivery archive failed verification.")
    return deliverable


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path(os.environ.get("ENZYMIND_RELEASE_ARCHIVE", ARCHIVE)))
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--web-evidence", type=Path)
    args = parser.parse_args()
    out = args.output.resolve()
    for name in ("model_integration", "unified_predictions", "method_comparison", "per_query_results",
                 "tables", "figures", "configs", "logs"):
        (out / name).mkdir(parents=True, exist_ok=True)
    (out / ".gitattributes").write_bytes(b"* -text -filter !working-tree-encoding\n")
    panels, metadata = load_panels(args.archive, ROOT)
    identity = sha256(json_text([panels, {name: sha256((ROOT / name).read_bytes()).hexdigest()
                                          for name in MODULES}]).encode()).hexdigest()
    sources = freeze_inputs(out, panels, metadata)
    models = model_status(out, sources)
    save_json(out / "model_integration" / "a03_versions.json", metadata.get("a03_ezhit_comparison", {}))
    evidence_file = out / "logs" / "web_evidence.json"
    evidence_source = args.web_evidence or evidence_file
    evidence = json.loads(evidence_source.read_text(encoding="utf-8")) if evidence_source.is_file() else {}
    save_json(out / "configs" / "replay.json", {
        "archive": str(args.archive), "source": SOURCE, "policy_identity": identity,
        "policy": "Appendix A V3–V6", "random_seed": None, "rounds": [2, 3, 4],
        "k": {"A00": [1, 2], "A01": [5, 10], "A02": [5, 10], "A03": [5, 10]},
        "panels": Counter(f"{p['dataset']}:{p['split']}" for p in panels),
        "candidate_counts": {p["query_id"]: len(p["candidates"]) for p in panels},
        "input_metadata": metadata,
    })
    records, paired = run_replay(out, panels, identity)
    if expected := evidence.get("preview_sha256"):
        preview = out / "per_query_results" / "web_panels.json"
        if sha256(preview.read_bytes()).hexdigest() != expected:
            if args.web_evidence:
                raise ValueError("Supplied web acceptance evidence belongs to a different replay.")
            evidence = {}
    reference = crosscheck_reference(out, records)
    summary = paired_summary(paired)
    save_csv(out / "method_comparison" / "query_metrics.csv", records)
    save_csv(out / "method_comparison" / "paired_effects.csv", paired)
    save_csv(out / "method_comparison" / "paired_summary.csv", summary)
    save_json(evidence_file, evidence)
    write_tables(out, records, evidence=evidence)
    write_summary(out, models, summary, reference)
    delivery = bundle(out)
    print(f"{len(panels)} panels, {len(records)} method records, {sum(r['matches'] for r in reference.values())}/8 reference checks")
    print(delivery)


if __name__ == "__main__":
    main()
