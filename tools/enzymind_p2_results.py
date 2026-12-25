"""Package only the new code and validated, task-bound kcat data."""

import csv
from io import StringIO
from zipfile import ZIP_DEFLATED, ZipFile

from enzyme_miner.enzymind_p2 import MODELS, csv_bytes, native_values, read
from enzyme_miner.sources import ROOT, digest
from tools.enzymind_p0_workbench import REQUESTS

FILES = [
    "app.py",
    "enzyme_miner/enzymind_p2.py",
    "enzyme_miner/enzymind_p2_structures.py",
    "enzyme_miner/enzymind_p2_transport.py",
    "enzyme_miner/enzymind_p2_tasks.py",
    "enzyme_miner/enzymind_p2_ui.py",
    "tools/enzymind_p2_worker.py",
    "tools/run_enzymind_p2.py",
    "tools/enzymind_p2_acceptance.py",
    "tools/enzymind_p2_results.py",
    "tests/test_enzymind_p2.py",
    "tools/enzymind_p2_runtime.example.json",
    "tools/EnzyMind_P2_README.md",
]
LIVE = ("ok", "truncated")


def verify(rows):
    keys = set()
    for row in rows:
        identity = (row["run_type"], row["scenario"], row["task_id"], row["model"], row["sequence_id"])
        if identity in keys:
            raise ValueError("Duplicate request position")
        keys.add(identity)
        if row["status"] not in LIVE:
            if row.get("kcat") is not None:
                raise ValueError("Value assigned to invalid request")
            continue
        origin = ROOT / row["origin"]
        check = read(origin / "check.json")
        if (
            check["kind"] != "batch"
            or check["scope"] != row["calculation"]
            or check["model"] != row["model"]
            or digest(origin / "kcat.csv") != check["output_sha256"]
        ):
            raise ValueError("Missing or inconsistent batch receipt")
        with (origin / "kcat.csv").open(encoding="utf-8-sig", newline="") as stream:
            (native,) = (r for r in csv.DictReader(stream) if r["prediction_key"] == row["prediction_key"])
        if (
            native["prediction_status"] != "OK"
            or any(row[k] != v for k, v in native_values(row["model"], native).items())
            or (row["model"] == "DEKP" and row["structure_status"] != "exact_chain")
            or (row["encoded_length"] == row["original_length"]) != (row["status"] == "ok")
        ):
            raise ValueError("Raw prediction or attribution mismatch")


def totals(rows):
    ok = sum(r["status"] == "ok" for r in rows)
    cropped = sum(r["status"] == "truncated" for r in rows)
    return str(ok) + (f" + {cropped} 裁剪" if cropped else "")


def coverage(rows):
    group = [r for r in rows if r["model"] == "DEKP"]
    matched = sum(r.get("structure_status") == "exact_chain" for r in group)
    submitted = sum(bool(r["submitted"]) for r in group)
    n = sum(r["status"] == "ok" for r in group)
    ratio = f"{n / matched:.1%}" if matched else "无匹配结构"
    return f"{len(group)} 请求、{matched} 匹配、{submitted} 提交、{n} 全长有效。匹配结构成功率 {ratio}，总体覆盖率 {n / len(group):.1%}"


def code_zip(out):
    filename = out / "p2_code.zip"
    temp = filename.with_suffix(".tmp")
    with ZipFile(temp, "w", ZIP_DEFLATED) as archive:
        for name in FILES:
            archive.write(ROOT / name, name)
    with ZipFile(temp) as check:
        if (
            check.testzip()
            or check.namelist() != FILES
            or any(check.read(name) != (ROOT / name).read_bytes() for name in FILES)
        ):
            raise ValueError("Code archive mismatch")
    temp.replace(filename)


def deliver(out):
    fixed, repeated, work, cases = [], [], [], {}
    for case in REQUESTS:
        for name in MODELS:
            path = out / "fixed" / case / (name + ".json")
            if path.is_file():
                values = read(path)
                for key, row in values["predictions"].items():
                    hit = values["repeat"].get(key)
                    if hit:
                        if (
                            hit["submitted"]
                            or hit["source"] != "exact_cache"
                            or any(
                                hit[k] != row[k]
                                for k in ("raw", "kcat", "status", "calculation", "prediction_key")
                            )
                        ):
                            raise ValueError("Invalid cache hit")
                        repeated.append(hit)
                    fixed.append({**row, "repeat_source": hit["source"] if hit else ""})
        path = out / "workbench" / case / "p2.json"
        if path.is_file():
            cases[case] = item = read(path)
            if not all(item[k] for k in ("unchanged", "reopened", "export")):
                raise ValueError("Workbench validation incomplete")
            if (path.parent / "exports/p2_kcat.csv").read_bytes() != csv_bytes(item["rows"]):
                raise ValueError("Page and export mismatch")
            work.extend(item["rows"])
    if not fixed and not work:
        return
    rows = fixed + work
    verify(rows)
    content = csv_bytes(rows, include_repeat=True)
    if len(list(csv.DictReader(StringIO(content.decode("utf-8-sig"))))) != len(rows):
        raise ValueError("CSV count mismatch")
    (out / "p2_predictions.csv").write_bytes(content)
    code_zip(out)
    lines = [
        f"# EnzyMind P2 · kcat 接入验收 · {out.name}",
        "",
        "单位为 s⁻¹。全长和裁剪分开计数。对照误差为同一输入分别执行 A/B 原脚本与新接口后的绝对差。",
        "",
        "|模型|固定请求|输入合格|首轮新推有效|二次精确复用|原始值差 / 物理值差|工作台实推案例|结论|",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for model in MODELS:
        part = [r for r in fixed if r["model"] == model]
        approved = sum(bool(r["eligible"]) for r in part)
        new = [r for r in part if r["source"] == "live" and r["submitted"]]
        hits = [r for r in repeated if r["model"] == model]
        n = len(
            {
                r["scenario"]
                for r in work
                if r["model"] == model and r["status"] == "ok" and r["submitted"] and r["source"] == "live"
            }
        )
        path = out / "control" / (model + "_comparison.json")
        cmp = read(path) if path.is_file() else {}
        delta = f"{cmp['raw_error']:.5g} / {cmp['value_error']:.5g}" if cmp else ""
        verdict = "接口完成，原脚本对照待核实"
        if cmp.get("matched"):
            verdict = "独立实推通过" + ("，工作台保存通过" if n else "")
        title = model + ("（项目复现版）" if model == "DEKP" else "")
        lines.append(
            f"|{title}|{len(part) if part else ''}|{approved if part else ''}|{totals(new) if part else ''}|"
            f"{totals(hits) if part else ''}|{delta}|{str(n) + '/4' if cases else ''}|{verdict}|"
        )
    lines += [
        "",
        "### 工作台联调",
        "",
        "|原请求|任务 ID|检索 / 综合榜 / 决策池|DLKcat|UniKP|DEKP|重开、导出与两榜|",
        "|---|---:|---:|---:|---:|---:|---|",
    ]
    for case, title in zip(REQUESTS, ["纤维二糖", "木二糖", "乙酸乙酯", "L-丙氨酸"]):
        if case not in cases:
            continue
        item = cases[case]
        values = "|".join(
            totals([r for r in item["rows"] if r["model"] == m and r["submitted"]]) for m in MODELS
        )
        lines.append(
            f"|{case} {title}|{item['task']}|{item['total']} / {item['overall']} / {len(item['ids'])}|{values}|一致|"
        )
    lines += [""]
    controls = [
        read(out / "control" / (m + "_comparison.json"))
        for m in MODELS
        if (out / "control" / (m + "_comparison.json")).exists()
    ]
    if (
        len(controls) == len(MODELS)
        and all(c["matched"] for c in controls)
        and len({c["sequence_id"] for c in controls}) == 1
    ):
        probe = next((r for r in fixed if r["sequence_id"] == controls[0]["sequence_id"]), None)
        if probe:
            values = "、".join(f"{c['model']} {c['native']['kcat']:.6g}" for c in controls)
            lines.append(
                f"- **独立对照**　{probe['scenario']} {probe['accession']}，{values} s⁻¹。每个模型的两个入口使用不同的计算编号和输出文件。"
            )
    for title, group in [("固定池", fixed), ("工作台", work)]:
        if group and any(r["model"] == "DEKP" for r in group):
            lines.append(f"- **DEKP {title}**　{coverage(group)}。")
    missing = sorted({r["accession"] for r in rows if r["status"] == "structure_missing"})
    cropped = sorted(
        {
            f"{r['accession']}（{r['original_length']} → {r['encoded_length']}）"
            for r in rows
            if r["status"] == "truncated"
        }
    )
    if missing:
        lines.append("- **缺结构**　" + "、".join(missing) + " 未取得与候选全长一致的结构链，数值留空。")
    if cropped:
        lines.append("- **裁剪**　" + "、".join(cropped) + "。原版编码器使用首尾各 500 位，不算全长。")
    issues = sorted(
        {r["model"] + " " + r["reason"] for r in rows if r["status"] not in (*LIVE, "structure_missing")}
    )
    if issues:
        lines.append("- **待处理**　" + "、".join(issues))
    pool = {
        (r["scenario"], r["sequence_id"], r["model"], r["reaction"], r["substrate_smiles"]): r
        for r in fixed
        if r["status"] in LIVE and r["source"] == "live"
    }
    differences = []
    for row in work:
        key = (row["scenario"], row["sequence_id"], row["model"], row["reaction"], row["substrate_smiles"])
        if key not in pool or row["status"] not in LIVE or row["source"] != "live":
            continue
        if pool[key]["calculation"] == row["calculation"]:
            raise ValueError("Fixed calculation counted as live workbench inference")
        differences.append(abs(row["raw"] - pool[key]["raw"]))
    if differences:
        lines.append(
            f"- **同输入复核**　固定池与工作台有 {len(differences)} 对独立实推数值（含裁剪），最大原始值绝对差 {max(differences):.6g}。"
        )
    checks = out / "test_summary.json"
    if checks.is_file():
        t = read(checks)
        lines.append(
            f"- **回归测试**　{t['count']} 项，失败 {t['failures']}，错误 {t['errors']}，跳过 {t['skipped']}。"
        )
    if cases:
        pending = [k for k, v in cases.items() if v["state"] == "structure_pending"]
        lines.append(
            "- **隔离核对**　同任务候选、性质、完整 V6 和综合榜分数与次序、原下载文件一致。"
            + ("、".join(pending) + " 原工作台仍标记结构比对待补。" if pending else "")
        )
    lines += [
        "- **数值**　DLKcat 使用 log₂，UniKP 与 DEKP 使用 log₁₀。直接读取已还原值并验算。对照要求原始绝对误差 ≤ 10⁻⁶，物理值相对误差 ≤ 3×10⁻⁶ 或绝对误差 ≤ 10⁻⁸。",
        "- **环境**　UniKP 回归器由 scikit-learn 0.24.2 保存，本次两个入口均用 1.1.3 读取，有跨版本警告。DEKP 使用经回放检查的 best.pt 和 ET_latent.joblib。历史预测未计入本轮实推。验证只说明调用和结果一致性，不能证明预测准确率提高。",
        "",
        "### 复跑",
        "",
        "```powershell",
        f"python -m tools.run_enzymind_p2 --mode fixed --run-id {out.name}",
        f"python -m tools.run_enzymind_p2 --mode workbench --run-id {out.name} --resume",
        "python -m unittest discover -s tests -p 'test_enzymind*.py'",
        "```",
        "",
    ]
    (out / "SUMMARY.md").write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print("Validated", len(fixed), "fixed and", len(work), "workbench positions", flush=True)
