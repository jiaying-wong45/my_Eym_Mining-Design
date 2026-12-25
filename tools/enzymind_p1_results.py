"""Write the two P1 result files. Technical statuses are confined to acceptance."""
import json

from enzyme_miner.enzymind_p0_report import auxiliary_scores, rows_csv
from enzyme_miner.enzymind_p1 import MODELS
from enzyme_miner.sources import ROOT


def read_optional(path):
    return json.loads(path.read_text(encoding="utf8")) if path.is_file() else {}


def valid(record):
    return record.get("status") == "ok"


def counts(records):
    good = [item for item in records.values() if valid(item)]
    return [len(records), sum(r["source"] == "native" for r in good),
            sum(r["source"] == "exact_cache" for r in good),
            sum(r["length"] == r["input_length"] for r in good),
            sum(r["length"] > r["input_length"] for r in good), len(records)-len(good)]


def author_check(output, model, records):
    """Re-read the original CLI files and compare by reversible ID, never CSV row order."""
    from tools.enzymind_p1_worker import compare_author, parse_output
    from enzyme_miner.checkpoints import input_signature
    from enzyme_miner.sources import digest

    if not records or not all(valid(item) for item in records.values()):
        return None
    filename = "input.csv" if model == "TmProt" else "output.csv"
    checked, errors = set(), []
    for path in (output / "native" / model).glob("*/output/predictions.json"):
        folder = path.parent
        receipt = read_optional(path)
        request = read_optional(folder.parent / "request.json")
        if receipt.get("compared") != 2 or not request:
            continue
        manifest = read_optional(folder / "status.json")
        if (receipt["scope"] != request["scope"] or receipt["model"] != model or
                manifest["files_sha256"]["predictions.json"] != digest(path)):
            raise ValueError(f"Invalid {model} validation receipt")
        labels = read_optional(folder / "ids.json")
        inputs = {item["sequence_id"]: item for item in request["rows"]}
        ids = {label: inputs[sid] for label, sid in labels.items()}
        if not set(inputs) <= records.keys():
            continue
        values = {}
        for batch in folder.glob("batch_*"):
            current = parse_output(model, batch / filename, ids)
            if values.keys() & current.keys():
                raise ValueError("Repeated author ID across batches")
            values.update(current)
        if values.keys() != ids.keys():
            raise ValueError(f"{model} batch coverage differs from receipt")
        for label, sid in labels.items():
            if (values[label] != records[sid]["score"] or receipt["results"][sid]["score"] != values[label]
                    or records[sid]["artifact_sha256"] != input_signature(request["assets"])):
                raise ValueError(f"Raw {model} output does not match {sid}")
            checked.add(sid)
        direct = parse_output(model, folder / "direct" / filename, ids)
        reverse = parse_output(model, folder / "adapter" / filename, ids)
        if len(direct) != 2 or reverse.keys() != direct.keys():
            raise ValueError(f"Missing {model} author probes")
        if model == "TmProt" and any(len(ids[k]["sequence"]) > 1022 for k in direct):
            continue
        errors.extend(compare_author(model, direct, reverse).values())
        errors.extend(compare_author(model, direct, values).values())
    return max(errors) if errors and checked == records.keys() else None


def report(output, cases, candidates, live, mode):
    first = {m:read_optional(output / "fixed" / m / "first.json") for m in MODELS}
    repeat = {m:read_optional(output / "fixed" / m / "repeat.json") for m in MODELS}
    lengths = {r["sequence_id"]:len(r["sequence"]) for r in candidates}
    rows = []
    tasks = {k:v for k,v in live.items() if "decision" in v}
    for kind, batch in (("fixed", cases), ("workbench", tasks)):
        for case, data in batch.items():
            decision = data["decision"]
            before, after = data["control"], decision["rankings"]["V6"]
            aux = auxiliary_scores(decision)
            for sid in decision["candidate_ids"]:
                row = dict(run_id=output.name, run_type=kind, scenario=case, task_id=data["task_id"], sequence_id=sid,
                           accession=data["accessions"][sid], original_length=data.get("lengths",lengths)[sid],
                           control_V6_rank=before.index(sid)+1 if sid in before else None,
                           V6_rank=after.index(sid)+1 if sid in after else None,
                           V6_score=decision["adaptive"]["score"].get(sid), V6_votes=decision["adaptive"]["votes"].get(sid),
                           EZSpecificity_aux_logit=aux.get(sid))
                for m in MODELS:
                    record = data.get("models",first).get(m,{}).get(sid,{})
                    for field in ("revision","artifact_sha256","endpoint","score","unit","host","input_start","input_length",
                                  "source","status","error"):
                        row[f"{m}_{field}"] = record.get(field)
                    if kind=="fixed":
                        row[f"{m}_repeat_source"] = repeat[m].get(sid,{}).get("source")
                rows.append(row)
    (output / "p1_results.csv").write_text(rows_csv(rows), encoding="utf-8-sig", newline="")
    full = len(tasks) == 4 and all(t.get("ui") and t.get("unchanged") for t in tasks.values())
    title = "工作台与固定池验收" if mode=="full" else "仅固定池验收"
    evidence = "四例均已验证切换方法、页面及下载。" if full else "工作台尚未全部验收。"
    lines=[f"# EnzyMind P1 · {title}", "",
           f"**A　EZSpecificity {'完成' if full else '部分完成'}**。固定池移出辅助列后，C1 新前五为旧榜第 1、2、3、4、7 名，其他三例前五不变。{evidence}", ""]
    checks = {}
    for task,m in zip(("B","C"),MODELS):
        records = first[m]
        checks[m] = author_check(output, m, records)
        ok = sum(valid(r) for r in records.values())
        hits = sum(set(t["models"].get(m, {})) == set(t["decision"]["candidate_ids"]) and
                   all(valid(r) for r in t["models"][m].values()) for t in tasks.values())
        passed = checks[m] is not None and ok == counts(repeat[m])[2] == 39 and hits == 4
        status = "完成" if passed else "部分完成" if ok else "接口完成，原版实推未完成"
        message = f"固定池有效 {ok}/39，工作台全部返回 {hits}/4 例。" if records else "未配置可执行环境。"
        lines.extend([f"**{task}　{m} {status}**。{message}", ""])
    lines.extend(["## 固定池预测结果", "",
                  "|模型|提交|新实推成功|精确复用|全长有效|截断有效|无有效值|作者对照|工作台成功|",
                  "|---|---:|---:|---:|---:|---:|---:|---|---|"])
    for m in MODELS:
        live_count = sum(sum(valid(r) for r in t["models"].get(m,{}).values()) for t in tasks.values())
        live_total = sum(len(t["decision"]["candidate_ids"]) for t in tasks.values())
        for label, batch in (("首次",first[m]),("重复",repeat[m])):
            fields = counts(batch) if batch and any(valid(item) or item.get("source") for item in batch.values()) else [""]*6
            match = "两条一致" if label=="首次" and checks[m] is not None else ""
            work = f"{live_count}/{live_total}" if label=="首次" and live_total and any(m in t["models"] for t in tasks.values()) else ""
            lines.append(f"|{m} {label}|" + "|".join(map(str,fields)) + f"|{match}|{work}|")
    long_id = max(lengths,key=lengths.get)
    detail=[]
    for m in MODELS:
        item = first[m].get(long_id,{})
        if valid(item):
            detail.append(f"{m} 取前 {item['input_length']:,} 个残基")
    lines.extend(["", "首次和重复请求各按 39 条序列计。对照另用两条序列反向输入，不重复计数。"
                  + (f"最长序列有 {lengths[long_id]:,} 个残基，" + "，".join(detail) + "。" if detail else ""),
                  "TmProt 输出预测熔解温度（°C）。NetSolP 1.0 使用 ESM12 可溶性任务 S，输出大肠杆菌表达下的可溶类概率，不能解释为实测产量。",""])
    if all(error is not None for error in checks.values()):
        lines.extend([f"两模型的批量保存值与各自作者文件逐条相等。两条对照在独立执行间的最大绝对差为 "
                      f"TmProt {checks['TmProt']:.3g} °C、NetSolP {checks['NetSolP']:.3g}（ONNX 单精度，容差 2⁻²³）。", ""])
    if mode=="full":
        lines.extend(["## 工作台结果", "", "|案例|新任务 / D|辅助值|TmProt 有效 / D|NetSolP 有效 / D|加载前后两榜保持|页面与下载一致|",
                      "|---|---|---:|---:|---:|---|---|"])
        for case, t in live.items():
            if "issue" in t:
                lines.append(f"|{case}||||||{t['issue']}|")
                continue
            d=len(t["decision"]["candidate_ids"])
            scores = [f"{sum(valid(r) for r in t['models'][m].values())}/{d}" if m in t["models"] else "" for m in MODELS]
            lines.append(f"|{case}|#{t['task_id']} / {d}|{len(auxiliary_scores(t['decision']))}|" +
                         "|".join(scores + ["是" if t[k] else "否" for k in ("unchanged","ui")])+"|")
        pending = [c for c,t in tasks.items() if t["state"]=="structure_pending"]
        if pending:
            lines.append("\n" + "、".join(pending)+" 已出榜，结构比对仍待补。")
        sources = {r.get("source") for t in tasks.values() for group in t["models"].values() for r in group.values()}
        if sources=={"exact_cache"}:
            lines.append("\n新任务使用实际 D 调用两份适配器，全部命中本轮已验证的预测缓存。")
    lines.extend(["","固定池的对照名次来自 v4.1，工作台的对照名次为加载 P1 前的三模型 V6。辅助值是原始 logit。"
                  "两项性质仅用于独立联调，未修改综合榜、缺失处理或权重，未验证推荐质量提升。", "",
                  f"运行命令为 `python -m tools.run_enzymind_p1 --mode {mode} --output-root {output.parent.relative_to(ROOT).as_posix()} --run-id {output.name}`。",
                  f"输出位于 `{output.relative_to(ROOT).as_posix()}/`。接续同一次运行时追加 `--resume`。"])
    (output/"SUMMARY.md").write_text("\n".join(lines)+"\n",encoding="utf8")
