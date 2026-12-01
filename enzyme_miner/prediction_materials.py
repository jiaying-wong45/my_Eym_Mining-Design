"""Collect prediction gaps and apply the structures supplied for those gaps."""

import re
from collections import Counter

from .activity import CHEBI_ID, chemical_record
from .pipeline import benchmark, order_screening_candidates, score
from .review import prediction_gaps


def prediction_material_requests(result):
    requests = []
    for step in result["steps"]:
        prediction = step.get("performance_prediction")
        if not prediction:
            continue
        attempted = set(prediction["models"]) | set(prediction["missing_models"])
        context = prediction.get("activity_context") or {}
        structures = [
            issue for issue in context.get("reactant_issues", ())
            if issue.get("reason") == "missing_structure" and "position" in issue
        ]
        for metric, reason, count in prediction_gaps(step, result["candidate_pool"][step["id"]]):
            if metric in attempted:
                requests.append({
                    "step": step["id"], "label": step["label"], "metric": metric,
                    "reason": reason, "count": count, "structures": structures if metric == "kcat" else [],
                })
    return requests


def structure_material(value, source, issue, sync):
    value = value.strip()
    source = source.strip()
    if match := CHEBI_ID.fullmatch(value):
        identifier = f"CHEBI:{match[1]}"
        if issue.get("chebi") and identifier != issue["chebi"]:
            raise ValueError(f"此反应物需要 {issue['chebi']} 对应的结构。")
        record = chemical_record(int(match[1]), sync)
        if not record or record.get("variable_polymer"):
            raise ValueError("该编号未取得确定的化学结构。可核对编号或提交有出处的 SMILES。")
        return {**record, "provided_by_user": True}

    if not source or len(source) > 500:
        raise ValueError("请填写 SMILES 的出处，最多 500 字符。")
    if not re.fullmatch(r"[A-Za-z0-9@+\-:\[\]().=#$/\\%]{1,4096}", value):
        raise ValueError("请提交单个完整的 SMILES 字符串。")
    closing = {"(": ")", "[": "]"}
    brackets = []
    for symbol in value:
        if symbol in closing:
            brackets.append(closing[symbol])
        elif symbol in ")]" and (not brackets or brackets.pop() != symbol):
            raise ValueError("SMILES 的括号不匹配。")
    if brackets:
        raise ValueError("SMILES 的括号不匹配。")
    try:
        from pysmiles import read_smiles
    except ImportError as error:
        raise ValueError("当前环境缺少本地 SMILES 解析器，可填写 ChEBI 编号。") from error
    try:
        molecule = read_smiles(value, strict=True)
        if not molecule or not all(atom.get("element") for _, atom in molecule.nodes(data=True)):
            raise ValueError("分子结构不完整")
    except (ValueError, IndexError, KeyError, TypeError) as error:
        raise ValueError("无法解析该 SMILES。请核对原始结构和完整性。") from error
    return {"name": issue["name"], "smiles": value, "source": source,
            "provided_by_user": True, "chebi": None}


def apply_prediction_materials(result, materials):
    from .models import predict_baselines

    applied = []
    for step in result["steps"]:
        step_id = step["id"]
        if not (supplied := materials.get(step_id)):
            continue
        prediction = step["performance_prediction"]
        activity = prediction["activity_context"]
        issues = []
        for issue in activity["reactant_issues"]:
            position = issue["position"]
            record = supplied.get(str(position))
            if issue["reason"] == "missing_structure" and record:
                activity["reactants"].append({**record, "position": position})
                applied.append({"step": step_id, "reactant": issue["name"], "source": record["source"]})
            else:
                issues.append(issue)
        activity["reactant_issues"] = issues
        activity["missing_reactants"] = [issue["name"] for issue in issues]
        activity["reactants"].sort(key=lambda row: row["position"])
        activity["substrate"] = ".".join(row["smiles"] for row in activity["reactants"]) if not issues else ""

        rows = result["candidate_pool"][step_id]
        for row in rows:
            row.get("prediction_missing_reasons", {}).pop("kcat", None)
        reasons = prediction["missing_reasons"]
        reasons.pop("kcat", None)
        used = predict_baselines(rows, {"kcat": result["weights"]["kcat"]}, activity=activity,
                                 missing_reasons=reasons)
        if "kcat" in used:
            prediction["models"] = list(dict.fromkeys([*prediction["models"], "kcat"]))
            prediction["missing_models"] = [metric for metric in prediction["missing_models"] if metric != "kcat"]
            result["applied_exploratory_models"].update(used)
        ordered = score(rows, result["weights"])
        order_screening_candidates(ordered, prediction, step.get("structure_search"), step.get("literature_site_screen"))
        for row in ordered:
            row.pop("rank", None)
        top = ordered[:result["limit"]]
        for rank, row in enumerate(top, 1):
            row["rank"] = rank
        step["candidates"] = top
        step["evidence_counts"] = dict(Counter(row["evidence"] for row in top))
        result["candidate_pool"][step_id] = ordered
    if applied:
        result["benchmark"] = benchmark(result["case"], result["steps"], result["candidate_pool"], result["limit"])
    return applied
