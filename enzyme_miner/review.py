"""Rank combinations without discarding candidate options or expanding large products."""

import heapq
import math
from collections import Counter

from .activity import activity_missing_message
from .pipeline import CURRENCY
from .reactions import normalize
from .residues import residue_gate_priority, site_ranking_signals
from .structures import MIN_COVERAGE, MIN_TM_SCORE

METRICS = ("kcat", "solubility", "tm", "source", "structure")
SITE_EVIDENCE_FACTOR = 0.1
METRIC_LABELS = {"kcat": "活性", "solubility": "可溶性", "tm": "热稳定性", "source": "来源证据", "structure": "结构比对"}
PERFORMANCE_UNITS = {"kcat": " s⁻¹", "solubility": "", "tm": " °C"}
SOURCE_EVIDENCE = {"A": 1.0, "B": 2 / 3, "C": 1 / 3}
REACTION_EVIDENCE_LABELS = {
    "A": "目标反应有直接实验依据",
    "B": "有审核注释或近缘反应依据",
    "C": "目标反应待核验",
}

SHARED_CARRIERS = {normalize(name) for name in CURRENCY} | {
    "o2", "nad(+)", "nadh", "nadp(+)", "nadph", "nad(1-)", "nadh(2-)",
    "nadp(3-)", "nadph(4-)", "coenzyme a(4-)", "atp(4-)", "adp(3-)",
}


def reaction_links(result):
    if result.get("workflow") == "cascade":
        return result["cascade"]["connections"]
    steps = {step["id"]: step for step in result["steps"] if step["role"] != "auxiliary"}
    if result.get("compatibility"):
        links = {}
        for link in result["compatibility"]["links"]:
            source, target = link["from"], link["to"]
            if source in steps and target in steps and normalize(link["metabolite"]) not in SHARED_CARRIERS:
                links.setdefault((source, target), set()).add(link["metabolite"])
        return [
            {"from": steps[source]["label"], "to": steps[target]["label"],
             "intermediates": sorted(compounds), "status": "方程式中间体已匹配"}
            for (source, target), compounds in links.items()
        ]

    connections = []
    ordered = list(steps.values())
    for previous, following in zip(ordered, ordered[1:]):
        intermediates = following.get("input_intermediates", ())
        if "input_intermediates" not in following and not any(
            step.get("resolution_error") or step.get("seed_recoverable") for step in (previous, following)
        ):
            products = {normalize(name) for name in previous["parsed"]["products"]}
            substrates = {normalize(name) for name in following["parsed"]["reactants"]}
            intermediates = (products & substrates) - SHARED_CARRIERS
        connections.append({
            "from": previous["label"], "to": following["label"], "intermediates": sorted(intermediates),
            "status": "方程式中间体已匹配" if intermediates else "中间体衔接待核对",
        })
    return connections


def performance_ranges(rows):
    values = {}
    for metric in METRICS[:3]:
        raw = [row.get("performance", {}).get(metric) for row in rows]
        values[metric] = [value if isinstance(value, (float, int)) and math.isfinite(value) else None for value in raw]
    limits = {metric: (min(known), max(known)) for metric, scores in values.items()
              if (known := [value for value in scores if value is not None])}
    return values, limits


def rank_group(rows, weights):
    values, limits = performance_ranges(rows)
    members = []
    for index, row in enumerate(rows):
        axis_scores = dict.fromkeys(METRICS)
        for metric, (low, high) in limits.items():
            if (value := values[metric][index]) is not None:
                axis_scores[metric] = (value - low) / (high - low) if high > low else 0.5
        axis_scores["source"] = SOURCE_EVIDENCE.get(row["evidence"])
        alignment = row.get("structure_alignment") or {}
        if (alignment.get("eligible") and not alignment.get("shared_template")
                and not alignment.get("template_dependent")):
            axis_scores["structure"] = alignment["tm_score"]
        known = {metric: value for metric, value in axis_scores.items() if value is not None}
        base_score = sum(weights[metric] * value for metric, value in known.items())
        site_adjustment = SITE_EVIDENCE_FACTOR * sum(
            weights[metric] * direction for metric, direction in site_ranking_signals(row).items()
        )
        score = min(1.0, max(0.0, base_score + site_adjustment))
        members.append({
            "accession": row["accession"], "scores": axis_scores,
            "score": score, "site_adjustment": score - base_score,
            "coverage": sum(weights[metric] for metric in known),
        })
    return sorted(members, key=lambda member: (-member["score"], -member["coverage"], member["accession"]))


def prepare_ranking(result, requested_weights=None):
    weights = {metric: (requested_weights or {}).get(metric, 1.0) for metric in METRICS}
    total = sum(weights.values())
    weights = {metric: weight / total for metric, weight in weights.items()}
    eligible_steps = [step for step in result["steps"] if step["role"] != "chemical"]
    pool = result["candidate_pool"]
    groups = []
    excluded_by_sites = {}
    for step in eligible_steps:
        step_id = step["id"]
        rows = []
        for row in pool[step_id]:
            if residue_gate_priority(row) == 2:
                excluded_by_sites.setdefault(step_id, []).append(row["accession"])
            else:
                rows.append(row)
        seeds = step.get("seed_mining", {}).get("seeds", [])
        if len(eligible_steps) == 1 and len(seeds) == 2 and seeds[0]["accession"] != seeds[1]["accession"]:
            for index, seed in enumerate(seeds, 1):
                subset = [row for row in rows if row["seed_alignment"]["seed_accession"] == seed["accession"]]
                groups.append({"step": step["id"], "label": f"参考组 {index} · {seed['name']}",
                               "members": rank_group(subset, weights)})
        else:
            groups.append({"step": step["id"], "label": step["label"], "members": rank_group(rows, weights)})
    return {
        "groups": groups, "weights": weights, "links": reaction_links(result),
        "count": combination_count([group["members"] for group in groups]),
        "same_reaction": len(groups) > len(eligible_steps),
        "excluded_by_sites": excluded_by_sites,
    }


def participating_sites(result):
    ranking = result["combination_ranking"]
    ranked = {}
    for group in ranking["groups"]:
        ranked.setdefault(group["step"], {}).update(
            (member["accession"], member) for member in group["members"]
        )
    applied = {}
    for step, pool in result["candidate_pool"].items():
        members = ranked.get(step, {})
        excluded = set(ranking.get("excluded_by_sites", {}).get(step, ()))
        sites = set()
        for row in pool:
            if not (screen := row.get("residue_screen")):
                continue
            accession = row["accession"]
            signals = site_ranking_signals(row) if members.get(accession, {}).get("site_adjustment") else {}
            for site in screen.get("sites", ()):
                status = site.get("structure", {}).get("status")
                metric = site.get("metric")
                used_for_order = site["mode"] == "prioritize" and (
                    (status == "matched" and signals.get(metric) == 1)
                    or (status == "caution" and signals.get(metric) == -1)
                )
                used_for_filter = site["mode"] == "retain" and (
                    (status == "matched" and screen.get("review") == "matched" and accession in members)
                    or (status == "different" and accession in excluded)
                )
                if used_for_order or used_for_filter:
                    sites.add((screen["seed_accession"], site["position"], site["reference"], metric or ""))
        applied[step] = sorted(sites)
    return applied


def coverage_counts(result):
    ranked = {}
    for group in result["combination_ranking"]["groups"]:
        ranked.setdefault(group["step"], {}).update({row["accession"]: row["scores"] for row in group["members"]})
    for step in result["steps"]:
        if not (pool := result["candidate_pool"].get(step["id"])):
            continue
        scores = ranked.get(step["id"], {})
        yield step, {
            "total": len(pool),
            "activity": sum(scores.get(row["accession"], {}).get("kcat") is not None for row in pool),
            "coordinates": sum(bool(row.get("coordinate_source") or
                                    (row.get("structure_alignment") or {}).get("candidate_structure")) for row in pool),
            "compared": sum((row.get("structure_alignment") or {}).get("tm_score") is not None for row in pool),
            "alignment": sum(scores.get(row["accession"], {}).get("structure") is not None for row in pool),
        }


def predicted_value(protein, metric):
    evidence = (protein.get("performance_evidence") or {}).get(metric) or {}
    value = protein.get("performance", {}).get(metric)
    if evidence.get("origin") == "exploratory_baseline" and isinstance(value, (float, int)) and math.isfinite(value):
        return value
    return None


def prediction_missing_reason(step, protein, metric):
    if reason := (protein.get("prediction_missing_reasons") or {}).get(metric):
        return reason
    prediction = step.get("performance_prediction") or {}
    if reason := (prediction.get("missing_reasons") or {}).get(metric):
        return reason
    if metric == "kcat" and (context := prediction.get("activity_context")) and not context.get("substrate"):
        return activity_missing_message(context, step.get("equation", ""))
    if protein.get("performance", {}).get(metric) is not None:
        return "本次只有可用实测值，预测列显示模型结果"
    if not prediction:
        return "本次未运行性能预测"
    if metric in prediction.get("missing_models", ()):
        return "本次记录了该指标缺失，历史记录未保存具体故障原因"
    if metric not in prediction.get("models", ()):
        return "本次未运行该指标的预测"
    return "该候选酶无可用模型数值，历史记录未保存具体故障原因"


def prediction_gaps(step, proteins):
    for metric in METRICS[:3]:
        counts = Counter(prediction_missing_reason(step, protein, metric)
                         for protein in proteins if predicted_value(protein, metric) is None)
        for reason, count in counts.items():
            yield metric, reason, count


def combination_count(pools):
    return math.prod(map(len, pools)) if pools else 0


def group_score_ranges(ranking, proteins_by_group):
    return [
        performance_ranges([proteins[member["accession"]] for member in group["members"]])[1]
        for group, proteins in zip(ranking["groups"], proteins_by_group, strict=True)
    ]


def performance_explanation(protein, metric, score, ranges):
    if score is None:
        return "待补", "当前记录缺少可用于评分的数值。"
    value = protein["performance"][metric]
    unit = PERFORMANCE_UNITS[metric]
    raw = f"{value:.5g}{unit}"
    evidence = protein.get("performance_evidence", {}).get(metric) or {}
    origin = "当前记录"
    if evidence.get("origin") == "exploratory_baseline":
        origin = "模型预测"
    elif assay := evidence.get("assay"):
        origin = f"实测批次「{assay}」"
    reason = f"{origin}给出 {raw}。"
    if host := evidence.get("expression_host"):
        fallback = "，使用后备模型" if evidence.get("fallback") else ""
        reason += f"表达宿主为 {host}{fallback}。"
    if source := evidence.get("source"):
        reason += f"实测来源为 {source}。"
    if metric not in ranges:
        return raw, reason
    low, high = ranges[metric]
    if low == high:
        reason += f"本组该项可用数值均为 {low:.5g}{unit}，按规则计 0.5。"
    else:
        reason += f"本组范围 {low:.5g}–{high:.5g}{unit}，按（该值 − 组内最低值）÷（最高值 − 最低值）归一化。"
    return raw, reason


def structure_explanation(protein, score):
    alignment = protein.get("structure_alignment")
    if not alignment:
        if protein.get("structure_status") == "reference":
            return "本组结构参考", "本记录用作结构参考，当前缺少可计分的独立比对。"
        if protein.get("coordinate_source"):
            return "已有坐标", "当前缺少可用于计分的结构比对。"
        return "待补", "当前缺少可用于计分的结构比对。"
    raw = f"{'局部 ' if alignment.get('partial') else ''}TM-score {alignment['tm_score']:.5f}"
    reason = f"与参考酶 {alignment.get('reference_accession') or '本步参考'} 的结构叠合得出。"
    if source := (alignment.get("candidate_structure") or {}).get("type"):
        reason += f"候选坐标来自 {source}。"
    if alignment.get("reference_coverage") is not None and alignment.get("candidate_coverage") is not None:
        reason += f"参考和候选覆盖率分别为 {alignment['reference_coverage']:.1%}、{alignment['candidate_coverage']:.1%}。"
    threshold = f"较小的归一化 TM-score ≥ {MIN_TM_SCORE:.2f}，且两端覆盖率均 ≥ {MIN_COVERAGE:.0%}"
    if score is not None:
        reason += f"达到计分条件（{threshold}），采用较小的 TM-score。"
    elif alignment.get("partial"):
        reason += "局部片段比对仅供参考，覆盖率按各自的完整序列计算。"
    elif alignment.get("template_dependent"):
        reason += "坐标依赖模板重建，比对分仅供参考。"
    elif alignment.get("shared_template"):
        reason += "候选和参考共享模板，比对分仅供参考。"
    else:
        reason += f"整体结构比对未达到计分条件（{threshold}）。"
    return raw, reason


def member_score_details(ranking, combination, proteins, ranges):
    size = len(proteins)
    details = []
    for group, member, protein, bounds in zip(ranking["groups"], combination["members"], proteins, ranges, strict=True):
        metrics = {}
        for metric in METRICS:
            value = member["scores"][metric]
            weight = ranking["weights"][metric]
            if metric == "structure":
                raw, reason = structure_explanation(protein, value)
            elif metric == "source":
                grade = protein["evidence"]
                raw = f"{grade} 级"
                reason = (protein.get("reason") or "采用本步骤的来源证据分级").rstrip("。") + "。"
                if value is not None:
                    reason += f"等级 {grade} 按规则计 {value:.4f}。"
            else:
                raw, reason = performance_explanation(protein, metric, value, bounds)
            metrics[metric] = {
                "label": METRIC_LABELS[metric], "raw": raw, "normalized": value, "weight": weight,
                "points": None if value is None else 100 * weight * value / size,
                "reason": reason,
            }
        details.append({
            "group": group["label"], "accession": member["accession"], "name": protein.get("name"),
            "metrics": metrics, "points": 100 * member["score"] / size,
            "site_points": 100 * member.get("site_adjustment", 0.0) / size,
        })
    return details


def explain_metric_points(metric):
    score = metric["normalized"]
    if score is None:
        detail = "未计入组合分"
    else:
        detail = f"计分值 {score:.4f}，权重 {metric['weight']:.1%}，贡献 {metric['points']:.3f} 分"
    return f"{metric['label']}（{detail}）。{metric['reason']}"


def explain_combination(ranking, combination, proteins, compatibility=None, *, ranges=None):
    """Explain pathway connections and the contributors to the existing score."""
    size = len(proteins)
    members = member_score_details(ranking, combination, proteins, ranges if ranges is not None else [{}] * size)
    matched = [link for link in ranking["links"] if link["intermediates"]]
    intermediates = list(dict.fromkeys(name for link in matched for name in link["intermediates"]))
    if ranking["same_reaction"]:
        connection_summary = "同一反应的两组候选对照"
        connections = ["两个成员分别代表同一反应的两个参考酶组，可对照它们的证据和性能分项。"]
    elif size == 1:
        connection_summary = "单步反应候选"
        connections = []
    else:
        connection_summary = f"经{'、'.join(intermediates)}衔接" if matched else "中间体衔接待核对"
        assigned = {member["group"]: f"{member['group']}（{member['accession']}）" for member in members}
        connections = [
            f"{assigned.get(link['from'], link['from'])}所对应方程式的产物"
            f"与{assigned.get(link['to'], link['to'])}的底物匹配，共享{'、'.join(link['intermediates'])}。"
            if link["intermediates"] else f"{link['from']}到{link['to']}的中间体衔接待核对。"
            for link in ranking["links"]
        ] or ["当前反应记录尚未确认成员之间的中间体衔接。"]

    contributions = []
    for metric in METRICS:
        covered = []
        missing = []
        for member in members:
            points = member["metrics"][metric]["points"]
            if points is None:
                missing.append(member["accession"])
            else:
                covered.append(points)
        contributions.append({
            "label": METRIC_LABELS[metric],
            "points": sum(covered),
            "covered": len(covered),
            "missing": missing,
        })
    summary = connection_summary + "。"
    summary += "综合分由 " + "、".join(f"{member['accession']} 贡献 {member['points']:.2f} 分" for member in members) + "。"
    largest = sorted(zip(METRICS, contributions, strict=True), key=lambda item: item[1]["points"], reverse=True)[:2]
    for metric, item in largest:
        if item["points"] > 0:
            shares = "、".join(f"{member['accession']} {member['metrics'][metric]['points']:.2f} 分"
                              for member in members if (member["metrics"][metric]["points"] or 0) > 0)
            summary += f"{item['label']}共 {item['points']:.2f} 分，其中 {shares}。"
    if any(item["missing"] for item in contributions):
        summary += "存在评分缺项。"
    site_effects = [member for member in members if member["site_points"]]
    if site_effects:
        summary += "结构复核后的关键位点也参与排序。"
        affected = {member["accession"] for member in site_effects}
        contributions.append({
            "label": "关键位点证据", "points": sum(member["site_points"] for member in site_effects),
            "covered": len(site_effects),
            "missing": [member["accession"] for member in members if member["accession"] not in affected],
        })

    exact = sum(bool(protein.get("exact_reaction_annotation")) for protein in proteins)
    evidence = f"{exact}/{size} 个成员有匹配的目标反应注释。"
    limits = []
    if size > 1 and not ranking["same_reaction"]:
        route = compatibility or {}
        if names := list(dict.fromkeys(item["metabolite"] for item in route.get("unavailable_reactants", ()))):
            limits.append(f"路线仍需核对{'、'.join(names)}的供给。")
        comparisons = [item["status"] for protein in proteins for item in protein.get("stage_optimum_alignment", ())]
        outside = comparisons.count("outside_reported_optimum")
        within = comparisons.count("within_reported_optimum")
        if outside or within:
            limits.append(f"已有 {within} 项阶段条件落在成员文献最适范围内，{outside} 项超出该范围。")
        limits.append("组合的共同运行条件及联合转化表现待验证。")
    return {"summary": summary, "connections": connections, "evidence": evidence, "limits": limits,
            "contributions": contributions, "members": members}


def combination_row(members, score, coverage, *, weakest=None):
    """Build a result row from scores summed in stage order."""
    size = len(members)
    scores = {}
    for metric in METRICS:
        values = [member["scores"][metric] for member in members]
        scores[metric] = sum(values) / size if all(value is not None for value in values) else None
    result = {"accessions": tuple(member["accession"] for member in members), "members": members,
              "score": score / size, "coverage": coverage / size, "scores": scores}
    if weakest is not None:
        result["bottleneck_score"] = weakest
        result["bottleneck_members"] = [index for index, member in enumerate(members) if member["score"] == weakest]
    return result


def ranked_combinations(pools, *, bottleneck=False):
    """Visit the product in descending score using a heap of neighboring positions."""
    if not combination_count(pools):
        return
    size = len(pools)

    def priority(positions):
        members = [pool[index] for pool, index in zip(pools, positions, strict=True)]
        weakest = min(member["score"] for member in members)
        return (-weakest if bottleneck else 0, -sum(member["score"] for member in members),
                -sum(member["coverage"] for member in members), positions)

    start = (0,) * size
    queue = [priority(start)]
    visited = {start}
    while queue:
        weakest, score, coverage, positions = heapq.heappop(queue)
        members = [pool[index] for pool, index in zip(pools, positions, strict=True)]
        yield combination_row(members, -score, -coverage, weakest=-weakest if bottleneck else None)
        for axis, index in enumerate(positions):
            if index + 1 >= len(pools[axis]):
                continue
            neighbor = (*positions[:axis], index + 1, *positions[axis + 1:])
            if neighbor not in visited:
                visited.add(neighbor)
                heapq.heappush(queue, priority(neighbor))
