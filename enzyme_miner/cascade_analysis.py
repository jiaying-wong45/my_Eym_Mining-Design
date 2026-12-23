"""Orchestrate confirmed single-reaction analyses and rank cascade assemblies."""

from itertools import islice

from .checkpoints import Checkpoints, input_signature
from .reactions import ReactionDetailsRequired, equation_parts
from .review import SHARED_CARRIERS, prepare_ranking, ranked_combinations


def reaction_graph(steps):
    participants = [equation_parts(step.get("input_equation", step["equation"])) for step in steps]
    substrates = [{name for _, name in left} for left, _, _ in participants]
    products = [{name for _, name in right} for _, _, right in participants]
    links, recycling, regenerated = [], [], set()
    for start, step in enumerate(steps):
        for end, next_step in enumerate(steps):
            if start == end:
                continue
            shared = products[start] & substrates[end]
            if end == start + 1:
                shared |= set(next_step.get("input_intermediates", ()))
            if shared and (shared & SHARED_CARRIERS or end < start):
                recycled = shared if end < start else shared & SHARED_CARRIERS
                recycling.append({"from": step["id"], "to": next_step["id"], "compounds": sorted(recycled)})
                if end < start:
                    regenerated.add(step["id"])
            if start < end and (intermediates := shared - SHARED_CARRIERS):
                links.append({"from": step["label"], "to": next_step["label"],
                              "from_step": step["id"], "to_step": next_step["id"],
                              "intermediates": sorted(intermediates), "status": "中间体已匹配"})
    roles = {}
    for index, step in enumerate(steps):
        prior_inputs = set().union(*substrates[:index])
        if step["role"] == "auxiliary" or (step["id"] in regenerated
                and products[index] <= prior_inputs | SHARED_CARRIERS | {"nh4(+)", "ammonium", "ammonia", "h2o", "co2"}):
            roles[step["id"]] = "regeneration"
        else:
            roles[step["id"]] = step["role"]
    return links, recycling, roles


def connected_main_route(links, roles):
    main = {step for step, role in roles.items() if role != "regeneration"}
    if not main:
        return False
    reachable = {next(iter(main))}
    for _ in main:
        for link in links:
            pair = {link["from_step"], link["to_step"]}
            if pair <= main and pair & reachable:
                reachable.update(pair)
    return reachable == main


def extract_step(report, step):
    if mining := report.get("multichannel"):
        ranking = mining.get("overall_ranking") or mining.get("r7_ranking") or {}
        by_sequence = {row["sequence_id"]: row for row in mining["union"]}
        rows = []
        for entry in ranking.get("ranking", ()):
            candidate = by_sequence[entry["sequence_id"]]
            rows.append({**candidate, "performance": candidate.get("performance") or {},
                         "evidence": candidate.get("evidence") or "C",
                         "reason": candidate.get("reason") or "四通道检索，具体依据见候选证据。"})
        return {**step, "performance_prediction": mining.get("property_prediction"),
                "structure_search": mining.get("screening", {}), "cascade_engine": "multichannel",
                "cascade_provisional": not mining.get("complete")}, rows
    (analyzed,) = report["steps"]
    return {**analyzed, **step, "cascade_engine": "analysis"}, report["candidate_pool"][analyzed["id"]]


def run_cascade(plan, request, weights, limit, pending, analyze, *, emit=None, checkpoints=None):
    case, parsed_steps, route = plan
    links, recycling, roles = reaction_graph(parsed_steps)
    pending = list(pending)
    pending_ids = {row["step"] for row in pending}
    steps, pool = [], {}
    for step in parsed_steps:
        step_id = step["id"]
        if emit:
            emit("cascade_step", "working", step=step_id, label=step["label"])
        if step_id in pending_ids:
            detail, rows, status = step, [], "pending"
        elif step["role"] == "chemical":
            detail, rows, status = step, [], "chemical"
        else:
            try:
                detail, rows = extract_step(analyze(step), step)
                status = ("partial" if detail.get("cascade_provisional") else "ready") if rows else "empty"
            except ReactionDetailsRequired as error:
                pending.extend({**item, "step": step_id, "cascade_step": True} for item in error.steps)
                detail, rows, status = step, [], "pending"
            except OSError as error:
                pending.append({"step": step_id, "label": step["label"], "equation": step["equation"],
                                "choices": (), "issue": f"本步检索暂未完成，可重新核对。{error}",
                                "cascade_step": True})
                detail, rows, status = step, [], "pending"
        detail = {**detail, "cascade_role": roles[step_id], "cascade_status": status, "candidates": rows}
        steps.append(detail)
        pool[step_id] = rows
        if emit:
            emit("cascade_step", status, step=step_id, label=step["label"], candidate_count=len(rows))

    connected = connected_main_route(links, roles)
    result = {"workflow": "cascade", "case": case, "route_source": route, "target_reaction": request,
              "steps": steps, "candidate_pool": pool, "compatibility": None, "weights": weights,
              "cascade": {"pending_reactions": pending, "connections": links, "recycling": recycling,
                          "main_route_connected": connected, "common_conditions": "unverified"}}
    ranking = prepare_ranking(result, weights)
    ranking.update(objective="bottleneck", top_k=limit)
    if pending or not connected:
        ranking.update(count=0, top_combinations=[])
    else:
        ranking["top_combinations"] = list(islice(ranked_combinations(
            [group["members"] for group in ranking["groups"]], bottleneck=True), limit))
    result["combination_ranking"] = ranking
    if checkpoints is not None:
        checkpoints.save("cascade_result", result)
    return result


def step_checkpoint(checkpoints, step, options):
    if checkpoints is None:
        return None
    root = checkpoints.directory
    # Workbench input confirmations change the run signature, but keep the same task.
    base = root.parent if root.parent.name == "stages" else root
    signature = input_signature([step, options])
    return Checkpoints(base / "cascade_steps" / signature)
