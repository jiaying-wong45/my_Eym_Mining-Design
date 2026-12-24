"""Orchestrate confirmed single-reaction analyses and rank cascade assemblies."""

from collections import Counter
from itertools import islice
from math import isfinite

from .benchmarks import fingerprint
from .checkpoints import Checkpoints, input_signature
from .pipeline import literature_proteins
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


def keep_literature_references(rows, step, species="", predictions=()):
    """Keep exact experimental references in the combination pool, once per sequence."""
    references = {fingerprint(row["sequence"]): row for row in literature_proteins(step, species)
                  if row["evidence"] == "A" and row.get("literature_source")}
    if not references:
        return rows
    inferred = {row["sequence_id"]: row for row in predictions if row.get("sequence_id")}
    kept, matched = [], set()
    for row in rows:
        sequence_id = fingerprint(row["sequence"]) if row.get("sequence") else row.get("sequence_id")
        if sequence_id not in references:
            kept.append(row)
            continue
        if sequence_id not in matched:
            reference = references[sequence_id]
            kept.append({**reference, **row, "sequence_id": sequence_id, "evidence": "A",
                         "literature_source": reference["literature_source"],
                         "reason": reference["reason"],
                         "literature_reference_accession": reference["accession"],
                         "cascade_candidate_source": "literature_reference"})
            matched.add(sequence_id)
    for sequence_id, reference in references.items():
        if sequence_id in matched:
            continue
        prediction = inferred.get(sequence_id, {})
        properties = {key: prediction[key] for key in ("performance", "performance_evidence", "prediction_status",
                                                     "prediction_missing_reasons", "prediction_risks") if key in prediction}
        kept.append({**reference, **properties, "sequence_id": sequence_id,
                     "literature_reference_accession": reference["accession"],
                     "cascade_candidate_source": "literature_reference"})
    return kept


def literature_sequence_ids(step, species):
    return {fingerprint(row["sequence"]) for row in literature_proteins(step, species)
            if row["evidence"] == "A" and row.get("literature_source")}


def complete_cascade_structures(detail, rows, examples, *, online=False, work=None, progress=None):
    """Recheck all unresolved structures in saved steps, preserving completed alignments."""
    from .mining_evaluation import STRUCTURE_FIELDS, compare_candidate_structures
    from .structures import STRUCTURE_POLICY_VERSION, independent_structure_score

    def completed_alignment(row):
        alignment = row.get("structure_alignment") or {}
        if not alignment.get("reference_accession"):
            return False
        metrics = (alignment.get(key) for key in ("tm_score", "reference_coverage", "candidate_coverage"))
        return all(isinstance(value, (int, float)) and isfinite(value) and 0 <= value <= 1 for value in metrics)

    previous = detail.get("structure_search") or {}
    without_reference = previous.get("status") in {None, "no_reference", "no_reference_structure", "aligner_unavailable", "failed"}
    reused_step = "cascade_reused_from" in detail or "cascade_refreshed_from" in detail
    retry_missing = reused_step or (without_reference and previous.get("policy_version") != STRUCTURE_POLICY_VERSION)
    targets = [dict(row) for row in rows if row.get("sequence") and not completed_alignment(row)
               and not (row.get("structure_status") == "reference" and row.get("coordinate_source"))
               and (retry_missing or row.get("structure_alignment") or row.get("structure_status") in {None, "not_aligned"})]
    if not targets:
        return detail, rows

    try:
        identity = input_signature([STRUCTURE_POLICY_VERSION, online, examples, targets]) if work is not None else None
        saved = work.load("structure_pass", identity=identity) if work is not None else None
        if saved is None:
            evidence = compare_candidate_structures(targets, examples, online=online, checkpoints=work, progress=progress)
            if work is not None:
                values = [{key: row[key] for key in STRUCTURE_FIELDS if key in row} for row in targets]
                work.save("structure_pass", {"evidence": evidence, "rows": values}, identity=identity)
        else:
            evidence = saved["evidence"]
            for row, fields in zip(targets, saved["rows"], strict=True):
                for key in STRUCTURE_FIELDS:
                    row.pop(key, None)
                row.update(fields)
    except (OSError, ValueError, TypeError, KeyError) as error:
        evidence = {"status": "failed", "reason": str(error)}
        for row in targets:
            row.setdefault("structure_status", "structure_lookup_failed")
    updated = {fingerprint(row["sequence"]): row for row in targets}
    rows = [updated.get(fingerprint(row["sequence"]), row) if row.get("sequence") else row for row in rows]
    status = Counter(row.get("structure_status") or "not_aligned" for row in rows)
    had_alignments = any(completed_alignment(row) for row in rows)
    evidence.update(statuses=dict(status), candidates=len(rows), candidates_with_coordinates=sum(
        bool(row.get("coordinate_source") or row.get("structure_alignment")) for row in rows),
        compared_count=sum(completed_alignment(row) for row in rows),
        independent_alignments=sum(completed_alignment(row) and independent_structure_score(row["structure_alignment"]) is not None
                                   for row in rows))
    if previous.get("references"):
        known = {item["accession"]: item for item in previous["references"]}
        known.update((item["accession"], item) for item in evidence.get("references", ()))
        evidence["references"] = list(known.values())
    if previous.get("structure_gaps"):
        checked_accessions = {alias for row in targets for alias in (
            row["accession"], f"{row['accession']}.{fingerprint(row['sequence'])[:12]}",
            f"{row['accession']}.{fingerprint(row['sequence'])[:16]}")}
        unchanged = [item for item in previous["structure_gaps"] if item["accession"] not in checked_accessions]
        evidence["structure_gaps"] = [*unchanged, *evidence.get("structure_gaps", ())]
    attempt_status = evidence["status"]
    if not without_reference and had_alignments and attempt_status != "ok":
        evidence["status"] = previous["status"]
    evidence["latest_attempt"] = {"candidates": len(targets), "completed": len(targets) if attempt_status != "failed" else 0,
                                 "compared": sum(completed_alignment(row) for row in targets),
                                 "outcomes": dict(Counter(row.get("structure_status") for row in targets)),
                                 "status": attempt_status, "lookup_online": online}
    return {**detail, "structure_search": {**previous, **evidence}}, rows


def refresh_cascade_references(previous, step, species, *, work=None, evaluate_properties=True, emit=None):
    """Run seed retrieval for new literature evidence while reusing exact reaction scores."""
    from .cascade_discovery import search_seed_candidates
    from .mining_evaluation import PROPERTIES
    from .models import predict_baselines

    def sequence_id(row):
        return fingerprint(row["sequence"])

    rows = {sequence_id(row): row for row in previous["candidates"] if row.get("sequence")}
    if len(rows) != len(previous["candidates"]):
        raise ValueError("The saved cascade step must have unique full candidate sequences")
    refs = [row for row in literature_proteins(step, species) if row["evidence"] == "A" and row.get("literature_source")]

    def search():
        candidates, receipt = search_seed_candidates(refs, species, work, directed=True)
        return {"candidates": candidates, "receipt": receipt}

    if emit:
        emit("run_progress", "working", progress=25, message="用已核验的文献参考酶重新检索同源候选")
    identity = input_signature([species, sorted(sequence_id(ref) for ref in refs)])
    found = work.load("literature_homology", identity=identity) if work is not None else None
    if found is None:
        found = search()
        if work is not None and found["receipt"]["status"] == "complete":
            work.save("literature_homology", found, identity=identity)
    receipt = found["receipt"]
    existing_accessions = {row["accession"] for row in rows.values()}
    for candidate in found["candidates"]:
        key = sequence_id(candidate)
        if key in rows:
            row = rows[key]
            channels = list(dict.fromkeys([*row.get("channels", ()), "homology"]))
            evidence = row.get("channel_evidence", {})
            rows[key] = {**row, "channels": channels, "cascade_candidate_source": "homolog",
                         "channel_evidence": {**evidence, "homology": [*evidence.get("homology", ()),
                                                                        *candidate["retrieval_evidence"]]}}
        else:
            if candidate["accession"] in existing_accessions:
                accession = candidate["accession"]
                candidate = {**candidate, "original_accession": accession, "accession": f"{accession}.{key[:16]}"}
            existing_accessions.add(candidate["accession"])
            rows[key] = {**candidate, "channels": ["homology"], "structure_status": "not_aligned",
                         "cascade_candidate_source": "homolog"}
    merged = keep_literature_references(list(rows.values()), step, species)
    old_ids = {sequence_id(row) for row in previous["candidates"]}
    added = [row for row in merged if sequence_id(row) not in old_ids]
    prediction = previous.get("performance_prediction") or {}
    additional_models = {}
    missing = {}
    if added and evaluate_properties:
        if emit:
            emit("run_progress", "working", progress=68, message="为新增参考和同源候选预测性质")
        additional_models = predict_baselines(added, PROPERTIES, activity=prediction.get("activity_context"),
                                             expression_host=prediction.get("requested_expression_host"),
                                             missing_reasons=missing,
                                             **({"checkpoints": work.section("property_batches")} if work else {}))
    previously_partial = previous.get("cascade_reference_refresh_prior_provisional",
                                      previous.get("cascade_status") == "partial")
    return {**previous, **step, "cascade_discovery_status": receipt["status"],
            "cascade_reference_refresh": receipt,
            "cascade_reference_refresh_prior_provisional": previously_partial,
            "cascade_reference_refresh_predictions": {"added_candidates": len(added), "models": list(additional_models),
                                                       "missing_reasons": missing},
            "cascade_provisional": receipt["status"] != "complete" or previously_partial}, merged


def extract_step(report, step, species=""):
    if mining := report.get("multichannel"):
        ranking = mining.get("overall_ranking") or mining.get("r7_ranking") or {}
        by_sequence = {row["sequence_id"]: row for row in mining["union"]}
        rows = []
        for entry in ranking.get("ranking", ()):
            candidate = by_sequence[entry["sequence_id"]]
            origin = {"cascade_candidate_source": "homolog"} if "homology" in candidate.get("channels", ()) else {}
            rows.append({**candidate, **origin, "performance": candidate.get("performance") or {},
                         "evidence": candidate.get("evidence") or "C",
                         "reason": candidate.get("reason") or "四通道检索，具体依据见候选证据。"})
        homo = mining.get("channels", {}).get("homology")
        discovery = "not_run" if homo is None else "complete" if homo.get("complete") else "partial"
        if homo and homo.get("status") == "no_cited_reference":
            discovery = "no_reference"
        predictions = mining.get("reference_selection", {}).get("proteins", ())
        rows = keep_literature_references(rows, step, species, predictions)
        return {**step, "performance_prediction": mining.get("property_prediction"),
                "structure_search": mining.get("screening", {}), "cascade_engine": "multichannel",
                "cascade_discovery_status": discovery,
                "cascade_homology": ({"status": homo.get("status"), "complete": homo.get("complete"),
                                      "seeds": [seed.get("accession") for seed in homo.get("seeds", {}).values()]}
                                     if homo is not None else None),
                "cascade_provisional": not mining.get("complete")}, rows
    (analyzed,) = report["steps"]
    rows = keep_literature_references(report["candidate_pool"][analyzed["id"]], step, species)
    detail = {**analyzed, **step, "cascade_engine": "analysis"}
    discovery = analyzed.get("cascade_seed_retrieval", {}).get("status", "not_run")
    detail.update(cascade_discovery_status=discovery, cascade_provisional=discovery != "complete")
    return detail, rows


def run_cascade(plan, request, weights, limit, pending, analyze, *, emit=None, checkpoints=None, species="", prior=None,
                refresh_reference=None, refresh_structure=None):
    case, parsed_steps, route = plan
    links, recycling, roles = reaction_graph(parsed_steps)
    pending = list(pending)
    pending_ids = {row["step"] for row in pending}
    previous_steps = {step["id"]: step for step in prior["result"]["steps"]} if prior else {}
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
                previous = previous_steps.get(step_id, {})
                identity = ("equation", "input_equation", "role", "rhea_direction_id", "rhea_url")
                if (previous.get("cascade_engine") == "multichannel" and previous.get("candidates")
                        and step.get("rhea_direction_id") and all(previous.get(key) == step.get(key) for key in identity)):
                    existing = {row.get("sequence_id") for row in previous["candidates"]
                                if row.get("cascade_candidate_source") == "literature_reference"}
                    current = literature_sequence_ids(step, species) if refresh_reference else existing
                    pending_refresh = previous.get("cascade_reference_refresh", {}).get("status") in {"not_run", "partial"}
                    if refresh_reference and (current > existing or (current and current == existing and pending_refresh)):
                        detail, rows = refresh_reference(previous, step)
                        detail["cascade_refreshed_from"] = prior["run_id"]
                    elif current != existing:
                        detail, rows = extract_step(analyze(step), step, species)
                    else:
                        rows = previous["candidates"]
                        detail = {**previous, **step, "cascade_reused_from": prior["run_id"],
                                  "cascade_provisional": previous.get("cascade_status") == "partial"}
                else:
                    detail, rows = extract_step(analyze(step), step, species)
                if rows and refresh_structure:
                    detail, rows = refresh_structure(detail, rows, step)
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
        if detail.get("cascade_discovery_status"):
            detail.update(cascade_reference_count=sum(row.get("cascade_candidate_source") == "literature_reference"
                                                      for row in rows),
                          cascade_new_candidate_count=sum(
                              row.get("cascade_candidate_source") == "homolog" or
                              (not row.get("cascade_candidate_source") and "homology" in row.get("channels", ()))
                              for row in rows))
        steps.append(detail)
        pool[step_id] = rows
        if emit:
            fields = {key: detail[key] for key in ("cascade_reference_count", "cascade_new_candidate_count",
                                                   "cascade_discovery_status", "cascade_reused_from",
                                                   "cascade_refreshed_from") if key in detail}
            emit("cascade_step", status, step=step_id, label=step["label"], candidate_count=len(rows), **fields)

    connected = connected_main_route(links, roles)
    result = {"workflow": "cascade", "case": case, "route_source": route, "target_reaction": request,
              "steps": steps, "candidate_pool": pool, "compatibility": None, "weights": weights,
              "cascade": {"pending_reactions": pending, "connections": links, "recycling": recycling,
                          "main_route_connected": connected, "common_conditions": "unverified"}}
    if prior:
        result["cascade"]["rerun_of"] = prior["run_id"]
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
