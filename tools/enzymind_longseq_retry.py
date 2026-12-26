"""Retry transient public-source attempts in an isolated workbench run."""

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path


def retry_attempt(attempt, row):
    from enzyme_miner.structures import alphafold_model, pdbe_structures, QUERY_ONLY

    if attempt.get("status") != "source_unavailable" or not attempt.get("id"):
        return None
    source, identifier = attempt["source"], attempt["id"]
    detail = {"source": source, "id": identifier}
    if source == "PDBe":
        codes, status = pdbe_structures(identifier, QUERY_ONLY)
        if codes:
            return {"status": "requires_alignment"}
        detail.update(status=status)
    elif source == "AlphaFold DB":
        model = alphafold_model(identifier, row["sequence"], QUERY_ONLY, diagnosis=detail)
        if model is not None:
            return {"status": "requires_alignment"}
    else:
        return None
    if detail.get("status") not in (
        "no_records",
        "below_threshold",
        "no_matching_model",
        "low_confidence",
        "insufficient_coverage",
        "sequence_mismatch",
    ):
        return None
    return {
        **detail,
        "previous_status": "source_unavailable",
        "checked_at": datetime.now(timezone.utc).isoformat(),
    }


def probe(folder):
    from enzyme_miner.sources import write_json
    from tools.enzymind_longseq_controls import artifact

    stage = artifact(folder)
    rows = json.loads((stage / "union.json").read_bytes())
    screening = json.loads((stage / "screening.json").read_bytes())
    changes = []
    for gap in screening.get("structure_gaps", ()):
        attempts = gap.get("lookup", {}).get("attempts", ())
        for attempt in attempts:
            if attempt.get("status") != "source_unavailable":
                continue
            found = [
                r
                for r in rows
                if r["accession"] == gap["accession"]
                and attempt in r.get("structure_lookup", {}).get("attempts", ())
            ]
            if len(found) != 1:
                continue
            row = found[0]
            if hashlib.sha256(row["sequence"].encode("ascii")).hexdigest() != row["sequence_id"]:
                raise ValueError("Invalid full-length sequence")
            result = retry_attempt(attempt, row)
            print(
                gap["accession"],
                attempt["source"],
                attempt["id"],
                (result or {}).get("status", "unavailable"),
                flush=True,
            )
            if result:
                changes.append(
                    dict(
                        accession=row["accession"],
                        sequence_id=row["sequence_id"],
                        before=attempt,
                        after=result,
                    )
                )
    if changes:
        write_json(
            folder / "source_retry.json",
            dict(
                screening_sha256=hashlib.sha256((stage / "screening.json").read_bytes()).hexdigest(),
                changes=changes,
            ),
        )
    return changes


def merge_diagnostics(mining, changes):
    """Replace one failed observation only if its full identity and both copies agree."""
    from copy import deepcopy

    rows = {r["sequence_id"]: r for r in mining["union"]}
    gaps = {r["accession"]: r for r in mining["screening"]["structure_gaps"]}
    updates = {}
    for item in changes:
        prev, nxt = item["before"], item["after"]
        if nxt["status"] == "requires_alignment":
            continue
        if (
            prev.get("status") != "source_unavailable"
            or nxt["status"]
            not in (
                "no_records",
                "below_threshold",
                "no_matching_model",
                "low_confidence",
                "insufficient_coverage",
                "sequence_mismatch",
            )
            or any(prev.get(k) != nxt.get(k) for k in ("source", "id"))
        ):
            raise ValueError("Invalid public-source transition")
        sid, acc = item["sequence_id"], item["accession"]
        row = rows[sid]
        if (
            row["accession"] != acc
            or row.get("coordinate_source")
            or hashlib.sha256(row["sequence"].encode("ascii")).hexdigest() != sid
        ):
            raise ValueError("Candidate changed during retry")
        gap = gaps[acc]
        if row["structure_lookup"] != gap["lookup"]:
            raise ValueError("Stale candidate diagnostics")
        observation = deepcopy(row["structure_lookup"])
        old = observation["attempts"]
        if old.count(prev) != 1:
            raise ValueError("Missing or ambiguous prior observation")
        old[old.index(prev)] = nxt
        rows[sid] = {**row, "structure_lookup": observation}
        gaps[acc] = {**gap, "lookup": observation}
        updates[sid] = rows[sid]
    if not updates:
        return None
    screening = {
        **mining["screening"],
        "structure_gaps": [gaps[r["accession"]] for r in mining["screening"]["structure_gaps"]],
    }
    return {
        **mining,
        "union": [updates.get(r["sequence_id"], r) for r in mining["union"]],
        "screening": screening,
    }


def refresh_sources(work, case):
    """Resolve transport failures after a full alignment pass. Never synthesize alignments."""
    from enzyme_miner.history import load_search, update_saved_result
    from enzyme_miner.workbench_tasks import (
        task_directory,
        task_status,
        result_structure_pending,
        structure_checkpoint,
    )
    from enzyme_miner.sources import write_json, digest
    from tools.cci_job import lock
    from tools.enzymind_longseq_controls import artifact
    from tools.enzymind_longseq_baseline import RUNS
    from tools.enzymind_p1_acceptance import ranks
    from tools.enzymind_longseq_workbench import snapshot
    import gc

    work = Path(work).resolve()
    folder = work / case
    if (
        not work.is_relative_to(RUNS.resolve())
        or work.parts[-2:] != ("R11", "workbench")
        or folder.parent != work
    ):
        raise ValueError("Not an isolated workbench")
    baseline = folder / "longseq_before.json"
    before = json.loads(baseline.read_bytes())
    task = before["task"]
    task_dir = task_directory(task).resolve()
    if task_dir != work / "tasks" / str(task):
        raise ValueError("Invalid task directory")
    state = task_status(task)
    if state["status"] != "structure_pending":
        return
    stage = artifact(folder)
    path = folder / "source_retry.json"
    prior = json.loads(path.read_bytes()) if path.is_file() else {}
    if prior.get("screening_sha256") == digest(stage / "screening.json"):
        changes = prior["changes"]
    else:
        changes = probe(folder)
    if not changes:
        return
    if any(item["after"].get("status") == "requires_alignment" for item in changes):
        return "requires_alignment"
    from enzyme_miner.checkpoints import input_signature

    exported = folder / "exports/candidate_overall_ranking.json"
    original = json.loads(exported.read_bytes())
    revised = merge_diagnostics(
        {"union": original["candidates"], "screening": original["screening"]}, changes
    )
    if not revised:
        return
    expected = input_signature(
        {**original, "candidates": revised["union"], "screening": revised["screening"]}
    )
    del original, revised
    owner = "EnzyMind P0 " + case
    with lock(task_dir / "submission.lock"), lock(task_dir / "worker.lock"):
        if task_status(task) != state or json.loads(path.read_bytes())["screening_sha256"] != digest(
            stage / "screening.json"
        ):
            raise ValueError("Task changed while checking public sources")
        old = load_search(owner, task)["result"]
        mining = old["multichannel"]
        check, _ = structure_checkpoint(task, state, mining)
        if check.directory.resolve() != stage.resolve():
            raise ValueError("Wrong workbench stage")
        new = merge_diagnostics(mining, changes)
        if new is None:
            return
        decision = json.loads((stage / "decision_ranking.json").read_bytes())
        if ranks(new, decision) != before["ranks"] or ranks(mining, decision) != before["ranks"]:
            raise ValueError("Unexpected change of evidence or ranking")
        steps = list(old["steps"])
        steps[0] = {**steps[0], "candidates": new["union"]}
        fresh = {
            **old,
            "multichannel": new,
            "steps": steps,
            "candidate_pool": {**old["candidate_pool"], "reaction": new["union"]},
        }
        before_retry = folder / "before_source_retry.json"
        if not before_retry.exists():
            write_json(before_retry, before)
        update_saved_result(owner, task, old, fresh)
        for key in ("screening", "union"):
            write_json(stage / (key + ".json"), new[key])
        if not result_structure_pending(fresh):
            write_json(
                task_dir / "status.json", dict(state, status="completed", message="分析完成，结果已保存")
            )
        del old, mining, new, fresh, steps
        gc.collect()
    reopened = snapshot(work, case)
    if (
        input_signature(json.loads(exported.read_bytes())) != expected
        or reopened["task"] != task
        or reopened["ids"] != before["ids"]
        or reopened["ranks"] != before["ranks"]
        or reopened["files"][:3] != before["files"][:3]
    ):
        raise ValueError("Ranking or decision download changed during diagnostic refresh")
    write_json(baseline, reopened)
    print(case, len(changes), "verified public retries, ranking retained", reopened["state"], flush=True)
