"""Exercise real Streamlit actions and compare each task with its own original downloads."""

import gc
import os
import time
from unittest.mock import patch

from enzyme_miner.enzymind_p2 import (
    config_profiles,
    csv_bytes,
    directed_input,
    match_batch,
    model_key,
    read,
)
from enzyme_miner.sources import ROOT, write_json
from tools.enzymind_longseq_workbench import fresh, snapshot
from tools.enzymind_p0_workbench import REQUESTS, button, refresh, run_workbench
from tools.enzymind_p1_acceptance import prepare, ranks


def check_export(at, rows):
    import streamlit as st

    actual = []
    original = st.download_button

    def capture(label, data, **kw):
        if kw.get("file_name") == "p2_kcat.csv":
            actual.append(data)
        return original(label, data, **kw)

    with patch.object(st, "download_button", side_effect=capture):
        refresh(at)
    if actual != [csv_bytes(rows)]:
        raise ValueError("Independent kcat download not available or values changed")
    return actual[0]


def verify_values(mining, ids, models, rows, task, case):
    by_id = {r["sequence_id"]: r for r in mining["union"]}
    expected = {(sid, model) for sid in ids for model in models}
    if len(rows) != len(expected) or {(r["sequence_id"], r["model"]) for r in rows} != expected:
        raise ValueError("Workbench selection or model return mismatch")
    target = directed_input(mining["reaction"])
    for row in rows:
        if (
            not target
            or row["substrate_smiles"] != target
            or row["reaction"] != mining["reaction"]["smiles"]
            or row["task_id"] != task
            or row["scenario"] != case
            or row["run_type"] != "workbench"
            or row["accession"] != (by_id[row["sequence_id"]].get("accession") or row["sequence_id"])
        ):
            raise ValueError("Candidate, task or directed substrate mismatch")
        if row["status"] not in ("ok", "truncated"):
            if row.get("kcat") is not None:
                raise ValueError("Failed result has a physical value")
            continue
        import csv

        from enzyme_miner.enzymind_p2 import native_values

        origin = ROOT / row["origin"]
        with (origin / "kcat.csv").open(encoding="utf-8-sig", newline="") as stream:
            (native,) = (r for r in csv.DictReader(stream) if r["prediction_key"] == row["prediction_key"])
        if read(origin / "check.json")["scope"] != row["calculation"] or any(
            row[k] != v for k, v in native_values(row["model"], native).items()
        ):
            raise ValueError("Workbench differs from its physical result")


def check_case(work, case, models):
    # Import after prepare() so that history and task roots are isolated at module import.
    from enzyme_miner.enzymind_p2_tasks import context, directory, state

    os.environ["ENZYME_MINER_P2_SCENARIO"] = case
    folder = work / case
    before = read(folder / "longseq_before.json")
    ids, task = before["ids"], before["task"]
    at, trace, result = run_workbench(work, case, attempt=case)
    m = result["multichannel"]
    if task != trace["task_id"] or trace["request"] != REQUESTS[case]:
        raise ValueError("Unexpected workbench request")
    artifact = ROOT / m["artifact_directory"] / "decision_ranking.json"
    if before["ranks"] != ranks(m, read(artifact)) or m["p0_decision_input"]["candidate_ids"] != ids:
        raise ValueError("Pre-prediction rank changed")
    job = directory(context(f"EnzyMind P0 {case}", task), m)
    model_key_ui = "p2_models_" + job.name
    candidate_key = "p2_candidates_" + job.name
    if at.multiselect(key=candidate_key).value != ids:
        raise ValueError("UI did not expose the same decision candidates")
    status = state(job)
    previous = folder / "p2.json"
    config = config_profiles()
    changed = False
    if status.get("status") == "saved":
        rows = read(job / status["ticket"] / "results.json")["rows"]
        expected = {(sid, model) for sid in ids for model in models}
        changed = (
            len(rows) != len(expected)
            or {(r.get("sequence_id"), r.get("model")) for r in rows} != expected
            or any(
                r.get("model") not in models
                or r.get("substrate_smiles") != directed_input(m["reaction"])
                or r.get("direction") != (m["reaction"].get("direction") or "as_written")
                or r.get("model_signature") != model_key(r["model"], config.get(r["model"], {}))
                or r.get("status") not in ("ok", "structure_missing")
                or (r.get("status") == "ok" and r.get("encoded_length") != r.get("original_length"))
                for r in rows
            )
        )
        if not changed and "DEKP" in models:
            coordinates = match_batch(
                [r for r in m["union"] if r["sequence_id"] in ids],
                work.parent / "structures",
                config.get("DEKP", {}),
            )
            changed = any(
                row.get(k) != coordinates[row["sequence_id"]].get(k)
                for row in rows
                if row["model"] == "DEKP"
                for k in ("chain", "structure_sha256", "source_sha256")
            )
    if status.get("status") not in ("running", "starting", "saved") or changed:
        at.multiselect(key=model_key_ui).set_value(list(models))
        refresh(at)
        trigger = button(at, "运行 kcat 预测")
        if not trigger or trigger.disabled:
            raise ValueError("P2 action unavailable")
        trigger.click()
        refresh(at)
        status = state(job)
        if not status:
            raise ValueError("P2 action did not persist a job")
    ticket = status["ticket"]
    deadline = time.monotonic() + 7200
    message = None
    while status["status"] in ("starting", "running"):
        if message != status.get("model", "starting"):
            message = status.get("model", "starting")
            print(case, "task", task, ticket, message, flush=True)
        if time.monotonic() >= deadline:
            raise TimeoutError("Job is still running, resume by ticket")
        time.sleep(5)
        status = state(job)
    if status["status"] != "saved" or ticket != status["ticket"]:
        raise ValueError(status.get("notice", "Interrupted P2 job"))
    records = read(job / ticket / "results.json")
    rows = records["rows"]
    verify_values(m, ids, models, rows, task, case)
    data = check_export(at, rows)
    # The full workbench history can contain thousands of annotated candidates.
    # Release it before each independent reopen so only one result is resident.
    total, overall = len(m["union"]), len(m["overall_ranking"]["ranking"])
    del at, m, result
    gc.collect()
    reopened, trace2, result2 = run_workbench(work, case, attempt=case)
    if (
        task != trace2["task_id"]
        or check_export(reopened, rows) != data
        or state(job)["ticket"] != ticket
        or before["ranks"] != ranks(result2["multichannel"], read(artifact))
    ):
        raise ValueError("Reopen changed the calculation or rankings")
    del reopened, result2
    gc.collect()
    after = snapshot(work, case, after=True)
    if after != before:
        raise ValueError("Rank or export changed after P2")
    (folder / "exports" / "p2_kcat.csv").write_bytes(data)
    saved = dict(
        **records,
        task=task,
        models=list(models),
        state=trace["state"],
        unchanged=True,
        reopened=True,
        export=True,
        ids=ids,
        total=total,
        overall=overall,
        rank_hash=after["ranks"],
        file_hashes=after["files"],
    )
    write_json(previous, saved)
    print(case, task, "reopen, both rankings and exports verified", len(rows), flush=True)
    return saved


def workbench(out, models, cases=None):
    os.environ["ENZYME_MINER_P2_OUTPUT"] = str(out)
    work = prepare(out)
    if not cases:
        fresh(out)
    incomplete = []
    for case in cases or REQUESTS:
        try:
            result = check_case(work, case, models)
            for name in models:
                group = [r for r in result["rows"] if r["model"] == name]
                if not any(r["status"] == "ok" for r in group) or any(
                    r["status"] in ("execution_error", "unconfigured", "invalid_output") for r in group
                ):
                    incomplete.append(f"{case} {name}")
        except Exception as exc:
            import traceback

            traceback.print_exc()
            incomplete.append(f"{case} {exc}")
        gc.collect()
    return incomplete
