"""Exercise the workbench with real tasks and normal UI confirmation controls."""

import argparse
import json
import os
from pathlib import Path
import time

from enzyme_miner.sources import ROOT, write_json


REQUESTS = {"C1": "我想找能把纤维二糖水解成葡萄糖的酶，请给出候选排名。",
            "C2": "有哪些酶可以把木二糖水解成木糖？",
            "C3": "请找能催化乙酸乙酯水解生成乙酸和乙醇的酶。",
            "C4": "请找能催化L-丙氨酸与α-酮戊二酸反应生成丙酮酸和L-谷氨酸的酶，以L-丙氨酸为目标底物。"}


def xylobiose_supplement():
    """M-CSA 548, ChEBI 28309 + water to two ChEBI 28161 molecules."""
    from rdkit import Chem

    substrate = Chem.MolFromInchi("InChI=1S/C10H18O9/c11-3-1-18-10(8(15)5(3)12)19-4-2-17-9(16)7(14)6(4)13/"
                                 "h3-16H,1-2H2/t3-,4-,5+,6+,7-,8-,9?,10+/m1/s1")
    product = Chem.MolFromSmiles("C1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O")
    mono = Chem.MolToSmiles(product)
    return f"O.{Chem.MolToSmiles(substrate)}>>{mono}.{mono}"


def configure(output):
    os.environ["ENZYME_MINER_HISTORY_DB"] = str(output / "history.sqlite3")
    os.environ["ENZYME_MINER_WORKBENCH_TASKS"] = str(output / "tasks")
    os.environ["ENZYME_MINER_P0_WORKBENCH"] = str(output / "models")
    os.environ["ENZYME_MINER_EZHIT_WRITE_ROOT"] = str(output / "ezhit_retrieval")


def button(at, label):
    return next((item for item in at.button if item.label == label), None)


def refresh(at):
    at.run()
    if at.exception:
        raise RuntimeError(at.exception[0].message)


def wait_for_change(at, username, run_id, directory):
    from enzyme_miner.history import load_search
    from enzyme_miner.workbench_tasks import task_status
    from tools.cci_job import render_monitor

    deadline = time.monotonic() + int(os.environ.get("ENZYME_MINER_P0_WORKBENCH_TIMEOUT", "7200"))
    shown = None
    while time.monotonic() < deadline:
        saved = load_search(username, run_id)
        status = task_status(run_id) or {}
        progress = status.get("candidate_progress") or {}
        monitor = status.get("p0_monitor") or status.get("monitor_url")
        description = (status.get("status"), status.get("message"), progress.get("completed"), progress.get("total"), monitor)
        if description != shown:
            print(username, run_id, *description, status.get("notice", ""), flush=True)
            write_json(directory / "progress.json", {"task_id": run_id, **status})
            render_monitor(directory / "monitor.html", status.get("message", "等待工作台更新"),
                           detail=monitor or status.get("notice", ""), progress=json.dumps(progress, ensure_ascii=False),
                           finished=bool(saved["result"] or saved["error"]))
            shown = description
        if saved["result"] or saved["error"] or status.get("status") in {"waiting", "interrupted", "compute_pending", "paused"}:
            refresh(at)
            return saved, status
        time.sleep(4)
    return load_search(username, run_id), {"status": "timeout", "notice": "Workbench observation timed out; the saved task can resume."}


def run_workbench(output, scenario, *, supplement=None, attempt=None, original_only=False):
    from streamlit.testing.v1 import AppTest
    from enzyme_miner.history import recent_search_ids

    request = REQUESTS[scenario]
    name = attempt or scenario
    username = f"EnzyMind P0 {name}"
    directory = output / name
    record_path = directory / "workbench.json"
    record = json.loads(record_path.read_text(encoding="utf-8")) if record_path.is_file() else {"request": request, "actions": []}
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=1800)
    at.session_state["history_username"] = username
    refresh(at)
    if not (run_id := record.get("task_id")):
        at.text_area(key="task_request").set_value(request)
        assert not at.text_area(key="task_examples").value
        button(at, "运行分析").click()
        refresh(at)
        run_id = recent_search_ids(username, limit=1)[0]
        record.update(task_id=run_id)
        record["actions"].append("submitted_original_text_in_app")
        write_json(record_path, record)
    else:
        at.session_state["watched_task"] = (username, run_id)
        at.text_area(key="task_request").set_value(request)
        refresh(at)

    for _ in range(5):
        saved, status = wait_for_change(at, username, run_id, directory)
        record.update(state=status.get("status"), issue=status.get("notice") or saved.get("error"),
                      pending=saved["options"].get("pending_reactions", ()))
        if original_only and not (directory / "first_submission.json").exists():
            write_json(directory / "first_submission.json", record)
        if saved.get("result") or status.get("status") != "waiting":
            break
        if original_only:
            break
        action = None
        if confirmation := button(at, "确认反应并继续分析"):
            widgets = [item for item in (*at.radio, *at.selectbox) if (item.key or "").startswith("reaction_choice_")]
            if len(widgets) == 1 and len(widgets[0].options) == 1:
                choice, = (choice for step in record["pending"] for choice in step.get("choices", ()))
                widgets[0].set_value(choice["rhea_id"])
                confirmation.click()
                action = "confirmed_reaction"
                record["confirmed_reaction"] = {"rhea_id": choice["rhea_id"],
                                                "reason": next(item.get("issue") for item in record["pending"] if item.get("choices"))}
        if supplement and (structure := button(at, "提交结构并继续分析")):
            widget, = (item for item in at.text_area if (item.key or "").startswith("supplement_structure_"))
            widget.set_value(supplement)
            structure.click()
            action = "supplied_verified_reaction_structure"
        if literature := button(at, "跳过待补文献并继续"):
            literature.click()
            action = "continued_with_available_literature"
        if not action or action in record["actions"]:
            break
        record["actions"].append(action)
        write_json(record_path, record)
        refresh(at)
    result = saved.get("result")
    if result:
        write_json(directory / "result.json", result)
    write_json(record_path, record)
    return at, record, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("scenario", choices=tuple(REQUESTS))
    parser.add_argument("--supplement", action="store_true")
    args = parser.parse_args()
    configure(args.output.resolve())
    run_workbench(args.output.resolve(), args.scenario, supplement=xylobiose_supplement() if args.supplement else None)


if __name__ == "__main__":
    main()
