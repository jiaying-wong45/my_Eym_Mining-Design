"""Run a workbench search independently of the browser and persist its state."""

import argparse
from copy import deepcopy
import errno
import json
import os
import re
import subprocess
import sys
import traceback
from datetime import datetime
from statistics import median
from threading import Lock
from time import time
from uuid import uuid4

from tools.cci_job import lock

from .checkpoints import Checkpoints, input_signature
from .compound_names import matching_compound_aliases
from .history import (
    confirmed_compound_aliases, finish_search, load_search, recent_search_ids, save_search, update_saved_result,
    update_search_options,
)
from .sources import QUERY_ONLY, ROOT, write_json


TASKS = ROOT / "results" / "workbench_tasks"
CHANNELS = ("annotation", "reaction_similarity", "homology", "ezhit")
ACTIVE = {"starting", "running"}
RESUMABLE = {"interrupted", "compute_pending"}


def task_directory(run_id):
    if type(run_id) is not int or run_id < 1:
        raise ValueError("无效的分析任务编号。")
    return TASKS / str(run_id)


def read_task_file(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return None


def worker_is_running(folder):
    path = folder / "worker.lock"
    if not path.exists():
        return False
    try:
        with lock(path):
            return False
    except OSError as error:
        if error.errno not in {errno.EACCES, errno.EAGAIN, errno.EDEADLK} or getattr(error, "winerror", None) == 5:
            raise
        return True


def task_status(run_id):
    folder = task_directory(run_id)
    state = read_task_file(folder / "status.json")
    if state and state["status"] in ACTIVE and not worker_is_running(folder):
        if state["status"] == "running" or time() - state["started"] > 30:
            return {**state, "status": "interrupted", "notice": "后台进程已停止，可以从已保存的进度继续。"}
    return state


def latest_task(username):
    latest = None
    for run_id in recent_search_ids(username):
        if state := task_status(run_id):
            if state["status"] in ACTIVE:
                return run_id
            if latest is None:
                latest = run_id
    return latest


def past_completion_times(username, run_id):
    samples = {}
    for previous_id in recent_search_ids(username, limit=12):
        if previous_id == run_id:
            continue
        state = read_task_file(task_directory(previous_id) / "status.json")
        if not state or state["status"] != "completed" or "finished" not in state:
            continue
        for phase, timing in state.get("candidate_timings", {}).items():
            samples.setdefault(phase, []).append({**timing, "remaining": state["finished"] - timing["finished"]})
    return samples


def estimate_completion(count, now, samples):
    total, completed = count["total"], count["completed"]
    # Compare runs of a similar size and scale by the current amount of work.
    comparable = [row for row in samples if total / 2 <= row["total"] <= total * 2]
    elapsed = max(0, now - count["started"])
    processed = completed - count.get("initial_completed", 0)
    if completed == total:
        phase_end = count["updated"]
    elif processed >= min(3, total) and elapsed >= 2:
        phase_end = now + elapsed * (total - completed) / processed
    elif comparable:
        seconds_per_row = median((row["finished"] - row["started"]) / row["total"] for row in comparable)
        estimated_duration = seconds_per_row * total
        if elapsed >= estimated_duration:
            return None, None
        phase_end = count["started"] + estimated_duration
    else:
        return None, None
    if not comparable:
        return phase_end, None
    remaining = median(row["remaining"] * total / row["total"] for row in comparable)
    return phase_end, max(now, phase_end) + remaining


def task_inputs(run_id):
    folder = task_directory(run_id)
    status = read_task_file(folder / "status.json") or {}
    signature = status.get("signature", "")
    if not re.fullmatch(r"[0-9a-f]{64}", signature):
        return {}
    return read_task_file(folder / "inputs" / f"{signature}.json") or {}


def submit_task(username, options, *, history_id=None, materials=None, prediction=None, structures=None):
    TASKS.mkdir(parents=True, exist_ok=True)
    with lock(TASKS / f"user_{input_signature(username)}.lock"):
        aliases = matching_compound_aliases(options["request"], {
            **confirmed_compound_aliases(username), **options.get("compound_aliases", {}),
        })
        if aliases:
            options = {**options, "compound_aliases": aliases}
        if history_id is None:
            for current in recent_search_ids(username):
                status = task_status(current) or {}
                if status.get("status") not in (ACTIVE | RESUMABLE) or task_inputs(current).get("options") != options:
                    continue
                if status["status"] in RESUMABLE:
                    start_task(username, current)
                return current
            history_id = save_search(username, options, started=datetime.now().astimezone())
        start_task(username, history_id, options=options, materials=materials, prediction=prediction, structures=structures)
        return history_id


def start_task(username, run_id, *, options=None, materials=None, prediction=None, structures=None):
    """Create one worker for the saved search, or resume its original inputs."""
    folder = task_directory(run_id)
    folder.mkdir(parents=True, exist_ok=True)
    with lock(folder / "submission.lock"):
        saved = load_search(username, run_id)
        if saved is None or saved["result"] is not None or saved["error"] is not None:
            raise ValueError("此任务当前无法继续。")
        status = task_status(run_id) or {}
        if status.get("status") in ACTIVE or worker_is_running(folder):
            return False
        if options is None:
            payload = task_inputs(run_id)
            if not payload or status.get("status") not in RESUMABLE:
                raise ValueError("此任务没有可续跑的输入。")
        else:
            payload = {"options": options, "materials": materials or {}, "prediction": prediction, "structures": structures}
        ticket = uuid4().hex
        signature = input_signature([1, payload])
        input_file = folder / "inputs" / f"{signature}.json"
        if not input_file.is_file() or read_task_file(input_file) != payload:
            write_json(input_file, payload)
        state = {"status": "starting", "ticket": ticket, "signature": signature, "started": time(),
                 "message": "准备接续已保存的分析", "progress": 0,
                 "artifact_directory": str(folder / "stages" / signature)}
        if status.get("signature") == signature:
            for key in ("cci_task_id", "cci_manifest", "progress", "ezhit_checkpoint", "channel_progress"):
                if key in status:
                    state[key] = status[key]
            state["progress"] = min(99, state["progress"])
        return launch_worker(run_id, folder, state)


def launch_worker(run_id, folder, state):
    write_json(folder / "status.json", state)
    flags = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
    try:
        with (folder / "worker.log").open("ab") as log:
            subprocess.Popen([sys.executable, "-u", "-m", "enzyme_miner.workbench_tasks", str(run_id), state["ticket"]],
                             cwd=ROOT, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                             creationflags=flags, start_new_session=os.name != "nt")
    except OSError as error:
        write_json(folder / "status.json", {**state, "status": "interrupted", "notice": str(error)})
        raise
    return True


def result_structure_pending(result):
    from .mining_evaluation import structure_pending

    return structure_pending((result.get("multichannel") or {}).get("screening", {}))


def structure_checkpoint(run_id, state, mining):
    from .multichannel import REFERENCE_EVIDENCE_VERSION

    stage = (task_directory(run_id) / "stages" / state["signature"]).resolve()
    output = (ROOT / mining["artifact_directory"]).resolve()
    if output.parent != stage or not output.name.startswith("mining_"):
        raise ValueError("已保存的工作目录与任务不一致。")
    checkpoint = Checkpoints(output)
    evidence = checkpoint.load("reference_evidence", identity=REFERENCE_EVIDENCE_VERSION)
    if not evidence or not evidence[2]:
        raise ValueError("这份历史结果缺少已核验的示例酶记录。")
    return checkpoint, evidence


def recheck_saved_literature(username, run_id, mining_id, paper_key, *, text=None):
    from .literature_review import pending_literature, validate_literature_text
    from .residues import recheck_literature

    saved = load_search(username, run_id)
    previous = (saved or {}).get("result")
    mining = (previous or {}).get("multichannel", {})
    if not mining or mining["run_id"] != mining_id:
        raise ValueError("请从历史记录重新打开这次挖酶结果。")
    screening = mining.get("screening", {})
    screen = (screening.get("literature_recheck") or {}).get("literature") or screening.get("literature")
    papers = pending_literature(
        [{"label": previous["target_reaction"], "literature_site_screen": screen}], allow_resubmission=True,
    )
    outstanding = {paper["key"]: paper for paper in papers}
    if paper_key not in outstanding:
        raise ValueError("请重新选择仍需补充材料的论文。")
    materials = {paper_key: validate_literature_text(outstanding[paper_key], text)} if text is not None else None
    state = task_status(run_id)
    if state is None or not state.get("signature"):
        raise ValueError("这份历史结果缺少已保存的反应与参考酶记录。")
    _, (_, step, examples, _, _, _) = structure_checkpoint(run_id, state, mining)
    if not step:
        raise ValueError("这份历史结果缺少可用于核对论文的反应记录。")
    reviewed = recheck_literature(step, examples, screen, {paper_key}, submitted=materials)
    result = {**previous, "multichannel": {**mining, "screening": {**screening, "literature_recheck": {
        **(screening.get("literature_recheck") or {}), "literature": reviewed,
    }}}}
    update_saved_result(username, run_id, previous, result)
    return result


def start_structure_retry(username, run_id):
    folder = task_directory(run_id)
    if not folder.is_dir():
        raise ValueError("这份历史结果没有可用于补跑结构的检查点。")
    with lock(folder / "submission.lock"):
        state = task_status(run_id) or {}
        if state.get("status") in ACTIVE or worker_is_running(folder):
            return False
        saved = load_search(username, run_id)
        result = (saved or {}).get("result")
        if not result or not result_structure_pending(result) or not task_inputs(run_id):
            raise ValueError("此任务当前没有可补跑的结构步骤。")
        structure_checkpoint(run_id, state, result["multichannel"])
        next_state = {key: state[key] for key in ("signature", "artifact_directory", "cci_task_id") if key in state}
        next_state.update(status="starting", ticket=uuid4().hex, started=time(), progress=0,
                          structure_retry_user=username, message="准备补跑结构比对")
        return launch_worker(run_id, folder, next_state)


def retry_structure(run_id, username, state, emit):
    from .mining_evaluation import PROPERTIES, integrated_rank, screen_candidates

    saved = load_search(username, run_id)
    previous = saved["result"]
    result = deepcopy(previous)
    mining = result["multichannel"]
    checkpoint, (_, step, examples, basis, literature, _) = structure_checkpoint(run_id, state, mining)
    old_screening = mining["screening"]
    if "literature" in old_screening:
        literature = old_screening["literature"]
    union = mining["union"]
    emit({"tool": "run_progress", "status": "working", "progress": 5, "message": "核查已保存示例酶的结构"})

    def progress(phase, completed, total):
        start, end = (5, 70) if phase == "候选结构查询" else (70, 97)
        emit({"tool": "run_progress", "status": "working", "progress": start + int((end - start) * completed / total),
              "message": phase, "completed": completed, "total": total})

    retained, screening = screen_candidates(
        union, examples, step, PROPERTIES, structure_lookup_online=True, reference_basis=basis, literature=literature,
        checkpoints=checkpoint.section("alignment_batches"), progress=progress,
    )
    if "literature_recheck" in old_screening:
        screening["literature_recheck"] = old_screening["literature_recheck"]
    mining["screening"] = screening
    mining["overall_ranking"] = integrated_rank(retained, mining["r7_ranking"], saved["options"].get("weights"),
                                                mining.get("property_prediction"))
    result["steps"][0]["candidates"] = result["candidate_pool"]["reaction"] = union
    for name in ("screening", "overall_ranking", "union"):
        write_json(checkpoint.directory / f"{name}.json", mining[name])
    update_saved_result(username, run_id, previous, result)
    return result


def run_task(run_id, ticket):
    folder = task_directory(run_id)
    with lock(folder / "worker.lock"):
        state = read_task_file(folder / "status.json")
        if state is None or state["ticket"] != ticket:
            return
        payload = task_inputs(run_id)
        if input_signature([1, payload]) != state["signature"]:
            raise ValueError("任务输入与已保存的检查点不一致。")
        checkpoint = Checkpoints(folder / "stages" / state["signature"])
        state["status"] = "running"
        write_json(folder / "status.json", state)
        if "structure_retry_user" not in state:
            update_search_options(run_id, payload["options"])
        run_analysis(run_id, payload, checkpoint, state, folder / "status.json")


def run_analysis(run_id, payload, checkpoint, state, status_path):
    from .agent import (LiteratureTextsRequired, PredictionMaterialsRequired, ReactionChoicesRequired,
                        ReactionDetailsRequired, execute, finish_prediction_review)

    updates = Lock()
    completed_channels = set()

    def update(**fields):
        state.update(fields)
        write_json(status_path, state)

    def emit(event):
        tool, status = event["tool"], event["status"]
        if tool == "ezhit" and status == "compute_progress":
            completed, total = event.get("completed"), event.get("total")
            message = event.get("message") or "EzHit 候选评分"
            if event.get("phase") == "waiting_memory":
                with updates:
                    update(message=message, waiting_memory=True)
                return
            with updates:
                state.pop("waiting_memory", None)
                if event.get("message") and not total:
                    update(message=message)
            if type(total) is int and type(completed) is int and 0 <= completed <= total and total > 0:
                emit({"tool": "run_progress", "status": "working", "progress": 60 + int(22 * completed / total),
                      "message": "EzHit 候选评分", "completed": completed, "total": total})
            return
        with updates:
            if tool == "run_progress":
                if event.get("total", 0):
                    now = time()
                    phase = event["message"]
                    previous = state.get("candidate_progress", {})
                    completed, total = event["completed"], event["total"]
                    if previous.get("phase") == phase and previous["total"] == total:
                        started = previous["started"]
                        initial_completed = previous.get("initial_completed", 0)
                        if now - previous["updated"] < 1 and completed < total:
                            return
                    else:
                        started = now
                        initial_completed = completed
                    state["candidate_progress"] = {"phase": phase, "completed": completed, "total": total,
                                                   "started": started, "updated": now, "initial_completed": initial_completed}
                    if completed == total:
                        state.setdefault("candidate_timings", {})[phase] = {
                            "total": total, "started": started, "finished": now,
                        }
                else:
                    state.pop("candidate_progress", None)
                update(message=event["message"], progress=min(99, max(state["progress"], event["progress"])))
            elif tool == "ezhit" and status == "monitor" and re.fullmatch(r"http://127\.0\.0\.1:\d+/", event["url"]):
                update(monitor_url=event["url"])
            elif tool == "ezhit" and status == "task_identity":
                update(**{name: event[name] for name in ("cci_task_id", "cci_manifest") if name in event})
            elif tool == "ezhit" and status == "backend":
                state.pop("waiting_memory", None)
                if event["backend"] != "本机 CPU":
                    state.pop("notice", None)
                if state.get("candidate_progress", {}).get("phase") == "EzHit 候选评分":
                    state.pop("candidate_progress", None)
                update(ezhit_backend=event["backend"], message=f"EzHit · {event['backend']}")
            elif tool == "ezhit" and status == "backend_route":
                update(ezhit_route=event["route"])
            elif tool == "ezhit" and status == "backend_unavailable":
                update(notice=event["message"])
            elif tool == "ezhit" and status == "checkpoint_saved":
                update(ezhit_checkpoint=event["completed"])
            elif tool == "ezhit" and status == "compute_pending":
                update(compute_wait_reason=event["message"], message="EzHit 等待算力")
            elif tool == "ezhit" and status in {"cpu_fallback", "cpu_running", "queued", "reconnecting", "publication_pending"}:
                update(message=event["message"], **({"notice": event["message"]} if status in {"cpu_fallback", "publication_pending"} else {}))
            elif tool in CHANNELS and "target" in event:
                state.setdefault("channel_progress", {})[tool] = {
                    "complete": event["complete"], "candidate_count": event.get("candidate_count", 0),
                    "candidate_file": event.get("candidate_file"),
                }
                if event["complete"]:
                    completed_channels.add(tool)
                if tool == "ezhit":
                    state.pop("monitor_url", None)
                    state.pop("waiting_memory", None)
                update(message=f"已完成 {len(completed_channels)}/{len(CHANNELS)} 个检索通道",
                       progress=max(state["progress"], 10 + len(completed_channels) * 17))

    options = payload["options"]
    pending = None
    try:
        if "structure_retry_user" in state:
            result = retry_structure(run_id, state["structure_retry_user"], state, emit)
        elif payload["prediction"] is not None:
            result = finish_prediction_review(payload["prediction"], structures=payload["structures"], emit=emit)
        else:
            search = {**options, "sync": False, "reaction_lookup_online": True,
                      "protein_lookup_online": True, "candidate_lookup_online": True, "manual_site_review": True}
            result = execute(**search, emit=emit, require_reaction_choices=True, sync_literature=QUERY_ONLY,
                             submitted_literature=payload["materials"], checkpoints=checkpoint)
        if "structure_retry_user" not in state:
            finish_search(run_id, result=result, options=options)
        if result_structure_pending(result):
            update(status="structure_pending", progress=100, message="结果已保存，结构比对待补", finished=time())
        else:
            update(status="completed", progress=100, message="分析完成，结果已保存", finished=time())
    except (ReactionChoicesRequired, ReactionDetailsRequired) as error:
        pending = {"pending_reactions": error.steps}
    except LiteratureTextsRequired as error:
        pending = {"pending_literature": error.papers}
    except PredictionMaterialsRequired as error:
        pending = {"pending_prediction": error.requests, "prediction_checkpoint": error.checkpoint}
    except Exception as error:
        if reason := state.get("compute_wait_reason"):
            update(status="compute_pending", message="EzHit 等待算力", notice=reason)
        else:
            traceback.print_exc()
            update(status="interrupted", notice=str(error) or type(error).__name__)
    if pending is not None:
        update_search_options(run_id, {**options, **pending})
        update(status="waiting", message="等待核对输入后继续")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run_id", type=int)
    parser.add_argument("ticket")
    args = parser.parse_args()
    run_task(args.run_id, args.ticket)
