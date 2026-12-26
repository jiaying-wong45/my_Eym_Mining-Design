"""Acceptance against saved UI components and fresh four-case workbench tasks."""
import gc
import json

from enzyme_miner.checkpoints import input_signature
from enzyme_miner.enzymind_decision import AUX_POLICY
from enzyme_miner.enzymind_p1 import MODELS, predict_p1
from enzyme_miner.sources import ROOT, write_json
from tools.enzymind_p0_open import isolated_case
from tools.enzymind_p0_v4 import prepare_workbench
from tools.enzymind_p0_workbench import REQUESTS


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def prepare(output):
    import os
    if (base := os.environ.get("ENZYME_MINER_LONGSEQ_OUTPUT")) and output.resolve().parent == ROOT.joinpath(base).resolve() and output.name != "R00":
        from tools.enzymind_p0_workbench import configure
        work = output / "workbench"
        configure(work)
        os.environ["ENZYME_MINER_P0_PRIOR_MODELS"] = str(output.parent / "R00/workbench/models" if output.name.startswith("R")
                                                         else output / "workbench/models")
        return work
    work = prepare_workbench(output)
    index = output / "cache/structure/prior_sources.json"
    if not index.is_file():
        sources = {}
        prior = ROOT / "results/EnzyMind_P0/p0_v4_1"
        if (prior / "run.json").exists():
            for attempt in read(prior / "run.json").get("primary", {}).values():
                export = prior / "workbench" / attempt / "exports/candidate_overall_ranking.json"
                if export.exists():
                    for row in read(export)["candidates"]:
                        item = row.get("coordinate_source")
                        if item and not item.get("partial") and not item.get("template_dependent"):
                            sources.setdefault(row["sequence_id"], item)
        write_json(index, sources)
    return work


def ranks(mining, decision):
    return input_signature([decision, mining["overall_ranking"], mining["p0_decision_input"]["candidate_ids"],
                            [(r["sequence_id"], r.get("performance"), r.get("performance_score"))
                             for r in mining["union"]]])


def live_case(work, case, config):
    folder = work / case
    done = folder / "properties.json"
    if done.exists():
        saved = read(done)
        ids = saved["decision"]["candidate_ids"]
        if (ids and saved["decision"].get("policy") == AUX_POLICY and saved["ui"] and saved["unchanged"]
                and all(set(saved["models"].get(name, {})) == set(ids) and
                        all(r["status"] == "ok" for r in saved["models"][name].values()) for name in MODELS)):
            return saved
    # A terminated test runner may leave a workbench task with a saved ticket.
    if (folder / "workbench.json").exists():
        from enzyme_miner.workbench_tasks import start_task, task_status
        task = read(folder / "workbench.json").get("task_id")
        if task and (task_status(task) or {}).get("status") == "interrupted":
            start_task(f"EnzyMind P0 {case}", task)
    original = not (folder / "first_submission.json").exists()
    trace, result, methods = isolated_case(work, case, attempt=case, original_only=original, switch_back=True)
    if trace.get("state") == "waiting" and not result and original:
        trace, result, methods = isolated_case(work, case, attempt=case, switch_back=True)
    if not result or not all(m in methods for m in ("V6","V3")) or trace.get("state") == "failed":
        raise RuntimeError(trace.get("issue") or trace.get("state") or "No decision")
    mining = result["multichannel"]
    decision = methods["V3"]["decision"]
    ids = mining["p0_decision_input"]["candidate_ids"]
    if (not ids or decision.get("policy") != AUX_POLICY or decision["candidate_ids"] != ids or
            decision["rankings"]["V6"] != methods["V6"]["decision"]["rankings"]["V6"]):
        raise ValueError("Workbench policy, retrieval pool or ranking mismatch")
    artifact = ROOT / mining["artifact_directory"] / "decision_ranking.json"
    before = ranks(mining, decision)
    control = list(decision["rankings"]["V6"])
    verified = all(v["check"]["download"] and v["check"]["original_download"] for v in methods.values())
    verified = verified and methods["V6"]["check"].get("switch_back", False)
    original_files = [artifact, folder / "exports/candidate_overall_ranking.json",
                      *(folder / "exports" / f"decision_ranking_{m}.csv" for m in ("V3","V6"))]
    from enzyme_miner.sources import digest
    snapshot = [digest(p) for p in original_files]
    data, unchanged = {}, True
    for name in MODELS:
        if name in config:
            data.update(predict_p1(mining, ids, {name:config[name]}, work.parent / "native"))
            unchanged &= ranks(mining, decision) == before
    if all(m in data and all(r["status"] == "ok" for r in data[m].values()) for m in MODELS):
        both = predict_p1(mining, ids, config, work.parent / "native")
        unchanged &= all(both[m][k]["score"] == data[m][k]["score"] for k in ids for m in MODELS)
    unchanged &= ranks(mining, decision) == ranks(mining, read(artifact)) == before
    unchanged &= snapshot == [digest(p) for p in original_files]
    item = {"task_id":trace["task_id"], "actions":trace["actions"], "state":trace["state"],
            "decision":decision, "control":control, "unchanged":unchanged,
            "ui":verified, "models":data, "overall":[r["sequence_id"] for r in mining["overall_ranking"]["ranking"]],
            "accessions":{row["sequence_id"]:row.get("accession") for row in mining["union"] if row["sequence_id"] in ids},
            "lengths":{row["sequence_id"]:len(row["sequence"]) for row in mining["union"] if row["sequence_id"] in ids}}
    write_json(done,item)
    return item


def workbench(output, config):
    work = prepare(output)
    cases = {}
    for case in REQUESTS:
        try:
            cases[case] = live_case(work, case, config)
            print(case, "UI", cases[case]["ui"], "ranks", cases[case]["unchanged"], flush=True)
        except (KeyError, OSError, RuntimeError, ValueError, AssertionError) as exc:
            print(case, "incomplete", repr(exc), flush=True)
            cases[case] = {"issue":str(exc)}
        gc.collect()
    return cases


def deliver(output, cases, rows, live, mode):
    from tools.enzymind_p1_results import report
    report(output, cases, rows, live, mode)
