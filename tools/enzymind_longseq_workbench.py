"""Fresh isolated workbench tasks. Reopen the same saved rankings after inference."""
import gc
from pathlib import Path

from enzyme_miner.enzymind_p1 import P1
from enzyme_miner.sources import ROOT, digest, write_json
from tools.enzymind_p0_open import isolated_case
from tools.enzymind_p0_workbench import REQUESTS
from tools.enzymind_p1_acceptance import prepare, ranks, read


def snapshot(work, case, *, after=False):
    folder = work / case
    saved = folder / "workbench.json"
    if saved.exists():
        from enzyme_miner.workbench_tasks import start_task, task_status
        task = read(saved).get("task_id")
        if task and (task_status(task) or {}).get("status") == "interrupted":
            start_task(f"EnzyMind P0 {case}", task)
    original = not saved.exists()
    trace, result, methods = isolated_case(work, case, attempt=case, original_only=original, switch_back=True)
    if original and trace.get("state") == "waiting" and not result:
        trace, result, methods = isolated_case(work, case, attempt=case, switch_back=True)
    if not result or trace.get("state") == "failed" or set(methods) != {"V3", "V6"}:
        raise RuntimeError(trace.get("issue") or trace.get("state") or "No rankings")
    m = result["multichannel"]
    ids = m["p0_decision_input"]["candidate_ids"]
    artifact = ROOT / m["artifact_directory"] / "decision_ranking.json"
    decision = read(artifact)
    if (not ids or ids != decision["candidate_ids"] or not methods["V6"]["check"]["switch_back"]
            or not all(v["check"]["download"] and v["check"]["original_download"] for v in methods.values())):
        raise ValueError("Decision pool, method switch or user exports mismatch")
    files = [artifact, *(folder / "exports" / f"decision_ranking_{name}.csv" for name in ("V3", "V6")),
             folder / "exports/candidate_overall_ranking.json"]
    record = dict(task=trace["task_id"], state=trace["state"], ids=ids, request=trace["request"],
                  ranks=ranks(m, decision), files=[digest(p) for p in files])
    baseline = folder / "longseq_before.json"
    if after:
        if read(baseline) != record:
            raise ValueError("Saved decision or downloads changed")
    elif not baseline.exists():
        write_json(baseline, record)
    return record


def fresh(output):
    work = prepare(output)
    for case in REQUESTS:
        if (work / case / "longseq_before.json").exists():
            continue
        try:
            item = snapshot(work, case)
            print(case, item["task"], len(item["ids"]), item["state"], flush=True)
        except (KeyError, OSError, ValueError, RuntimeError, AssertionError) as error:
            print(case, "incomplete", repr(error), flush=True)
        gc.collect()


def validate(output, samples, results, profiles):
    from enzyme_miner.enzymind_longseq import METHODS
    from enzyme_miner.enzymind_p1 import predict_p1
    fresh(output)
    work=prepare(output)
    records={}
    for case in REQUESTS:
        folder=work/case
        before=read(folder/"longseq_before.json")
        mining=read(folder/"result.json")["multichannel"]
        artifact=ROOT/mining["artifact_directory"]/"decision_ranking.json"
        decision=read(artifact)
        ids=mining["p0_decision_input"]["candidate_ids"]
        if before["ranks"]!=ranks(mining,decision) or before["ids"]!=ids:
            raise ValueError("Workbench changed before validation")
        properties={}
        for model in results:
            rows=predict_p1(mining,ids,{model:profiles[model]},output,
                            longseq_methods=METHODS[model])[model]
            if set(rows)!=set(ids) or ranks(mining,decision)!=before["ranks"]:
                raise ValueError("Changed workbench inputs or ranks")
            properties[model]=rows
            for k,v in rows.items():
                if k in results[model] and any(row["score"]!=results[model][k][m]["score"]
                                                for m,row in v.items()):
                    raise ValueError("Inconsistent shared sequence")
                results[model].setdefault(k,v)
        if ranks(mining,read(artifact))!=before["ranks"]:
            raise ValueError("On-disk decision changed")
        record=snapshot(work,case,after=True)
        by_id={r["sequence_id"]:r for r in mining["union"]}
        for sid in ids:
            row=by_id[sid]
            samples.append(dict(dataset="workbench",condition=case,sample_id=row.get("accession") or sid,
                                sequence_id=sid,sequence=row["sequence"],
                                sources={model:{m:v["source"] for m,v in data[sid].items()}
                                         for model,data in properties.items()}))
        records[case]=dict(task=record["task"], state=record["state"], n=len(ids),
                           overall=len(mining["overall_ranking"]["ranking"]),unchanged=True)
        write_json(folder/"longseq_after.json",dict(snapshot=record,properties=properties))
        print(case,records[case],flush=True)
        gc.collect()
    return records


if __name__ == "__main__":
    fresh(P1 / "longseq_v1")
