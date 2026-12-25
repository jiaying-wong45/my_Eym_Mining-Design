"""Replay the frozen v4.1 decision sets and run the two independent P1 adapters."""
import argparse
from collections import Counter
import csv
from datetime import datetime
import json
from pathlib import Path

from enzyme_miner.enzymind_decision import AUX_POLICY, PRIMARY, ORDER, replay
from enzyme_miner.enzymind_p0 import attach_auxiliary
from enzyme_miner.enzymind_p1 import MODELS, P1, config_profiles, predict_p1
from enzyme_miner.enzymind_p0_report import auxiliary_scores
from enzyme_miner.ezhit_full_worker import read_library
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256
from enzyme_miner.sources import ROOT, digest, write_json

BASE = ROOT / "results/EnzyMind_P0/p0_v4_1/p0_results.csv"
CASES = {"C1": (1,147,9), "C2": (2,48,10), "C3": (5,2890,10), "C4": (4,84,10)}


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def require(test, message):
    if not test:
        raise ValueError(message)


def frozen():
    with BASE.open(encoding="utf-8-sig", newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["run_id"] == "p0_v4_1" and
                r["run_type"] == "workbench" and r["primary"].strip().lower() == "true"]
    library, checksum = read_library(CURRENT_LIBRARY)
    require(checksum == CURRENT_SHA256 and len(rows) == 3169, "Unexpected library or baseline")
    scenarios, candidates = {}, {}
    for case, (task, u, d) in CASES.items():
        pool = [r for r in rows if r["scenario"] == case and int(r["task_id"]) == task]
        selected = {r["sequence_id"]: r for r in pool if r["decision_pool"].strip().lower() == "true"}
        require(len({r["sequence_id"] for r in pool}) == len(pool) == u and len(selected) == d, "Bad primary scope")
        def fetch(name, ids):
            return {k: float(selected[k]["adaptive_" + name + "_score"]) for k in ids
                    if selected[k]["adaptive_" + name + "_score"]}
        old = replay(selected, 5, fetch, True, eligible=ORDER)
        require(all(int(selected[k]["V6_rank"]) == n for n,k in enumerate(old["robust"],1)), "Legacy order changed")
        base = replay(selected, 5, fetch, True, eligible=PRIMARY)
        decision = {"policy": AUX_POLICY, "adaptive": base, "candidate_ids": list(selected), "k": 5,
                    "rankings": {"V6": base["robust"]}}
        aux = {k: {"status": "ok", "score": v, "source": selected[k]["adaptive_EZSpecificity_source"]}
               for k,v in fetch("EZSpecificity", selected).items()}
        def unavailable(_):
            raise RuntimeError("Auxiliary service unavailable")
        check = json.dumps(decision, sort_keys=True)
        for source in (unavailable, lambda _: ({}, {}), lambda _: (aux, {})):
            actual = attach_auxiliary(decision, source)
            require(json.dumps({k:actual[k] for k in decision}, sort_keys=True) == check, "Auxiliary changed ranking")
        old_positions = [int(selected[k]["V6_rank"]) for k in base["robust"][:5]]
        require(old_positions == ([1,2,3,4,7] if case=="C1" else [1,2,3,4,5]), "Unexpected regression")
        print(case, "old positions", old_positions, "auxiliary", len(auxiliary_scores(actual)), flush=True)
        scenarios[case] = {"task_id":task, "decision":actual, "control":old["robust"], "overall": None,
                           "accessions":{key:r["accession"] for key,r in selected.items()}}
        for key in selected:
            candidates[key] = {"sequence_id":key, "sequence":library["proteins"][key]["sequence"]}
    require(len(candidates)==39, "Wrong distinct sequence count")
    return scenarios, list(candidates.values())


def fixed(output, config):
    cases, rows = frozen()
    folder = output / "fixed"
    if not (folder / "decisions.json").exists():
        write_json(folder / "decisions.json", cases)
    else:
        require(read(folder / "decisions.json") == json.loads(json.dumps(cases)), "Fixed input or replay changed")
    # The two author probes should be full length. Keep the long record in the batch.
    ordered = [r["sequence_id"] for r in sorted(rows, key=lambda r: len(r["sequence"]) > 1022)]
    mining = {"union":rows}
    for name in MODELS:
        if name not in config:
            print(name, "not configured")
            continue
        ids = ordered
        for saved in (output / "native" / name).glob("*/request.json"):
            request = read(saved)
            original = [r["sequence_id"] for r in request["rows"]]
            if request["compare"] and len(original) == len(ordered) and set(original) == set(ordered):
                ids = original
                break
        path = folder / name / "first.json"
        first = read(path) if path.exists() else {}
        if first:
            require(set(first) == set(ids), "Saved predictions do not match D")
        if not first or any(item.get("status") != "ok" for item in first.values()):
            compare = not any(item.get("status") == "ok" for item in first.values())
            result = predict_p1(mining, ids, {name:config[name]}, output/"native", compare=compare)[name]
            for key,item in result.items():
                if first.get(key,{}).get("status") != "ok":
                    first[key] = item
            write_json(path, first)
        print(name, Counter(item["status"] for item in first.values()), flush=True)
        if all(r["status"] == "ok" for r in first.values()):
            path = folder / name / "repeat.json"
            repeat = read(path) if path.exists() else predict_p1(mining, ids, {name:config[name]}, output/"native")[name]
            require(all(repeat[k]["source"] == "exact_cache" and repeat[k]["score"] == first[k]["score"]
                        and repeat[k]["scope"] == first[k]["scope"] for k in ids), "Cache verification failed")
            if not path.exists():
                write_json(path, repeat)
    return cases, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("fixed","full"), required=True)
    parser.add_argument("--output-root", type=Path, default=P1)
    parser.add_argument("--run-id", default="p1_v1")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if Path(args.run_id).name != args.run_id or args.run_id in ("",".",".."):
        parser.error("Expected a single run name")
    output = (args.output_root / args.run_id).resolve()
    if not output.is_relative_to(P1.resolve()):
        parser.error("Use the independent results/EnzyMind_P1 folder")
    if output.exists() and not args.resume and any(output.iterdir()):
        output = output.with_name(output.name + datetime.now().strftime("_%Y%m%d_%H%M%S_%f"))
    print("P1 output", output, flush=True)
    config = config_profiles()
    marker = output / "run.json"
    from enzyme_miner.checkpoints import input_signature
    identity = {"suite":"p1-v1","mode":args.mode,"run_id":output.name,"policy":AUX_POLICY,
                "baseline":digest(BASE),"assets":input_signature(config)}
    if args.resume:
        if not marker.is_file() or read(marker) != identity:
            parser.error("Mismatched run, mode, baseline or assets")
    else:
        write_json(marker, identity)
    cases, rows = fixed(output, config)
    from tools.enzymind_p1_acceptance import deliver, workbench
    live = workbench(output, config) if args.mode == "full" else {}
    deliver(output, cases, rows, live, args.mode)


if __name__ == "__main__":
    main()
