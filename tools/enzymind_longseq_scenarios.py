"""Small development controls. Select the reactions before reading any labels."""

from tools.enzymind_longseq_baseline import OUT, prepare_run
import gc, sys, os, time

# Three other public hydrolyses from the existing six-reaction index.
SCENARIOS = {
    "new": ("请找能催化棉子糖水解生成蔗糖和 D-半乳糖的酶。", 70276),
    "distance": ("请找能把乳糖水解成 β-D-半乳糖和 D-葡萄糖的酶。", 10077),
    "no_reference": ("请找能催化蔗糖水解生成 β-D-果糖和 α-D-葡萄糖的酶。", 33796),
}


def scenarios(out, run):
    if run not in {"G00", "G11", "M00", "M11"}:
        raise ValueError(run)
    folder = prepare_run(out, run)
    from tools.enzymind_p0_workbench import REQUESTS, configure
    from tools.enzymind_longseq_workbench import snapshot
    from enzyme_miner.sources import write_json
    from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context

    REQUESTS.clear()
    REQUESTS.update(
        {case: q for case, (q, _) in SCENARIOS.items() if not run.startswith("M") or case == "new"}
    )
    work = folder / "workbench"
    configure(work)
    if run.startswith("M"):
        os.environ["ENZYME_MINER_MASK_DIRECT"] = "1"
    db = library_context(CURRENT_LIBRARY)[1]
    write_json(folder / "config.json", dict(queries=REQUESTS, database=db, masked=run.startswith("M")))
    failures = []
    for case in REQUESTS:
        if (work / case / "longseq_before.json").exists() or (work / case / "flow.json").exists():
            continue
        start = time.monotonic()
        try:
            # Old workbench can request an explicit structure. Use the directed public
            # reaction only through the existing confirmation UI, retaining the original attempt.
            if run == "G00" and (work / case / "workbench.json").exists():
                from tools.enzymind_p0_workbench import run_workbench
                from enzyme_miner.multichannel import read_json, agent_options, drfp_path

                trace = read_json(work / case / "workbench.json")
                if trace.get("state") == "waiting" and any(
                    i.get("scope") == "structure" for i in trace.get("pending", ())
                ):
                    index = read_json(drfp_path(agent_options(work, False)))
                    (entry,) = [r for r in index["reactions"] if int(r["rhea"]) == SCENARIOS[case][1]]
                    if entry["direction"] != "LR":
                        raise ValueError("Direction mismatch")
                    run_workbench(work, case, attempt=case, supplement=entry["reaction_smiles"])
            item = snapshot(work, case)
            print(run, case, item["task"], item["state"], flush=True)
        except (KeyError, RuntimeError, OSError, ValueError, AssertionError) as e:
            folder = work / case
            if (folder / "verified_rankings.json").exists() and (folder / "result.json").exists():
                from enzyme_miner.compatibility.inputs import read_json

                m = read_json(folder / "result.json")["multichannel"]
                if m.get("decision_ranking", {}).get("status") == "insufficient_candidates":
                    checks = read_json(folder / "verified_rankings.json")
                    if not all(
                        checks[m]["check"].get("original_download") and not checks[m]["check"].get("download")
                        for m in ("V3", "V6")
                    ):
                        failures.append(case)
                        continue
                    print(run, case, "insufficient_candidates, overall download verified", flush=True)
                    write_json(folder / "timing.json", {"seconds": time.monotonic() - start})
                    write_json(
                        folder / "flow.json",
                        dict(status="insufficient_candidates", ids=m["p0_decision_input"]["candidate_ids"]),
                    )
                    continue
            print(run, case, str(e)[:240], flush=True)
            failures.append(case)
        write_json(work / case / "timing.json", {"seconds": time.monotonic() - start})
        gc.collect()
    return failures


if __name__ == "__main__":
    sys.exit(bool(scenarios(OUT, sys.argv[1])))
