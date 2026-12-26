"""Resume the isolated long-sequence acceptance via the production workbench."""

import argparse, gc, json, os, subprocess, sys, time
from pathlib import Path
from tools.enzymind_longseq_baseline import RUNS, ROOT, OUT, baseline, prepare_run

STAGES = ("baseline", "longseq", "library", "retrieval", "structure", "family", "generalization", "workbench")


def read(path):
    return json.loads(path.read_bytes())


def verify_run(out, run):
    from enzyme_miner.sources import digest, write_json
    from enzyme_miner.checkpoints import input_signature
    from enzyme_miner.mining_frozen import CURRENT_LIBRARY
    from tools.enzymind_p0_workbench import REQUESTS
    from tools.enzymind_longseq_scenarios import SCENARIOS

    files = [
        "enzyme_miner/" + p + ".py"
        for p in (
            "mining_frozen",
            "mining_union",
            "mining_evaluation",
            "multichannel",
            "structures",
            "structure_cache",
            "reactions",
            "mining_ranking",
            "enzymind_p0",
            "enzymind_decision",
        )
    ]
    files += [
        "experiments/phase3_multispecies_hydrolysis.json",
        "enzyme_miner/enzymind_interpro_extensions.json",
    ]
    target = out / run / "inputs.json"
    key = input_signature(
        [
            SCENARIOS if run.startswith(("G", "M")) else REQUESTS,
            run,
            "exclude-af3",
            digest(CURRENT_LIBRARY),
            digest(out / "library/snapshot.json")
            if run.endswith("1") and run != "R01" or run == "R10"
            else None,
            {s: digest(ROOT / s) for s in files},
        ]
    )
    if target.exists() and read(target)["identity"] != key:
        raise RuntimeError(
            "Inputs or code changed. Retain prior tasks and use a new isolated --output directory."
        )
    profile = os.environ.get("ENZYME_MINER_P0_CONFIG")
    settings = (
        [Path(profile)]
        if profile
        else [
            ROOT / "results/EnzyMind_P0" / kind / "runtime.json" for kind in ("resources", "open_resources")
        ]
    )
    sources = [
        "workbench_tasks",
        "mining_homology",
        "mining_pfam_cache",
        "domain_evidence",
        "mining_ezhit_expansion",
        "enzymind_p0_report",
        "mining_structure_review",
    ]
    settings.extend(ROOT / "enzyme_miner" / (name + ".py") for name in sources)
    settings.extend(
        ROOT / "enzyme_miner" / (name + ".json")
        for name in ("enzymind_interpro_families", "enzymind_family_profiles")
    )
    runtime = input_signature([digest(p) if p.is_file() else None for p in settings])
    previous = read(target) if target.is_file() else {}
    if previous.get("runtime", runtime) != runtime:
        raise RuntimeError("Workbench models or dependencies changed. Use a new isolated --output directory.")
    if not previous.get("runtime"):
        write_json(target, dict(identity=key, runtime=runtime))


def ui(out, run, cases=None):
    base = prepare_run(out, run)
    from tools.enzymind_p2_acceptance import workbench
    from enzyme_miner.enzymind_p2 import MODELS
    from tools.enzymind_p0_workbench import REQUESTS

    missing = workbench(base, MODELS, cases=cases or list(REQUESTS))
    if missing:
        raise RuntimeError(str(missing))


def structures(out):
    verify_run(out, "R11")
    base = prepare_run(out, "R11")
    from tools.enzymind_longseq_workbench import snapshot
    from tools.enzymind_p0_workbench import REQUESTS, configure
    from enzyme_miner.workbench_tasks import start_structure_retry, task_status
    from enzyme_miner.sources import write_json
    from tools.enzymind_longseq_fixed import fixed
    from tools.enzymind_longseq_coordinates import index
    from tools.enzymind_longseq_retry import refresh_sources
    from enzyme_miner.sources import digest

    work = base / "workbench"
    configure(work)
    problems = []
    index(out)
    revision = digest(out / "library/coordinates.json")
    for case in REQUESTS:
        folder = work / case
        before = folder / "longseq_before.json"
        if not before.exists():
            problems.append(case + " no completed retrieval")
            continue
        task = read(before)["task"]
        state = task_status(task)
        receipt = folder / "structure_retry.json"
        if state.get("status") != "structure_pending":
            continue
        if (
            receipt.exists()
            and read(receipt).get("ticket") == state.get("ticket")
            and read(receipt).get("coordinates") == revision
            and os.environ.get("ENZYME_MINER_EXPLICIT_STRUCTURE_RECHECK") != "1"
        ):
            if refresh_sources(work, case) != "requires_alignment":
                continue
        first = folder / "pre_structure.json"
        if not first.exists():
            write_json(first, read(before))
        if start_structure_retry("EnzyMind P0 " + case, task):
            while True:
                current = task_status(task)
                if current["status"] not in ("running", "starting"):
                    break
                time.sleep(5)
            if current["status"] not in ("completed", "structure_pending"):
                problems.append(case + " " + current.get("message", "structure failed"))
                continue
            result = snapshot(work, case)
            write_json(before, result)
            write_json(
                receipt,
                dict(
                    ticket=current["ticket"],
                    coordinates=revision,
                    state=current["status"],
                    old_rank=read(first)["ranks"],
                    new_rank=result["ranks"],
                    source_policy="public and local; AF3 excluded",
                ),
            )
            if current["status"] == "structure_pending":
                refresh_sources(work, case)
        gc.collect()
    index(out)
    errors = fixed(out, ["DEKP"])
    if errors or problems:
        raise RuntimeError(str([errors, problems]))


def run(out, stage):
    os.environ["ENZYME_MINER_EXCLUDE_AF3"] = "1"
    if stage == "baseline":
        verify_run(out, "R00")
        baseline(out)
    elif stage == "longseq":
        from enzyme_miner.enzymind_p2 import MODELS, config_profiles
        from tools.enzymind_longseq_assays import evaluate
        from tools.enzymind_longseq_fixed import fixed
        from tools.enzymind_residue_probe import probe

        if not set(MODELS) <= config_profiles().keys():
            raise RuntimeError("Missing model configuration")
        problems = []
        for f in (probe, fixed, evaluate):
            try:
                problems.extend(f(out) or [])
            except Exception as e:
                problems.append([f.__name__, str(e)])
        if problems:
            raise RuntimeError(str(problems)[:400])
    elif stage == "library":
        from tools.enzymind_snapshot import build

        build(out)
    elif stage in ("R01", "R10"):
        from tools.enzymind_longseq_controls import control

        verify_run(out, stage)
        control(out, stage)
    elif stage == "R11":
        verify_run(out, stage)
        baseline(out, "R11")
    elif stage == "structure":
        structures(out)
    elif stage == "family":
        from tools.enzymind_longseq_external import scan

        scan(out)
    elif stage in ("G00", "G11", "M00", "M11"):
        from tools.enzymind_longseq_scenarios import scenarios

        verify_run(out, stage)
        failures = scenarios(out, stage)
        if failures and stage == "G00":
            failures = scenarios(out, stage)
        if failures:
            raise RuntimeError(f"Pending workbench cases {failures}")
    elif stage == "workbench":
        verify_run(out, "R11")
        ui(out, "R11")
    else:
        raise ValueError(stage)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--stage", choices=("all", *STAGES), default="all")
    p.add_argument("--output", type=Path, default=OUT)
    p.add_argument("--resume", action="store_true")
    p.add_argument(
        "--worker", choices=(*STAGES, "G00", "G11", "M00", "M11", "R11", "R01", "R10"), help=argparse.SUPPRESS
    )
    args = p.parse_args()
    out = args.output.resolve()
    if not out.is_relative_to(RUNS.resolve()) or out == RUNS.resolve():
        p.error("Use an isolated results/EnzyMind_longseq_p0 subdirectory")
    if args.worker:
        run(out, args.worker)
        return
    if out.is_dir() and any(out.iterdir()) and not args.resume:
        p.error("Existing outputs require --resume")
    out.mkdir(parents=True, exist_ok=True)
    os.environ["ENZYME_MINER_EXCLUDE_AF3"] = "1"
    from enzyme_miner.sources import write_json

    if args.stage == "structure" and args.resume:
        os.environ["ENZYME_MINER_EXPLICIT_STRUCTURE_RECHECK"] = "1"
    status = out / "stages.json"
    state = read(status) if status.exists() else {}
    failed = []
    for name in STAGES if args.stage == "all" else [args.stage]:
        children = {
            "retrieval": ["R01", "R10", "R11"],
            "generalization": ["G00", "G11", "M00", "M11", "family"],
        }.get(name, [name])
        errors = []
        for task in children:
            print("Stage", name, task, flush=True)
            state[name] = dict(status="running", task=task, failed=errors)
            write_json(status, state)
            rc = subprocess.call(
                [
                    sys.executable,
                    "-m",
                    "tools.run_enzymind_longseq_p0",
                    "--worker",
                    task,
                    "--output",
                    str(out),
                ],
                cwd=ROOT,
            )
            if rc:
                errors.append(task)
        state[name] = dict(status="partial" if errors else "executed", failed=errors)
        write_json(status, state)
        if errors:
            failed.append(name)
    if args.stage in ("all", "workbench"):
        from tools.enzymind_longseq_report import cases, requests, summary

        failed.extend(summary(out, requests(out), cases(out), state))
    for name in sorted(set(failed)):
        print(
            f"python -m tools.run_enzymind_longseq_p0 --stage {name} --output {out.relative_to(ROOT).as_posix()} --resume"
        )
    return 2 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
