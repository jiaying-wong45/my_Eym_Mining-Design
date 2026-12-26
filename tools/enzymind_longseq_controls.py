"""Crossed channel runs on frozen reaction and public query inputs. No labels."""

import os, sys, time
from tools.enzymind_longseq_baseline import OUT, prepare_run


def artifact(folder):
    from enzyme_miner.compatibility.inputs import read_json

    case = read_json(folder / "workbench.json")
    task = folder.parent / "tasks" / str(case["task_id"])
    stages = [p.parent for p in task.glob("stages/*/mining_*/decision_ranking.json")]
    if len(stages) != 1:
        raise ValueError(f"Expected one final decision for {folder}")
    return stages[0]


def control(out, run):
    if run not in ("R01", "R10"):
        raise ValueError(run)
    work = prepare_run(out, run)
    os.environ["ENZYME_MINER_EZHIT_CACHE_ONLY"] = "1"
    from enzyme_miner.multichannel import (
        agent_options,
        dispatch,
        AGENT_CONFIG,
        read_json,
        structural_retrieval,
        write_json,
        rank_mined_union,
        link_exact,
        candidate_union,
        CURRENT_LIBRARY,
        library_context,
        with_full_domains,
    )
    from tools.enzymind_p0_workbench import REQUESTS
    from enzyme_miner.sources import digest

    config = read_json(AGENT_CONFIG)
    context = library_context(CURRENT_LIBRARY)
    for case in REQUESTS:
        baseline = out / "R00/workbench" / case
        path = artifact(baseline)
        key, target = read_json(path / "resolved_reaction.json")["target"]
        if target["annotation_species"]:
            raise ValueError("A changed species constraint requires a fresh workbench run")
        start = time.monotonic()
        dest = work / case
        dest.mkdir(parents=True, exist_ok=True)
        args = agent_options(dest, True)
        args.frozen_context = context
        args.candidate_lookup_online = True
        args.resume_channels = False
        structural_retrieval(target, config["minimum_drfp_tanimoto"])
        _, step, examples, _, _, merge = read_json(path / "reference_evidence.json")
        if merge:
            target["merge_public_candidates"] = True
        if examples:
            target["interactive_references"] = examples
            if target.get("reaction_smiles"):
                target["blocked_channels"].pop("homology", None)
        # Public rows contain the archived external response, before local sequence projection.
        if step:
            anno = path / "annotation" / key
            state = read_json(anno / "status.json")
            public = []
            if state.get("lookup"):
                if digest(anno / "candidates.json") != state["candidate_sha256"]:
                    raise ValueError("Unverified public snapshot")
                public = [
                    r
                    for c in read_json(anno / "candidates.json")
                    for r in c.get("records", ())
                    if r.get("sequence_sha256") and "retrieval_evidence" in r
                ]
            args.public_reaction_lookup = lambda: (
                public,
                state.get("lookup") or {"status": "not_applicable"},
            )
        manifest = dispatch(args, config, {key: target}, dest)
        results = {}
        for name, block in manifest["channels"].items():
            detail = block["targets"][key]
            status = read_json(dest / detail["status_file"]) if "status_file" in detail else {}
            rows = read_json(dest / detail["candidate_file"]) if "candidate_file" in detail else []
            if name == "annotation" and run == "R01":
                rows = [link_exact(r, context[0]) for r in rows]
            if detail["status"] == "failed":
                raise ValueError(str(detail.get("error")))
            results[name] = {**status, **detail, "candidates": rows}
        union = with_full_domains(candidate_union(results), args.sources, CURRENT_LIBRARY)
        prev = read_json(path / "r7_ranking.json")
        ranking = rank_mined_union(
            results,
            union,
            dest / "ezhit" / key / "scores.json",
            reranker=prev["requested_reranker"],
            limit=prev["requested_shortlist_k"],
        )
        write_json(dest / "r7_ranking.json", ranking)
        write_json(dest / "union.json", union)
        identical = ranking["shortlist"] == prev["shortlist"]
        write_json(
            dest / "control.json",
            dict(
                database=context[1],
                key=key,
                elapsed=time.monotonic() - start,
                public_rows=len(public) if step else 0,
                same_shortlist=identical,
                case=case,
                baseline=path.relative_to(out).as_posix(),
            ),
        )
        print(run, case, len(union), identical, [(k, v["status"]) for k, v in results.items()], flush=True)


if __name__ == "__main__":
    control(OUT, sys.argv[1])
