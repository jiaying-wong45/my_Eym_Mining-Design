"""Reproducible P2 validation. Each model has its own, resumable control and batch."""

import argparse
import math
import re
from collections import Counter

from enzyme_miner.checkpoints import input_signature
from enzyme_miner.enzymind_p2 import (
    MODELS,
    P2,
    config_profiles,
    directed_input,
    match_batch,
    native_values,
    predict_p2,
    read,
    write_json,
)
from enzyme_miner.enzymind_p2_transport import dispatch
from enzyme_miner.sources import ROOT
from tools.run_enzymind_p1 import frozen


def fixed_inputs(out=None):
    """Restore only directions and candidates, never old prediction columns."""
    scenarios, proteins = frozen()
    sequences = {r["sequence_id"]: r["sequence"] for r in proteins}
    for case, record in scenarios.items():
        prior = ROOT / "results/EnzyMind_P1/longseq_v1/workbench" / case
        if out and not (prior / "result.json").exists():
            prior = out / "workbench" / case
            if not (prior / "result.json").exists():
                from tools.enzymind_longseq_workbench import fresh

                fresh(out)
        m = read(prior / "result.json")["multichannel"]
        ids = record["decision"]["candidate_ids"]
        if set(m["p0_decision_input"]["candidate_ids"]) != set(ids):
            raise ValueError("Fixed candidate identity changed")
        lookup = {r["sequence_id"]: r for r in m["union"] if r["sequence_id"] in ids}
        if any(lookup[k]["sequence"] != sequences[k] for k in ids):
            raise ValueError("Fixed full-length sequence mismatch")
        fields = (
            "sequence_id",
            "accession",
            "sequence",
            "accessions",
            "coordinate_source",
            "alphafold",
            "identifiers",
            "structure_lookup",
        )
        rows = [{k: v for k, v in lookup[sid].items() if k in fields} for sid in ids]
        yield (
            case,
            dict(
                union=rows,
                run_id=m["run_id"],
                reaction=m["reaction"],
                p2_context=dict(task_id=record["task_id"], scenario=case, run_type="fixed"),
            ),
            ids,
        )


def control(out, mining, sid, model, profile):
    destination = out / "control" / (model + ".json")
    row = next(r for r in mining["union"] if r["sequence_id"] == sid)
    reaction = mining["reaction"]
    smiles = directed_input(reaction)
    fields = {}
    if model == "DEKP":
        fields = match_batch([row], out / "structures", profile)[sid]
        if fields["structure_status"] != "exact_chain":
            raise ValueError("No matching control structure")
    key = input_signature(["control", model, sid, reaction["smiles"], smiles])
    req = dict(prediction_key=key, sequence_id=sid, sequence=row["sequence"], substrate_smiles=smiles, **fields)
    rows, meta = dispatch(out / "control", model, profile, [req], kind="independent")
    if len(rows) != 1 or rows[0]["prediction_key"] != key or rows[0]["prediction_status"] != "OK":
        raise ValueError("Standalone prediction failed")
    native_values(model, rows[0])
    data = dict(sequence_id=sid, smiles=reaction["smiles"], substrate_smiles=smiles, answer=rows[0], meta=meta)
    write_json(destination, data)
    return data


def compare(model, baseline, actual):
    native = native_values(model, baseline["answer"])
    if (
        actual["sequence_id"] != baseline["sequence_id"]
        or actual["substrate_smiles"] != baseline["substrate_smiles"]
        or actual["reaction"] != baseline["smiles"]
        or actual["calculation"] == baseline["meta"]["calculation"]
        or actual["origin"] == baseline["meta"]["origin"]
        or actual["status"] != "ok"
    ):
        raise ValueError("Inconsistent or non-independent control")
    raw_error = abs(native["raw"] - actual["raw"])
    value_error = abs(native["kcat"] - actual["kcat"])
    return dict(
        model=model,
        sequence_id=actual["sequence_id"],
        raw_error=raw_error,
        value_error=value_error,
        matched=raw_error <= 1e-6 and math.isclose(native["kcat"], actual["kcat"], abs_tol=1e-8, rel_tol=3e-6),
        native=native,
        independent=baseline["meta"]["calculation"],
        interface=actual["calculation"],
    )


def verify_repeat(first, second):
    for k, before in first.items():
        if before["status"] not in ("ok", "truncated"):
            continue
        after = second[k]
        if (
            after["source"] != "exact_cache"
            or after["submitted"]
            or any(
                before[t] != after[t]
                for t in ("raw", "kcat", "unit", "prediction_key", "calculation", "status")
            )
        ):
            raise ValueError("Repeated request did not hit the correct success cache")


def fixed(out, models, config):
    incomplete = []
    cases = list(fixed_inputs(out))
    for model in models:
        profile = config.get(model, {})
        if not profile:
            incomplete.append(model + " unconfigured")
        first_case, m, ids = cases[0]
        baseline = None
        if profile:
            try:
                baseline = control(out, m, ids[0], model, profile)
            except Exception as exc:
                print(model, "control error", repr(exc), flush=True)
                incomplete.append(model + " control")
                continue
        for case, mining, ids in cases:
            path = out / "fixed" / case / (model + ".json")
            prior = read(path)["predictions"] if path.exists() else {}
            original = input_signature(mining)
            groups = [ids[:1], ids[1:]] if case == first_case else [ids]
            results = {}
            for group in groups:
                data = predict_p2(mining, group, mining["reaction"], config, out, models=[model])[model]
                results.update(data)
                if baseline and group == ids[:1]:
                    if data[group[0]]["status"] == "ok":
                        check = compare(model, baseline, data[group[0]])
                        write_json(out / "control" / (model + "_comparison.json"), check)
                        if not check["matched"]:
                            incomplete.append(model + " control discrepancy")
                        print("Comparison", check, flush=True)
            repeat_ids = [k for k in reversed(ids) if results[k]["status"] in ("ok", "truncated")]
            repeated = {}
            if repeat_ids:
                repeated = predict_p2(mining, repeat_ids, mining["reaction"], config, out, models=[model])[
                    model
                ]
            verify_repeat(results, repeated)
            if input_signature(mining) != original:
                raise ValueError("P2 changed fixed inputs")
            for k, v in list(results.items()):
                if v["source"] == "exact_cache":
                    # A restart may find the verified receipt before the case summary was committed.
                    original_row = prior.get(k, {})
                    if original_row.get("calculation") != v["calculation"]:
                        original_row = read(out / "cache" / model / (v["prediction_key"] + ".json"))
                    if all(
                        original_row.get(t) == v[t]
                        for t in ("prediction_key", "calculation", "kcat", "raw", "unit")
                    ):
                        results[k] = original_row
                if v["status"] in ("execution_error", "unconfigured", "invalid_output"):
                    incomplete.append(f"{model} {case} {v['reason']}")
            write_json(path, dict(predictions=results, repeat=repeated))
            print(
                model,
                case,
                Counter(r["status"] for r in results.values()),
                len(repeated),
                "cache hits",
                flush=True,
            )
    return sorted(set(incomplete))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["fixed", "workbench"], required=True)
    p.add_argument("--run-id", required=True)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--models", nargs="+", choices=MODELS, default=MODELS)
    args = p.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", args.run_id) or args.run_id == "resources_v1":
        p.error("Invalid output id")
    out = P2 / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    config = config_profiles()
    if args.mode == "fixed":
        incomplete = fixed(out, args.models, config)
    else:
        from tools.enzymind_p2_acceptance import workbench

        incomplete = workbench(out, args.models)
    if len(args.models) == 3:
        from tools.enzymind_p2_results import deliver

        deliver(out)
    if incomplete:
        raise SystemExit("Unresolved: " + " | ".join(incomplete))


if __name__ == "__main__":
    main()
