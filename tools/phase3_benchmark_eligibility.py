"""Trace per-assay benchmark eligibility to frozen observations and actual run tables."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import write_csv


DEFAULT = ROOT / "results/phase3_ablation_final"
CONDITIONS = ("ph", "temperature_c", "reported_temperature", "concentration_mm", "method", "units", "literature",
              "author_split", "endpoint", "reaction_direction")
CHANNELS = ("R0", "R1", "R2", "R3")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle)


def name_for_channel(value):
    return next((code for code in CHANNELS if value.startswith(code)), None)


def state_for(channel, observed, fixed_states, partial, supported, blockers):
    if channel in observed:
        return "fixed_result_recorded"
    if channel in partial:
        return "linked_subset_only"
    blockers_for_channel = sorted(fixed_states[channel])
    if blockers_for_channel:
        return ";".join(blockers_for_channel)
    if supported:
        return "eligible_inputs_but_no_verified_run"
    return ";".join(blockers)


def run(root):
    audit = root / "testset_audit"
    measurements = audit / "observations.jsonl"
    statistics, conditions, keys = defaultdict(Counter), defaultdict(set), defaultdict(set)
    with measurements.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            logical = row.get("historical_query") or row["assay_id"]
            status = row["status"]
            task = (row["dataset_id"], logical, "historical_panel" if row.get("historical_query") else "source_observations")
            sequence, reaction = row["sequence_sha256"], row.get("reaction_smiles")
            paired = bool(sequence and reaction and status in {"detected", "not_detected"})
            count = statistics[task]
            count["rows"] += 1
            count[status] += 1
            count["with_valid_sequence"] += bool(sequence)
            count["with_directed_reaction"] += bool(reaction)
            count["with_numeric_readout"] += isinstance(row["measurement"], (float, int))
            if paired:
                count["exact_labelled_rows"] += 1
                count["exact_positive_rows"] += status == "detected"
            if sequence:
                keys[task].add(sequence)
            context = [reaction or row.get("substrate_smiles"), row.get("product_smiles"),
                       *(row.get(key) for key in CONDITIONS)]
            conditions[task].add(json.dumps(context, ensure_ascii=False, separators=(",", ":")))
    fixed_states = defaultdict(lambda: defaultdict(set))
    fixed_results, partial_results = defaultdict(set), defaultdict(set)
    availability = root / "fixed_panel_availability.csv"
    rates = root / "experimental_hit_rate.csv"
    linked = root / "fixed_a01_ncbi_associations.csv"
    for row in rows(availability):
        task = row["dataset_id"], row["assay_id"], "historical_panel"
        for channel in row["method"].split("/"):
            fixed_states[task][channel].add(row["status"])
    for row in rows(rates):
        channel = name_for_channel(row["method"])
        if row["mode"] == "fixed" and channel:
            task = row["dataset_id"], row["assay_id"], "historical_panel"
            fixed_results[task].add(channel)
    if linked.is_file():
        for row in rows(linked):
            if row["status"] == "linked_subset_only":
                task = row["dataset_id"], row["assay_id"], "historical_panel"
                partial_results[task].add(name_for_channel(row["method"]))
    output = []
    for task, values in sorted(statistics.items()):
        dataset, logical, population = task
        blockers = []
        if not values["with_valid_sequence"]:
            blockers.append("no_exact_sequence")
        if not values["with_directed_reaction"]:
            blockers.append("no_directed_full_reaction")
        if not (values["detected"] or values["not_detected"]):
            blockers.append("no_documented_binary_endpoint")
        if not values["exact_labelled_rows"] and not blockers:
            blockers.append("sequence_reaction_and_label_not_present_on_same_row")
        task_hash = hashlib.sha256(json.dumps(task, ensure_ascii=False).encode("utf-8")).hexdigest()
        output.append({"dataset_id": dataset, "task_sha256": task_hash,
            "assay_id": logical if dataset in {"A00", "A01", "A02"} and population == "historical_panel" else None,
            "population": population, "observation_rows": values["rows"],
            "condition_signatures": len(conditions[task]), "unique_sequences": len(keys[task]),
            **{key: values[key] for key in ("with_valid_sequence", "with_directed_reaction", "with_numeric_readout",
              "detected", "not_detected", "unmeasured", "ambiguous", "proposed", "invalid", "exact_labelled_rows", "exact_positive_rows")},
            "input_blockers": ";".join(blockers),
            **{code: state_for(code, fixed_results[task], fixed_states[task], partial_results[task],
                               values["exact_labelled_rows"], blockers) for code in CHANNELS}})
    duplicate = {"dataset_id": "B02", "population": "duplicate_source_only",
                 **{code: "excluded_shared_raw_source_A05_A06" for code in CHANNELS}}
    final = audit / "benchmark_eligibility_by_task.csv"
    write_csv(final, [*output, duplicate])
    write_json(audit / "benchmark_eligibility_receipt.json", {
        "observations_sha256": digest(measurements), "fixed_availability_sha256": digest(availability),
        "fixed_results_sha256": digest(rates), "linked_subset_sha256": digest(linked) if linked.is_file() else None,
        "records_sha256": digest(final), "unique_tasks": len(output),
        "normalized_observation_rows": sum(row["observation_rows"] for row in output),
        "datasets_represented": len({row["dataset_id"] for row in [*output, duplicate]}),
        "historical_fixed_tasks": sum(row["population"] == "historical_panel" for row in output),
        "task_with_label_sequence_reaction": sum(bool(row["exact_labelled_rows"]) for row in output),
        "task_grouping": "dataset and assay, with original condition signatures counted in each group; no outcome pooling",
        "identified_task_names": "named historical panels; SHA-256 lookup key for additional original assay groups"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT)
    run(parser.parse_args().output)
