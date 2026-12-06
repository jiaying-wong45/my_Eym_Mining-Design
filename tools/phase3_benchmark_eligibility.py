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
    overlay_path = audit / "yang_acceptor_label_overlay.csv"
    overlay_receipt = audit / "yang_acceptor_label_receipt.json"
    overlay = {}
    seen_overlay = set()
    if overlay_receipt.is_file():
        label_proof = json.loads(overlay_receipt.read_bytes())
        if (label_proof["overlay_sha256"] != digest(overlay_path)
                or label_proof["base_observations_sha256"] != digest(measurements)):
            raise ValueError("Author GAR overlay does not match the audited observations")
        overlay = {row["experiment_id"]: row for row in rows(overlay_path)}
        if len(overlay) != label_proof["total_entries"]:
            raise ValueError("Author GAR overlay did not cover the expected cells")
    statistics, conditions, keys = defaultdict(Counter), defaultdict(set), defaultdict(set)
    with measurements.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if row["experiment_id"] in overlay:
                verified = overlay[row["experiment_id"]]
                if (row["dataset_id"] != "A10" or verified["sequence_sha256"] != row["sequence_sha256"]
                        or verified["previous_status"] != row["status"]):
                    raise ValueError("Author GAR observation does not match its source")
                seen_overlay.add(row["experiment_id"])
                row.update(status=verified["status"], ph=float(verified["assay_ph"]),
                           temperature_c=int(verified["assay_temperature_c"]), method=verified["method"])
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
    if seen_overlay != overlay.keys():
        raise ValueError("Author GAR overlay contains observations absent from the archive")
    fixed_states = defaultdict(lambda: defaultdict(set))
    fixed_results, partial_results = defaultdict(set), defaultdict(set)
    quantitative_runs = {}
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
    b01 = root / "fixed_b01_ppest/evaluation_receipt.json"
    b01_input = b01.with_name("input_receipt.json")
    b01_channels = b01.with_name("channel_receipt.json")
    if b01.is_file():
        receipt = json.loads(b01.read_bytes())
        source = json.loads(b01_input.read_bytes())
        channels = json.loads(b01_channels.read_bytes())
        if receipt["correlation_sha256"] != digest(b01.with_name("quantitative_correlations.csv")):
            raise ValueError("B01 quantitative eligibility lacks the verified correlations")
        for query, native in source["native_quantitative_assays"].items():
            short = query.removeprefix("pnp_").removesuffix("_hydrolysis")
            quantitative_runs[("B01", f"pNP {short}", "source_observations")] = (
                query, sum(native["measured_by_cohort"].values()), channels["assays"][query])
    a03 = root / "fixed_a03_li/evaluation_receipt.json"
    a03_open = a03.parent / "open_frozen_v2/evaluation_receipt.json"
    li_assays = {}
    if a03.is_file():
        proof = json.loads(a03.read_bytes())
        source = a03.with_name("input_receipt.json")
        normalized = a03.with_name("source_assays.csv")
        frozen = json.loads(source.read_bytes())
        if (proof["input_sha256"]["observations"] != digest(normalized)
                or frozen["observation_sha256"] != digest(normalized)):
            raise ValueError("A03 fixed assay observations differ from their source receipt")
        li_assays = {name: dict(entry["native_labels"]) for name,entry in frozen["assays"].items()}
    li_open_rows = []
    if a03_open.is_file():
        replay = json.loads(a03_open.read_bytes())
        search_space = a03_open.with_name("assay_search_space_audit.csv")
        if replay["files"][search_space.name] != digest(search_space):
            raise ValueError("A03 open coverage differs from its verified result")
        li_open_rows = list(rows(search_space))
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
            "assay_id": logical if dataset == "A10" or (dataset in {"A00", "A01", "A02"} and population == "historical_panel") else None,
            "population": population, "observation_rows": values["rows"],
            "condition_signatures": len(conditions[task]), "unique_sequences": len(keys[task]),
            **{key: values[key] for key in ("with_valid_sequence", "with_directed_reaction", "with_numeric_readout",
              "detected", "not_detected", "unmeasured", "ambiguous", "proposed", "invalid", "exact_labelled_rows", "exact_positive_rows")},
            "input_blockers": ";".join(blockers),
            **{code: state_for(code, fixed_results[task], fixed_states[task], partial_results[task],
                               values["exact_labelled_rows"], blockers) for code in CHANNELS}})
        if task in quantitative_runs:
            query, measured_count, available = quantitative_runs[task]
            if available["curated_neighbours"]:
                r1_state = "curated_scope_intersection_not_evaluated"
            else:
                r1_state = "structure_only_no_curated_source" if available["structural_neighbours"] else "no_structural_matches"
            output[-1].update({"assay_id": logical, "quantitative_fixed_assay_id": query, "mean_maxv_proteins_evaluated": measured_count,
                "R2": "fixed_quantitative_result_recorded", "R3": "fixed_quantitative_result_recorded",
                "R0": "exact_mapping_found_not_replayed" if available["exact_rhea_records"] else "no_exact_catalogue_mapping",
                "R1": r1_state,
                "input_blockers": "native_binary_detection_rule_unavailable_for_maxv"})
        if dataset == "A03" and li_assays:
            evaluated_rows = sum(sum(counts.values()) for counts in li_assays.values())
            output[-1].update({"partial_fixed_assays": len(li_assays), "partial_fixed_rows": evaluated_rows,
                "partial_fixed_assay_ids": ";".join(sorted(li_assays)),
                **{channel: "verified_fixed_subset_see_A03_receipt" for channel in CHANNELS}})
            if li_open_rows:
                output[-1].update({"open_reactions_evaluated": len(li_open_rows),
                    "open_reactions_with_in_scope_positives": sum(int(row["positive_in_library"]) > 0 for row in li_open_rows)})
    duplicate = {"dataset_id": "B02", "population": "duplicate_source_only",
                 **{code: "excluded_shared_raw_source_A05_A06" for code in CHANNELS}}
    final = audit / "benchmark_eligibility_by_task.csv"
    write_csv(final, [*output, duplicate])
    write_json(audit / "benchmark_eligibility_receipt.json", {
        "observations_sha256": digest(measurements), "fixed_availability_sha256": digest(availability),
        "fixed_results_sha256": digest(rates), "linked_subset_sha256": digest(linked) if linked.is_file() else None,
        "supplemental_quantitative_sha256": digest(b01) if b01.is_file() else None,
        "acceptor_label_overlay_sha256": digest(overlay_path) if overlay else None,
        "li_transaminase_evaluation_sha256": digest(a03) if li_assays else None,
        "li_transaminase_open_evaluation_sha256": digest(a03_open) if li_open_rows else None,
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
