"""Reproduce A01/A02 source mappings without treating retrospective assays as holdouts."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import file_digest
import io
import json
from math import isclose
from pathlib import Path

from enzyme_miner.enzymind_panels import VIEWS, _release_tables


ROOT = Path(__file__).resolve().parents[1]
DATASETS = {"A01": ("continuous_specific_activity", 96, 147), "A02": ("continuous_A650", 167, 218)}
INPUTS = {
    "observations": (
        Path("results/phase3_ablation_final/testset_audit/observations.jsonl"),
        "2313b895174ed51adb3954e845e049f597ee2a73631a1231ca5ecd1f7cf22ad2",
    ),
    "label_audit": (
        Path("results/final_data_completion/assay_label_audit.csv"),
        "550ddb51b3d8cccf8282cffc7eff21f631af6257d98bd5cc16f85d2cdfdbf51a",
    ),
    "exposure_audit": (
        Path("results/phase3_ablation_final/testset_audit/leakage_audit.csv"),
        "1767863da6d78b528e605dd3b37ac3daba3cb3d9d1261c231302bcd92aa99f61",
    ),
}
DEFAULT_OUTPUT = Path("results/EnzyMind_minimum_loop/model_integration")
FIELDS = (
    "dataset_id", "archive_group", "archive_row", "binary_sample_id", "continuous_sample_id",
    "experiment_id", "assay_id", "enzyme_id", "sequence_sha256", "source_file", "source_record",
    "label_binary", "source_measurement", "source_units", "reaction_id", "historical_subset",
    "historical_query", "ezhit_training_exposure", "ezhit_exact_sequence_training_rows",
    "prior_benchmark_split", "independent_eligible",
)


def sha256_file(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def source_observations(path):
    observations = defaultdict(list)
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            row = json.loads(line)
            if row["dataset_id"] in DATASETS:
                observations[row["dataset_id"]].append(row)
    return observations


def source_audit(path):
    records = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["dataset_id"] not in DATASETS:
                continue
            experiment = row["experiment_id"]
            if experiment in records:
                raise ValueError(f"Duplicate source audit experiment in {path.name}: {experiment}")
            records[experiment] = row
    return records


def archive_views(dataset, archive_rows, expected_count):
    continuous_view, _, _ = DATASETS[dataset]
    binary, continuous = {}, {}
    for row in archive_rows:
        sample_id = row["sample_id"]
        sample_dataset, raw_index, enzyme_id, suffix = sample_id.split(":", 3)
        ordinal = int(raw_index)
        if row["dataset_id"] != dataset or sample_dataset != dataset or not enzyme_id:
            raise ValueError(f"Invalid archive sample identity: {sample_id}")
        if suffix == "bin" and row["subtask"] == VIEWS[dataset]:
            view = binary
        elif suffix == "cont" and row["subtask"] == continuous_view:
            view = continuous
        else:
            raise ValueError(f"Unexpected archive view: {sample_id}")
        if not 1 <= ordinal <= expected_count or ordinal in view:
            raise ValueError(f"Unexpected archive sample ordinal: {sample_id}")
        view[ordinal] = row
    if len(binary) != expected_count or len(continuous) != expected_count:
        raise ValueError(f"Incomplete paired archive views for {dataset}")
    return binary, continuous


def map_observation(dataset, ordinal, source, audit, exposure, binary, continuous):
    experiment = source["experiment_id"]
    enzyme = source["enzyme_id"]
    prefix = f"{dataset}:{ordinal}:{enzyme}:"
    sequence_hash = source["sequence_sha256"]
    expected_label = {"detected": 1, "not_detected": 0}.get(source["status"])
    if (binary["sample_id"] != prefix + "bin" or continuous["sample_id"] != prefix + "cont"
            or binary["group"] != continuous["group"] or len(sequence_hash) != 64
            or len(binary["sequence_hash"]) != 20 or not sequence_hash.startswith(binary["sequence_hash"])
            or binary["sequence_hash"] != continuous["sequence_hash"]
            or expected_label is None or float(binary["label_binary"]) != expected_label
            or not isclose(float(continuous["label_continuous"]), float(source["measurement"]),
                           rel_tol=1e-12, abs_tol=1e-14)):
        raise ValueError(f"Archive views disagree with source experiment: {experiment}")
    for key in ("dataset_id", "assay_id", "source_file", "source_record", "sequence_sha256", "status"):
        if audit[key] != source[key]:
            raise ValueError(f"Source label audit disagrees with {experiment}: {key}")
    if not isclose(float(audit["measurement"]), float(source["measurement"]), rel_tol=1e-12, abs_tol=1e-14):
        raise ValueError(f"Source audit measurement disagrees with {experiment}")
    for key in ("dataset_id", "assay_id", "enzyme_id", "sequence_sha256"):
        if exposure[key] != source[key]:
            raise ValueError(f"Training exposure audit disagrees with {experiment}: {key}")
    if exposure["outcome"] != source["status"]:
        raise ValueError(f"Training exposure audit label disagrees with {experiment}")
    return {
        "dataset_id": dataset, "archive_group": binary["group"], "archive_row": ordinal,
        "binary_sample_id": binary["sample_id"], "continuous_sample_id": continuous["sample_id"],
        "experiment_id": experiment, "assay_id": source["assay_id"], "enzyme_id": enzyme,
        "sequence_sha256": sequence_hash, "source_file": source["source_file"], "source_record": source["source_record"],
        "label_binary": expected_label, "source_measurement": audit["measurement"], "source_units": audit["units"],
        "reaction_id": audit["reaction_id"], "historical_subset": int(source["historical_subset"]),
        "historical_query": source["historical_query"], "ezhit_training_exposure": exposure["training_exposure"],
        "ezhit_exact_sequence_training_rows": exposure["exact_sequence_rows"], "prior_benchmark_split": exposure["split"],
        "independent_eligible": 0,
    }


def dataset_mapping(dataset, archive_rows, sources, labels, exposures):
    _, expected_groups, expected_group_size = DATASETS[dataset]
    expected_count = expected_groups * expected_group_size
    binary, continuous = archive_views(dataset, archive_rows, expected_count)
    if len(sources) != expected_count:
        raise ValueError(f"Unexpected source assay observation count for {dataset}")
    rows, groups = [], defaultdict(list)
    for ordinal, source in enumerate(sources, 1):
        experiment = source["experiment_id"]
        row = map_observation(dataset, ordinal, source, labels[experiment], exposures[experiment],
                              binary[ordinal], continuous[ordinal])
        rows.append(row)
        groups[row["archive_group"]].append(row)
    if (len({r["experiment_id"] for r in rows}) != expected_count
            or len({(r["source_file"], r["source_record"]) for r in rows}) != expected_count):
        raise ValueError(f"Duplicate original assay observation for {dataset}")
    if (set(groups) != {str(i) for i in range(expected_groups)}
            or len({group[0]["assay_id"] for group in groups.values()}) != expected_groups):
        raise ValueError(f"Archive groups are not in bijection with the {dataset} source assays")

    summaries = []
    for group_id in sorted(groups, key=int):
        group = groups[group_id]
        assay_ids = {row["assay_id"] for row in group}
        if len(group) != expected_group_size or len(assay_ids) != 1:
            raise ValueError(f"Incomplete or mixed source roster: {dataset} group {group_id}")
        if len({row["sequence_sha256"] for row in group}) != expected_group_size:
            raise ValueError(f"Sequence repeated in one source assay: {dataset} group {group_id}")
        reactions = {row["reaction_id"] for row in group}
        summaries.append({
            "archive_group": group_id,
            "assay_id": group[0]["assay_id"],
            "candidates": len(group),
            "detected": sum(row["label_binary"] for row in group),
            "not_detected": sum(1 - row["label_binary"] for row in group),
            "historical_subset_matches": sum(row["historical_subset"] for row in group),
            "ezhit_observed_training_exposure": sum(row["ezhit_training_exposure"] == "observed" for row in group),
            "ezhit_exact_training_sequence_matches": sum(int(row["ezhit_exact_sequence_training_rows"] or 0) > 0 for row in group),
            "complete_directed_reaction_mapping": len(reactions) == 1 and "" not in reactions,
            "independent_eligible": False,
        })
    summary = {
        "observations": len(rows),
        "paired_archive_views": 2 * len(rows),
        "binary_view": VIEWS[dataset],
        "continuous_view": DATASETS[dataset][0],
        "query_count": len(groups),
        "queries_with_both_classes": sum(bool(s["detected"] and s["not_detected"]) for s in summaries),
        "historical_query_count": sum(bool(s["historical_subset_matches"]) for s in summaries),
        "independent_query_count": 0,
        "source_units": dict(Counter(row["source_units"] for row in rows)),
        "prior_benchmark_split": dict(Counter(row["prior_benchmark_split"] for row in rows)),
        "ezhit_training_exposure_by_label": {
            label: dict(Counter(row["ezhit_training_exposure"] for row in rows if row["label_binary"] == target))
            for label, target in (("detected", 1), ("not_detected", 0))
        },
        "groups": summaries,
    }
    return rows, summary


def build_mapping(archive, root):
    provenance = {}
    for name, (relative, expected) in INPUTS.items():
        actual = sha256_file(root / relative)
        if actual != expected:
            raise ValueError(f"Pinned {name} checksum differs: {relative}")
        provenance[name] = {"path": relative.as_posix(), "sha256": actual}
    tables, archive_checksums = _release_tables(archive)
    sources = source_observations(root / INPUTS["observations"][0])
    labels = source_audit(root / INPUTS["label_audit"][0])
    exposures = source_audit(root / INPUTS["exposure_audit"][0])
    rows, summaries = [], {}
    for dataset in DATASETS:
        mapped, summaries[dataset] = dataset_mapping(dataset, tables[dataset], sources[dataset], labels, exposures)
        rows.extend(mapped)
        summaries[dataset]["archive_member"] = f"EnzLoop/release/official/results/benchmark1/{dataset}.csv.gz"
        summaries[dataset]["archive_member_sha256"] = archive_checksums[dataset]
    return rows, {
        "archive": {"file": archive.name, "sha256": sha256_file(archive)},
        "sources": provenance,
        "mapping_rule": "The dataset-specific sample ordinal locates the source observation. Both archive views, "
                        "assay and enzyme identity, sequence hash, source coordinates and observed labels were verified.",
        "evaluation_scope": "retrospective_mapping_only",
        "independence_evidence": "No prior-tuning exclusion receipt exists for these mapped queries. Known EzHit "
                                 "training exposure and previous benchmark inclusion are recorded separately. A "
                                 "below-threshold assay result is a measured non-detection under that assay's conditions.",
        "source_scope": {"A01": "Specific activity. Commercial preparation and whole-cell units differ.",
                         "A02": "Relative OD650 greater than 0.20. Sequence hashes are archived UniProt references."},
        "datasets": summaries,
    }


def write_mapping(output, rows, summary):
    output.mkdir(parents=True, exist_ok=True)
    mapped = output / "a01_a02_source_mapping.tsv.gz"
    with mapped.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
        with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    summary["mapping"] = {"file": mapped.name, "sha256": sha256_file(mapped), "observations": len(rows)}
    document = output / "a01_a02_source_mapping_summary.json"
    document.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="EnzLoop release archive containing the benchmark1 result tables")
    parser.add_argument("--project-root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, help=f"Defaults to {DEFAULT_OUTPUT} under the project root")
    args = parser.parse_args()
    rows, summary = build_mapping(args.archive, args.project_root)
    write_mapping(args.output or args.project_root / DEFAULT_OUTPUT, rows, summary)
    print(f"Verified {len(rows):,} A01/A02 mappings across both archive views. Independent queries: 0.")


if __name__ == "__main__":
    main()
