"""Validate dataset checksums, evidence boundaries and candidate membership."""

import argparse
import json
from collections import Counter
from pathlib import Path

from ..sources import ROOT, digest
from .inputs import read_json, rows


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(out):
    manifests = [out / "sha256.json"]
    if (cluster_checksum := out / "cluster_sha256.json").is_file():
        manifests.append(cluster_checksum)
    checked = {}
    for manifest in manifests:
        for name, checksum in read_json(manifest).items():
            target = (out / name).resolve()
            require(target.is_relative_to(out), f"An asset escaped the bundle: {name}")
            require(digest(target) == checksum, f"Checksum mismatch: {name}")
            checked[name] = checksum

    report = read_json(out / "quality_report.json")
    universe = read_json(out / "candidate_universe.json")
    candidate_ids = set(universe["sequence_ids"])
    pair_ids = set()
    negative_pairs = {row["pair_id"] for row in rows(out / "N.csv")}
    for artifact in ("P.csv", "quarantine/P.csv"):
        values = list(rows(out / artifact))
        require(all(row["label"] == "P" for row in values), f"Wrong positive label: {artifact}")
        pairs = {row["pair_id"]: int(row["measurements"]) for row in values}
        require(len(values) == len(pairs), f"Duplicate pair rows: {artifact}")
        measurements = list(rows(out / artifact.replace("P.csv", "P_measurements.csv")))
        require(Counter(row["pair_id"] for row in measurements) == pairs, f"Measurement count mismatch: {artifact}")
        for measurement in measurements:
            require(all(measurement[name] for name in ("raw_reactants", "raw_products", "raw_reaction",
                "canonical_reactants", "canonical_products", "record_id", "condition_group_id")),
                "Original or canonical measurement fields missing")
            require(measurement["train_permission"].startswith("allowed") == (artifact == "P.csv"),
                    "A held measurement crossed the permission boundary")
        pair_ids.update(pairs)

    checked_unknown = set()
    known = pair_ids | negative_pairs
    protein_ids = {row["sequence_id"] for row in rows(out / "proteins.csv")}
    for folder in (out, out / "quarantine"):
        reaction_ids = {r["reaction_id"] for r in rows(folder / "reactions.csv")}
        pools = {}
        for pool in rows(folder / "candidate_pools.csv"):
            selection = dict(json.loads(pool["selection"]))
            require(pool["universe_id"] == universe["universe_id"] and set(selection) <= candidate_ids,
                    "Invalid candidate universe or roster")
            require(len(selection) == int(pool["candidate_count_before_evidence"]), "Duplicate candidates or wrong pool size")
            require(pool["reaction_id"] in reaction_ids, "Candidate pool refers to an unknown reaction")
            pools[pool["pool_id"]] = (pool["reaction_id"], selection, int(pool["unknown_count"]))
        seen = Counter()
        for row in rows(folder / "U.csv"):
            pair_id = row["pair_id"]
            require(row["label"] == "U" and pair_id not in known and pair_id not in checked_unknown,
                    "The unknown pool contains a duplicate or a known pair")
            checked_unknown.add(pair_id)
            require(row["train_permission"].startswith("allowed_as_unlabeled") == (folder == out),
                    "An unknown record crossed the permission boundary")
            target, roster, _ = pools[row["pool_id"]]
            require(target == row["reaction_id"] and roster.get(row["sequence_id"]) == row["stratum"],
                    "Unknown record is outside its frozen candidate pool")
            require(row["sequence_id"] in protein_ids and bool(json.loads(row["candidate_source_files"])),
                    "Unknown record has no independently sourced sequence")
            seen[row["pool_id"]] += 1
        require(all(seen[pid] == pool[2] for pid, pool in pools.items()), "Wrong number of unknown rows for a pool")
    require(len(checked_unknown) == sum(report["outputs"]["U.csv"].values()), "Total unknown rows mismatch")
    require(all(row["label"] == "A" for row in rows(out / "A.csv")), "Annotation evidence was used as an experimental label")
    require(len(pair_ids) == report["unique_normalized_pairs"], "Total positive chemistry pairs mismatch")

    if (cluster_table := out / "protein_clusters40.csv").is_file():
        clusters = list(rows(cluster_table))
        require(len(clusters) == len(protein_ids) and {row["sequence_id"] for row in clusters} == protein_ids,
                "The clustering result does not cover the approved sequence table")
        require(all(row["cluster40_id"] and row["split_group40_id"] for row in clusters), "A clustering group is missing")
    return {"files": len(checked), "positive_pairs_including_held": len(pair_ids), "negative_pairs": len(negative_pairs),
            "unknown_pairs_including_held": len(checked_unknown), "scientific_validation": "data_checks_passed"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, default=ROOT / "results" / "compatibility_stage2")
    print(json.dumps(verify(parser.parse_args().bundle.resolve()), ensure_ascii=False))


if __name__ == "__main__":
    main()
