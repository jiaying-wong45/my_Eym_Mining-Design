"""Seal actual current-library channel outputs and verify every reused EzHit score."""

import argparse
import gzip
from pathlib import Path
import shutil

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import DELTA_ARCHIVE, EXPANDED_TARGETS, historical_archive, locate_archive
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
from enzyme_miner.retrieval_acceptance import positives_for
from enzyme_miner.sources import ROOT, digest, write_json


def compress(source, target):
    with source.open("rb") as stream, target.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as archive:
        shutil.copyfileobj(stream, archive)
    return {"file": target.name, "sha256": digest(target), "uncompressed_sha256": digest(source)}


def verify_scores(identifier, channels_dir, baseline, delta):
    observed = read_json(channels_dir / "scores.json")
    rows = baseline | delta
    if baseline.keys() & delta.keys() or rows.keys() != observed.keys():
        raise ValueError(f"Score archive coverage differs for {identifier}")
    for key, received in observed.items():
        score = rows[key]["scores"][identifier]
        if (score["members"] != received["checkpoint_outputs"] or score["ensemble"] != received["probability"] or
                score["std"] != received["ensemble_std"] or score["mi"] != received["ensemble_mi"]):
            raise ValueError(f"Score changed during the merge for {identifier} / {key}")
    return {"preserved_historical_scores": len(baseline), "actual_new_scores": len(delta),
            "verified_proteins": len(observed), "verified_checkpoint_outputs": 5 * len(observed),
            "scores_sha256": digest(channels_dir / "scores.json")}


def package(root):
    _, context = library_context(CURRENT_LIBRARY)
    delta_bundle = locate_archive(DELTA_ARCHIVE)
    if delta_bundle is None:
        raise FileNotFoundError("Required published EzHit delta archive")
    delta, _, delta_provenance = read_full_scores(delta_bundle)
    archived = {}
    result, verification, audit = {}, {}, {}
    for identifier in sorted(EXPANDED_TARGETS | {"10441"}):
        receipt = read_json(root / ("heldout_cli.json" if identifier == "10441" else f"regression_{identifier}.json"))
        directory = ROOT / receipt["artifact_directory"]
        destination = root / "cases" / identifier
        destination.mkdir(parents=True, exist_ok=True)
        assays = {"30680": "cellobiose", "58149": "ethyl_acetate"}
        if identifier in assays:
            from enzyme_miner.benchmarks import fingerprint

            truth = {key: fingerprint(row["sequence"]) for key, row in positives_for(assays[identifier]).items()}
        else:
            truth = {}
        match = {}
        results = {}
        for name, channel in receipt["channels"].items():
            source = directory / channel["candidate_file"]
            if digest(source) != channel["candidate_sha256"] or channel["database"] != context:
                raise ValueError(f"Cannot verify {name} / {identifier} candidate file or library")
            rows = read_json(source)
            sequences = {row["sequence_id"] for row in rows}
            match[name] = sorted(key for key, sequence in truth.items() if sequence in sequences)
            record = compress(source, destination / f"{name}_candidates.json.gz")
            channel_status = directory / channel["status_file"]
            shutil.copyfile(channel_status, destination / f"{name}_status.json")
            results[name] = {**record, "candidate_count": len(rows), "status_file": f"{name}_status.json",
                             "status_sha256": digest(channel_status)}
        if truth:
            audit[identifier] = {"assay_positives": len(truth), "channel_matched_assay_positives": match,
                                 "union_matched_assay_positives": sorted(set().union(*map(set, match.values())))}
        if identifier in EXPANDED_TARGETS:
            source = historical_archive(identifier)
            if source not in archived:
                archived[source] = read_full_scores(source)[0]
            verification[identifier] = verify_scores(identifier, directory / "ezhit" / identifier, archived[source], delta)
        alignment_files = {}
        homologs = directory / "homology" / identifier
        homology_status = read_json(homologs / "status.json")["tools"]["mmseqs"]
        for name, checksum_field in (("mmseqs.tsv", "output_sha256"), ("mmseqs.log", "log_sha256")):
            source = homologs / name
            if digest(source) != homology_status[checksum_field]:
                raise ValueError(f"MMseqs2 log or alignment hash differs for {identifier}")
            shutil.copyfile(source, destination / name)
            alignment_files[name] = homology_status[checksum_field]
        result[identifier] = {"channels": results, "union": compress(directory / "union.json", destination / "union.json.gz"),
                              "run_id": receipt["run_id"], "candidate_union": receipt["union_count"],
                              "mmseqs_files_sha256": alignment_files}
    entries = [read_json(root / f"heldout_{name}.json") for name in ("api", "web", "cli")]
    hashes = [{name: row["candidate_sha256"] for name, row in entry["channels"].items()} for entry in entries]
    if hashes[1:] != hashes[:-1]:
        raise ValueError("The three public entry points produced different candidate files")
    write_json(root / "frozen_results.json", {"database": context, "cases": result,
               "heldout_entrypoint_candidate_hashes_equal": True})
    write_json(root / "cache_audit.json", {"reactions": verification, "delta": delta_provenance})
    write_json(root / "assay_recall.json", audit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    package(parser.parse_args().output)


if __name__ == "__main__":
    main()
