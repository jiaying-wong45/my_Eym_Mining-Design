"""Compute 40% sequence clusters for the preparation bundle with MMseqs2."""

import argparse
import csv
import json
import os
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from ..sources import ROOT, digest
from .inputs import read_json, rows
from .prepare import write_records

OPTIONS = ("--min-seq-id", "0.4", "-c", "0.8", "--cov-mode", "0", "--seq-id-mode", "0",
           "--alignment-mode", "3", "--cluster-mode", "1", "--single-step-clustering", "1")
RELEASE_URL = "https://github.com/soedinglab/MMseqs2/releases/tag/20-ae60e"
UPSTREAM_WIN64_SHA256 = "56d79e866cbd0080f17fb51693c750f210ee315f96774b6c1b2eb89924b52540"


def split_groups(clusters, proteins):
    # Preserve the author's split grouping as well as newly aligned local clusters.
    parent = {sid: clusters[sid] for sid in clusters}

    def root(sid):
        while parent[sid] != sid:
            parent[sid] = parent[parent[sid]]
            sid = parent[sid]
        return sid

    author_groups = defaultdict(list)
    for protein in proteins:
        for cluster in json.loads(protein["catpred_sequence_cluster40"]):
            author_groups[cluster].append(protein["sequence_id"])
    for members in author_groups.values():
        leader = root(members[0])
        for member in members[1:]:
            other = root(member)
            older, newer = sorted((leader, other))
            parent[newer] = older
            leader = older
    return {sid: root(sid) for sid in parent}


def cluster_bundle(bundle, mmseqs, threads):
    artifacts = [bundle / f for f in ("protein_clusters40.csv", "cluster_report.json", "cluster_sha256.json")]
    if any(path.exists() for path in artifacts):
        raise ValueError("Cluster artifacts already exist. Select a fresh bundle.")
    source = bundle / "proteins.csv"
    if digest(source) != read_json(bundle / "sha256.json")[source.name]:
        raise ValueError("Protein sequence table failed bundle validation")
    proteins = list(rows(source))
    sequence_ids = {protein["sequence_id"] for protein in proteins}
    universe = set(read_json(bundle / "candidate_universe.json")["sequence_ids"])
    version = subprocess.check_output([str(mmseqs), "version"], text=True, timeout=30).strip()
    with TemporaryDirectory(dir=bundle.parent, prefix=".compatibility-mmseqs-") as staging:
        stage = Path(staging)
        input_file = stage / "proteins.fasta"
        with input_file.open("w", encoding="ascii", newline="\n") as stream:
            for protein in proteins:
                stream.write(f">{protein['sequence_id']}\n{protein['sequence']}\n")
        command = [str(mmseqs), "easy-cluster", input_file.name, "result", "tmp", *OPTIONS, "--threads", str(threads)]
        with (stage / "mmseqs.log").open("w", encoding="utf-8") as log:
            completed = subprocess.run(command, cwd=stage, stdout=log, stderr=subprocess.STDOUT, timeout=1200)
        if completed.returncode:
            tail = (stage / "mmseqs.log").read_text(encoding="utf-8", errors="replace").splitlines()[-15:]
            raise RuntimeError("MMseqs2 clustering failed. " + "\n".join(tail))
        clusters = {}
        with (stage / "result_cluster.tsv").open(encoding="utf-8", newline="") as stream:
            for representative, sequence in csv.reader(stream, delimiter="\t"):
                if sequence in clusters:
                    raise ValueError("MMseqs2 returned duplicate memberships")
                clusters[sequence] = representative
        if clusters.keys() != sequence_ids or any(clusters.get(rep) != rep for rep in clusters.values()):
            raise ValueError("MMseqs2 did not cover every approved sequence with a valid representative")
        groups = split_groups(clusters, proteins)
        write_records(stage / artifacts[0].name, ("sequence_id", "cluster40_id", "split_group40_id",
                      "catpred_sequence_cluster40", "eligible_candidate_universe"), (
            {"sequence_id": p["sequence_id"], "cluster40_id": clusters[p["sequence_id"]],
             "split_group40_id": groups[p["sequence_id"]], "catpred_sequence_cluster40": p["catpred_sequence_cluster40"],
             "eligible_candidate_universe": p["sequence_id"] in universe} for p in proteins))
        report = {"method": "MMseqs2 connected components; split groups also preserve CatPred author clusters",
                  "tool_version": version, "options": list(OPTIONS), "source": RELEASE_URL, "license": "MIT (MMseqs2 source)",
                  "windows_release_sha256": UPSTREAM_WIN64_SHA256 if version.startswith("ae60e") and os.name == "nt" else None,
                  "input_sha256": digest(source), "total_sequences": len(clusters), "mmseqs40_groups": len(set(clusters.values())),
                  "conservative_split_groups": len(set(groups.values())), "universe_with_cluster": len(universe & sequence_ids)}
        (stage / artifacts[1].name).write_text(json.dumps(report, indent=2), encoding="utf-8")
        (stage / artifacts[2].name).write_text(json.dumps({path.name: digest(stage / path.name) for path in artifacts[:2]},
            indent=2), encoding="utf-8")
        for path in artifacts:
            os.rename(stage / path.name, path)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, default=ROOT / "results" / "compatibility_stage2")
    parser.add_argument("--mmseqs", required=True, type=Path)
    parser.add_argument("--threads", type=int, choices=range(1, 17), default=6)
    args = parser.parse_args()
    print(json.dumps(cluster_bundle(args.bundle.resolve(), args.mmseqs.resolve(), args.threads), ensure_ascii=False))


if __name__ == "__main__":
    main()
