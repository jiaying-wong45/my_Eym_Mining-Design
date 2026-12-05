"""Freeze historical panel rosters and audit overlap with a frozen open library."""

import argparse
from collections import Counter
from pathlib import Path

from enzyme_miner.benchmarks import fingerprint
from enzyme_miner.ezhit_full_worker import read_library
from enzyme_miner.screening import read_panel
from enzyme_miner.screening_panels import PANELS
from enzyme_miner.sources import digest, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    library, checksum = read_library(args.library)
    if not library["complete"]:
        raise ValueError("Audit requires a completed frozen open library")
    args.output.mkdir(parents=True, exist_ok=True)
    roster_path = args.output / "historical_rosters.json"
    frozen = {}
    panels = {}
    for name, source in PANELS.items():
        panel, proteins = read_panel(name)
        panels[name] = panel
        frozen[name] = {"source_file": source.name, "source_sha256": digest(source),
                        "sequence_ids": {key: fingerprint(row["sequence"]) for key, row in sorted(proteins.items())}}
    write_json(roster_path, frozen)
    audits = {}
    for name, panel in panels.items():
        sequences = frozen[name]["sequence_ids"]
        present = {accession for accession, sequence in sequences.items() if sequence in library["proteins"]}
        queries = {}
        for query in panel["queries"]:
            observations = query["observations"]
            queries[query["id"]] = {
                "fixed_roster_observations": dict(Counter(observations.values())),
                "open_library_observations": dict(Counter(observations[key] for key in sorted(present))),
                "open_library_positive_ids": sorted(key for key in present if observations[key] == "detected"),
            }
        audits[name] = {"fixed_roster_sequences": len(sequences), "sequences_in_open_library": len(present),
                        "queries": queries}
    write_json(args.output / "scope_audit.json", {
        "open_library_source_sha256": checksum, "open_library_sequences": len(library["proteins"]),
        "historical_roster_sha256": digest(roster_path), "panels": audits,
    })


if __name__ == "__main__":
    main()
