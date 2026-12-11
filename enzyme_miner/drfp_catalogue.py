"""Build and search the release-wide Rhea structure and direction inventory."""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
from importlib.metadata import version
import json
from pathlib import Path
import re
from time import perf_counter

from .compatibility.inputs import provenance, read_json
from .drfp_index import (CATALOGUE, DIRECTIONS, EC, STRUCTURES, chemical_sides, now, source_links,
                         side_participants, tsv)
from .mining_similarity import matching_reactions, normalized_reaction, pack_fingerprints
from .reactions import load_catalog
from .sources import ROOT, digest, write_json


SCHEMA = "rhea_directional_structures_v1"
DEFAULT = ROOT / "results" / "phase3_final" / "drfp_catalogue" / "catalogue.json.gz"


def build_catalogue(work, industrial_index):
    started = perf_counter()
    sources = {name: provenance(work / name) for name in (CATALOGUE, DIRECTIONS, STRUCTURES, EC)}
    catalog = load_catalog(work / CATALOGUE, sources[CATALOGUE]["sha256"])
    inventory = [int(row["Reaction identifier"].removeprefix("RHEA:")) for row in tsv(work / CATALOGUE)]
    if len(inventory) != len(set(inventory)):
        raise ValueError("Duplicate master reaction in the Rhea inventory")
    directions = {int(row["RHEA_ID_MASTER"]): {sign: int(row[f"RHEA_ID_{sign}"]) for sign in ("LR", "RL", "BI")}
                  for row in tsv(work / DIRECTIONS)}
    with (work / STRUCTURES).open(encoding="utf-8-sig", newline="") as handle:
        structures = {int(identifier.removeprefix("CHEBI:")): smiles for identifier, smiles in csv.reader(handle, delimiter="\t")}
    ec_links = source_links(work / EC, set(inventory))
    industrial = {record["rhea"]: record for record in industrial_index["reactions"]}
    dispositions, reactions = {}, []
    for master in sorted(inventory):
        if master not in directions or master not in catalog:
            dispositions[master] = {"reason": "missing_parsed_reaction_or_directions"}
            continue
        equation, ec, left_slots, right_slots = catalog[master]
        sides, excluded = chemical_sides((left_slots, right_slots), structures)
        if excluded:
            dispositions[master] = excluded if isinstance(excluded, dict) else {"reason": excluded}
            continue
        first, second, orientation = sides
        left, right = (first, second) if orientation == "LR" else (second, first)
        lhs, rhs = ".".join(sorted(left)), ".".join(sorted(right))
        try:
            normalized, blocks = normalized_reaction(f"{lhs}>>{rhs}")
        except (ValueError, RuntimeError, IndexError) as error:
            dispositions[master] = {"reason": "fingerprint_unavailable", "detail": str(error)}
            continue
        ids = directions[master]
        forward = pack_fingerprints(blocks)
        reverse = {**forward, "reactants": forward["products"], "products": forward["reactants"]}
        reactants, products = normalized.split(">>", 1)
        for sign, (a, b, a_slots, b_slots, fingerprint) in {
            "LR": (reactants, products, left_slots, right_slots, forward),
            "RL": (products, reactants, right_slots, left_slots, reverse),
        }.items():
            active = industrial.get(ids[sign], {})
            links = [entry for entry in active.get("protein_annotations", ()) if entry["direction_support"] != "opposite_only"]
            reactions.append({"master": master, "rhea": ids[sign], "direction": sign, "bidirectional": ids["BI"],
                              "opposite": ids["RL" if sign == "LR" else "LR"], "equation": equation,
                              "reaction_smiles": f"{a}>>{b}",
                              "reactant_stoichiometry": side_participants(a_slots),
                              "product_stoichiometry": side_participants(b_slots),
                              "ec": sorted(set(re.findall(r"EC:([\d.-]+)", ec)) | ec_links[master].keys()),
                              "ec_direction_codes": {code: sorted(flags) for code, flags in ec_links[master].items()},
                              "source": f"https://www.rhea-db.org/rhea/{ids[sign]}",
                              "protein_annotations": links, "association_scope": "archived_industrial" if active else "structure_only",
                              "ncbi_status": "not_resolved", "literature_status": "not_resolved", **fingerprint})
        dispositions[master] = {"reason": "fingerprinted", "directions": ids}
    counts = Counter(row["reason"] for row in dispositions.values())
    report = {"catalogue_masters": len(inventory), "fingerprinted_masters": counts["fingerprinted"],
              "success_rate": counts["fingerprinted"] / len(inventory) if inventory else 0,
              "directional_records": len(reactions), "with_ec": sum(bool(row["ec"]) for row in reactions),
              "with_archived_protein_links": sum(bool(row["protein_annotations"]) for row in reactions),
              "disposition_counts": dict(counts), "legacy_industrial_masters": len({r["master"] for r in industrial.values()})}
    return {"schema": SCHEMA, "sources": sources, "tools": {name: version(name) for name in ("drfp", "rdkit")},
            "build_started_from": industrial_index.get("built_at_utc"), "built_at_utc": now(),
            "build_seconds": perf_counter() - started, "coverage": report, "reactions": reactions}, dispositions


def read_catalogue(path):
    return cached_catalogue(path, path.stat().st_mtime_ns)


@lru_cache(maxsize=2)
def cached_catalogue(path, modified):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        catalogue = json.load(stream)
    if catalogue["schema"] != SCHEMA:
        raise ValueError("Unsupported Rhea structure catalogue format")
    return catalogue


@lru_cache(maxsize=2)
def query_catalogue(path, modified):
    catalogue = cached_catalogue(path, modified)
    by_direction = {row["rhea"]: row for row in catalogue["reactions"]}
    by_smiles = {}
    for row in by_direction.values():
        by_smiles.setdefault(row["reaction_smiles"], []).append(row)
    return by_direction, by_smiles


def resolve_catalogued_query(query, *, path=DEFAULT):
    """Resolve the submitted direction against the full Rhea structure catalogue."""
    identifier = re.fullmatch(r"(?:RHEA:)?(\d+)", query.strip(), re.I)
    if path.is_file():
        by_direction, by_smiles = query_catalogue(path, path.stat().st_mtime_ns)
    else:
        by_direction, by_smiles = {}, {}
    if identifier:
        row = by_direction.get(int(identifier[1]))
        if row is None:
            return None
        smiles = row["reaction_smiles"]
    else:
        smiles, _ = normalized_reaction(query)
        matches = by_smiles.get(smiles, ())
        row = matches[0] if len(matches) == 1 else None
    return {"record": row, "reaction_smiles": smiles, "source_reaction_smiles": smiles,
            "hydrolysis_orientation_applied": False}


def search_catalogue(catalogue, query, threshold):
    if not 0 <= threshold <= 1:
        raise ValueError("DRFP threshold must be between 0 and 1")
    reference = None
    if identifier := re.fullmatch(r"(?:RHEA:)?(\d+)", query.strip(), re.I):
        number = int(identifier[1])
        reference = next((record for record in catalogue["reactions"] if number == record["rhea"]), None)
        if reference is None:
            reference = next((record for record in catalogue["reactions"] if number in {record["master"], record["bidirectional"]}), None)
        if reference is None:
            raise ValueError("No complete structure for the requested Rhea record")
        query = reference["reaction_smiles"]
    smiles, _ = normalized_reaction(query)
    hits = matching_reactions({"master": reference["master"] if reference else None, "reaction_smiles": smiles},
                              catalogue, threshold)
    # Publication of similarity results is structural. It does not expand searches for protein sequences.
    for record in hits:
        record.pop("protein_annotations", None)
    return {"schema": catalogue["schema"], "query_smiles": smiles, "query_rhea": reference["rhea"] if reference else None,
            "query_master": reference["master"] if reference else None,
            "query_direction": reference["direction"] if reference else None,
            "matched_reactions": sorted(hits, key=lambda row: (-row["drfp_tanimoto"], row["rhea"])),
            "searched_directional_records": catalogue["coverage"]["directional_records"], "threshold": threshold,
            "structure_only": True, "sources": catalogue["sources"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    build = sub.add_parser("build")
    build.add_argument("--sources", type=Path, default=ROOT / "data" / "drfp_expansion")
    build.add_argument("--legacy-index", type=Path, default=ROOT / "results" / "phase3_closeout" / "drfp" / "reaction_index.json")
    build.add_argument("--output", type=Path, required=True)
    query = sub.add_parser("query")
    query.add_argument("reaction")
    query.add_argument("--catalogue", type=Path, default=DEFAULT)
    query.add_argument("--minimum", type=float, default=0.30)
    query.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "build":
        catalogue, dispositions = build_catalogue(args.sources, read_json(args.legacy_index))
        path = args.output / "catalogue.json.gz"
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as output:
            json.dump(catalogue, output, separators=(",", ":"), ensure_ascii=False)
        write_json(args.output / "dispositions.json", dispositions)
        write_json(args.output / "catalogue_receipt.json", {**catalogue["coverage"], "catalogue_sha256": digest(path),
                   "legacy_index_sha256": digest(args.legacy_index), "build_seconds": catalogue["build_seconds"]})
        print(json.dumps(catalogue["coverage"]))
    else:
        result = search_catalogue(read_catalogue(args.catalogue), args.reaction, args.minimum)
        write_json(args.output, result)
        print(f"{len(result['matched_reactions'])} structural matches")


if __name__ == "__main__":
    main()
