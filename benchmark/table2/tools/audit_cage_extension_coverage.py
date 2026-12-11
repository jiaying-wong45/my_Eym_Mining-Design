"""Check existing EnzymeCAGE structures and author reaction assets against new pools."""

import csv
from collections import defaultdict
from hashlib import sha256
from io import TextIOWrapper
import json
import pickle
from zipfile import ZipFile

from rdkit import RDLogger

from run_snapshot_baselines import DATA, ROOT, directed
from table2_files import read, write


BASE = ROOT / "runs/gpu_preparation"
ASSET_PREFIX = "dataset/RHEA/2025-02-05/feature/reaction/"
STRUCTURE_AUDIT = ROOT / "manifests/cage_extension_coverage.json"


def reaction_assets():
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        with archive.open(ASSET_PREFIX + "molecule_conformation/mol2id.csv") as handle:
            molecules = {row["SMILES"] for row in csv.DictReader(TextIOWrapper(handle, encoding="utf-8-sig"))
                         if ASSET_PREFIX + f"molecule_conformation/{row['ID']}.sdf" in archive.NameToInfo}
        with archive.open(ASSET_PREFIX + "drfp/rxn2fp.pkl") as handle:
            fingerprints = pickle.load(handle)
    normalized = defaultdict(set)
    for reaction in fingerprints:
        if reaction.count(">>") != 1:
            continue
        pieces = reaction.replace(">>", ".").split(".")
        if all(piece in molecules or piece == "[*H2]" for piece in pieces):
            if canonical := directed(reaction):
                normalized[canonical].add(reaction)
    return normalized


def graph_index():
    indices = {}
    graph_dir = BASE / "R5" / "graphs"
    for receipt in sorted(graph_dir.glob("shard_*.json")):
        if not receipt.with_suffix(".pt").is_file():
            continue
        for row in read(receipt)["records"]:
            if "sequence_indices" in row:
                indices.setdefault(row["sequence_sha256"], (row["uid"], receipt.stem))
    return indices


def matching_pockets(entry, graphs):
    proteins, pools, queries = (read(entry / name) for name in ("proteins.json.gz", "pools.json.gz", "queries.json.gz"))
    covered = {i for i, protein in enumerate(proteins) if protein[0] in graphs}
    covered_pools = [[index for index in pool if index in covered] for pool in pools]
    return proteins, queries, covered, covered_pools


def scope(entry, chemistry, graphs):
    proteins, queries, covered, covered_pools = matching_pockets(entry, graphs)
    usable = []
    for row in queries:
        known = set(row["positive"]) & covered
        options = chemistry.get(row["reaction"], set())
        if not known or not options:
            continue
        selected = row["reaction"] if row["reaction"] in options else min(options)
        pool = covered_pools[row["pool"]]
        usable.append((row, selected, pool, known))
    metrics = {"dataset": entry.name, "queries": len(queries), "candidate_sequences": len(proteins),
               "sequences_with_author_pockets": len(covered), "queries_with_author_reaction_features": sum(
                   bool(chemistry.get(row["reaction"])) for row in queries),
               "queries_with_author_features_and_known_positive": len(usable),
               "scoring_pairs": sum(len(pool) for _, _, pool, _ in usable)}
    if usable:
        out = BASE / "R5" / "structure_overlap" / entry.name
        out.mkdir(parents=True, exist_ok=True)
        retained_pools = {row["pool"] for row, _, _, _ in usable}
        structures = {}
        for i in sorted({i for pool in retained_pools for i in covered_pools[pool]}):
            key, sequence = proteins[i]
            if sha256(sequence.encode("ascii")).hexdigest() != key:
                raise ValueError("R4 protein sequence does not match the pocket digest")
            uid, shard = graphs[key]
            structures[i] = {"sequence_sha256": key, "sequence": sequence, "UniprotID": uid, "graph_shard": shard}
        write(out / "scoring_input.json.gz", {"proteins": structures,
              "pools": {i: covered_pools[i] for i in sorted(retained_pools)},
              "queries": [{"query": row["query"], "split": row["split"], "pool": row["pool"],
                           "CANO_RXN_SMILES": reaction, "positive": sorted(gold)} for row, reaction, _, gold in usable]})
        write(out / "coverage.json", metrics)
    return metrics


def main():
    RDLogger.DisableLog("rdApp.*")
    chemistry = reaction_assets()
    indices = graph_index()
    entries = sorted(path.parent for path in (BASE / "R4").glob("*/input_receipt.json")
                     if path.parent.name not in {"D02", "D03", "B01"})
    result = [scope(entry, chemistry, indices) for entry in entries]
    write(STRUCTURE_AUDIT, result)
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
