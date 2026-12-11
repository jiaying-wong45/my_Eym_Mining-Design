"""Stage the published EnzymeCAGE reaction assets and build pocket graphs on CPU."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
from io import TextIOWrapper
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import torch

from feature import gvp_torchdrug_feature as gvp
from feature import main as upstream
from tools.final_resource_cage_pocket_order import REASON, recover
from tools.final_resource_cage_pockets import pocket_catalogue, prepare_one, write_json
from tools.final_resource_enzymecage import RHEA_FILES, digest


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/D02-D03_EnzymeCAGE_dataset.zip"
WORK = ROOT / "runs/gpu_preparation/R5"
TABLES = {"D02": "Orphan-335_retrievel_cands.csv", "D03": "Enzyme-405.csv"}
SHARD = 128
ANNOTATIONS = {}
ALIGNMENT = {name: getattr(upstream, name) for name in ("parse_pocket_residue_ids", "infer_sequence_indices_from_sequence")}


def input_data():
    counts, queries = {}, {}
    for dataset, filename in TABLES.items():
        with (WORK / "inputs" / filename).open(encoding="utf-8-sig", newline="") as handle:
            rows = csv.DictReader(handle)
            scope, chemistry = Counter(), set()
            for row in rows:
                if row["UniprotID"] and row["sequence"]:
                    scope[row["UniprotID"], row["sequence"]] += 1
                if row["CANO_RXN_SMILES"]:
                    chemistry.add(row["CANO_RXN_SMILES"])
            counts[dataset], queries[dataset] = scope, chemistry
    return counts, queries


def stage_reactions(archive, queried):
    out = WORK / "reactions"
    conformers = out / "molecule_conformation"
    conformers.mkdir(parents=True, exist_ok=True)
    source = f"{RHEA_FILES}/feature/reaction"
    components = {part for rxn in queried for part in rxn.replace(">>", ".").split(".") if part}
    with archive.open(f"{source}/molecule_conformation/mol2id.csv") as binary:
        rows = list(csv.DictReader(TextIOWrapper(binary, encoding="utf-8-sig")))
    selected = [row for row in rows if row["SMILES"] in components and row["ID"].isdecimal()
                and f"{source}/molecule_conformation/{row['ID']}.sdf" in archive.NameToInfo]
    for row in selected:
        name = f"{row['ID']}.sdf"
        (conformers / name).write_bytes(archive.read(f"{source}/molecule_conformation/{name}"))
    with (conformers / "mol2id.csv").open("w", encoding="utf-8", newline="") as handle:
        output = csv.DictWriter(handle, fieldnames=rows[0].keys())
        output.writeheader()
        output.writerows(selected)
    for relative in ("drfp/rxn2fp.pkl", "reacting_center/reacting_center.pkl"):
        (out / Path(relative).name).write_bytes(archive.read(f"{source}/{relative}"))
    return {"requested_molecules": len(components), "published_conformers": len(selected),
            "missing_conformers": sorted(components - {row["SMILES"] for row in selected})}


def graph_shard(folder, index, proteins):
    name = folder / f"shard_{index:04}"
    manifest, tensors = name.with_suffix(".json"), name.with_suffix(".pt")
    expected = [(uid, sha256(sequence.encode("ascii")).hexdigest()) for uid, sequence in proteins]
    if manifest.is_file() and tensors.is_file():
        prior = json.loads(manifest.read_text(encoding="utf-8"))
        if ([(row["uid"], row["sequence_sha256"]) for row in prior["records"]] == expected
                and digest(tensors) == prior["graph_file_sha256"]):
            return prior["records"]
    alphabet = gvp.ProteinGraphDataset([]).letter_to_num
    graphs, details = {}, []
    with ZipFile(SOURCE) as archive, TemporaryDirectory(dir=folder) as scratch:
        pocket = Path(scratch) / "pocket.pdb"
        for uid, sequence in proteins:
            row, graph = prepare_one(archive, uid, sequence, ANNOTATIONS, ALIGNMENT, gvp, pocket)
            if graph is not None and row.get("alignment_detail") == REASON:
                try:
                    patch = recover(row, sequence, graph, archive, ANNOTATIONS, ALIGNMENT, gvp, alphabet, pocket)
                except ValueError as error:
                    row["alignment_detail"] = str(error)
                else:
                    if "sequence_indices" in patch:
                        row.update(sequence_indices=patch["sequence_indices"], alignment_status=patch["status"])
            if graph is not None and "sequence_indices" in row:
                graphs[uid, row["sequence_sha256"]] = graph
            details.append(row)
    temporary = tensors.with_suffix(".pt.tmp")
    torch.save(graphs, temporary)
    temporary.replace(tensors)
    write_json(manifest, {"graph_file_sha256": digest(tensors), "records": details})
    return details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--inputs-only", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    counts, queries = input_data()
    with ZipFile(SOURCE) as archive:
        reactions = stage_reactions(archive, set.union(*queries.values()))
        if not args.inputs_only:
            ANNOTATIONS.update(pocket_catalogue(archive))
    receipt = {dataset: {"pairs": sum(rows.values()), "proteins_by_accession_and_sequence": len(rows),
                         "queries": len(queries[dataset])} for dataset, rows in counts.items()}
    receipt["reaction_assets"] = reactions
    write_json(WORK / "input_receipt.json", receipt)
    print(json.dumps(receipt), flush=True)
    if args.inputs_only:
        return
    proteins = sorted(set.union(*(set(rows) for rows in counts.values())))
    folder = WORK / "graphs"
    folder.mkdir(parents=True, exist_ok=True)
    details = {}
    tasks = [(i // SHARD, proteins[i:i + SHARD]) for i in range(0, len(proteins), SHARD)]
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        pending = [workers.submit(graph_shard, folder, i, batch) for i, batch in tasks]
        for i, future in enumerate(pending, 1):
            for row in future.result():
                details[row["uid"], row["sequence_sha256"]] = row
            if i % 10 == 0 or i == len(tasks):
                print(f"EnzymeCAGE CPU graphs: {i}/{len(tasks)} shards", flush=True)
    for dataset, scope in counts.items():
        verified = [(uid, seq) for uid, seq in scope if "sequence_indices" in details[uid, sha256(seq.encode("ascii")).hexdigest()]]
        receipt[dataset].update(aligned_proteins=len(verified), rows_with_exact_pocket_mapping=sum(scope[k] for k in verified))
    write_json(WORK / "graph_receipt.json", receipt)
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
