"""Join prepared EnzymeCAGE reaction and pocket features to the author candidate rows."""

import csv
import json
import pickle
from pathlib import Path

import torch

from enzyme_miner.sources import digest, write_json
from hashlib import sha256


ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "runs/gpu_preparation/R5"
TABLES = {"D02": "Orphan-335_retrievel_cands.csv", "D03": "Enzyme-405.csv"}


def main():
    graph_index = {}
    graph_folder = WORK / "graphs"
    for receipt in sorted(graph_folder.glob("shard_*.json")):
        for row in json.loads(receipt.read_text(encoding="utf-8"))["records"]:
            if "sequence_indices" in row:
                graph_index[row["uid"], row["sequence_sha256"]] = receipt.stem
    if not (WORK / "graph_receipt.json").is_file() or not graph_index:
        raise ValueError("The CPU pocket graph preparation must complete before joining scoring inputs")

    reactions = WORK / "reactions"
    cache = reactions / "molecule_conformation/mol_graph_dict.pt"
    candidates = torch.load(cache, weights_only=False, map_location="cpu")
    with (reactions / "rxn2fp.pkl").open("rb") as handle:
        fingerprints = pickle.load(handle)
    result = {}
    for dataset, filename in TABLES.items():
        original = WORK / "inputs" / filename
        target = WORK / f"{dataset}_scoring_pairs.csv"
        temp = target.with_suffix(".csv.tmp")
        queries, selected, input_rows, output_rows = set(), set(), 0, 0
        reaction_status = {}
        with original.open(encoding="utf-8-sig", newline="") as source, temp.open("w", encoding="utf-8", newline="") as output:
            rows = csv.DictReader(source)
            writer = csv.DictWriter(output, fieldnames=[*rows.fieldnames, "table2_graph_shard", "table2_sequence_sha256"])
            writer.writeheader()
            for row in rows:
                input_rows += 1
                reaction = row["CANO_RXN_SMILES"]
                queries.add(reaction)
                if reaction not in reaction_status:
                    components = reaction.replace(">>", ".").split(".")
                    reaction_status[reaction] = reaction in fingerprints and all(value in candidates or value == "[*H2]" for value in components)
                if not reaction_status[reaction]:
                    continue
                sequence_hash = sha256(row["sequence"].encode("ascii")).hexdigest()
                if shard := graph_index.get((row["UniprotID"], sequence_hash)):
                    writer.writerow({**row, "table2_graph_shard": shard, "table2_sequence_sha256": sequence_hash})
                    output_rows += 1
                    selected.add(reaction)
        temp.replace(target)
        result[dataset] = {"input_rows": input_rows, "input_queries": len(queries), "scoring_rows": output_rows,
                           "scoring_queries": len(selected), "pair_sha256": digest(target)}
    write_json(WORK / "scoring_input_receipt.json", result)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
