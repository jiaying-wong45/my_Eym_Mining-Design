"""Lock the measured positives of EnzymeCAGE's published D02/D03 candidate pools."""

from collections import defaultdict
import csv
import gzip
import json
from zipfile import ZipFile

from rdkit import RDLogger

from run_snapshot_baselines import HISTORY, ROOT, digest, directed, records


STAGE = ROOT / "runs/gpu_preparation/R5"
DATASETS = ("D02", "D03")


def orphan_positives():
    result = defaultdict(set)
    with ZipFile(HISTORY) as archive:
        for row in records(archive, "dataset/internal-test-set/Orphan-335/Orphan-335.csv"):
            if row["sequence"] and (reaction := directed(row["CANO_RXN_SMILES"])) and row.get("Label", "1") == "1":
                result[reaction].add(digest(row["sequence"]))
    return result


def prepare(dataset, orphan_gold):
    protein_index, protein_rows = {}, {}
    pools, labels = defaultdict(set), defaultdict(set)
    input_path = STAGE / f"{dataset}_scoring_pairs.csv"
    with input_path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            sequence = row["sequence"]
            key = row["table2_sequence_sha256"]
            if digest(sequence) != key:
                raise ValueError(f"{dataset} candidate sequence differs from its pocket receipt")
            reaction = row["CANO_RXN_SMILES"]
            if key in protein_index:
                index = protein_index[key]
            else:
                index = protein_index.setdefault(key, len(protein_index))
                protein_rows[index] = {"sequence_sha256": key, "sequence": sequence,
                                       "UniprotID": row["UniprotID"], "graph_shard": row["table2_graph_shard"]}
            pools[reaction].add(index)
            positive = (key in orphan_gold.get(directed(reaction), ()) if dataset == "D02" else row["Label"] == "1")
            if positive:
                labels[reaction].add(index)
    queries, indexed_pools = [], {}
    for reaction, positive in sorted(labels.items()):
        index = len(indexed_pools)
        indexed_pools[index] = sorted(pools[reaction])
        queries.append({"query": reaction, "split": dataset + " author candidate pool", "pool": index,
                        "CANO_RXN_SMILES": reaction, "positive": sorted(positive)})
    if not queries:
        raise ValueError(f"{dataset} has no structurally representable author positives")
    selected = {key for pool in indexed_pools.values() for key in pool}
    proteins = {key: protein_rows[key] for key in sorted(selected)}
    work = STAGE / "structure_overlap" / dataset
    work.mkdir(parents=True, exist_ok=True)
    source = work / "scoring_input.json.gz"
    temp = source.with_suffix(".tmp")
    with gzip.open(temp, "wt", encoding="utf-8") as stream:
        json.dump({"proteins": proteins, "pools": indexed_pools, "queries": queries}, stream, separators=(",", ":"))
    temp.replace(source)
    receipt = {"dataset": dataset, "protocol": "published retrieval pool with exact author measured positives by reaction and sequence",
               "scoring_queries": len(queries), "scoring_pairs": sum(map(len, indexed_pools.values())),
               "in_pool_positive_pairs": sum(len(row["positive"]) for row in queries), "unique_candidate_sequences": len(proteins),
               "queries_without_retained_positive": len(pools) - len(queries)}
    (work / "labelled_pool_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    RDLogger.DisableLog("rdApp.*")
    positives = orphan_positives()
    for dataset in DATASETS:
        prepare(dataset, positives)
