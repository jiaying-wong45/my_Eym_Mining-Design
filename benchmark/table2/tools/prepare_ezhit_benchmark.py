"""Freeze the EzHit benchmark inputs without using a GPU."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from io import TextIOWrapper
import json
from pathlib import Path
from zipfile import ZipFile

from run_assay_reaction_extensions import DATASETS as REACTION_PANELS, SCOPED_BASELINES, load_panel
from run_assay_snapshot import assays
from run_b04_variants import load_b04
from run_cpu_extensions import b03_data
from run_cyp_product_panels import DATASETS as CYP_PANELS, load_cyp_products
from run_named_cpu_cases import SOURCE_ZIP, mean_activity
from run_snapshot_baselines import DATA, HISTORY, HISTORICAL_TABLE, ROOT, cage, digest, directed, esibank, reactzyme, records


DATASETS = ("D01", "D02", "D03", "D04", "A00", "A01", "A02", "A03", *REACTION_PANELS, *CYP_PANELS, "B01", "B03", "B04")
PREP = ROOT / "runs/gpu_preparation/R4"
CPU = ROOT / "runs/cpu_formal/R0"


def public_rows(dataset, sequences):
    if dataset == "D01":
        splits = reactzyme(sequences)
    elif dataset == "D04":
        splits = esibank(sequences)
    else:
        name = "Orphan-335" if dataset == "D02" else "Enzyme-405"
        table = HISTORICAL_TABLE if dataset == "D02" else f"dataset/internal-test-set/{name}/{name}.csv"
        with ZipFile(HISTORY) as archive:
            for item in records(archive, table):
                if sequence := item["sequence"]:
                    sequences[digest(sequence)] = sequence
        splits = cage(dataset, set(sequences))
    for split, queries in splits:
        for reaction, pool, positive in queries:
            if known := positive & pool:
                yield split, reaction, reaction, pool, known, None


def assay_rows(dataset, sequences):
    for name, raw, labels in assays(dataset, sequences):
        known = {key for key, label in labels.items() if label == "detected"}
        if known and (reaction := directed(raw)):
            yield "fixed_measured_assay", name, reaction, labels.keys(), known, None


def ppest_rows(sequences):
    suffixes = ("acetate", "butyrate", "octanoate")
    with ZipFile(DATA / "测试集.zip") as archive:
        path = "B01_PpEST_CSIRO/PpEST_sequences.csv"
        with archive.open(path) as handle, TextIOWrapper(handle, encoding="utf-8-sig", newline="") as stream:
            source = csv.DictReader(line for line in stream if not line.startswith("#") and line.strip())
            by_accession = {}
            for row in source:
                if sequence := row["sequence"].strip().upper():
                    key = digest(sequence)
                    by_accession[row["accession"]] = key
                    sequences[key] = sequence
        activity = {suffix: mean_activity(archive, suffix, by_accession) for suffix in suffixes}
    with ZipFile(SOURCE_ZIP) as archive:
        path = "my_Eym_Mining-Design-main/results/phase3_ablation_final/fixed_b01_ppest/input_receipt.json"
        chemistry = json.loads(archive.read(path))["native_quantitative_assays"]
    for suffix, values in activity.items():
        reaction = directed(chemistry[f"pnp_{suffix}_hydrolysis"]["reaction_smiles"])
        if not reaction or not values:
            raise ValueError(f"B01 {suffix} lacks a directed reaction or measured activity")
        yield "fixed_continuous_maxv", suffix, reaction, values.keys(), set(), values


def organizyme_rows(sequences):
    proteins, positives = b03_data()
    sequences.update({key: row[0] for key, row in proteins.items()})
    pool = proteins.keys()
    for query, known in sorted(positives.items()):
        if reaction := directed(query):
            yield "fixed_wildtype_activity", query, reaction, pool, known, None


def reconstructed_reaction_rows(dataset, sequences):
    proteins, queries, receipt = load_panel(dataset)
    sequences.update(proteins)
    for reaction, (pool, positives, _) in queries.items():
        yield receipt["source"], reaction, reaction, pool, positives, None


def variant_rows(sequences):
    (_, candidates, _, queries, _), _ = load_b04()
    sequences.update({key: sequence for key, (sequence, _) in candidates.items()})
    for split, reaction, _, pool, positives in queries:
        yield split, reaction, reaction, pool, positives, None


def cyp_product_rows(dataset, sequences):
    proteins, queries, receipt = load_cyp_products(dataset)
    sequences.update(proteins)
    for reaction, (pool, positives) in queries.items():
        yield receipt["protocol"], reaction, reaction, pool, positives, None


def write(path, value):
    temporary = path.with_name(path.name + ".tmp")
    opener = gzip.open if path.suffix == ".gz" else Path.open
    with opener(temporary, "wt", encoding="utf-8") as output:
        json.dump(value, output, separators=(",", ":"))
        output.write("\n")
    temporary.replace(path)


def prepare(dataset):
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    sequences = {}
    loaders = {"B01": ppest_rows, "B03": organizyme_rows, "B04": variant_rows}
    if dataset.startswith("D"):
        rows = public_rows(dataset, sequences)
    elif dataset in REACTION_PANELS:
        rows = reconstructed_reaction_rows(dataset, sequences)
    elif dataset in CYP_PANELS:
        rows = cyp_product_rows(dataset, sequences)
    elif dataset in loaders:
        rows = loaders[dataset](sequences)
    else:
        rows = assay_rows(dataset, sequences)
    keys, pools, queries = {}, [], []
    shared_pool = None
    for split, name, reaction, pool, known, values in rows:
        if pool is not shared_pool:
            pool_id = len(pools)
            pools.append([keys.setdefault(key, len(keys)) for key in sorted(pool)])
            shared_pool = pool
        row = {"split": split, "query": name, "reaction": reaction, "pool": pool_id,
               "positive": sorted(keys[key] for key in known)}
        if values is not None:
            row["activity"] = {keys[key]: activity for key, activity in values.items()}
        queries.append(row)
    if not queries:
        raise ValueError(f"No evaluable directed queries for {dataset}")
    if dataset != "B01":
        baseline = CPU.parent / "R1" if dataset in SCOPED_BASELINES else CPU
        previous = json.loads((baseline / dataset / "per_query.json").read_text(encoding="utf-8"))
        candidates = [(row["query"], len(pools[row["pool"]]), len(row["positive"])) for row in queries]
        expected = [(row["query"], row["candidate_pool"], row["known_positive"]) for row in previous]
        if candidates != expected:
            raise ValueError(f"{dataset} no longer matches the frozen annotation baseline pool")
    proteins = [[key, sequences[key]] for key in keys]
    if any(digest(sequence) != key for key, sequence in proteins):
        raise ValueError(f"Candidate sequence checksum mismatch for {dataset}")
    target = PREP / dataset
    target.mkdir(parents=True, exist_ok=True)
    write(target / "proteins.json.gz", proteins)
    write(target / "queries.json.gz", queries)
    write(target / "pools.json.gz", pools)
    receipt = {"dataset": dataset, "queries": len(queries), "reactions": len({row["reaction"] for row in queries}),
               "proteins": len(proteins), "candidate_pools": len(pools),
               "pairs": sum(len(pools[row["pool"]]) for row in queries),
               "protocol": "PpEST measured continuous MaxV" if dataset == "B01" else
               f"same query and candidate scope as {baseline.name}"}
    write(target / "input_receipt.json", receipt)
    print(json.dumps(receipt), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*")
    args = parser.parse_args()
    datasets = args.datasets or DATASETS
    if set(datasets) - set(DATASETS):
        parser.error("Unknown EzHit dataset")
    with ProcessPoolExecutor(max_workers=4) as workers:
        jobs = [workers.submit(prepare, dataset) for dataset in datasets]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
