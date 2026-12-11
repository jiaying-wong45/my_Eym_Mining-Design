"""Evaluate MMseqs2 on author pools using the locked independent references."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
from statistics import mean
import time
from zipfile import ZipFile

from run_mmseqs_panels import BUDGETS, CONFIG, OUTPUT, ROOT, rank_metrics, search


DATA = ROOT / "data"
REFERENCES = ROOT / "manifests/reference_seeds.tsv.gz"


def digest(sequence):
    return sha256(sequence.encode("ascii")).hexdigest()


def records(archive, path):
    with archive.open(path) as f, TextIOWrapper(f, encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def seed_table(dataset):
    by_split = defaultdict(lambda: defaultdict(set))
    sequences = {}
    with gzip.open(REFERENCES, "rt", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["dataset"] != dataset:
                continue
            key, seq = row["reference_sha256"], row["reference_sequence"]
            if digest(seq) != key:
                raise ValueError("Invalid source reference sequence hash")
            by_split[row["split"]][row["query"]].add(key)
            sequences[key] = (seq, "reference")
    return by_split, sequences


def reactzyme(by_split):
    import torch

    for split, reference in by_split.items():
        with ZipFile(DATA / "ReactZyme" / split) as archive:
            name, = (m for m in archive.namelist() if m.startswith("positive_test_"))
            pairs = torch.load(BytesIO(archive.read(name)), weights_only=True, map_location="cpu")
        sequences = {row[1]: digest(row[1]) for row in pairs.values()}
        catalogue = {key: (sequence, "candidate") for sequence, key in sequences.items()}
        positive = defaultdict(set)
        for raw, sequence, *_ in pairs.values():
            query = raw.replace("*", "C")
            if query in reference:
                positive[query].add(sequences[sequence])
        yield split, catalogue, {query: (catalogue.keys(), labels) for query, labels in positive.items()}


def orphan(by_split):
    split = "Orphan-335"
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        index = {entry["sequence"] for entry in records(archive, "dataset/RHEA/2023-07-12/rhea_rxn2uids.csv")
                 if entry["sequence"]}
        catalogue = {digest(seq): (seq, "candidate") for seq in index}
        positive = {entry["CANO_RXN_SMILES"]: {digest(entry["sequence"])}
                    for entry in records(archive, f"dataset/internal-test-set/{split}/{split}.csv")
                    if entry["CANO_RXN_SMILES"] in by_split[split] and entry["sequence"]}
    yield split, catalogue, {query: (catalogue.keys(), p) for query, p in positive.items()}


def esibank(by_split):
    with ZipFile(DATA / "D04_ESIBank_BRENDA_benchmark_tables.zip") as archive:
        sequences = [row["sequences"] for row in records(archive, "esi_brenda_enzymes.csv")]
        keys = [digest(seq) for seq in sequences]
        catalogue = {key: (seq, "candidate") for key, seq in zip(keys, sequences) if seq}
        for split, reference in by_split.items():
            group, fold = split.split("/")
            pools, positives = defaultdict(set), defaultdict(set)
            for row in records(archive, f"esisplit_{group}_testing_datas_{fold}.csv"):
                query, key = row["reaction"], keys[int(row["enzyme"])]
                if query not in reference or key not in catalogue:
                    continue
                pools[query].add(key)
                if row["label"] == "1":
                    positives[query].add(key)
            yield split, catalogue, {q: (pools[q], p) for q, p in positives.items()}


def run(dataset, configuration):
    start = time.monotonic()
    by_split, sequences = seed_table(dataset)
    loader = {"D01": reactzyme, "D02": orphan, "D04": esibank}[dataset]
    output = OUTPUT / dataset
    output.mkdir(parents=True, exist_ok=True)
    evaluated = []
    blocked = 0
    for split, catalogue, queries in loader(by_split):
        inputs = {k: sequences[k] for q in queries for k in by_split[split][q]}
        data = output / split.replace("/", "_")
        results = search(data, inputs, catalogue, 8, configuration)
        for query, (pool, positives) in queries.items():
            refs = by_split[split][query]
            eligible = positives & pool - refs
            if not eligible:
                blocked += 1
                continue
            hits = {}
            for key in refs:
                for name, value in results[key].items():
                    if name in pool and name not in refs:
                        hits[name] = max(value, hits.get(name, 0))
            evaluated.append({"split": split, "query": query, "known_outside_pool": len(positives - eligible),
                              **rank_metrics(hits, eligible, len(pool) - len(refs & pool))})
        print(dataset, split, "finished", len(queries), flush=True)
    scores = [f"recall_at_{k}" for k in BUDGETS] + ["reciprocal_rank"]
    assert evaluated
    summary = {"method": "R2 MMseqs2", "dataset": dataset, "queries": len(evaluated), "excluded_no_in_pool_positive": blocked,
               "protocol": "author pools and independent reference sequences; D02 historical 2023 protein universe",
               "duration_seconds": round(time.monotonic() - start, 3),
               **{key: mean(row[key] for row in evaluated) for key in scores}}
    (output / "per_query.json").write_text(json.dumps(evaluated) + "\n", encoding="utf-8")
    pending = output / "summary.tmp"
    pending.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    pending.replace(output / "summary.json")
    return summary


if __name__ == "__main__":
    config = json.loads(CONFIG.read_text(encoding="utf-8"))["sequence_thresholds"]
    with ProcessPoolExecutor(max_workers=3) as pool:
        jobs = {dataset: pool.submit(run, dataset, config) for dataset in ("D01", "D02", "D04")}
        for dataset, task in jobs.items():
            print(dataset, json.dumps(task.result()), flush=True)
