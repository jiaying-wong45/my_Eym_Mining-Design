"""Lock query references drawn only from official training or historical data."""

from collections import defaultdict
import csv
import gzip
import hashlib
from io import BytesIO, TextIOWrapper
import json
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "manifests"
LIMIT = 3


def rows(archive, path):
    with archive.open(path) as stream, TextIOWrapper(stream, encoding="utf-8-sig", newline="") as source:
        yield from csv.DictReader(source)


def exact_matches(training, excluded):
    return {query: sorted(training[query] - proteins)[:LIMIT]
            for query, proteins in excluded.items() if training.get(query, set()) - proteins}


def reactzyme():
    import torch

    releases = ("time_split.zip", "enzyme_smi_split.zip", "reaction_smi_split.zip")
    for name in releases:
        with ZipFile(DATA / "ReactZyme" / name) as archive:
            train, = [x for x in archive.namelist() if x.startswith("positive_train_val_")]
            test, = [x for x in archive.namelist() if x.startswith("positive_test_")]
            reference_pairs = torch.load(BytesIO(archive.read(train)), weights_only=True, map_location="cpu")
            evaluation_pairs = torch.load(BytesIO(archive.read(test)), weights_only=True, map_location="cpu")
        references, evaluation = defaultdict(set), defaultdict(set)
        evaluation_proteins = {v[1] for v in evaluation_pairs.values()}
        for row in reference_pairs.values():
            if row[1] not in evaluation_proteins:
                references[row[0].replace("*", "C")].add(row[1])
        for row in evaluation_pairs.values():
            evaluation[row[0].replace("*", "C")].add(row[1])
        matches = exact_matches(references, evaluation)
        yield "D01", name, len(evaluation), matches


def orphan():
    name = "Orphan-335"
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        test = list(rows(archive, f"dataset/internal-test-set/{name}/{name}.csv"))
        references = {row["similar_rxn"].strip() for row in test if row["similar_rxn"].strip()}
        excluded = {row["sequence"] for row in test}
        history = defaultdict(set)
        for row in rows(archive, "dataset/RHEA/2023-07-12/rhea_rxn2uids.csv"):
            if not row["sequence"] or row["sequence"] in excluded:
                continue
            for key in {row["RHEA_ID"], row["CANO_RXN_SMILES"], row["SMILES"]} & references:
                history[key].add(row["sequence"])
    matches = {row["CANO_RXN_SMILES"]: sorted(history[row["similar_rxn"].strip()])[:LIMIT] for row in test
               if history.get(row["similar_rxn"].strip())}
    yield "D02", name, len(test), matches


def enzyme405():
    name = "Enzyme-405"
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        excluded = defaultdict(set)
        for row in rows(archive, f"dataset/internal-test-set/{name}/{name}.csv"):
            excluded[row["CANO_RXN_SMILES"]].add(row["sequence"])
        references = defaultdict(set)
        for row in rows(archive, "dataset/RHEA/2023-07-12/rhea_rxn2uids.csv"):
            reaction = row["CANO_RXN_SMILES"]
            if reaction in excluded and row["sequence"]:
                references[reaction].add(row["sequence"])
    yield "D03", name, len(excluded), exact_matches(references, excluded)


def esibank():
    with ZipFile(DATA / "D04_ESIBank_BRENDA_benchmark_tables.zip") as archive:
        enzymes = [row["sequences"].strip() for row in rows(archive, "esi_brenda_enzymes.csv")]
        for split in ("random", "enzyme", "reaction", "all"):
            for fold in range(4):
                name = f"esisplit_{split}"
                excluded = defaultdict(set)
                for row in rows(archive, f"{name}_testing_datas_{fold}.csv"):
                    sequence = enzymes[int(row["enzyme"])]
                    if sequence:
                        excluded[row["reaction"]].add(sequence)
                references = defaultdict(set)
                for row in rows(archive, f"{name}_training_datas_{fold}.csv"):
                    query = row["reaction"]
                    if query in excluded and row["label"] == "1":
                        sequence = enzymes[int(row["enzyme"])]
                        if sequence:
                            references[query].add(sequence)
                yield "D04", f"{split}/{fold}", len(excluded), exact_matches(references, excluded)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summaries = []
    pending = OUT / "reference_seeds.tsv.gz.tmp"
    with gzip.open(pending, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["dataset", "split", "query", "reference_sha256", "reference_sequence"])
        for build in (reactzyme, orphan, enzyme405, esibank):
            for dataset, split, queries, matches in build():
                for query, sequences in sorted(matches.items()):
                    for sequence in sequences:
                        digest = hashlib.sha256(sequence.encode()).hexdigest()
                        writer.writerow([dataset, split, query, digest, sequence])
                summaries.append({"dataset": dataset, "split": split, "queries": queries,
                                  "with_independent_training_seed": len(matches)})
    pending.replace(OUT / "reference_seeds.tsv.gz")
    (OUT / "reference_seeds_summary.json").write_text(json.dumps(summaries, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summaries, ensure_ascii=False))


if __name__ == "__main__":
    main()
