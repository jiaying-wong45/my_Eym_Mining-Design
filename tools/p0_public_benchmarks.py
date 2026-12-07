"""Run aggregate, training-only reference baselines on the P0 author datasets."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
import io
import json
from pathlib import Path
from statistics import mean
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
ARCHIVES = ROOT / "output/P0-benchmarks/archives"
RESULTS = ROOT / "results/p0_public_benchmarks"
BUDGETS = (1, 3, 5, 10, 20, 50)
REACTION = "CANO_RXN_SMILES"
ENZYME = "UniprotID"


def checksum(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def table(archive, name, delimiter=","):
    with archive.open(name) as binary, io.TextIOWrapper(binary, encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter=delimiter)


def ranking_metrics(results):
    """Summarize fixed rankings, treating unranked annotated positives as misses."""
    outcomes = list(results)
    if not outcomes:
        raise ValueError("No eligible test queries")
    output = {
        "queries": len(outcomes),
        "candidate_count_mean": mean(n for n, _, _ in outcomes),
        "catalogue_coverage": sum(bool(ranks) for _, _, ranks in outcomes) / len(outcomes),
        "mrr": mean(1 / min(ranks) if ranks else 0 for _, _, ranks in outcomes),
    }
    for k in BUDGETS:
        output[f"hit_at_{k}"] = mean(any(rank <= k for rank in ranks) for _, _, ranks in outcomes)
        output[f"macro_recall_at_{k}"] = mean(sum(rank <= k for rank in ranks) / positives
                                              for _, positives, ranks in outcomes)
    return output


def binary_metrics(labels_and_scores):
    """Compute tie-aware AUROC and average precision by score group."""
    groups = defaultdict(Counter)
    for label, score in labels_and_scores:
        if label not in (0, 1):
            raise ValueError("Unrecognized binary label")
        groups[score][label] += 1
    positives = sum(counts[1] for counts in groups.values())
    negatives = sum(counts[0] for counts in groups.values())
    if not positives or not negatives:
        raise ValueError("Evaluation needs both benchmark label classes")
    ap = favorable = tp = fp = 0
    for score in sorted(groups, reverse=True):
        counts = groups[score]
        favorable += counts[1] * (negatives - fp - counts[0] / 2)
        tp += counts[1]
        fp += counts[0]
        ap += counts[1] / positives * tp / (tp + fp)
    return {"pairs": positives + negatives, "positives": positives, "benchmark_negatives": negatives,
            "auroc": favorable / (positives * negatives), "average_precision": ap}


def ranks_by_frequency(candidates, frequency):
    return {enzyme: rank for rank, enzyme in enumerate(
        sorted(candidates, key=lambda enzyme: (-frequency[enzyme], enzyme)), 1)}


def cage(path):
    old = "dataset/RHEA/2023-07-12/rhea_rxn2uids.csv"
    new = "dataset/RHEA/2025-02-05/rhea_rxn2uids.csv"
    with ZipFile(path) as archive:
        orphan = list(table(archive, "dataset/internal-test-set/Orphan-335/Orphan-335.csv"))
        matching = list(table(archive, "dataset/internal-test-set/Enzyme-405/Enzyme-405.csv"))
        if len(orphan) != 335 or Counter(r["Label"] for r in matching) != {"1": 961, "0": 14960}:
            raise ValueError("The EnzymeCAGE benchmark row counts do not match the authors' release")
        queries = {r[REACTION] for r in orphan}
        sources = {r["similar_rxn"] for r in orphan} - queries
        historical = defaultdict(set)
        frequency = Counter()
        for row in table(archive, old):
            frequency[row[ENZYME]] += 1
            if row[REACTION] in sources:
                historical[row[REACTION]].add(row[ENZYME])
        ground_truth = defaultdict(set)
        for row in table(archive, new):
            if row[REACTION] in queries:
                ground_truth[row[REACTION]].add(row[ENZYME])

    orphan_outcomes = []
    missing = 0
    for row in orphan:
        query = row[REACTION]
        registered = ground_truth[query]
        if row[ENZYME] not in registered:
            missing += 1
        truth = registered | {row[ENZYME]}
        ranking = ranks_by_frequency(historical[row["similar_rxn"]], frequency)
        orphan_outcomes.append((len(ranking), len(truth), [ranking[key] for key in truth if key in ranking]))
    orphan_report = {
        "method": "author-recorded single nearest reaction, historical annotation frequency ordering",
        "candidate_source": "Rhea 2023-07-12 from the author archive",
        "evaluation_labels": "Orphan-335 positive pairs and exact reaction matches in Rhea 2025-02-05",
        "test_list_positives_missing_in_later_snapshot": missing,
        "ranking": ranking_metrics(orphan_outcomes),
    }

    by_reaction = defaultdict(dict)
    for row in matching:
        query, uid, label = row[REACTION], row[ENZYME], int(row["Label"])
        labels = by_reaction[query]
        if uid in labels and labels[uid] != label:
            raise ValueError("Conflicting labels for an Enzyme-405 pair")
        labels[uid] = label
    matching_outcomes = []
    for labels in by_reaction.values():
        ranking = ranks_by_frequency(labels, frequency)
        ranks = [ranking[uid] for uid, label in labels.items() if label]
        matching_outcomes.append((len(ranking), len(ranks), ranks))
    matching_report = {
        "method": "historical enzyme annotation frequency",
        "candidate_source": "official Enzyme-405 fixed pairs; historical frequency from Rhea 2023-07-12",
        "raw_rows": len(matching),
        "positive_enzyme_accessions": len({r[ENZYME] for r in matching if r["Label"] == "1"}),
        "positive_enzyme_accessions_seen_in_2023": len({r[ENZYME] for r in matching if r["Label"] == "1"} & frequency.keys()),
        "matching": binary_metrics((int(row["Label"]), frequency[row[ENZYME]]) for row in matching),
        "deduplicated_pair_matching": binary_metrics(
            (label, frequency[uid]) for labels in by_reaction.values() for uid, label in labels.items()),
        "ranking": ranking_metrics(matching_outcomes),
    }
    return {"archive_sha256": checksum(path), "D02": orphan_report, "D03": matching_report}


def esibank(path):
    report = {}
    with ZipFile(path) as archive:
        substrates = [row["substrates"] for row in table(archive, "esi_brenda_reaction.csv")]
        for split in ("random", "enzyme", "reaction", "all"):
            report[split] = []
            for fold in range(4):
                prefix = f"esisplit_{split}"
                training = defaultdict(Counter)
                seen_pairs = set()
                global_counts = Counter()
                for row in table(archive, f"{prefix}_training_datas_{fold}.csv"):
                    enz, reaction, label = int(row["enzyme"]), int(row["reaction"]), int(row["label"])
                    training[substrates[reaction]][label] += 1
                    global_counts[label] += 1
                    seen_pairs.add((enz, reaction))
                global_prior = global_counts[1] / global_counts.total()
                unseen = duplicates = 0
                predictions = []
                for row in table(archive, f"{prefix}_testing_datas_{fold}.csv"):
                    enz, reaction, label = int(row["enzyme"]), int(row["reaction"]), int(row["label"])
                    counts = training.get(substrates[reaction])
                    if counts is None:
                        predictions.append((label, global_prior))
                        unseen += 1
                    else:
                        predictions.append((label, (counts[1] + 10 * global_prior) / (counts.total() + 10)))
                    duplicates += (enz, reaction) in seen_pairs
                report[split].append({"fold": fold, "training_rows": global_counts.total(),
                    "test_rows_unseen_substrate": unseen, "test_rows_pair_in_training": duplicates,
                    **binary_metrics(predictions)})
    return {"method": "training-only substrate label prevalence with shrinkage to the training prior",
            "scope": "official BRENDA tables, 16 test folds, official benchmark labels",
            "archive_sha256": checksum(path), "splits": report}


def reactzyme(folder):
    import torch

    index = json.loads((folder / "zenodo-13635807.json").read_bytes())
    expected = {file["key"]: file for file in index["files"]}
    releases = ("time_split.zip", "enzyme_smi_split.zip", "reaction_smi_split.zip")
    report, pending = {}, []
    for name in releases:
        path = folder / name
        if not path.is_file():
            pending.append(name)
            continue
        spec = expected[name]
        with path.open("rb") as stream:
            if path.stat().st_size != spec["size"] or file_digest(stream, "md5").hexdigest() != spec["checksum"].split(":")[1]:
                raise ValueError(f"Unverified ReactZyme archive: {name}")
        with ZipFile(path) as archive:
            train_files = [key for key in archive.namelist() if Path(key).name.startswith("positive_train_val_") and key.endswith(".pt")]
            test_files = [key for key in archive.namelist() if Path(key).name.startswith("positive_test_") and key.endswith(".pt")]
            (training_file,), (testing_file,) = train_files, test_files
            train = torch.load(io.BytesIO(archive.read(training_file)), weights_only=True, map_location="cpu")
            test = torch.load(io.BytesIO(archive.read(testing_file)), weights_only=True, map_location="cpu")
        enzyme_frequency = Counter(row[1] for row in train.values())
        known_train = {(row[0].replace("*", "C"), row[1]) for row in train.values()}
        positives = defaultdict(set)
        for row in test.values():
            positives[row[0].replace("*", "C")].add(row[1])
        candidates = set().union(*positives.values())
        ranking = ranks_by_frequency(candidates, enzyme_frequency)
        report[name] = {
            "archive_sha256": checksum(path),
            "positive_test_rows": len(test),
            "positive_training_validation_rows": len(train),
            "test_candidate_enzymes": len(candidates),
            "test_enzymes_seen_in_training_validation": len(candidates & enzyme_frequency.keys()),
            "exact_test_pairs_in_training_validation": sum((query, key) in known_train for query, hits in positives.items() for key in hits),
            "ranking": ranking_metrics((len(candidates), len(enzymes), [ranking[key] for key in enzymes])
                                       for enzymes in positives.values()),
        }
    if not report:
        raise FileNotFoundError("No official ReactZyme split is verified on disk")
    return {"method": "training-validation positive-pair frequency, reaction-to-enzyme ranking on fixed test positives",
            "scope": "positive-only retrieval; test enzyme pool from the official split",
            "pending_splits": pending, "splits": report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=("reactzyme", "cage", "esibank"))
    parser.add_argument("--archives", type=Path, default=ARCHIVES)
    parser.add_argument("--output", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.dataset == "cage":
        name = "D02-D03_EnzymeCAGE_dataset.zip"
        result = cage(args.archives / name)
    elif args.dataset == "esibank":
        name = "D04_ESIBank_BRENDA_benchmark_tables.zip"
        result = esibank(args.archives / name)
    else:
        result = reactzyme(args.archives / "ReactZyme")
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / f"{args.dataset}_baseline.json"
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    temp.replace(path)
    print(path)


if __name__ == "__main__":
    main()
