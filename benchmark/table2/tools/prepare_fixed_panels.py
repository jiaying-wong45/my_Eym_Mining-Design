"""Freeze sequence-disjoint reference and evaluation partitions for substrate panels."""

from collections import defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/测试集.zip"
MANIFESTS = ROOT / "manifests"
PANELS = {
    "A01": "esterase_binary.csv", "A02": "phosphatase_chiral_binary.csv",
    "A03": "aminotransferase_binary.csv", "A04": "nitrilase_binary.csv",
    "A05": "halogenase_NaBr_binary.csv", "A06": "halogenase_NaCl_binary.csv",
    "A07": "olea_binary.csv", "A08": "duf_binary.csv",
    "A09": "gt_donors_chiral_binary.csv", "A10": "gt_acceptors_chiral_binary.csv",
}
UNCERTAIN_ZEROS = {"A05", "A06", "A09", "A10"}


def source_rows(archive, path, delimiter=","):
    with archive.open(path) as payload, io.TextIOWrapper(payload, encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        return reader.fieldnames, list(reader)


def panels(archive):
    for dataset, filename in PANELS.items():
        path, = (n for n in archive.namelist() if n.startswith(f"{dataset}_") and n.endswith("/" + filename))
        columns, table = source_rows(archive, path)
        activity = columns[-1]
        yield dataset, path, ((row["SUBSTRATES"], row["SEQ"], row[activity]) for row in table)

    base = "A11_HaloS/experiment/"
    _, enzyme_table = source_rows(archive, base + "enzymes.csv")
    _, labels = source_rows(archive, base + "experiment_label.csv")
    sequences = {row["uniprots"]: row["sequences"] for row in enzyme_table}
    yield "A11", base + "experiment_label.csv", (
        (row["substrate"], sequences[row["enzyme"]], row["label"]) for row in labels)

    base = "A13_IRED_RedAm/mendeley_v2/"
    _, sequence_table = source_rows(archive, base + "IRED_sequences_cavities.csv", delimiter=";")
    _, measurements = source_rows(archive, base + "div-screen_carbonyl.csv", delimiter=";")
    sequences = {row["enzyme"]: row["sequence"] for row in sequence_table}
    yield "A13", base + "div-screen_carbonyl.csv", (
        (row["carbonyl_SMILES"] + "||" + row["amine_SMILES"], sequences[row["enzyme"]], row["hit"])
        for row in measurements if row["enzyme"] in sequences
        and row["carbonyl_SMILES"].strip() and row["amine_SMILES"].strip())


def binary_label(value, dataset):
    value = value.strip().casefold()
    if value in {"1", "1.0", "true", "yes"}:
        return "detected"
    if value in {"0", "0.0", "false", "no"} and dataset not in UNCERTAIN_ZEROS:
        return "not_detected"
    return "unknown"


def prepare(dataset, records):
    grouped = defaultdict(dict)
    for substrate, sequence, raw in records:
        substrate, sequence = substrate.strip(), sequence.strip().upper()
        if not substrate or not sequence or not sequence.isalpha():
            continue
        states = grouped[substrate].setdefault(sequence, set())
        states.add(binary_label(raw, dataset))

    for substrate, candidates in sorted(grouped.items()):
        development, evaluation = [], []
        for seq, states in candidates.items():
            digest = hashlib.sha256(seq.encode()).hexdigest()
            label = next(iter(states)) if len(states) == 1 else "unknown"
            row = (digest, seq, label)
            # Use the same global partition for exact sequences shared across panels.
            if int(digest[:8], 16) % 5 == 0:
                if label == "detected":
                    development.append(row)
            else:
                evaluation.append(row)
        if development and any(row[2] == "detected" for row in evaluation):
            yield substrate, sorted(development)[:3], sorted(evaluation)


def main():
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    summary = {}
    pending = MANIFESTS / "fixed_substrate_panels.tsv.gz.tmp"
    with ZipFile(DATA) as archive, gzip.open(pending, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["dataset", "substrate", "partition", "sequence_sha256", "sequence", "label"])
        for dataset, path, records in panels(archive):
            counts = {"source": path, "eligible_substrates": 0, "evaluation_pairs": 0,
                      "evaluation_positive_pairs": 0, "development_reference_pairs": 0}
            for substrate, dev, test in prepare(dataset, records):
                counts["eligible_substrates"] += 1
                counts["evaluation_pairs"] += len(test)
                counts["evaluation_positive_pairs"] += sum(row[2] == "detected" for row in test)
                counts["development_reference_pairs"] += len(dev)
                for partition, values in (("development_reference", dev), ("evaluation", test)):
                    writer.writerows((dataset, substrate, partition, *row) for row in values)
            summary[dataset] = counts
    pending.replace(MANIFESTS / "fixed_substrate_panels.tsv.gz")
    (MANIFESTS / "fixed_substrate_panels_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
