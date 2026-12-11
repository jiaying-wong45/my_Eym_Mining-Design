"""Validate dataset input contracts for table 2 without scoring any candidates."""

from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from functools import lru_cache
import io
import json
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem, RDLogger


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
AB = DATA / "测试集.zip"
AUDITS = ROOT / "source/results/final_data_completion/dataset_manifests"
OUTPUT = ROOT / "manifests/input_audit.json"


@contextmanager
def rows(archive, path, delimiter=","):
    with archive.open(path) as payload:
        with io.TextIOWrapper(payload, encoding="utf-8-sig", newline="") as stream:
            yield csv.DictReader(stream, delimiter=delimiter)


def table(archive, path):
    with rows(archive, path) as reader:
        return list(reader)


@lru_cache(maxsize=200_000)
def reaction_status(value):
    parts = value.split(">")
    if len(parts) != 3 or not parts[0].strip() or not parts[-1].strip():
        return "missing_side"
    left = Chem.MolFromSmiles(parts[0].strip())
    right = Chem.MolFromSmiles(parts[-1].strip())
    if left is None or right is None:
        return "unparsed_side"
    for mol in (left, right):
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
    if Chem.MolToSmiles(left) == Chem.MolToSmiles(right):
        return "identical_sides"
    return "directed_input"


def index_pair_audit(archive, prefix, pairing_files):
    enzymes = table(archive, f"{prefix}enzymes.csv")
    reactions = table(archive, f"{prefix}reactions.csv" if prefix.endswith("/") else f"{prefix}reaction.csv")
    states = [reaction_status(row.get("reactions") or "") for row in reactions]
    counts = {}
    for name in pairing_files:
        values = Counter()
        positives = set()
        with rows(archive, name) as reader:
            for row in reader:
                try:
                    enzyme, reaction = int(row["enzyme"]), int(row["reaction"])
                    label = int(row["label"])
                except (KeyError, TypeError, ValueError):
                    values["non_integer_pair_or_label"] += 1
                    continue
                if not (0 <= enzyme < len(enzymes) and 0 <= reaction < len(reactions)):
                    values["index_out_of_bounds"] += 1
                    continue
                if not (enzymes[enzyme].get("sequences") or "").strip():
                    values["missing_sequence"] += 1
                    continue
                values["indexed_pairs"] += 1
                values[f"author_label_{label}"] += 1
                if states[reaction] == "directed_input":
                    values["directed_input_pairs"] += 1
                    if label == 1:
                        positives.add(reaction)
                        values["directed_input_positive_pairs"] += 1
        counts[name] = {**values, "directed_input_positive_queries": len(positives)}
    return {"protein_rows": len(enzymes), "reaction_rows": len(reactions),
            "reaction_input_status": dict(Counter(states)), "candidate_tables": counts}


def d01():
    official = ROOT / "source/results/p0_public_benchmarks/reactzyme_baseline.json"
    historic = json.loads(official.read_text(encoding="utf-8"))["splits"]
    folds = {}
    for name, reported in historic.items():
        with ZipFile(DATA / "ReactZyme" / name) as archive:
            members = {entry.filename: entry.file_size for entry in archive.infolist() if not entry.is_dir()}
        assert len(members) == 2 and all(n.endswith(".pt") for n in members)
        folds[name] = {"members": members, "archived_test_rows": reported["positive_test_rows"],
                       "archived_test_proteins": reported["test_candidate_enzymes"]}
    return {"archive_splits": folds}


def d02_d03():
    result = {}
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        for key, directory in (("D02", "Orphan-335"), ("D03", "Enzyme-405")):
            path = f"dataset/internal-test-set/{directory}/{directory}.csv"
            records = table(archive, path)
            by_query = defaultdict(set)
            labels = Counter()
            aligned = 0
            for row in records:
                query = row["CANO_RXN_SMILES"]
                label = row.get("Label") or "author_positive"
                labels[label] += 1
                if not row["sequence"].strip():
                    continue
                by_query[query].add(label)
                pocket = f"dataset/RHEA/2025-02-05/pockets/pocket/{row['UniprotID']}.pdb"
                if pocket in archive.NameToInfo:
                    aligned += 1
            positive = "1" if key == "D03" else "author_positive"
            result[key] = {"source": path, "records": len(records), "label_rows": dict(labels),
                           "queries": len(by_query), "with_same_accession_pocket_pdb": aligned,
                           "directed_input_positive_queries": sum(
                               positive in status and reaction_status(query) == "directed_input"
                               for query, status in by_query.items())}
    return result


def ab_data():
    results = {}
    with ZipFile(AB) as archive:
        with rows(archive, "来源与覆盖.tsv", delimiter="\t") as reader:
            coverage = list(reader)
        for row in coverage:
            key, directory = row["编号"], row["目录"]
            manifest = json.loads((AUDITS / f"{key}.json").read_text(encoding="utf-8"))["summary"]
            assert any(n.startswith(directory + "/") and not n.endswith("/") for n in archive.namelist())
            results[key] = {"directory": directory, "published_scope": row["收录范围"],
                            "archived_input_audit": {field: manifest.get(field) for field in
                                ("实验记录", "确证实验序列", "可解析底物", "可解析产物", "完整反应", "其中规则推断反应")}}
        results["A11"]["current_archive_index_audit"] = index_pair_audit(
            archive, "A11_HaloS/experiment/", ["A11_HaloS/experiment/data.csv"])
        labels = table(archive, "A11_HaloS/experiment/experiment_label.csv")
        results["A11"]["experimental_labels"] = dict(Counter(row["label"] for row in labels))
    return results


def main():
    RDLogger.DisableLog("rdApp.error")
    RDLogger.DisableLog("rdApp.warning")
    result = {"D01": d01(), **d02_d03()}
    with ZipFile(DATA / "D04_ESIBank_BRENDA_benchmark_tables.zip") as archive:
        official = sorted(n for n in archive.namelist() if n.startswith("esisplit_") and "_testing_" in n)
        assert len(official) == 16
        result["D04"] = index_pair_audit(archive, "esi_brenda_", official)
    result.update(ab_data())
    assert len(result) == 24
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pending = OUTPUT.with_suffix(".tmp")
    pending.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    pending.replace(OUTPUT)
    print(OUTPUT)
    print("D02/D03", result["D02"]["directed_input_positive_queries"], result["D03"]["directed_input_positive_queries"])
    print("D04", result["D04"]["reaction_input_status"], len(result["D04"]["candidate_tables"]))
    print("A11", result["A11"]["current_archive_index_audit"])


if __name__ == "__main__":
    main()
