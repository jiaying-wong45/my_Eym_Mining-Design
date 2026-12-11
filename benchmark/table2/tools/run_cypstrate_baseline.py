"""Evaluate substrate-only nearest-neighbor ranking on the CYPstrate author split."""

from collections import defaultdict
import json
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
import xlrd


ROOT = Path(__file__).resolve().parents[1]
PREFIX = "A14_CYPstrate/author_supplement/Supplementary Material-"
OUTPUT = ROOT / "runs/cpu_supplemental/A14"


def labels(archive, index):
    workbook = xlrd.open_workbook(file_contents=archive.read(f"{PREFIX}{index}.xls"))
    observed = defaultdict(lambda: defaultdict(set))
    for sheet in workbook.sheets():
        isoform = sheet.name.split()[0]
        for i in range(1, sheet.nrows):
            _, smiles, label = sheet.row_values(i)
            if not smiles or label not in (0, 1):
                continue
            mol = Chem.MolFromSmiles(smiles)
            if mol is not None:
                observed[Chem.MolToSmiles(mol, isomericSmiles=True)][isoform].add(int(label))
    return {smiles: {isoform: next(iter(values)) for isoform, values in assays.items() if len(values) == 1}
            for smiles, assays in observed.items()}


def main():
    RDLogger.DisableLog("rdApp.*")
    with ZipFile(ROOT / "data/测试集.zip") as archive:
        test, train = labels(archive, 1), labels(archive, 2)
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    features = {smiles: generator.GetFingerprint(Chem.MolFromSmiles(smiles)) for smiles in train.keys() | test.keys()}
    references = defaultdict(list)
    for smiles, assays in train.items():
        for isoform, label in assays.items():
            if label:
                references[isoform].append((smiles, features[smiles]))
    output = []
    for smiles, measured in sorted(test.items()):
        if len(measured) < 2 or not any(measured.values()):
            continue
        scores = {}
        for isoform in measured:
            candidates = [fp for ligand, fp in references[isoform] if ligand != smiles]
            if candidates:
                scores[isoform] = max(DataStructs.BulkTanimotoSimilarity(features[smiles], candidates))
        gold = {isoform for isoform, label in measured.items() if label}
        ranks = [sum(other >= scores[isoform] for other in scores.values()) for isoform in gold & scores.keys()]
        result = {"query": smiles, "assayed_isoforms": len(measured), "known_positive": len(gold),
                  "recall_at_1": sum(rank <= 1 for rank in ranks) / len(gold),
                  "recall_at_3": sum(rank <= 3 for rank in ranks) / len(gold),
                  "reciprocal_rank": 1 / min(ranks) if ranks else 0.0}
        output.append(result)
    if not output:
        raise ValueError("No eligible CYPstrate author test queries")
    report = {"dataset": "A14", "method": "substrate-Morgan nearest neighbor", "queries": len(output),
              "protocol": "author train/test files; assayed CYP isoforms; exact query excluded from neighbors",
              **{key: mean(row[key] for row in output) for key in ("recall_at_1", "recall_at_3", "reciprocal_rank")}}
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for file, data in (("summary.json", report), ("per_query.json", output)):
        (OUTPUT / file).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
