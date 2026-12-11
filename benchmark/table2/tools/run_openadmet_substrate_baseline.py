"""Rank two CYP isoforms using measured depletion and published compound structures."""

from collections import defaultdict
import csv
from hashlib import md5, sha256
from io import TextIOWrapper
import json
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold


ROOT = Path(__file__).resolve().parents[1]
ISOZYMES = ("CYP2J2", "CYP3A4")
STRUCTURE_FILES = {
    "inhibition.tsv": "7eb9d74cd82762f765f9e7b99c436e95",
    "will_it_fly_in_mass_spec.tsv": "1faf98dd8fa3bd7fc4b12149d56303e1",
}


def measures():
    structures = defaultdict(set)
    for name, expected in STRUCTURE_FILES.items():
        path = ROOT / "data/openadmet_publisher" / name
        if md5(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"OpenADMET publisher checksum differs for {name}")
        with path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["standardized_smiles"] and (mol := Chem.MolFromSmiles(row["standardized_smiles"])) is not None:
                    structures[row["ocnt_batch"]].add(Chem.MolToSmiles(mol, isomericSmiles=True))
    pairs = defaultdict(dict)
    with ZipFile(ROOT / "data/测试集.zip") as source, source.open("A15_OpenADMET_CYP/reactivity.tsv") as payload:
        for row in csv.DictReader(TextIOWrapper(payload, encoding="utf-8-sig"), delimiter="\t"):
            pairs[row["ocnt_batch"]][row["enzyme"]] = float(row["pct_remaining"])
    data = defaultdict(lambda: [[], []])
    matched = 0
    for key, remaining in pairs.items():
        if len(structures[key]) == 1 and remaining.keys() == set(ISOZYMES):
            smiles = next(iter(structures[key]))
            for i, isozyme in enumerate(ISOZYMES):
                data[smiles][i].append(100.0 - remaining[isozyme])
            matched += 1
    return {smiles: tuple(mean(ls) for ls in activity) for smiles, activity in sorted(data.items())}, len(pairs), matched


def agreement(score, observed):
    if score == 0:
        return 0.5
    return float((score > 0) == (observed > 0))


def main():
    RDLogger.DisableLog("rdApp.*")
    data, compounds, matched = measures()
    fingerprint = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    groups = defaultdict(list)
    for smiles, activity in data.items():
        mol = Chem.MolFromSmiles(smiles)
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or smiles
        fold = int(sha256(scaffold.encode("utf-8")).hexdigest()[:8], 16) % 5
        groups[fold].append((smiles, fingerprint.GetFingerprint(mol), activity[1] - activity[0]))
    results = []
    for fold, test in sorted(groups.items()):
        train = [x for split, rows in groups.items() if split != fold for x in rows]
        train_features = [x[1] for x in train]
        prior = mean(x[2] for x in train)
        for smiles, fp, observed in test:
            if observed == 0:
                continue
            similarity = DataStructs.BulkTanimotoSimilarity(fp, train_features)
            nearest = sorted(range(len(train)), key=lambda i: (-similarity[i], train[i][0]))[:5]
            prediction = mean(train[i][2] for i in nearest)
            results.append({"query": smiles, "fold": fold, "measured_depletion_difference_CYP3A4_minus_CYP2J2": observed,
                            "predicted_difference": prediction, "knn_agreement": agreement(prediction, observed),
                            "prior_agreement": agreement(prior, observed)})
    if not results:
        raise ValueError("No paired CYP depletion comparisons")
    decisive = [row for row in results if abs(row["measured_depletion_difference_CYP3A4_minus_CYP2J2"]) >= 10]
    report = {"dataset": "A15", "protocol": "two-isozyme candidate ranking by continuous measured depletion; five-fold scaffold split",
              "compound_ids_in_original_table": compounds, "compound_ids_with_joined_structures": matched,
              "queries": len(results), "knn_top1_pairwise_agreement": mean(r["knn_agreement"] for r in results),
              "training_mean_prior_agreement": mean(r["prior_agreement"] for r in results),
              "queries_with_at_least_10_percentage_points_difference": len(decisive),
              "knn_agreement_for_at_least_10_points": mean(r["knn_agreement"] for r in decisive) if decisive else None}
    output = ROOT / "runs/cpu_supplemental/A15"
    output.mkdir(parents=True, exist_ok=True)
    for file, obj in (("summary.json", report), ("per_query.json", results)):
        (output / file).write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
