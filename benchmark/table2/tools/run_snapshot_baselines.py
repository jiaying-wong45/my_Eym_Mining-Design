"""Run annotation and DRFP scoring with frozen annotations on public candidate pools."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import csv
from io import BytesIO, TextIOWrapper
import json
from pathlib import Path
import re
from statistics import mean
import time
from zipfile import ZipFile

from rdkit import Chem, RDLogger

from enzyme_miner.mining_similarity import normalized_reaction, similarity
from run_mmseqs_panels import BUDGETS, ROOT, rank_metrics
from run_mmseqs_public import DATA, digest, records


HISTORY = DATA / "D02-D03_EnzymeCAGE_dataset.zip"
HISTORICAL_TABLE = "dataset/RHEA/2023-07-12/rhea_rxn2uids.csv"
EC = re.compile(r"\d+\.\d+\.\d+\.\d+")
OUTPUT = ROOT / "runs/cpu_formal"
THRESHOLD = json.loads((ROOT / "source/experiments/phase3_multispecies_hydrolysis.json").read_text())["minimum_drfp_tanimoto"]


@lru_cache(maxsize=100_000)
def directed(raw):
    parts = raw.split(">")
    if len(parts) != 3 or not parts[0] or not parts[-1] or "*" in raw:
        return None
    left, right = [Chem.MolFromSmiles(field) for field in (parts[0], parts[-1])]
    if left is None or right is None:
        return None
    for molecule in (left, right):
        for atom in molecule.GetAtoms():
            atom.SetAtomMapNum(0)
    sides = [Chem.MolToSmiles(molecule, isomericSmiles=True) for molecule in (left, right)]
    return ">>".join(sides) if sides[0] != sides[1] else None


@lru_cache(maxsize=100_000)
def fingerprint(smiles):
    try:
        return normalized_reaction(smiles)[1]
    except (ValueError, RuntimeError):
        return None


def history():
    by_reaction, by_protein, by_ec, reaction_ec = (defaultdict(set) for _ in range(4))
    sequence_pool = set()
    with ZipFile(HISTORY) as archive:
        for row in records(archive, HISTORICAL_TABLE):
            sequence = row["sequence"]
            if not sequence:
                continue
            key = digest(sequence)
            sequence_pool.add(key)
            if rxn := directed(row["CANO_RXN_SMILES"]):
                by_reaction[rxn].add(key)
                by_protein[key].add(rxn)
                for ec in EC.findall(row["EC number"]):
                    reaction_ec[rxn].add(ec)
                    by_ec[ec].add(key)
    return sequence_pool, by_reaction, by_protein, by_ec, reaction_ec


def reactzyme_crosswalk():
    possible = defaultdict(set)
    with (DATA / "ReactZyme/rhea_molecules.tsv").open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            raw = f"{row['substrate']}>>{row['product']}"
            if rxn := directed(raw):
                pieces = (row["substrate"] + "." + row["product"]).split(".")
                variants = (pieces, [p for p in pieces if p not in {"[H]O[H]", "O", "[H+]"}])
                for variant in variants:
                    possible[tuple(sorted(variant))].add(rxn)
    return {parts: next(iter(rxns)) for parts, rxns in possible.items() if len(rxns) == 1}


def reactzyme(sequences=None):
    import torch

    crosswalk = reactzyme_crosswalk()
    for split in ("time_split.zip", "enzyme_smi_split.zip", "reaction_smi_split.zip"):
        with ZipFile(DATA / "ReactZyme" / split) as archive:
            member, = (n for n in archive.namelist() if n.startswith("positive_test_"))
            labels = torch.load(BytesIO(archive.read(member)), weights_only=True, map_location="cpu")
        candidates = {row[1]: digest(row[1]) for row in labels.values()}
        if sequences is not None:
            sequences.update({key: sequence for sequence, key in candidates.items()})
        pool = set(candidates.values())
        positive = defaultdict(set)
        for raw, sequence, *_ in labels.values():
            if rxn := crosswalk.get(tuple(sorted(raw.split(".")))):
                positive[rxn].add(candidates[sequence])
        yield split, ((rxn, pool, targets) for rxn, targets in positive.items())


def cage(dataset, historical_pool):
    name = {"D02": "Orphan-335", "D03": "Enzyme-405"}[dataset]
    pool, positive = defaultdict(set), defaultdict(set)
    with ZipFile(HISTORY) as archive:
        for row in records(archive, f"dataset/internal-test-set/{name}/{name}.csv"):
            if not row["sequence"] or not (rxn := directed(row["CANO_RXN_SMILES"])):
                continue
            key = digest(row["sequence"])
            pool[rxn].add(key)
            if row.get("Label", "1") == "1":
                positive[rxn].add(key)
    yield name, ((rxn, historical_pool if dataset == "D02" else pool[rxn], targets)
                 for rxn, targets in positive.items())


def esibank(sequences=None):
    with ZipFile(DATA / "D04_ESIBank_BRENDA_benchmark_tables.zip") as archive:
        enzymes = []
        for row in records(archive, "esi_brenda_enzymes.csv"):
            sequence = row["sequences"]
            key = digest(sequence) if sequence else None
            enzymes.append(key)
            if key and sequences is not None:
                sequences[key] = sequence
        reactions = [directed(row["reactions"]) for row in records(archive, "esi_brenda_reaction.csv")]
        splits = sorted(n for n in archive.namelist() if n.startswith("esisplit_") and "_testing_" in n)
        for split in splits:
            pools, positives = defaultdict(set), defaultdict(set)
            for row in records(archive, split):
                rxn, key = reactions[int(row["reaction"])], enzymes[int(row["enzyme"])]
                if not rxn or not key:
                    continue
                pools[rxn].add(key)
                if row["label"] == "1":
                    positives[rxn].add(key)
            yield split, ((rxn, pools[rxn], targets) for rxn, targets in positives.items())


def scores_for(method, rxn, pool, source):
    _, by_reaction, by_protein, by_ec, reaction_ec = source
    if method == "R0":
        scores = {key: 1.0 for ec in reaction_ec.get(rxn, ()) for key in by_ec[ec] if key in pool}
        scores.update({key: 2.0 for key in by_reaction.get(rxn, ()) if key in pool})
        return scores
    fp = fingerprint(rxn)
    if fp is None:
        return None
    associations = defaultdict(set)
    if len(pool) < len(by_reaction):
        for enzyme in pool:
            for ref in by_protein.get(enzyme, ()):
                associations[ref].add(enzyme)
    else:
        associations = by_reaction
    scores = {}
    for other, enzymes in associations.items():
        if other == rxn or not (ref := fingerprint(other)):
            continue
        if (s := similarity(fp["drfp"], ref["drfp"])) < THRESHOLD:
            continue
        same = similarity(fp["reactants"], ref["reactants"]) + similarity(fp["products"], ref["products"])
        reverse = similarity(fp["reactants"], ref["products"]) + similarity(fp["products"], ref["reactants"])
        if same <= reverse:
            continue
        for key in enzymes if associations is not by_reaction else pool & enzymes:
            scores[key] = max(s, scores.get(key, 0))
    return scores


def execute(dataset, method):
    RDLogger.DisableLog("rdApp.error")
    RDLogger.DisableLog("rdApp.warning")
    start = time.monotonic()
    source = history()
    splits = reactzyme() if dataset == "D01" else esibank() if dataset == "D04" else cage(dataset, source[0])
    results = []
    outside = unparsed = 0
    for split, queries in splits:
        for rxn, pool, known in queries:
            eligible = known & pool
            if not eligible:
                outside += 1
                continue
            values = scores_for(method, rxn, pool, source)
            if values is None:
                unparsed += 1
                continue
            results.append({"query": rxn, "split": split, "known_outside_pool": len(known - eligible),
                            **rank_metrics(values, eligible, len(pool))})
        print(dataset, method, split, "evaluated cumulatively", len(results), flush=True)
    scores = [f"recall_at_{k}" for k in BUDGETS] + ["reciprocal_rank"]
    output = OUTPUT / method / dataset
    output.mkdir(parents=True, exist_ok=True)
    report = {"dataset": dataset, "method": method + (" Rhea+EC+UniProt" if method == "R0" else " DRFP"),
              "queries": len(results), "outside_pool_queries": outside, "unparsed_queries": unparsed,
              "protocol": "2023 Rhea/UniProt annotation snapshot; D01 exact direction crosswalk; D02 historical protein universe; D03/D04 author fixed pairs",
              "duration_seconds": round(time.monotonic() - start, 3),
              **{key: mean(row[key] for row in results) if results else None for key in scores}}
    (output / "per_query.json").write_text(json.dumps(results) + "\n", encoding="utf-8")
    if results:
        pending = output / "summary.tmp"
        pending.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        pending.replace(output / "summary.json")
    return report


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=5) as workers:
        jobs = {(dataset, method): workers.submit(execute, dataset, method)
                for method in ("R0", "R1") for dataset in ("D01", "D02", "D03", "D04")}
        for (dataset, method), task in jobs.items():
            print(dataset, method, json.dumps(task.result()), flush=True)
