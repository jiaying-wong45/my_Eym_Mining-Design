"""Evaluate CYP pairs supported by assay labels and curated compound-to-product evidence."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from hashlib import md5
import json
import re
from zipfile import ZipFile

from rdkit import Chem, RDLogger

from run_cpu_extensions import family_runs, sequence_runs, summarize
from run_cypstrate_baseline import labels
from run_cypstrate_homology import ACCESSIONS as CYPSTRATE_ACCESSIONS
from run_mmseqs_panels import rank_metrics
from run_mmseqs_public import DATA, ROOT, digest, records
from run_openadmet_substrate_baseline import measures
from run_snapshot_baselines import HISTORY, directed, history, scores_for


SOURCE = DATA / "metxbiodb/metxbiodb.csv"
SOURCE_URL = "https://zenodo.org/records/13235312"
CHECKSUM = "23f83a75deb30d8593d566fdb5f4b792"
ACCESSIONS = {**CYPSTRATE_ACCESSIONS, "2J2": "P51589"}
ISOFORM = re.compile(r"\bCYP([123][ABCDEJ]\d+)\b", re.I)
REFERENCE = re.compile(r"PMID:\s*\d+|DOI:\s*10\.", re.I)
DATASETS = ("A14", "A15")
PROTOCOLS = {
    "A14": "CYPstrate test substrate labels joined by complete InChIKey and human isoform to curated MetXBioDB metabolites",
    "A15": "OpenADMET higher measured substrate depletion, joined by complete InChIKey and human isoform to curated MetXBioDB metabolites",
}


def indexed_tests(dataset):
    if dataset == "A14":
        with ZipFile(DATA / "测试集.zip") as archive:
            observations = labels(archive, 1)
    else:
        observations = {s: {"2J2": int(a > b), "3A4": int(b > a)} for s, (a, b) in measures()[0].items() if a != b}
    by_compound = defaultdict(list)
    for smiles, measurements in observations.items():
        if len(measurements) >= 2 and any(measurements.values()):
            by_compound[Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))].append(measurements)
    return {key: panels[0] for key, panels in by_compound.items() if key and all(panel == panels[0] for panel in panels)}


@lru_cache(maxsize=3000)
def reaction_molecule(inchi, key):
    if not inchi or not key:
        return None
    mol = Chem.MolFromInchi(inchi)
    return Chem.MolToSmiles(mol, isomericSmiles=True) if mol is not None and Chem.MolToInchiKey(mol) == key else None


def canonical_sequences(isoforms):
    sequences = defaultdict(set)
    by_accession = {ACCESSIONS[key]: key for key in isoforms}
    with ZipFile(HISTORY) as archive:
        for row in records(archive, "dataset/RHEA/2025-02-05/rhea_rxn2uids.csv"):
            if row["sequence"].isalpha() and row["UniprotID"] in by_accession:
                sequences[by_accession[row["UniprotID"]]].add(row["sequence"])
    if any(len(sequences[key]) != 1 for key in isoforms):
        raise ValueError("A curated human CYP entry does not resolve to one archive sequence")
    return {key: next(iter(sequences[key])) for key in isoforms}


@lru_cache(maxsize=2)
def load_cyp_products(dataset):
    if md5(SOURCE.read_bytes()).hexdigest() != CHECKSUM:
        raise ValueError("MetXBioDB dataset differs from the published release")
    tests = indexed_tests(dataset)
    evidence = defaultdict(dict)
    external_references = defaultdict(set)
    parties = {}
    with SOURCE.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["biosystem"] != "Human" or row["biotransformation_type"] != "Human Phase I":
                continue
            if not (test := tests.get(row["substrate_inchikey"])) or not REFERENCE.search(row["reference"]):
                continue
            observed_isoforms = {key.upper() for key in ISOFORM.findall(row["enzyme"])}
            positives = {key for key in observed_isoforms if test.get(key) == 1}
            if not positives:
                continue
            substrate = reaction_molecule(row["substrate_inchi"], row["substrate_inchikey"])
            product = reaction_molecule(row["prod_inchi"], row["prod_inchikey"])
            if not substrate or not product or not (reaction := directed(f"{substrate}>>{product}")):
                continue
            if reaction in parties and parties[reaction] != test.keys():
                raise ValueError("Multiple tested CYP pools map to the same exact substrate/product pair")
            parties[reaction] = test.keys()
            for key in positives:
                evidence[reaction].setdefault(key, []).append(row["biotid"])
            if dataset == "A15":
                external_references[reaction].update((observed_isoforms & ACCESSIONS.keys()) - test.keys())
    if not evidence:
        raise ValueError(f"No eligible {dataset} activity/structure matches")
    sequences = canonical_sequences({key for pool in parties.values() for key in pool})
    keys = {key: digest(seq) for key, seq in sequences.items()}
    proteins = {keys[key]: seq for key, seq in sequences.items()}
    queries = {reaction: ({keys[key] for key in parties[reaction]}, {keys[key] for key in positives})
               for reaction, positives in sorted(evidence.items())}
    receipt = {"dataset": dataset, "protocol": PROTOCOLS[dataset], "references": SOURCE_URL,
               "queries": len(queries), "matched_substrates": len({r.split(">>")[0] for r in queries}),
               "candidate_pairs": sum(len(pool) for pool, _ in queries.values()),
               "positive_pairs": sum(len(positive) for _, positive in queries.values()),
               "queries_with_multiple_exact_positives": sum(len(positive) > 1 for _, positive in queries.values()),
               "external_reference_isoforms": {reaction: sorted(refs) for reaction, refs in external_references.items() if refs},
               "matched_citations_by_reaction": dict(evidence)}
    return proteins, queries, receipt


def a15_homology():
    proteins, queries, receipt = load_cyp_products("A15")
    anchors = receipt["external_reference_isoforms"]
    sequences = canonical_sequences(set().union(*anchors.values()))
    keys = {name: digest(seq) for name, seq in sequences.items()}
    references = {keys[name]: (seq, "same_product_metxbiodb_reference") for name, seq in sequences.items()}
    if references.keys() & proteins.keys():
        raise ValueError("An A15 external reference overlaps a measured isoform")
    candidates = {key: (seq, "measured_isoform") for key, seq in proteins.items()}
    rows = [("OpenADMET paired depletion", reaction, {keys[name] for name in anchors[reaction]}, pool, positive)
            for reaction, (pool, positive) in queries.items() if reaction in anchors]
    protocol = PROTOCOLS["A15"] + "; reference isoforms with the same cited product, outside the two measured candidates"
    return "A15", candidates, references, rows, protocol


def run(dataset, annotation):
    _, queries, receipt = load_cyp_products(dataset)
    output = ROOT / "manifests" / f"{dataset.lower()}_cyp_product_scope.json"
    output.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    for method in ("R0", "R1"):
        rows = []
        for reaction, (pool, positive) in queries.items():
            if (scores := scores_for(method, reaction, pool, annotation)) is not None:
                rows.append({"query": reaction, **rank_metrics(scores, positive, len(pool))})
        if not rows:
            raise ValueError(f"No scoreable {method} {dataset} reaction pairs")
        summarize(dataset, method, receipt["protocol"], rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a15-homology", action="store_true")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    if args.a15_homology:
        task = a15_homology()
        with ThreadPoolExecutor(max_workers=2) as workers:
            jobs = (workers.submit(sequence_runs, (task,)), workers.submit(family_runs, (task,)))
            for job in jobs:
                job.result()
        path = ROOT / "manifests/a15_cyp_product_scope.json"
        receipt = dict(load_cyp_products("A15")[2])
        receipt["homology_queries"] = len(task[3])
        receipt["homology_reference_sequence_sha256"] = sorted(task[2])
        path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        return
    annotation = history()
    with ThreadPoolExecutor(max_workers=2) as workers:
        jobs = [workers.submit(run, dataset, annotation) for dataset in DATASETS]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
