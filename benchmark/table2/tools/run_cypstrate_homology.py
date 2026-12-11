"""Evaluate same-substrate CYPstrate retrieval with one verified reference isoform held out."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from statistics import mean
from zipfile import ZipFile

from rdkit import RDLogger

from enzyme_miner.sources import digest as file_digest
from run_cypstrate_baseline import labels
from run_mmseqs_panels import BUDGETS, CONFIG, rank_metrics, search
from run_mmseqs_public import DATA, ROOT, digest, records
from run_named_cpu_cases import OUTPUT, save
from run_pfam_panels import CHECKSUM, PFAM, decode, digital, included, seed_profiles
from run_snapshot_baselines import HISTORY


ACCESSIONS = {"1A2": "P05177", "2A6": "P11509", "2B6": "P20813", "2C8": "P10632", "2C9": "P11712",
              "2C19": "P33261", "2D6": "P10635", "2E1": "P05181", "3A4": "P08684"}
PROTOCOL = "CYPstrate author test labels; same-substrate known isoform seed removed from evaluation on each fold"


def proteins():
    found = defaultdict(set)
    member = "dataset/RHEA/2025-02-05/rhea_rxn2uids.csv"
    accessions = set(ACCESSIONS.values())
    with ZipFile(HISTORY) as archive:
        for row in records(archive, member):
            key, sequence = row["UniprotID"], row["sequence"]
            if key in accessions and sequence:
                found[key].add(sequence)
    if any(len(found[key]) != 1 for key in accessions):
        raise ValueError("A canonical CYP homology input is missing or has multiple sequences")
    sequences = {isoform: next(iter(found[key])) for isoform, key in ACCESSIONS.items()}
    keys = {isoform: digest(sequence) for isoform, sequence in sequences.items()}
    if len(set(keys.values())) != len(ACCESSIONS):
        raise ValueError("Canonical CYP sequence identities overlap")
    return keys, {keys[isoform]: (seq, ACCESSIONS[isoform]) for isoform, seq in sequences.items()}


def evaluate(method, hits, observations, keys):
    metrics = ("reciprocal_rank", *(f"recall_at_{k}" for k in (1, *BUDGETS)))
    results = []
    for substrate, labels_by_isoform in sorted(observations.items()):
        positive = {key for key, status in labels_by_isoform.items() if status == 1}
        if len(positive) < 2 or 0 not in labels_by_isoform.values():
            continue
        folds = []
        for reference in sorted(positive):
            pool = {keys[isoform] for isoform in labels_by_isoform if isoform != reference}
            expected = {keys[isoform] for isoform in positive if isoform != reference}
            scores = {key: value for key, value in hits[keys[reference]].items() if key in pool}
            ranks = [sum(value >= scores[key] for value in scores.values()) for key in expected & scores.keys()]
            folds.append({"reference_isoform": reference, "candidates": len(pool), "known_positive": len(expected),
                          "recall_at_1": sum(rank == 1 for rank in ranks) / len(expected),
                          **rank_metrics(scores, expected, len(pool))})
        results.append({"query": substrate, "folds": folds,
                        **{name: mean(row[name] for row in folds) for name in metrics}})
    if not results:
        raise ValueError("No CYPstrate substrates with an active reference and positive and negative candidates")
    save("A14", method, {"protocol": PROTOCOL, "sequence_accessions": ACCESSIONS,
                         "evaluated_folds": sum(len(row["folds"]) for row in results),
                         **{name: mean(row[name] for row in results) for name in metrics}}, results)
    print(method, len(results), "CYPstrate substrates", flush=True)


def family_hits(catalogue):
    if file_digest(PFAM) != CHECKSUM:
        raise ValueError("Unexpected Pfam database version")
    families, profiles, _ = seed_profiles(catalogue, 4)
    targets, rejected = digital(catalogue)
    if rejected:
        raise ValueError("Canonical CYP input digitization failed")
    domains = {decode(profile.accession): values for profile, values in included(profiles, targets, 4)}
    hits = defaultdict(dict)
    for key in catalogue:
        for family in families[key]:
            for target, score in domains.get(family, {}).items():
                hits[key][target] = max(hits[key].get(target, 0), score)
    return hits


def main():
    RDLogger.DisableLog("rdApp.*")
    keys, catalogue = proteins()
    with ZipFile(DATA / "测试集.zip") as archive:
        observations = labels(archive, 1)
    settings = json.loads(CONFIG.read_text(encoding="utf-8"))["sequence_thresholds"]
    with ThreadPoolExecutor(max_workers=2) as workers:
        sequence = workers.submit(search, OUTPUT / "R2/A14", catalogue, catalogue, 2, settings)
        family = workers.submit(family_hits, catalogue)
        evaluate("R2", sequence.result(), observations, keys)
        evaluate("R3", family.result(), observations, keys)


if __name__ == "__main__":
    main()
