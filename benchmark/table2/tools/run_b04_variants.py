"""Benchmark retrieval of high-activity variants on source-verified EnzEngDB assays."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from io import BytesIO, TextIOWrapper
import json
from math import ceil, isclose, isfinite
import re
from zipfile import ZipFile

from rdkit import RDLogger

from enzyme_miner.sources import digest as file_digest
from run_assay_reaction_extensions import composition
from run_cpu_extensions import family_runs, sequence_runs, summarize
from run_mmseqs_panels import rank_metrics
from run_mmseqs_public import DATA, ROOT, digest
from run_snapshot_baselines import directed, history, scores_for


PUBLISHED = DATA / "b04_pftrpb_publisher"
POSITIONS = (165, 183, 301)
PROTOCOL = "EnzEngDB PfTrpB variant panel; top quartile of measured activity in each sequence-disjoint test pool"


def upper_quartile(values):
    cutoff = sorted(values.values(), reverse=True)[ceil(len(values) / 4) - 1]
    return {key for key, value in values.items() if value >= cutoff}


def activity_table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        values = {row["AAs"]: float(row["fitness"]) for row in csv.DictReader(stream)}
    if not values or not all(isfinite(value) for value in values.values()):
        raise ValueError(f"Invalid publisher activity table: {path.name}")
    return values


def assay_rows(archive, member, source, parent):
    found, registered, reactions = {}, {}, set()
    excluded = Counter()
    positions = [i - 1 for i in POSITIONS]
    with TextIOWrapper(archive.open(member), encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            sequence = row["aa_sequence"].strip().upper()
            if len(sequence) != len(parent) or any(a != b for i, (a, b) in enumerate(zip(sequence, parent)) if i not in positions):
                excluded["unverified_construct"] += 1
                continue
            residues = "".join(sequence[i] for i in positions)
            if residues not in source:
                excluded["no_published_activity"] += 1
                continue
            activity = source[residues]
            if row["fitness_value"] and not isclose(float(row["fitness_value"]), activity, rel_tol=1e-7, abs_tol=1e-8):
                excluded["activity_disagrees"] += 1
                continue
            if not (reaction := directed(row["smiles_reaction"].strip() + ".O")):
                excluded["reaction_unparseable"] += 1
                continue
            key = digest(sequence)
            if key in found and (found[key] != activity or registered[key] != sequence):
                raise ValueError(f"A verified variant occurs with conflicting labels in {member}")
            found[key], registered[key] = activity, sequence
            reactions.add(reaction)
    if len(reactions) != 1:
        raise ValueError(f"Expected one source reaction for {member}, found {len(reactions)}")
    reaction, = reactions
    if composition(reaction.split(">>")[0]) != composition(reaction.split(">>")[1]):
        raise ValueError(f"TrpB reaction with water coproduct is imbalanced in {member}")
    return reaction, found, registered, excluded


def load_b04():
    provenance = json.loads((PUBLISHED / "source_receipt.json").read_text(encoding="utf-8"))
    for name, receipt in provenance["members"].items():
        if file_digest(PUBLISHED / name) != receipt["sha256"]:
            raise ValueError(f"Original B04 assay member changed: {name}")
    header, *residues = (PUBLISHED / "PfTrpB.fasta").read_text(encoding="ascii").splitlines()
    parent = "".join(residues).upper()
    if not header.startswith(">") or len(parent) != 388:
        raise ValueError("Author sequence does not match the expected PfTrpB scaffold")
    candidates, references, queries, coverage = {}, {}, [], {}
    with ZipFile(DATA / "测试集.zip") as tests, ZipFile(BytesIO(tests.read("B04_EnzEngDB/Data.zip"))) as archive:
        for name in sorted(provenance["members"]):
            if not name.endswith(".csv"):
                continue
            member = re.sub(r"PfTrpB-(\d+)([a-z]+)", r"PfTrpB_\1-\2", name)
            path = "Data/experiments/" + member
            if path not in archive.namelist():
                continue
            reaction, values, proteins, omitted = assay_rows(archive, path, activity_table(PUBLISHED / name), parent)
            development = {key: value for key, value in values.items() if int(key[:8], 16) % 5 == 0}
            test = {key: value for key, value in values.items() if key not in development}
            if not development or not test:
                raise ValueError(f"B04 {member} has no reference or test pool")
            reference = set(sorted(upper_quartile(development), key=lambda key: (-development[key], key))[:3])
            positive = upper_quartile(test)
            references.update({key: (proteins[key], "reference") for key in reference})
            candidates.update({key: (proteins[key], "candidate") for key in test})
            queries.append(("fixed_variant_panel", reaction, reference, test.keys(), positive))
            coverage[member] = {"published_data": provenance["members"][name], "matched_rows": len(values),
                                "test_candidates": len(test), "positives": len(positive), "reference": len(reference),
                                "excluded": dict(omitted)}
    if not queries or len({row[1] for row in queries}) != len(queries) or references.keys() & candidates.keys():
        raise ValueError("No distinct B04 queries with independent references")
    return ("B04", candidates, references, queries, PROTOCOL), coverage


def reaction_baselines(task):
    dataset, _, _, queries, protocol = task
    reference = history()
    for method in ("R0", "R1"):
        rows = []
        for split, reaction, _, pool, positive in queries:
            scores = scores_for(method, reaction, pool, reference)
            if scores is None:
                raise ValueError(f"{method} cannot fingerprint a verified B04 query")
            rows.append({"query": reaction, "split": split, **rank_metrics(scores, positive, len(pool))})
        summarize(dataset, method, protocol, rows)


def main():
    RDLogger.DisableLog("rdApp.*")
    task, coverage = load_b04()
    manifest = ROOT / "manifests/b04_pftrpb_scope.json"
    manifest.write_text(json.dumps({"source": "https://zenodo.org/records/15226691", "scope": PROTOCOL,
                                    "experiments": coverage}, indent=2) + "\n", encoding="utf-8")
    print("B04 test queries", len(task[3]), "candidates", len(task[1]), flush=True)
    with ThreadPoolExecutor(max_workers=3) as workers:
        jobs = (workers.submit(reaction_baselines, task), workers.submit(sequence_runs, (task,)),
                workers.submit(family_runs, (task,)))
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
