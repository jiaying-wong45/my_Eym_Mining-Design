"""Evaluate independently checkable extensions using published candidate and label evidence."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from statistics import mean
from zipfile import ZipFile

from openpyxl import load_workbook
from rdkit import RDLogger

from run_mmseqs_panels import BUDGETS, CONFIG, ROOT, rank_metrics, search
from run_mmseqs_public import DATA, digest, records
from run_named_cpu_cases import save
from run_pfam_panels import CHECKSUM, PFAM, evaluate, seed_profiles
from run_snapshot_baselines import HISTORY, HISTORICAL_TABLE, OUTPUT, directed, history, scores_for


def d03():
    pool, positive, neighboring = (defaultdict(set) for _ in range(3))
    candidates, references = {}, {}
    provenance = defaultdict(dict)
    with ZipFile(HISTORY) as archive:
        for row in records(archive, "dataset/internal-test-set/Enzyme-405/Enzyme-405.csv"):
            if not row["sequence"]:
                continue
            query, key = row["CANO_RXN_SMILES"], digest(row["sequence"])
            candidates[key] = row["sequence"], "author_candidate"
            pool[query].add(key)
            if row["Label"] == "1":
                positive[query].add(key)
            recorded = row["similar_rxn"]
            if recorded and recorded != query:
                neighboring[query].add(recorded)
                provenance[query][recorded] = float(row["rxn_similarity"])
        lookup = defaultdict(dict)
        relevant = set.union(*neighboring.values())
        for row in records(archive, HISTORICAL_TABLE):
            keys = relevant & {row["CANO_RXN_SMILES"], row["RHEA_ID"], row["SMILES"]}
            if not keys or not row["sequence"]:
                continue
            key = digest(row["sequence"])
            if key not in candidates:
                for rxn in keys:
                    lookup[rxn][key] = row["sequence"]
    queries, receipt = [], {}
    for query, gold in sorted(positive.items()):
        chosen = {}
        for reaction in sorted(neighboring[query], key=lambda rxn: (-provenance[query][rxn], rxn)):
            if reaction == query or (directed(reaction) and directed(reaction) == directed(query)):
                continue
            for key, seq in sorted(lookup[reaction].items()):
                if key not in chosen:
                    chosen[key] = reaction
                    references[key] = seq, "independent_reference"
                if len(chosen) == 3:
                    break
            if len(chosen) == 3:
                break
        if chosen:
            queries.append(("Enzyme-405", query, set(chosen), pool[query], gold))
            receipt[query] = chosen
    path = ROOT / "manifests/d03_similarity_references.json"
    path.write_text(json.dumps({"source_queries": len(positive), "eligible_queries": len(queries),
                                "historical_neighbors_by_reference": receipt}, indent=2) + "\n", encoding="utf-8")
    return "D03", candidates, references, queries, "author fixed pool; seeds from author-listed similar 2023 reactions outside all test sequences"


def sheet(archive, suffix):
    source, = (name for name in archive.namelist() if name.startswith("B02_") and name.endswith(suffix))
    with BytesIO(archive.read(source)) as payload:
        workbook = load_workbook(payload, data_only=True, read_only=True)
        try:
            return list(workbook.worksheets[0].values)[1:]
        finally:
            workbook.close()


def b02_data():
    with ZipFile(DATA / "测试集.zip") as archive:
        solubility = {str(row[0]).strip() for row in sheet(archive, "soluble_protein_ids.xlsx") if row[0]}
        roster = defaultdict(set)
        for _, _, construct, sequence, *_ in sheet(archive, "si_005.xlsx"):
            if str(construct).strip() in solubility and sequence:
                roster[str(construct).strip()].add(str(sequence).strip().upper())
        if any(len(roster[key]) != 1 for key in solubility):
            raise ValueError("A soluble Lewis construct does not resolve to one sequence")
        keys = {identifier: digest(next(iter(variants))) for identifier, variants in roster.items()}
        proteins = {keys[key]: (next(iter(seq)), "soluble_construct") for key, seq in roster.items()}
        positives = defaultdict(set)
        for construct, substrate, halide, conversion in sheet(archive, "si_004.xlsx"):
            if construct in keys and isinstance(conversion, (int, float)) and conversion >= 0.08:
                positives[f"{halide} | {substrate}"].add(keys[construct])
    return proteins, positives


def b03_data():
    audit = json.loads((ROOT / "manifests/b03_wildtype_positives.json").read_text(encoding="utf-8"))["observations"]
    measured = {row["measurement_id"]: row for row in audit}
    proteins, positives = {}, defaultdict(set)
    with ZipFile(DATA / "测试集.zip") as archive:
        for row in records(archive, "B03_OrganiZymeDB/measurements.csv"):
            if not (verified := measured.get(row["measurement_id"])):
                continue
            seq = row["sequence"].strip().upper()
            key = digest(seq)
            if key != verified["sequence_sha256"]:
                raise ValueError(f"OrganiZymeDB source sequence changed for {row['measurement_id']}")
            proteins[key] = seq, "direct_wild_type_activity"
            positives[verified["reaction_smiles"]].add(key)
    if (len(proteins), len(positives)) != (36, 6):
        raise ValueError("The WT OrganiZymeDB activity shortlist differs from the source audit")
    return proteins, positives


def held_out(dataset, proteins, positives, protocol):
    # Match the exact-sequence partition in the earlier assay benchmark.
    dev = {key for key in proteins if int(key[:8], 16) % 5 == 0}
    pool = set(proteins) - dev
    refs, rows = {}, []
    for name, gold in sorted(positives.items()):
        seeds = sorted(gold & dev)[:3]
        if seeds and (known := gold & pool):
            refs.update({key: proteins[key] for key in seeds})
            rows.append(("fixed_panel", name, set(seeds), pool, known))
    candidates = {key: proteins[key] for key in pool}
    return dataset, candidates, refs, rows, protocol


def summarize(dataset, method, protocol, rows):
    if not rows:
        print(f"{method} {dataset}: no eligible queries", flush=True)
        return
    fields = [*(f"recall_at_{k}" for k in BUDGETS), "reciprocal_rank"]
    save(dataset, method, {"protocol": protocol, **{field: mean(row[field] for row in rows) for field in fields}}, rows)


def sequence_runs(tasks):
    thresholds = json.loads(CONFIG.read_text(encoding="utf-8"))["sequence_thresholds"]
    for dataset, proteins, refs, queries, protocol in tasks:
        if not queries:
            continue
        hits = search(OUTPUT / "R2" / dataset, refs, proteins, 4, thresholds)
        results = []
        for split, name, seeds, pool, known in queries:
            matches = {}
            for key in seeds:
                for candidate, value in hits[key].items():
                    if candidate in pool:
                        matches[candidate] = max(matches.get(candidate, 0), value)
            results.append({"split": split, "query": name, "references": sorted(seeds),
                            **rank_metrics(matches, known, len(pool))})
        summarize(dataset, "R2", protocol, results)


def family_runs(tasks):
    with PFAM.open("rb") as archive:
        if sha256(archive.read()).hexdigest() != CHECKSUM:
            raise ValueError("Pfam-A checksum changed")
    refs = {key: row for _, _, references, _, _ in tasks for key, row in references.items()}
    families, models, _ = seed_profiles(refs, 8)
    for task in tasks:
        if task[3]:
            evaluate(task, families, models, 4)


def b03_annotation_runs(proteins, positives):
    reference = history()
    pool = proteins.keys()
    for method in ("R0", "R1"):
        rows = []
        for query, known in sorted(positives.items()):
            rxn = directed(query)
            if rxn and (scores := scores_for(method, rxn, pool, reference)) is not None:
                rows.append({"query": query, **rank_metrics(scores, known, len(pool))})
        summarize("B03", method, "fixed OrganiZymeDB WT activity candidate pool; positive under a reported assay condition", rows)


def main():
    RDLogger.DisableLog("rdApp.*")
    b02, b03 = b02_data(), b03_data()
    tasks = (d03(),
             held_out("B02", *b02, "fixed Lewis soluble constructs; measured conversion >=8%; exact-sequence-disjoint seeds"),
             held_out("B03", *b03, "fixed OrganiZymeDB WT activity candidate pool; exact-sequence-disjoint seeds"))
    print("Additional evaluation queries", {task[0]: len(task[3]) for task in tasks}, flush=True)
    with ThreadPoolExecutor(max_workers=3) as executor:
        jobs = [executor.submit(sequence_runs, tasks), executor.submit(family_runs, tasks),
                executor.submit(b03_annotation_runs, *b03)]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
