"""Evaluate the CATNIP observed-activity panel using author-listed UniProt accessions."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from io import BytesIO, StringIO
import json
import re
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from zipfile import ZipFile

from openpyxl import load_workbook
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from run_cpu_extensions import family_runs, held_out, sequence_runs
from run_mmseqs_public import DATA, ROOT, digest, records
from run_snapshot_baselines import HISTORY, HISTORICAL_TABLE, directed


TARGET = ROOT / "manifests/catnip_panel"
PREFIX = "A12_CATNIP_BioCatSet1/raw/"
ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})")
# Exact flavonoid reactions assayed in the literature cited by CATNIP.
LITERATURE_TARGETS = (
    (226, "A0A4D6Q9B0", "61085", "A0A4D6Q4T7"),
    (319, "Q9ZWQ9", "61133", "A0A4D6Q440"),
)


def workbook_rows(archive, filename, tab):
    with BytesIO(archive.read(PREFIX + filename)) as source:
        workbook = load_workbook(source, data_only=True, read_only=True)
        try:
            return list(workbook[tab].values)[1:]
        finally:
            workbook.close()


def snapshot(accessions):
    path = TARGET / f"uniprot_{accessions[0]}_{accessions[-1]}.tsv"
    if not path.exists():
        query = " OR ".join(f"accession:{accession}" for accession in accessions)
        url = "https://rest.uniprot.org/uniprotkb/search?" + urlencode({"query": "(" + query + ")", "format": "tsv",
                                                                           "fields": "accession,sequence", "size": 100})
        with urlopen(Request(url, headers={"User-Agent": "EnzLoop-benchmark"}), timeout=30) as response:
            body = response.read().decode("utf-8")
        if not body.startswith("Entry\tSequence"):
            raise ValueError("UniProt response did not contain the requested fields")
        path.write_text(body, encoding="utf-8")
    allowed = set(accessions)
    return {row["Entry"]: row["Sequence"] for row in csv.DictReader(StringIO(path.read_text(encoding="utf-8")), delimiter="\t")
            if row["Entry"] in allowed and row["Sequence"].isalpha()}


def source_sequences(required):
    local = defaultdict(set)
    with ZipFile(HISTORY) as archive:
        for row in records(archive, HISTORICAL_TABLE):
            if row["UniprotID"] in required and row["sequence"].isalpha():
                local[row["UniprotID"]].add(row["sequence"])
    sequences = {key: next(iter(values)) for key, values in local.items() if len(values) == 1}
    pending = sorted(required - sequences.keys())
    failures = []
    with ThreadPoolExecutor(max_workers=4) as workers:
        jobs = [workers.submit(snapshot, pending[start:start + 25]) for start in range(0, len(pending), 25)]
        for future in jobs:
            try:
                sequences.update(future.result())
            except (OSError, ValueError) as error:
                failures.append(str(error))
    return sequences, failures


def expressed_roster(archive):
    table = workbook_rows(archive, "SI_EnzymeTable_10012024.xlsx", "Enzyme Table")
    return {int(key): str(accession).strip() for key, database, accession, _, _, _, expressed, *_ in table
            if str(key).strip().isdigit() and database == "UniProt" and expressed == "Yes"
            and ACCESSION.fullmatch(str(accession).strip())}


@lru_cache(maxsize=1)
def literature_scope():
    with ZipFile(DATA / "测试集.zip") as archive:
        roster = expressed_roster(archive)
        substrates = {int(row[0]): row[2] for row in workbook_rows(
            archive, "SI_SubstrateTable_10242024.xlsx", "Summary") if str(row[0]).strip().isdigit()}
        events = {row[0]: row[1:8] for row in workbook_rows(
            archive, "SI_ReactionTable_10012024.xlsx", "Reaction Table")}
    sequences, failures = source_sequences(set(roster.values()))
    proteins = {digest(seq): seq for seq in sequences.values()}
    with ZipFile(HISTORY) as archive:
        requested = {(rhea_id, reference) for _, _, rhea_id, reference in LITERATURE_TARGETS}
        source = {(row["RHEA_ID"], row["UniprotID"]): row for row in records(archive, HISTORICAL_TABLE)
                  if (row["RHEA_ID"], row["UniprotID"]) in requested}
    uncharger = rdMolStandardize.Uncharger()
    results = {}
    for identifier, accession, reaction_id, reference in LITERATURE_TARGETS:
        substrate_id, enzyme_id, _, measured_in_literature, *_ = events[identifier]
        if measured_in_literature != "T" or roster.get(int(enzyme_id)) != accession or accession not in sequences:
            raise ValueError(f"A12 literature record or expressed accession mismatch for row {identifier}")
        row = source[reaction_id, reference]
        reaction = directed(row["CANO_RXN_SMILES"])
        substrate = uncharger.uncharge(Chem.MolFromSmiles(substrates[int(substrate_id)]))
        substrate_key = Chem.MolToInchiKey(substrate)
        reactants = (uncharger.uncharge(mol) for mol in Chem.GetMolFrags(
            Chem.MolFromSmiles(reaction.split(">>")[0]), asMols=True))
        if substrate_key not in {Chem.MolToInchiKey(mol) for mol in reactants}:
            raise ValueError(f"A12 stereochemical substrate mismatch for row {identifier}")
        witness = digest(row["sequence"])
        if witness in proteins:
            raise ValueError(f"A12 reference sequence for row {identifier} overlaps the candidate pool")
        results[reaction] = (Chem.MolToSmiles(substrate), digest(sequences[accession]),
                             witness, row["sequence"])
    if failures:
        raise ValueError("A12 expressed sequence roster could not be resolved from source")
    return proteins, results


def build_task():
    TARGET.mkdir(parents=True, exist_ok=True)
    with ZipFile(DATA / "测试集.zip") as archive:
        roster = expressed_roster(archive)
        reaction_table = workbook_rows(archive, "SI_ReactionTable_10012024.xlsx", "Reaction Table")
    sequences, failures = source_sequences(set(roster.values()))
    proteins = {digest(seq): (seq, "author_listed_uniprot_reference_sequence") for seq in sequences.values()}
    positives = defaultdict(set)
    included = 0
    for identifier, substrate, enzyme, transformation, _, observed, *_ in reaction_table:
        if observed != "T" or not (str(substrate).isdigit() and str(enzyme).isdigit() and transformation):
            continue
        if seq := sequences.get(roster.get(int(enzyme))):
            positives[f"{int(substrate):03} | {transformation}"].add(digest(seq))
            included += 1
    task = held_out("A12", proteins, positives,
                    "CATNIP author observed substrate/transformation; expressed UniProt accession subset; sequence-disjoint positive references")
    receipt = {"author_expressed_uniprot_accessions": len(set(roster.values())), "accessions_resolved": len(sequences),
               "retained_observed_rows": included, "targets_with_mapped_positives": len(positives),
               "eligible_holdout_queries": len(task[3]), "fetch_failures": failures}
    (TARGET / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt), flush=True)
    return task


def main():
    task = build_task()
    if task[3]:
        with ThreadPoolExecutor(max_workers=2) as workers:
            jobs = [workers.submit(run, (task,)) for run in (sequence_runs, family_runs)]
            for job in jobs:
                job.result()


if __name__ == "__main__":
    main()
