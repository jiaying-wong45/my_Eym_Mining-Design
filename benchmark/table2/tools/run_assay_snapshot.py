"""Evaluate frozen Rhea/DRFP evidence on measured assay-protein pairs."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
from io import TextIOWrapper
import json
from pathlib import PurePosixPath
from statistics import mean
import time
from zipfile import ZipFile

from rdkit import RDLogger

from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue
from run_mmseqs_panels import BUDGETS, rank_metrics
from run_snapshot_baselines import DATA, ROOT, directed, history, scores_for


PANEL_FILES = {
    "A00": "A00_Gao_2014/project_reproduction/gao2014_screening.json",
    "A01": "A01_Esterase/project_reproduction/esterase2018_screening.local.json",
    "A02": "A02_Phosphatase/project_reproduction/huang2015_screening.local.json",
}
LI = "my_Eym_Mining-Design-main/results/phase3_ablation_final/fixed_a03_li/"
OUTPUT = ROOT / "runs/cpu_formal"


def assays(dataset, sequences=None):
    if dataset == "A03":
        original = ROOT.parents[1] / "my_Eym_Mining-Design-main.zip"
        with ZipFile(original) as archive:
            receipt = json.loads(archive.read(LI + "input_receipt.json"))
            if sequences is not None:
                import gzip

                library = json.loads(gzip.decompress(archive.read(LI + "frozen_inputs/protein_library.json.gz")))
                sequences.update({key: row["sequence"] for key, row in library["proteins"].items()})
            rhea = {p["rhea"]: p["reaction_smiles"] for p in read_catalogue(DEFAULT)["reactions"]}
            rows = defaultdict(dict)
            with archive.open(LI + "source_assays.csv") as f, TextIOWrapper(f, encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream):
                    rows[row["assay_id"]][row["sequence_sha256"]] = row["status"]
        for name, labels in rows.items():
            yield name, rhea[receipt["assays"][name]["rhea"]], labels
        return

    with ZipFile(DATA / "测试集.zip") as archive:
        source = json.loads(archive.read(PANEL_FILES[dataset]))
        roster = {}
        for protein in source["proteins"]:
            accession = protein["accession"]
            if dataset == "A00":
                name = PurePosixPath(protein["snapshot"]).name
                blob = archive.read(f"A00_Gao_2014/uniprot_snapshots/{name}")
                if sha256(blob).hexdigest() != protein["sha256"]:
                    raise ValueError(f"A00 snapshot checksum changed for {accession}")
                record, = json.loads(blob)["results"]
                if record["primaryAccession"] != accession:
                    raise ValueError(f"A00 source accession differs for {accession}")
                seq = record["sequence"]["value"]
            else:
                seq = protein["sequence"]
            sequence_hash = sha256(seq.encode("ascii")).hexdigest()
            if dataset != "A00" and sequence_hash != protein["sequence_sha256"]:
                raise ValueError(f"Source sequence checksum changed for {accession}")
            if sequences is not None:
                sequences[sequence_hash] = seq
            roster[accession] = sequence_hash
    for query in source["queries"]:
        observations = query["observations"]
        grouped = defaultdict(set)
        for accession, label in observations.items():
            if seq := roster.get(accession):
                grouped[seq].add(label)
        retained = {key: next(iter(states)) for key, states in grouped.items() if len(states) == 1}
        yield query["id"], query.get("reaction_smiles") or "", retained


def run(dataset):
    RDLogger.DisableLog("rdApp.error")
    RDLogger.DisableLog("rdApp.warning")
    source = history()
    started = time.monotonic()
    for method in ("R0", "R1"):
        result = []
        omitted = []
        for name, raw, labels in assays(dataset):
            rxn = directed(raw)
            positive = {key for key, state in labels.items() if state == "detected"}
            if not rxn or not positive:
                omitted.append(name)
                continue
            pool = set(labels)
            scores = scores_for(method, rxn, pool, source)
            if scores is None:
                omitted.append(name)
                continue
            result.append({"query": name, **rank_metrics(scores, positive, len(pool))})
        assert result, (dataset, method)
        output = OUTPUT / method / dataset
        output.mkdir(parents=True, exist_ok=True)
        scores = [f"recall_at_{k}" for k in BUDGETS] + ["reciprocal_rank"]
        summary = {"dataset": dataset, "method": method + (" Rhea+EC+UniProt" if method == "R0" else " DRFP"),
                   "protocol": "fixed measured assay candidates; 2023 Rhea/UniProt external associations",
                   "queries": len(result), "unscored_assays": omitted,
                   "duration_seconds": round(time.monotonic() - started, 3),
                   **{key: mean(row[key] for row in result) for key in scores}}
        (output / "per_query.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        pending = output / "summary.tmp"
        pending.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        pending.replace(output / "summary.json")
        print(dataset, method, json.dumps(summary), flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as workers:
        jobs = [workers.submit(run, f"A{i:02}") for i in range(4)]
        for job in jobs:
            job.result()
