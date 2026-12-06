"""Freeze native PpEST activity endpoints and score their label-blind roster with EzHit."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem

from enzyme_miner.ezhit_remote import configured_profile, run_cci
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_a02_retrieval import BENCHMARK, sha
from tools.phase3_ablation import write_csv
from tools.phase3_assay_labels import delimited, named, number


PAPER = "https://www.biorxiv.org/content/10.64898/2026.06.02.729712v1.full"
WORK = ROOT / "data/agent_multichannel/expansion/phase3-assay-b01-ppest"
REPORT = BENCHMARK / "fixed_b01_ppest"
ASSAYS = {
    "pnp_acetate_hydrolysis": ("acetate", 13243, "CC(=O)", "CC(=O)O"),
    "pnp_butyrate_hydrolysis": ("butyrate", 75834, "CCCC(=O)", "CCCC(=O)O"),
    "pnp_octanoate_hydrolysis": ("octanoate", 97416, "CCCCCCCC(=O)", "CCCCCCCC(=O)O"),
}
PHENOL = "Oc1ccc([N+](=O)[O-])cc1"


def verified_reaction(acyl, acid):
    parts = [acyl + PHENOL, "O", acid, PHENOL]
    molecules = [Chem.MolFromSmiles(part) for part in parts]
    if any(mol is None for mol in molecules):
        raise ValueError("Invalid PubChem-linked reaction structure")

    def atoms(side):
        return Counter(atom.GetAtomicNum() for mol in side for atom in Chem.AddHs(mol).GetAtoms())

    if atoms(molecules[:2]) != atoms(molecules[2:]):
        raise ValueError("Unbalanced native ester hydrolysis")
    smiles = [Chem.MolToSmiles(mol, isomericSmiles=True) for mol in molecules]
    return ".".join(smiles[:2]) + ">>" + ".".join(smiles[2:])


def prepare(archive_path, work, report):
    raw_sources = {}
    with ZipFile(archive_path) as bundle:
        def load(filename):
            path = named(bundle, filename)
            content = bundle.read(path)
            raw_sources[path] = hashlib.sha256(content).hexdigest()
            return list(delimited(bundle, path))

        sequences = {row["accession"]: row["sequence"] for row in load("PpEST_sequences.csv")}
        cohorts = {row["accession"]: row["experimental_round"] for row in load("PpEST_experiment_cohorts.csv")}
        collated = {row["accession"]: row for row in load("PpEST_collated_activity_mean.csv")}
        if sequences.keys() != cohorts.keys() or sequences.keys() != collated.keys():
            raise ValueError("PpEST source assets have different sequence rosters")
        proteins, observations, queries, coverage = {}, [], [], {}
        hashes = {acc: sha(seq) for acc,seq in sequences.items()}
        if len(set(hashes.values())) != len(sequences):
            raise ValueError("The B01 candidate roster contains duplicate sequences")
        for accession, sequence in sequences.items():
            key = hashes[accession]
            proteins[key] = {"accession": accession, "length": len(sequence), "sequence_id": key, "sequence": sequence,
                "records": [{"accession": accession, "source": "PpEST author sequence roster", "family": "PpEST-like SGNH hydrolase"}]}
        for assay, (field, cid, acyl, acid) in ASSAYS.items():
            reaction = verified_reaction(acyl, acid)
            queries.append({"id": assay, "reaction_smiles": reaction})
            curated = {row["accession"]: row for row in load(f"PpEST_activity_{field}.csv")}
            if curated.keys() != sequences.keys():
                raise ValueError(f"PpEST {field} roster differs from authors' sequence asset")
            measured_by_cohort = Counter()
            for accession, item in curated.items():
                readout = number(item["mean"])
                if readout != number(collated[accession][field]):
                    raise ValueError(f"PpEST {field} mean differs from the collated author value")
                if readout is not None:
                    if not item["replicates"] or int(item["replicates"]) < 1:
                        raise ValueError("Measured PpEST value without positive native replicate count")
                    measured_by_cohort[cohorts[accession]] += 1
                observations.append({"query_id": assay, "accession": accession, "sequence_sha256": hashes[accession],
                    "experimental_round": cohorts[accession], "author_mean_maxv": readout, "replicates": item["replicates"] or None,
                    "label_status": "quantitative_only" if readout is not None else "unmeasured"})
            coverage[assay] = {"measured_by_cohort": dict(measured_by_cohort), "pubchem_cid": cid,
                "reaction_smiles": reaction, "native_endpoint": "author mean MaxV, no thermal pretreatment"}
    library = {"schema": 1, "complete": True, "accessions": len(proteins), "excluded": [], "proteins": proteins,
               "source": {"release": "B01 PpEST authors' fixed full roster", "complete": True,
                          "total": len(proteins), "paper": PAPER}}
    work.mkdir(parents=True, exist_ok=True)
    report.mkdir(parents=True, exist_ok=True)
    lib = work / "protein_library.json.gz"
    inputs = gzip.compress(json.dumps(library, sort_keys=True, separators=(",", ":")).encode(), mtime=0)
    q = work / "reactions.json"
    if (work / "cci_job.json").is_file():
        if lib.read_bytes() != inputs or json.loads(q.read_bytes()) != queries:
            raise ValueError("A submitted B01 job has immutable inputs")
    else:
        lib.write_bytes(inputs)
        write_json(q, queries)
    scores = report / "quantitative_observations.csv"
    write_csv(scores, observations)
    write_json(report / "input_receipt.json", {"paper": PAPER, "source_files": raw_sources, "test_archive_sha256": digest(archive_path),
        "candidate_library_sha256": digest(lib), "query_sha256": digest(q), "observation_sha256": digest(scores),
        "fixed_candidate_count": len(proteins), "native_quantitative_assays": coverage,
        "condition": {"temperature_c": 24, "pH": 8, "readout": "410 nm", "substrate_um": 750,
                      "assay": "clarified lysate p-nitrophenol release"},
        "not_used_as_catalysis": ["pNP butyrate @ 60c", "pNP butyrate @ 90c"],
        "binary_detection_rule": "not_established_from_author_maxv_tables"})
    return lib, q


def run_remote(lib, query):
    profile = configured_profile()
    if profile is None:
        raise ValueError("No authorized CCI profile")
    return run_cci(profile, WORK, lib, query, WORK / "inference.log",
                   lambda *_, **info: print(info["url"], flush=True) if "url" in info else None)[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cci", action="store_true")
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    args = parser.parse_args()
    library, queries = prepare(args.test_archive, WORK, REPORT)
    if args.cci:
        raise SystemExit(run_remote(library, queries))
