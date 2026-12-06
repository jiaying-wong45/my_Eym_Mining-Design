"""Evaluate study-independent carbohydrate hydrolase references on the frozen Gao panel."""

import argparse
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import shutil
from time import perf_counter
from urllib.parse import urlencode
from zipfile import ZipFile

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from enzyme_miner.compatibility.inputs import provenance, read_json
from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
from enzyme_miner.mining_homology import homology_retrieval, read_seeds
from enzyme_miner.multichannel import AGENT_CONFIG
from enzyme_miner.ncbi_candidates import EUTILS, fasta_records
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_a02_retrieval import BENCHMARK, pfam_inputs, verified_download
from tools.phase3_ablation import scoped_keys
from tools.phase3_assay_labels import named


TEST_PAPER = "25225266"
BASE_SOURCES = ROOT / "data/phase3_multispecies"
MMSEQS = ROOT / "data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe"
HMMER = ROOT / "data/tools/sequence_audit_sources/deps"

# Sources were selected for exact substrate hydrolysis and reviewed before joining assay outcomes.
ATBGL = {"accession": "P26208", "family": "GH1", "publication": "https://pubmed.ncbi.nlm.nih.gov/40621033/",
         "assay_evidence": "Wild-type AtBgl1A only, Table 3"}
CEL3A = {"accession": "Q12715", "family": "GH3", "publication": "https://pubmed.ncbi.nlm.nih.gov/25164811/",
         "assay_evidence": "Native HjCel3A, Table 2"}
REFERENCES = {
    "sophorose_hydrolysis": (ATBGL, CEL3A),
    "laminaribiose_hydrolysis": (ATBGL, CEL3A),
    "pnp_beta_glucoside_hydrolysis": (ATBGL, {**CEL3A, "publication": "https://pubmed.ncbi.nlm.nih.gov/26846743/",
                                             "assay_evidence": "Purified T. reesei Cel3A isozyme, pNPG substrate"}),
    "xylobiose_hydrolysis": (
        {"accession": "Q47PG8", "family": "GH43", "publication": "https://pmc.ncbi.nlm.nih.gov/articles/PMC3308730/",
         "genbank_protein": "AAZ55651.1",
         "identifier_evidence": "https://www.cazy.org/GH43_11_characterized.html",
         "assay_evidence": "Full-length wild-type Xyl43A, direct xylobiose hydrolysis"},
        {"accession": "O30360", "family": "GH39", "publication": "https://pmc.ncbi.nlm.nih.gov/articles/PMC1214693/",
         "identifier_evidence": "https://www.cazy.org/GH39_characterized.html",
         "assay_evidence": "XylB from JW/SL YS485, xylobiose kinetic assay"},
    ),
}


def copy_frozen_input(path):
    previous = BASE_SOURCES / path.name
    if not previous.is_file():
        return False
    provenance(previous)
    for filename in (path.name, path.name + ".meta.json"):
        shutil.copyfile(BASE_SOURCES / filename, path.parent / filename)
    return True


def exact_reaction_audit(queries, catalogue):
    """Check complete, direction-specific chemistry without dropping stereochemistry."""
    uncharger = rdMolStandardize.Uncharger()

    @lru_cache(maxsize=None)
    def molecule(part):
        mol = Chem.MolFromSmiles(part)
        if mol is None:
            raise ValueError("Expected valid chemistry in the frozen catalogue")
        return Chem.MolToSmiles(uncharger.uncharge(mol), isomericSmiles=True)

    def key(reaction):
        left, right = reaction.split(">>")
        return tuple(tuple(sorted(molecule(part) for part in side.split(".") if part != "[H+]"))
                     for side in (left, right))

    query_keys = {key(query["reaction_smiles"]): name for name,query in queries.items()}
    if len(query_keys) != len(queries):
        raise ValueError("Duplicate complete chemistry among the selected assays")
    matching = {name: [] for name in queries}
    for row in catalogue["reactions"]:
        name = query_keys.get(key(row["reaction_smiles"]))
        if name is not None:
            matching[name].append({"master": row["master"], "rhea": row["rhea"], "ec": row["ec"],
                                   "source": row["source"], "direction": row["direction"]})
    return matching


def archive_reference(record, entry, source, online):
    accession = record["accession"]
    identifier = entry["extraAttributes"]["uniParcId"]
    genbank = record["genbank_protein"]
    archived = source / f"{identifier}.json"
    fasta = source / f"{genbank}.fasta"
    archive_receipt = verified_download(archived, f"https://rest.uniprot.org/uniparc/{identifier}.json", online)
    url = EUTILS + "efetch.fcgi?" + urlencode({"db": "protein", "id": genbank,
                                             "rettype": "fasta", "retmode": "text", "tool": "enzyme_miner"})
    genbank_receipt = verified_download(fasta, url, online)
    data = read_json(archived)
    sequence = fasta_records(fasta.read_bytes())[genbank]["sequence"]
    if (data["uniParcId"] != identifier or sequence != data["sequence"]["value"]
            or not any(ref["id"] == accession for ref in data["uniParcCrossReferences"])):
        raise ValueError("Literature GenBank version and UniParc accession do not identify the same full sequence")
    features = [item for item in data["sequenceFeatures"] if item["database"] == "Pfam"]
    seed = {**record, "sequence": sequence, "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            "provider": {"uniparc": archive_receipt, "genbank": genbank_receipt, "status": "verified_archival_sequence"},
            "interpro": sorted({f["interproGroup"]["id"] for f in features if f.get("interproGroup")})}
    return seed, {f["databaseId"]: [accession] for f in features}


def reference_inputs(records, source, online):
    seeds, profiles = {}, defaultdict(list)
    for record in records:
        accession = record["accession"]
        path = source / f"{accession}.json"
        if not path.is_file() and not copy_frozen_input(path):
            verified_download(path, f"https://rest.uniprot.org/uniprotkb/{accession}.json", online)
        metadata = read_json(path)
        if metadata.get("sequence", {}).get("value"):
            found, hmms = read_seeds([record], source)
            seeds.update(found)
        else:
            seeds[accession], hmms = archive_reference(record, metadata, source, online)
        for identifier, providers in hmms.items():
            profiles[identifier].extend(providers)
    return seeds, profiles


def assay_roster(bundle, panel):
    proteins, families = {}, {}
    for protein in panel["proteins"]:
        raw = bundle.read(named(bundle, Path(protein["snapshot"]).name))
        if hashlib.sha256(raw).hexdigest() != protein["sha256"]:
            raise ValueError("Gao snapshot differs from its frozen manifest")
        entry, = json.loads(raw)["results"]
        accession = entry["primaryAccession"]
        if accession != protein["accession"]:
            raise ValueError("Gao snapshot accession mismatch")
        sequence = entry["sequence"]["value"]
        key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        proteins[key] = {"sequence": sequence, "sequence_id": key, "length": len(sequence), "accession": accession}
        families[key] = protein["family"]
    if len(proteins) != len(panel["proteins"]):
        raise ValueError("Repeated sequence in the fixed Gao panel")
    return {"complete": True, "proteins": proteins}, families


def execute_search(seeds, profiles, roster, sources, output, thresholds):
    """Persist the same native R2 engines, input signatures and real channel time."""
    path = output / "result.json"
    cache = output / "receipt.json"
    signature = {"roster": sorted(roster["proteins"]), "seeds": {a:r["sequence_sha256"] for a,r in seeds.items()},
                 "profiles": {p:digest(sources / f"{p}.hmm") for p in profiles},
                 "thresholds": thresholds, "mmseqs_sha256": digest(MMSEQS)}
    if path.is_file() and cache.is_file():
        receipt = read_json(cache)
        if receipt["signature"] == signature and receipt["result_sha256"] == digest(path):
            previous = read_json(path)
            if previous["complete"]:
                return previous, receipt
    start = perf_counter()
    result = homology_retrieval(seeds, profiles, roster, MMSEQS, sources, output, hmmer_deps=HMMER, **thresholds)
    for row in result["candidates"]:
        row.pop("sequence")
    write_json(path, result)
    receipt = {"signature": signature, "result_sha256": digest(path), "wall_seconds": perf_counter() - start}
    write_json(cache, receipt)
    return result, receipt


def run(output, archive_path, online):
    with ZipFile(archive_path) as bundle:
        raw = bundle.read(named(bundle, "gao2014_screening.json"))
        panel = json.loads(raw)
        roster, families = assay_roster(bundle, panel)
    frozen, database = library_context(CURRENT_LIBRARY)
    species = "Cellulomonas fimi"
    scope = scoped_keys(frozen["proteins"], species)
    if not roster["proteins"].keys() <= scope:
        raise ValueError("Frozen Gao roster must be contained in the historical C. fimi view")
    queries = {row["id"]: row for row in panel["queries"] if row["id"] in REFERENCES}
    if queries.keys() != REFERENCES.keys():
        raise ValueError("Supplemental Gao assays do not match the frozen benchmark")
    thresholds = read_json(AGENT_CONFIG)["sequence_thresholds"]
    catalogue = read_catalogue(DEFAULT)
    mapped = exact_reaction_audit(queries, catalogue)
    source = output / "sources"
    source.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, entries in REFERENCES.items():
        records = [{**r, "reference_reaction": name} for r in entries]
        seeds, profiles = reference_inputs(records, source, online)
        if any(row["sequence_sha256"] in roster["proteins"] or TEST_PAPER in row["publication"] for row in seeds.values()):
            raise ValueError("Test panel sequence or paper used as reference")
        for identifier in profiles:
            for extension in ("json", "hmm"):
                path = source / f"{identifier}.{extension}"
                if not path.is_file():
                    copy_frozen_input(path)
            if not all((source / f"{identifier}.{ext}").is_file() for ext in ("json", "hmm")):
                pfam_inputs(source, identifier, online)
        directory = output / name
        baseline, receipt = execute_search(seeds, profiles, roster, source, directory / "all", thresholds)
        held = {}
        for family in sorted(set(families.values())):
            retained = {a:row for a,row in seeds.items() if row["family"] != family}
            if retained.keys() == seeds.keys():
                held[family] = {"status": "all_references_outside_held_family", "reused_baseline": True}
                continue
            keep_profiles = {p:[a for a in accessions if a in retained] for p,accessions in profiles.items()
                             if set(accessions) & retained.keys()}
            result, evidence = execute_search(retained, keep_profiles, roster, source, directory / f"without_{family}", thresholds)
            held[family] = {"status": result["status"], "run": evidence, "excluded_references": sorted(seeds.keys() - retained.keys()),
                "result_path": f"{name}/without_{family}/result.json",
                "pfam_training_audit": "not_independently_verified"}
        results[name] = {"assay_reaction_smiles": queries[name]["reaction_smiles"], "status": baseline["status"], "run": receipt,
            "result_path": f"{name}/all/result.json", "family_holdouts": held,
            "exact_rhea_records": mapped[name], "r0_status": "exact_rhea_support" if mapped[name] else "no_exact_catalogue_mapping"}
        print(f"{name}: R2 {baseline['status']}, exact Rhea matches {len(mapped[name])}", flush=True)
    write_json(output / "receipt.json", {"test_archive_sha256": digest(archive_path), "panel_sha256": hashlib.sha256(raw).hexdigest(),
        "database_sha256": database["sha256"], "scope": species, "species_scope_size": len(scope),
        "panel_sha256s": sorted(roster["proteins"]), "test_pmid": TEST_PAPER, "catalogue_sha256": digest(DEFAULT),
        "catalogue_directional_records": catalogue["coverage"]["directional_records"],
        "chemistry_comparison": "exact two-sided isomeric structure with charge and free-proton normalization; direction retained",
        "reference_selection": "external literature with direct wild-type hydrolysis of the identical substrate before reading labels",
        "assays": results})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BENCHMARK / "fixed_a00_references")
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()
    run(args.output, args.test_archive, args.online)
