"""Verify the Li 2020 fixed aminotransferase roster and run the native EzHit checkpoints."""

import argparse
from collections import Counter
import gzip
import json
from math import isclose, log
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from enzyme_miner.drfp_catalogue import DEFAULT as CATALOGUE, read_catalogue
from enzyme_miner.ezhit_remote import configured_profile, run_cci
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_a02_retrieval import BENCHMARK
from tools.phase3_ablation import write_csv
from tools.phase3_assay_labels import delimited, named, sequence_record, xlsx


PAPER = "https://doi.org/10.1021/acscatal.0c01895"
PARSER = ("https://raw.githubusercontent.com/samgoldman97/enzyme-datasets/"
          "627556e265e2a52d39753e684c05b550d53a9be4/bin/reformat_aminotransferases.py")
WORK = ROOT / "data/agent_multichannel/expansion/phase3-assay-a03-li-transaminase"
REPORT = BENCHMARK / "fixed_a03_li"
ASSAYS = {
    "Ala": ("l_alanine_transamination", 19454),
    "Asp": ("l_aspartate_transamination", 21825),
    "Val": ("l_valine_transamination", 24814),
}


def verified_reactions():
    requested = {rhea for _, rhea in ASSAYS.values()}
    catalogue = {row["rhea"]: row for row in read_catalogue(CATALOGUE)["reactions"] if row["rhea"] in requested}
    if catalogue.keys() != requested or any(row["direction"] != "LR" for row in catalogue.values()):
        raise ValueError("Missing verified forward transamination from the frozen Rhea release")
    return catalogue


def freeze_inputs(archive_path):
    library, library_proof = library_context(CURRENT_LIBRARY)
    reactions = verified_reactions()
    paths = {}
    with ZipFile(archive_path) as bundle:
        for tag, filename in (("workbook", "aminotransferase_data.xlsx"),
                              ("roster", "aminotransferase_sequence_file.txt"),
                              ("regression", "aminotransferase.csv"),
                              ("binary", "aminotransferase_binary.csv")):
            paths[tag] = named(bundle, filename)
        protein_meta = {row["Entry"]: row for row in delimited(bundle, paths["roster"], "\t")}
        modes = {mode: {(row["SEQ"], row["SUBSTRATES"]): float(row["LogSpActivity"])
                        for row in delimited(bundle, paths[mode])} for mode in ("regression", "binary")}
        book = xlsx(bundle, paths["workbook"])
        name_axis, chemistry, *matrix = book["Sheet1"].values
        book.close()

    uncharger = rdMolStandardize.Uncharger()
    queries = []
    for label, (name, rhea) in ASSAYS.items():
        entry = reactions[rhea]
        parts = entry["reaction_smiles"].split(">>", 1)[0].split(".")
        donor = Chem.MolFromSmiles(chemistry[name_axis.index(label)])
        normalized = Chem.MolToSmiles(uncharger.uncharge(donor), isomericSmiles=True)
        inputs = {Chem.MolToSmiles(uncharger.uncharge(Chem.MolFromSmiles(mol)), isomericSmiles=True) for mol in parts}
        if normalized not in inputs:
            raise ValueError(f"Input isomer or reaction direction differs for {label}")
        queries.append({"id": name, "reaction_smiles": entry["reaction_smiles"]})

    proteins, measurement_rows, assays = {}, [], {}
    all_pairs = set()
    for number, row in enumerate(matrix, 3):
        assay_enzyme, accession = row[:2]
        if not accession:
            if any(value is not None for value in row[2:]):
                raise ValueError("Original worksheet has unassigned activity")
            continue
        accession = accession.strip()
        entry = protein_meta[accession]
        sequence, key = sequence_record(entry["Sequence"])
        if sequence is None or key in proteins:
            raise ValueError(f"Invalid or repeated sequence for {accession}")
        proteins[key] = {"accession": accession, "sequence": sequence, "sequence_id": key, "length": len(sequence),
                         "records": [{"accession": accession, "source": "Li 2020 frozen Goldman accession/sequence roster",
                                      "organism": entry["Organism"]}]}
        for col in range(2, len(chemistry)):
            original = row[col]
            pair = sequence, chemistry[col]
            processed = modes["regression"][pair]
            processed_label = int(modes["binary"][pair])
            if (not isinstance(original, (float, int)) or original < 0
                    or not isclose(log(original + .001), processed, abs_tol=1e-12)
                    or int(processed >= log(.01)) != processed_label):
                raise ValueError(f"Source activity or Goldman binary label differs at row {number}, column {col + 1}")
            all_pairs.add(pair)
            label = name_axis[col]
            if label not in ASSAYS:
                continue
            assay, rhea = ASSAYS[label]
            if assay not in assays:
                assays[assay] = {"substrate": label, "rhea": rhea, "master": reactions[rhea]["master"],
                                 "ec": reactions[rhea]["ec"], "native_labels": Counter(), "frozen_labels": Counter()}
            status = "detected" if processed_label else "not_detected"
            assays[assay]["native_labels"][status] += 1
            present = key in library["proteins"]
            if present:
                assays[assay]["frozen_labels"][status] += 1
            measurement_rows.append({"assay_id": assay, "accession": accession, "study_id": assay_enzyme,
                "sequence_sha256": key, "workbook_row": number, "workbook_column": col + 1, "original_activity": original,
                "goldman_log_activity": processed, "goldman_binary": processed_label, "status": status,
                "in_current_frozen_library": present})
    if any(data.keys() != all_pairs for data in modes.values()) or len(proteins) != len(protein_meta):
        raise ValueError("Processed, original, and full-sequence rosters differ")
    manifest = {"schema": 1, "complete": True, "accessions": len(proteins), "excluded": [], "proteins": proteins,
                "source": {"release": "Li 2020 frozen A03 panel", "complete": True, "total": len(proteins), "paper": PAPER}}
    WORK.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    lib, q = WORK / "protein_library.json.gz", WORK / "reactions.json"
    compressed = gzip.compress(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode(), mtime=0)
    if (WORK / "cci_job.json").is_file():
        if lib.read_bytes() != compressed or json.loads(q.read_bytes()) != queries:
            raise ValueError("An active or archived CCI job has immutable inputs")
    else:
        lib.write_bytes(compressed)
        write_json(q, queries)
    observations = REPORT / "source_assays.csv"
    write_csv(observations, measurement_rows)
    write_json(REPORT / "input_receipt.json", {"paper": PAPER, "goldman_parser": PARSER,
        "same_assay_source": "Li 2020 Figure 1C and Table S7 purified AT activity with 2-oxoglutarate as acceptor",
        "cascade_endpoints_excluded": "product conversion and cascade Table 1 were excluded",
        "condition_status": "temperature, pH and measurement unit not assigned from downstream cascade figures",
        "goldman_label_rule": "log(source activity + 0.001) >= log(0.01)",
        "test_archive_sha256": digest(archive_path), "source_members": paths, "raw_pairs_verified": len(all_pairs),
        "catalogue_sha256": digest(CATALOGUE), "open_library_sha256": library_proof["sha256"],
        "panel_sequences": len(proteins), "panel_in_frozen_library": len(proteins.keys() & library["proteins"].keys()),
        "candidate_library_sha256": digest(lib), "query_sha256": digest(q), "observation_sha256": digest(observations),
        "assays": assays})
    return lib, q


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    parser.add_argument("--cci", action="store_true")
    args = parser.parse_args()
    lib, queries = freeze_inputs(args.test_archive)
    if args.cci:
        profile = configured_profile()
        if profile is None:
            raise ValueError("No configured CCI profile")
        result, _, _ = run_cci(profile, WORK, lib, queries, WORK / "inference.log",
                              lambda *_, **info: print(info["url"], flush=True) if "url" in info else None)
        raise SystemExit(result)
