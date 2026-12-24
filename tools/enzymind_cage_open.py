"""Prepare exact open-pool EnzymeCAGE features in the worker's scratch directory."""

import csv
import json
import os
from pathlib import Path
import pickle
import re
import shutil
import subprocess
import sys
from urllib.error import URLError
from urllib.request import urlopen

from tools import enzymind_cage_worker as cage


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def native_modules(table2):
    source = table2 / "models/EnzymeCAGE/code"
    for entry in (source, source / "feature", source / "feature/pkgs", table2 / "source", table2 / "tools"):
        path = str(entry)
        if path not in sys.path:
            sys.path.append(path)
    return source


def reaction_inputs(table2, target, directory):
    """Use the deployed author-compatible DRFP, RXNMapper and conformer pipeline."""
    import numpy as np
    import torch
    from rdkit import rdBase
    from pkgs.rxnmapper import BatchedMapper
    from prepare_cage_generated_reactions import make_assets

    directory.mkdir(parents=True)
    rdBase.SeedRandomNumberGenerator(42)
    np.random.seed(42)
    torch.manual_seed(42)
    confidence, _ = make_assets(directory, [target], BatchedMapper(batch_size=8))
    if target not in confidence:
        raise ValueError("Native reaction mapping or 3D conformers did not pass validation")
    return {"rxn_fp": directory / "rxn2fp.pkl", "reaction_center": directory / "reacting_center.pkl",
            "mol_conformation": directory / "molecule_conformation"}


def exact_structure(sequence, context, destination, online):
    from Bio.PDB import PDBIO, PDBParser, Select
    from Bio.SeqUtils import seq1

    class ExactChain(Select):
        def __init__(self, chain):
            self.chain = chain

        def accept_chain(self, chain):
            return chain is self.chain

    mismatched = False

    def verify(path):
        nonlocal mismatched
        for chain in PDBParser(QUIET=True).get_structure("protein", path)[0]:
            residues = [residue for residue in chain if residue.id[0] == " " and "CA" in residue]
            if "".join(seq1(residue.resname) for residue in residues) != sequence:
                mismatched = True
                continue
            writer = PDBIO()
            writer.set_structure(chain.parent.parent)
            writer.save(str(destination), ExactChain(chain))
            return True
        return False

    for name in context.get("structures", ()):
        try:
            source = Path(name)
            if verify(source):
                return {"mode": "verified_existing_coordinates", "sha256": cage.file_sha256(source)}, None
        except (OSError, ValueError, KeyError):
            continue
    if online:
        for accession in context.get("accessions", ()):
            if not re.fullmatch(r"[A-Z][0-9][A-Z0-9]{3}[0-9](?:[A-Z0-9]{4})?", accession):
                continue
            atlas = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
            try:
                with urlopen(atlas, timeout=8) as stream:
                    entries = json.load(stream)
                for entry in entries:
                    if entry.get("isComplex") or entry.get("sequence", entry.get("uniprotSequence")) != sequence:
                        mismatched = True
                        continue
                    name = entry.get("pdbUrl", "").rsplit("/", 1)[-1]
                    if not re.fullmatch(rf"AF-{accession}-F\d+-model_v\d+\.pdb", name):
                        continue
                    url = f"https://alphafold.ebi.ac.uk/files/{name}"
                    source = destination.with_suffix(".download")
                    with urlopen(url, timeout=12) as stream, source.open("wb") as output:
                        shutil.copyfileobj(stream, output)
                    if verify(source):
                        return {"mode": "alphafold_db_exact", "url": url, "sha256": cage.file_sha256(source)}, None
            except (URLError, OSError, ValueError, KeyError, TypeError):
                continue
    return None, "cage_structure_sequence_mismatch" if mismatched else "cage_missing_structure"


def protein_inputs(args, rows, target, folder):
    """Generate author GVP and ESM-C inputs for exact coordinates and a native P2Rank pocket."""
    import numpy as np
    import torch
    from feature.main import calc_gvp_feature, get_esm_pocket_feature
    from tools.final_resource_esmc_token_audit import PUBLISHER_SHA256, load_author_model, verified_embeddings

    table2 = args.table2_root.resolve()
    source = native_modules(table2)
    context = json.loads(args.cage_candidates.read_bytes())
    structures = folder / "structures"
    structures.mkdir(parents=True)
    manifest, eligible, reasons = [], {}, {}
    for key, sequence in rows.items():
        proof, reason = exact_structure(sequence, context.get(key, {}), structures / f"{key}.pdb", args.cage_public_structures)
        if proof:
            eligible[key] = {"UniprotID": key, "sequence": sequence, "CANO_RXN_SMILES": target}
            manifest.append({"sequence_id": key, **proof})
        else:
            reasons[key] = reason
    if not eligible:
        return {}, {}, reasons, manifest
    fields = ("UniprotID", "sequence", "CANO_RXN_SMILES")
    inputs, pockets = folder / "candidates.csv", folder / "p2rank"
    cage.write_csv(inputs, fields, eligible.values())
    p2rank = args.cage_p2rank or table2 / "tools/p2rank-2.5.1/p2rank_2.5.1"
    command = [sys.executable, str(source / "scripts/extract_p2rank_pockets.py"), "--input_csv", str(inputs),
               "--structure_dir", str(structures), "--p2rank_home", str(p2rank), "--output_dir", str(pockets), "--threads", "4"]
    if args.cage_java:
        java_name = "java.exe" if os.name == "nt" else "java"
        java_home = args.cage_java
        if not (java_home / "bin" / java_name).is_file():
            installed = [binary.parent.parent for binary in java_home.glob(f"*/bin/{java_name}") if binary.is_file()]
            if len(installed) != 1:
                return {}, {}, {**reasons, **dict.fromkeys(eligible, "cage_pocket_java_unavailable")}, manifest
            java_home, = installed
        command.extend(("--java_home", str(java_home)))
    try:
        subprocess.run(command, check=True, cwd=folder, timeout=420)
    except (OSError, subprocess.SubprocessError):
        return {}, {}, {**reasons, **dict.fromkeys(eligible, "cage_pocket_preparation_failed")}, manifest
    pocket_dir = pockets / "pocket"
    retained = {key: row for key, row in eligible.items() if (pocket_dir / f"{key}.pdb").is_file()}
    reasons.update(dict.fromkeys(eligible.keys() - retained.keys(), "cage_pocket_not_found"))
    if not retained:
        return {}, {}, reasons, manifest
    cage.write_csv(inputs, fields, retained.values())
    files = {"protein_gvp_feat": folder / "pocket_graphs.pt", "esm_node_feature": folder / "pocket_esmc.pt",
             "esm_mean_feature": folder / "sequence_esmc.pkl"}
    node = folder / "residue_esmc"
    node.mkdir()
    try:
        calc_gvp_feature(inputs, str(pocket_dir), str(files["protein_gvp_feat"]))
        weights = table2 / "models/EnzymeCAGE/ESMC-600M/esmc_600m_2024_12_v0.pth"
        encoder, tokenizer, _ = load_author_model(weights)
        encoder.to(args.device)
        means = {}
        for key, row in retained.items():
            try:
                sequence = row["sequence"]
                vectors, _ = verified_embeddings(encoder, tokenizer, sequence)
                vectors = vectors.to(dtype=torch.float32, device="cpu")
                if tuple(vectors.shape) != (len(sequence) + 2, 1152) or not torch.isfinite(vectors).all():
                    raise ValueError("Unexpected native ESM-C token layout")
                np.savez_compressed(node / (key + ".npz"), node_feature=vectors.numpy())
                means[sequence] = vectors.mean(dim=0)
            except (OSError, RuntimeError, ValueError):
                reasons[key] = "cage_protein_feature_preparation_failed"
        with files["esm_mean_feature"].open("wb") as stream:
            pickle.dump(means, stream, protocol=4)
        get_esm_pocket_feature(str(inputs), str(pockets / "pocket_info.csv"), str(node), str(files["esm_node_feature"]), str(pocket_dir))
        graphs = torch.load(files["protein_gvp_feat"], map_location="cpu", weights_only=False)
        vectors = torch.load(files["esm_node_feature"], map_location="cpu", weights_only=False)
        ready = {key: row for key, row in retained.items() if key in graphs and key in vectors and row["sequence"] in means
                 and len(graphs[key][0]) == len(vectors[key]) > 0}
        reasons.update(dict.fromkeys(retained.keys() - ready.keys(), "cage_protein_feature_preparation_failed"))
        manifest.append({"encoder_sha256": PUBLISHER_SHA256, "native_protein_features": len(ready)})
        return ready, files, reasons, manifest
    except (OSError, RuntimeError, ValueError, KeyError, TypeError):
        return {}, {}, {**reasons, **dict.fromkeys(retained, "cage_protein_feature_preparation_failed")}, manifest
