"""Generate EnzymeCAGE reaction features for verified assay pools on CPU."""

import argparse
import csv
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory

from drfp import DrfpEncoder
import numpy as np
from rdkit import Chem, rdBase
import torch

from audit_cage_extension_coverage import BASE, graph_index, matching_pockets, scope
from enzyme_miner.sources import digest
from enzymecage.dataset.geometric import SKIP_MOL
from feature.calc_mol_conformation import generate_rdkit_conformation_v2
from feature.extract_reacting_center import extract_reacting_center
from pkgs.rxnmapper import BatchedMapper
from table2_files import read, write


SOURCE = "EnzymeCAGE RXNMapper, DRFP and RDKit conformers generated on CPU"


def make_assets(directory, reactions, mapper):
    molecules = directory / "molecule_conformation"
    molecules.mkdir()
    components = {rxn: {smi.replace("*", "C") for smi in rxn.replace(">>", ".").split(".") if smi not in SKIP_MOL}
                  for rxn in reactions}
    conformers = {}
    for smi in sorted(set().union(*components.values())):
        mol = generate_rdkit_conformation_v2(smi)
        if mol is not None and mol.GetNumConformers() and mol.GetConformer().Is3D():
            index = len(conformers)
            with Chem.SDWriter(str(molecules / f"{index}.sdf")) as writer:
                writer.write(mol)
            conformers[smi] = index
    eligible = [rxn for rxn in reactions if components[rxn] <= conformers.keys()]
    centers, fingerprints, confidence = {}, {}, {}
    for rxn, prediction in zip(eligible, mapper.map_reactions_with_info(eligible), strict=True):
        mapped = prediction.get("mapped_rxn")
        if not mapped:
            continue
        center = extract_reacting_center(rxn, {rxn: mapped})
        fingerprint = DrfpEncoder.encode([rxn])[0]
        if any(center) and fingerprint.shape == (2048,) and np.any(fingerprint):
            centers[rxn] = center
            fingerprints[rxn] = fingerprint
            confidence[rxn] = float(prediction["confidence"])
    used = set().union(*(components[rxn] for rxn in centers))
    with (molecules / "mol2id.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("SMILES", "ID"))
        writer.writerows((smi, conformers[smi]) for smi in sorted(used))
    for name, feature in (("rxn2fp.pkl", fingerprints), ("reacting_center.pkl", centers)):
        with (directory / name).open("wb") as stream:
            pickle.dump(feature, stream, protocol=4)
    return confidence, len(used)


def prepare(dataset, mapper, graphs):
    entry = BASE / "R4" / dataset
    structure = BASE / "R5" / "structure_overlap" / dataset
    assets = structure / "reactions"
    if (assets / "input_receipt.json").is_file():
        print(dataset, read(structure / "coverage.json"), flush=True)
        return
    _, queries, covered, _ = matching_pockets(entry, graphs)
    reactions = sorted({row["reaction"] for row in queries if set(row["positive"]) & covered})
    if not reactions:
        print(f"{dataset}: no assay positive with an exact author pocket", flush=True)
        return
    structure.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=structure) as scratch:
        pending = Path(scratch) / "reactions"
        pending.mkdir()
        confidence, compounds = make_assets(pending, reactions, mapper)
        if not confidence:
            print(f"{dataset}: none of {len(reactions)} reactions passed feature generation", flush=True)
            return
        coverage = scope(entry, {rxn: {rxn} for rxn in confidence}, graphs)
        coverage["reaction_feature_source"] = SOURCE
        write(structure / "coverage.json", coverage)
        write(pending / "input_receipt.json", {
            "reaction_features_by_dataset": {dataset: len(confidence)}, "unique_compounds": compounds,
            "requested_reactions": len(reactions), "source": SOURCE, "mapping_confidence": confidence,
            "input_sha256": digest(structure / "scoring_input.json.gz"),
        })
        pending.rename(assets)
    print(dataset, coverage, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="+")
    args = parser.parse_args()
    if torch.cuda.is_available():
        parser.error("Hide CUDA devices before generating CPU reaction features")
    torch.set_num_threads(2)
    rdBase.SeedRandomNumberGenerator(42)
    graphs = graph_index()
    mapper = BatchedMapper(batch_size=8)
    for dataset in args.datasets:
        prepare(dataset, mapper, graphs)


if __name__ == "__main__":
    main()
