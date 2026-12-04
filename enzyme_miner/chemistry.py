"""Canonical structure evidence shared by agent chemistry and offline validation."""

from functools import lru_cache

from rdkit import Chem, rdBase


@lru_cache(maxsize=8192)
def canonical_molecule(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    options = Chem.SmilesParserParams()
    options.parseName = False
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(smiles, options)
    if molecule is None or not molecule.GetNumAtoms() or any(atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms()):
        return None
    for atom in molecule.GetAtoms():
        atom.SetAtomMapNum(0)
    stereo = Chem.FindPotentialStereo(molecule)
    specified = sum(site.specified == Chem.StereoSpecified.Specified for site in stereo)
    return Chem.MolToSmiles(molecule, isomericSmiles=True), specified, len(stereo) - specified


def structure_evidence(smiles):
    if isinstance(smiles, str) and (record := canonical_molecule(smiles)):
        canonical, specified, unspecified = record
        return {"canonical_smiles": canonical, "stereochemistry_specified": specified,
                "stereochemistry_unspecified": unspecified, "parser": "RDKit", "parser_version": rdBase.rdkitVersion}
    return None
