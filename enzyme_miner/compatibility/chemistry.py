"""Normalize directed reaction structures while retaining stereo and stoichiometry."""

import gzip
import logging
import re
from collections import defaultdict
from functools import lru_cache

from pysmiles import read_smiles
from rdkit import Chem, RDLogger

from ..reactions import load_catalog
from ..sources import RAW
from .inputs import CHEBI_SDF, provenance, read_json, rows

AROMATIC_MAP = re.compile(r":\d+(?=\])")
CHEBI = re.compile(r"chebi:(\d+)", re.I)


def text_side(smiles):
    return tuple(sorted(AROMATIC_MAP.sub("", x) for x in smiles.strip().split("."))) if smiles.strip() else ()


@lru_cache(maxsize=None)
def passes_phase_one(smiles):
    if not smiles or "*" in smiles:
        return False
    try:
        return bool(read_smiles(smiles, strict=True))
    except (ValueError, TypeError, KeyError, IndexError, AssertionError, ZeroDivisionError):
        return False


@lru_cache(maxsize=None)
def canonical_molecule(smiles):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None or not molecule.GetNumAtoms() or any(atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms()):
        return None
    for atom in molecule.GetAtoms():
        atom.SetAtomMapNum(0)
    stereo = Chem.FindPotentialStereo(molecule)
    specified = sum(site.specified == Chem.StereoSpecified.Specified for site in stereo)
    return Chem.MolToSmiles(molecule, isomericSmiles=True), specified, len(stereo) - specified


def canonical_side(smiles):
    components = text_side(smiles)
    molecules = [canonical_molecule(part) for part in components]
    if not components or any(molecule is None for molecule in molecules):
        return None
    return (tuple(sorted(m[0] for m in molecules)),
            sum(m[1] for m in molecules), sum(m[2] for m in molecules))


def check_direction(raw, left, right):
    parts = raw.strip().split(">")
    if len(parts) != 3:
        return "missing_or_unparseable_reaction"
    first, last = canonical_side(parts[0]), canonical_side(parts[2])
    if first is None or last is None:
        return "missing_or_unparseable_reaction"
    if (first[0], last[0]) == (left, right):
        return "consistent_with_source"
    if (first[0], last[0]) == (right, left):
        return "opposite_to_source"
    return "participants_conflict"


def reference_reactions(cache):
    """Map balanced, fully specified participants from checksummed Rhea and ChEBI files."""
    chemicals = {}
    sdf = cache / CHEBI_SDF
    if sdf.is_file():
        provenance(sdf)
        with gzip.open(sdf, "rb") as stream:
            supplier = Chem.ForwardSDMolSupplier(stream, sanitize=True, removeHs=True)
            for molecule in supplier:
                if molecule is None or not molecule.HasProp("ChEBI ID"):
                    continue
                identifier = CHEBI.fullmatch(molecule.GetProp("ChEBI ID").strip())
                if identifier and all(atom.GetAtomicNum() for atom in molecule.GetAtoms()):
                    chemicals[int(identifier[1])] = Chem.MolToSmiles(molecule, isomericSmiles=True)
    for path in sorted(RAW.glob("chebi_[0-9]*.json")):
        if not re.fullmatch(r"chebi_\d+\.json", path.name):
            continue
        provenance(path)
        record = read_json(path)
        structure = record.get("default_structure") or {}
        smiles = structure.get("smiles")
        identifier = CHEBI.fullmatch(record.get("chebi_accession", ""))
        if identifier and smiles and not structure.get("is_r_group"):
            if canonical := canonical_molecule(smiles):
                chemicals[int(identifier[1])] = canonical[0]

    def make_side(slots):
        parts = []
        for count, names in slots:
            identifiers = {int(match[1]) for name in names if (match := CHEBI.fullmatch(name))}
            if len(identifiers) != 1 or count < 1 or count > 100 or int(count) != count:
                return ()
            if not (structure := chemicals.get(next(iter(identifiers)))):
                return ()
            parts.extend(structure.split(".") * int(count))
        return tuple(sorted(parts))

    rhea_path = RAW / "rhea-reactions.tsv"
    directions_path = RAW / "rhea-directions.tsv"
    catalog = load_catalog(rhea_path, provenance(rhea_path)["sha256"])
    provenance(directions_path)
    directions = {int(row["RHEA_ID_MASTER"]): tuple(int(row[key]) for key in ("RHEA_ID_LR", "RHEA_ID_RL", "RHEA_ID_BI"))
                  for row in rows(directions_path, "\t")}
    to_master = {direction: master for master, group in directions.items() for direction in group}
    to_master.update((master, master) for master in directions)
    index = defaultdict(set)
    for master, (_, _, left, right) in catalog.items():
        first, last = make_side(left), make_side(right)
        if first and last and first != last:
            index[first, last].add(master)
    by_structure = defaultdict(set)
    for identifier, structure in chemicals.items():
        by_structure[structure].add(identifier)
    return index, to_master, by_structure, len(chemicals), bool(sdf.is_file())


def quiet_parsers():
    logging.getLogger("pysmiles").setLevel(logging.CRITICAL)
    RDLogger.DisableLog("rdApp.warning")
    RDLogger.DisableLog("rdApp.error")
