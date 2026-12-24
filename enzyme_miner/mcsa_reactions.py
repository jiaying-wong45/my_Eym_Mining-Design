"""Resolve non-Rhea hydrolyses from a verified set of public M-CSA records."""

from collections import Counter
import json
import os
from pathlib import Path
import re
from urllib.parse import urlsplit

from .compatibility.inputs import pull_interactive
from .reactions import equation_parts, normalize
from .sources import ROOT


SOURCE = "https://www.ebi.ac.uk/thornton-srv/m-csa/api/entries/"
CATALOGUE = ROOT / "results/EnzyMind_P0/open_resources/mcsa_reactions.json"


def compound_match(query, recorded):
    query, recorded = normalize(query), normalize(recorded)
    if query == recorded:
        return True
    stereo = r"^(?:alpha|beta)-"
    if not re.match(stereo, query):
        recorded = re.sub(stereo, "", recorded)
    if query == recorded:
        return True
    return (not query.startswith("l-") and not recorded.startswith("l-")
            and query.removeprefix("d-") == recorded.removeprefix("d-"))


def matching_side(terms, records):
    if not terms or not records:
        return False
    # A named product without a coefficient leaves its multiplicity to the cited record.
    found = {index for index, entry in enumerate(records) if any(compound_match(term, entry["name"]) for _, term in terms)}
    return len(found) == len(records) and all(
        (count == 1 or count == sum(int(entry["count"]) for entry in records if compound_match(term, entry["name"])))
        and any(compound_match(term, entry["name"]) for entry in records) for count, term in terms)


def mol_url(entry):
    raw = entry.get("mol_file") or ""
    parsed = urlsplit(raw if raw.startswith("https://") else "https://" + raw)
    if parsed.netloc != "www.ebi.ac.uk" or not re.fullmatch(r"/thornton-srv/m-csa/media/compound_mols/[\w.-]+\.mol", parsed.path):
        raise ValueError("M-CSA record does not identify a supported molecular file")
    return "https://www.ebi.ac.uk" + parsed.path


def resolve_verified_hydrolysis(equation, *, catalogue=None):
    from rdkit import Chem
    from .mining_similarity import normalized_reaction

    path = Path(catalogue or os.environ.get("ENZYME_MINER_MCSA_CATALOGUE", CATALOGUE))
    if not path.is_file():
        return None
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("source") != SOURCE:
        return None
    left, _, right = equation_parts(equation)
    matches = {}
    for row in data["reactions"]:
        products = [entry for entry in row["compounds"] if entry["type"] == "product"]
        reactants = [entry for entry in row["compounds"] if entry["type"] == "reactant"]
        reactants = [{**entry, "name": "h2o" if entry["chebi_id"] == "15377" else entry["name"]} for entry in reactants]
        if not matching_side(left, reactants) or not matching_side(right, products):
            continue
        if not re.fullmatch(r"https://www\.ebi\.ac\.uk/thornton-srv/m-csa/entry/\d+/", row["source"]):
            continue
        identity = tuple(tuple(sorted(Counter(str(item["chebi_id"]) for item in side for _ in range(int(item["count"]))).items()))
                         for side in (reactants, products))
        matches.setdefault(identity, (reactants, products, row["source"]))
    if len(matches) != 1:
        return None
    reactants, products, reference = next(iter(matches.values()))
    compounds, urls = {}, []

    def molecules(side):
        for item in side:
            key = str(item["chebi_id"])
            if key not in compounds:
                url = mol_url(item)
                payload, _ = pull_interactive(url, "chemical/x-mdl-molfile")
                compound = Chem.MolFromMolBlock(payload.decode("utf-8"))
                if compound is None or any(atom.GetAtomicNum() == 0 for atom in compound.GetAtoms()):
                    raise ValueError("M-CSA participants do not provide explicit molecular structures")
                compounds[key] = compound
                urls.append(url)
            yield from (compounds[key] for _ in range(int(item["count"])))

    sides = tuple(tuple(molecules(side)) for side in (reactants, products))
    def balance(side):
        return (Counter(atom.GetAtomicNum() for molecule in side for atom in Chem.AddHs(molecule).GetAtoms()),
                sum(Chem.GetFormalCharge(molecule) for molecule in side))

    if balance(sides[0]) != balance(sides[1]):
        return None
    raw = ">>".join(".".join(Chem.MolToSmiles(mol) for mol in side) for side in sides)
    smiles, _ = normalized_reaction(raw)
    labels = []
    for side in (reactants, products):
        quantities = Counter()
        for entry in side:
            quantities[entry["name"]] += int(entry["count"])
        labels.append(" + ".join(name if count == 1 else f"{count} {name}" for name, count in quantities.items()))
    return {"record": None, "reaction_smiles": smiles, "source_reaction_smiles": raw, "structure_source": "mcsa_verified_hydrolysis",
            "sources": [reference, *urls], "source": reference, "equation": " → ".join(labels), "direction": "LR",
            "hydrolysis_orientation_applied": False}
