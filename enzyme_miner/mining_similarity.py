"""Index full, directed Rhea structures and retrieve proteins for DRFP neighbors."""

from collections import defaultdict
import csv
import gzip
from importlib.metadata import version
import re

import numpy as np
from rdkit import Chem, rdBase

from .chemistry import canonical_molecule
from .compatibility.feature_probe import reaction_blocks
from .compatibility.inputs import provenance
from .mining_library import library_from_uniprot
from .reactions import load_catalog
from .screening_retrieval import fetch_channel


CHEBI = re.compile(r"chebi:(\d+)", re.I)
FINGERPRINT_TYPES = ("drfp", "reactants", "products")


def normalized_reaction(smiles):
    parts = smiles.split(">") if isinstance(smiles, str) else []
    if len(parts) != 3 or not parts[0] or not parts[2]:
        raise ValueError("missing_complete_reaction")
    sides = []
    for part in (parts[0], parts[2]):
        canonical = [canonical_molecule(component) for component in part.split(".")]
        if any(record is None for record in canonical):
            raise ValueError("invalid_or_generic_reaction_component")
        sides.append(".".join(sorted(record[0] for record in canonical)))
    if sides[0] == sides[1]:
        raise ValueError("identical_reaction_sides")
    return ">>".join(sides), reaction_blocks(*sides)


def similarity(left, right):
    union = np.count_nonzero(left | right)
    return float(np.count_nonzero(left & right) / union) if union else 0.0


def pack_fingerprints(blocks):
    return {key: np.packbits(blocks[key]).tobytes().hex() for key in FINGERPRINT_TYPES}


def matching_reactions(query, index, minimum):
    _, target = normalized_reaction(query["reaction_smiles"])
    matched = []
    for reaction in index["reactions"]:
        if query.get("master") == reaction["master"]:
            continue
        drfp, left, right = (np.unpackbits(np.frombuffer(bytes.fromhex(reaction[key]), dtype=np.uint8))
                             for key in FINGERPRINT_TYPES)
        score = similarity(target["drfp"], drfp)
        same = (similarity(target["reactants"], left) + similarity(target["products"], right)) / 2
        opposite = (similarity(target["reactants"], right) + similarity(target["products"], left)) / 2
        if score >= minimum and same > opposite:
            matched.append({key: value for key, value in reaction.items() if key not in FINGERPRINT_TYPES}
                           | {"drfp_tanimoto": score, "forward_side_similarity": same,
                              "reverse_side_similarity": opposite})
    return matched


def build_reaction_index(scope, catalogue, directions_path, sdf, reviewed_links=None):
    """Build only the declared reaction-source scope, with missing structures listed."""
    catalog_meta = provenance(catalogue)
    direction_meta = provenance(directions_path)
    chebi_meta = provenance(sdf)
    catalog = load_catalog(catalogue, catalog_meta["sha256"])
    with directions_path.open(encoding="utf-8-sig", newline="") as handle:
        directions = {int(row["RHEA_ID_MASTER"]): {name: int(row[f"RHEA_ID_{name}"]) for name in ("LR", "RL", "BI")}
                      for row in csv.DictReader(handle, delimiter="\t")}
    requested = set(scope["rhea_masters"])
    needed = {int(m[1]) for master in requested & catalog.keys() for side in catalog[master][2:]
              for _, names in side for value in names if (m := CHEBI.fullmatch(value))}
    chemicals = {}
    with gzip.open(sdf, "rb") as stream, rdBase.BlockLogs():
        for molecule in Chem.ForwardSDMolSupplier(stream):
            if molecule is None or not molecule.HasProp("ChEBI ID"):
                continue
            match = CHEBI.fullmatch(molecule.GetProp("ChEBI ID"))
            if match and int(match[1]) in needed:
                chemicals[int(match[1])] = Chem.MolToSmiles(molecule, isomericSmiles=True)
                if chemicals.keys() == needed:
                    break
    crossrefs = defaultdict(set)
    crossref_meta = None
    if reviewed_links is not None:
        crossref_meta = provenance(reviewed_links)
        with reviewed_links.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if int(row["MASTER_ID"]) in requested:
                    crossrefs[int(row["RHEA_ID"])].add(row["ID"])
    reactions, excluded = [], []
    for master in sorted(requested):
        if master not in catalog or master not in directions:
            excluded.append({"master": master, "reason": "reaction_or_directions_unavailable"})
            continue
        equation, ec, left, right = catalog[master]
        parts = []
        unresolved = set()
        for slots in (left, right):
            components = []
            for count, names in slots:
                ids = [int(m[1]) for value in names if (m := CHEBI.fullmatch(value))]
                if len(ids) != 1 or ids[0] not in chemicals or int(count) != count or count < 1:
                    unresolved.update(str(identifier) for identifier in ids)
                    components.append("*")
                else:
                    components.extend([chemicals[ids[0]]] * int(count))
            parts.append(".".join(components))
        for sign, sides in (("LR", parts), ("RL", parts[::-1])):
            identifier = directions[master][sign]
            try:
                smiles, blocks = normalized_reaction(">>".join(sides))
            except ValueError as error:
                excluded.append({"master": master, "rhea": identifier, "reason": str(error),
                                 "unresolved_chebi": sorted(unresolved)})
                continue
            reactions.append({"master": master, "rhea": identifier, "direction": sign,
                              "equation": equation, "ec": ec, "reaction_smiles": smiles,
                              "opposite": directions[master]["RL" if sign == "LR" else "LR"], "bidirectional": directions[master]["BI"],
                              "source": f"https://www.rhea-db.org/rhea/{identifier}",
                              "reviewed_archive_links": sorted(crossrefs[identifier] | crossrefs[directions[master]["BI"]]),
                              "reviewed_archive_undirected_links": sorted(crossrefs[master]),
                              **pack_fingerprints(blocks)})
    return {"schema": 1, "scope": scope, "reactions": reactions, "excluded": excluded, "complete": not excluded,
            "sources": {"rhea": catalog_meta, "directions": direction_meta, "chebi": chebi_meta,
                        "rhea_reviewed_links": crossref_meta},
            "versions": {name: version(name) for name in ("rdkit", "drfp")}}


def catalytic_annotation(text, match):
    """Preserve cited UniProt blocks for the matched source reaction."""
    accepted = {match["master"], match["rhea"], match["bidirectional"]}
    relevant = []
    for block in re.split(r"CATALYTIC ACTIVITY:\s*", text)[1:]:
        base = block.split("PhysiologicalDirection=", 1)[0]
        identifiers = {int(value) for value in re.findall(r"Rhea:RHEA:(\d+)", base)}
        if identifiers.isdisjoint(accepted):
            continue
        values = re.findall(r"Evidence=\{([^{}]+)\}", base)
        evidence = sorted({item.strip() for value in values for item in value.split(",") if item.strip()})
        publications = sorted({publication for item in evidence
                               if (matched := re.fullmatch(r"ECO:0000269\|PubMed:(\d+)", item))
                               for publication in [matched[1]]})
        relevant.append({"rhea_ids": sorted(identifiers), "evidence": evidence,
                         "experimental_pubmed_for_source_reaction": publications})
    return relevant


def reaction_retrieval(query, index, minimum, cache, *, protein_scope="", refresh=False, online=True):
    """Get all UniProt links for similar reactions, preserving unknown direction evidence."""
    if not 0 <= minimum <= 1:
        raise ValueError("DRFP similarity must be between 0 and 1")
    target = query.get("reaction_smiles")
    try:
        matches = matching_reactions(query, index, minimum)
    except ValueError as error:
        return {"complete": False, "status": str(error), "candidates": [], "queries": []}
    hits, queries, excluded = {}, [], []
    for match in matches:
        direction_ids = {match["rhea"], match["bidirectional"]}
        expression = "(" + " OR ".join(f"rhea:{identifier}" for identifier in sorted(direction_ids | {match["master"]})) + ")"
        if protein_scope:
            expression += f" AND ({protein_scope})"
        source = fetch_channel(expression, cache, refresh=refresh, online=online)
        rows, receipt = source["records"], {key: value for key, value in source.items() if key != "records"}
        queries.append({**receipt, "rhea": match["rhea"], "downloaded": len(rows)})
        accepted, evidence = [], {}
        for row in rows:
            accession = row["Entry"]
            identifiers = {int(part) for part in re.findall(r"(?<!\w)\d+(?!\w)", row["Rhea ID"])}
            if identifiers.isdisjoint(direction_ids) and match["opposite"] in identifiers:
                excluded.append({"accession": accession, "rhea": match["rhea"], "reason": "opposite_direction_only"})
                continue
            accepted.append(row)
            evidence[accession] = {"source_rhea": match["rhea"], "rhea_master": match["master"],
                                   "direction_support": "explicit" if not identifiers.isdisjoint(direction_ids) else "unspecified",
                                   "protein_rhea_ids": sorted(identifiers), "drfp_tanimoto": match["drfp_tanimoto"],
                                   "forward_side_similarity": match["forward_side_similarity"],
                                   "reverse_side_similarity": match["reverse_side_similarity"], "accession": accession,
                                   "reaction_source": match["source"], "reaction_smiles": match["reaction_smiles"],
                                   "catalytic_annotations": catalytic_annotation(row["Catalytic activity"], match)}
        library = library_from_uniprot({**source, "records": accepted})
        excluded.extend({"rhea": match["rhea"], **item} for item in library["excluded"])
        for key, protein in library["proteins"].items():
            hit = hits.setdefault(key, {**protein, "records": [], "evidence": []})
            for row in protein["records"]:
                if row not in hit["records"]:
                    hit["records"].append(row)
                hit["evidence"].append(evidence[row["accession"]])
    complete = index["complete"] and all(row["complete"] for row in queries)
    return {"complete": complete, "status": "complete" if complete else "incomplete",
            "query_smiles": target, "minimum_drfp_tanimoto": minimum, "matched_reactions": matches,
            "queries": queries, "excluded": excluded, "candidates": list(hits.values()),
            "index_scope": index["scope"], "index_exclusions": index["excluded"], "versions": index["versions"]}
