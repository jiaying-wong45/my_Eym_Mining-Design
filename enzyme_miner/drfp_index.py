"""Inventory the Rhea release and index carbohydrate and short-chain ester hydrolysis."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from functools import lru_cache
from importlib.metadata import version
from pathlib import Path
import re
from time import perf_counter

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

from .chemistry import canonical_molecule
from .compatibility.inputs import provenance, pull, read_json
from .mining_similarity import CHEBI, matching_reactions, normalized_reaction, pack_fingerprints, reaction_retrieval
from .reactions import load_catalog
from .sources import ROOT, digest, rhea_search_job, write_json


BASE = "https://ftp.expasy.org/databases/rhea/tsv/"
CATALOGUE = "rhea-reactions.tsv"
DIRECTIONS = "rhea-directions.tsv"
STRUCTURES = "rhea-chebi-smiles.tsv"
EC = "rhea2ec.tsv"
PROTEINS = "rhea2uniprot_sprot.tsv"
SOURCES = {CATALOGUE: rhea_search_job(CATALOGUE)[1][0],
           **{name: BASE + name for name in (DIRECTIONS, STRUCTURES, EC, PROTEINS)}}
ESTER = Chem.MolFromSmarts("[CX3](=[OX1])[OX2][#6]")
ACID = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,O-]")
ALCOHOL = Chem.MolFromSmarts("[CX4][OX2H1]")
LACTONE = Chem.MolFromSmarts("[CX3;R](=[OX1])[OX2;R]")
UNCHARGER = rdMolStandardize.Uncharger()
LEGACY_SCOPE = "carbohydrate_and_short_chain_aliphatic_ester_hydrolysis"
SCOPE = "industrial_hydrolysis_and_commodity_sugar_isomerization"


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def fetch_sources(work):
    work.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.items():
        path = work / name
        if path.is_file() and path.with_suffix(".tsv.meta.json").is_file():
            if provenance(path).get("url") != url:
                raise ValueError(f"Unexpected source for {name}")
            continue
        data, headers = pull(url)
        path.write_bytes(data)
        write_json(path.with_suffix(".tsv.meta.json"), {
            "url": url, "sha256": digest(path), "bytes": len(data),
            "retrieved_utc": now(), "last_modified": headers.get("Last-Modified"),
        })


def tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def side_participants(slots):
    result = []
    for count, names in slots:
        ids = [int(match[1]) for term in names if (match := CHEBI.fullmatch(term))]
        if len(ids) != 1 or count < 1 or int(count) != count:
            return None
        result.append((ids[0], int(count)))
    return result


@lru_cache(maxsize=8192)
def molecule(smiles):
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles)


def glycan_component(mol, carbon, oxygen):
    rings = mol.GetRingInfo().AtomRings()
    return (carbon >= 4 and oxygen >= 3 and carbon <= 2 * oxygen
            and all(not atom.GetIsAromatic() for atom in mol.GetAtoms())
            and all(len(ring) in (5, 6) and sum(mol.GetAtomWithIdx(atom).GetAtomicNum() == 8
                                                 for atom in ring) == 1 for ring in rings)
            and len(set().union(*map(set, rings))) == sum(map(len, rings)))


def component(smiles):
    mol = molecule(smiles)
    if mol is None:
        return None
    elements = Counter(atom.GetAtomicNum() for atom in mol.GetAtoms() if atom.GetAtomicNum() != 1)
    if not elements or elements.keys() - {6, 8} or not elements[6]:
        return None
    return mol, elements[6], elements[8]


def classify_hydrolysis(left, right):
    """Match concrete carbohydrate or short aliphatic ester hydrolyses in water-consuming direction."""
    if left.count("O") <= right.count("O"):
        return None
    substrate = [term for term in left if term not in {"O", "[H+]"}]
    products = [term for term in right if term not in {"O", "[H+]"}]
    if len(substrate) != 1 or not products:
        return None
    items = [component(term) for term in substrate + products]
    if any(item is None for item in items):
        return None
    if sum(c for _, c, _ in items[1:]) != items[0][1]:
        return None
    def sugar_product(item):
        mol, carbon, oxygen = item
        return glycan_component(*item) or (carbon <= 6 and oxygen == 1 and not mol.GetRingInfo().NumRings()
                                           and mol.HasSubstructMatch(ALCOHOL))

    if (len(products) >= 2 and items[0][0].GetRingInfo().NumRings() and glycan_component(*items[0])
            and all(sugar_product(item) for item in items[1:])
            and all(c < items[0][1] for _, c, _ in items[1:])):
        return "carbohydrate"
    if len(items) == 2:
        (original, carbon, oxygen), (product, _, product_oxygen) = items
        if (3 <= carbon <= 8 and 2 <= oxygen <= 6 and product_oxygen == oxygen + 1
                and original.GetRingInfo().NumRings() == 1 and original.HasSubstructMatch(LACTONE)
                and not product.GetRingInfo().NumRings() and product.HasSubstructMatch(ACID)
                and product.HasSubstructMatch(ALCOHOL)):
            return "aliphatic_lactone"
    if (len(items) == 3 and max(c for _, c, _ in items) <= 12
            and all(not mol.GetRingInfo().NumRings() and not any(atom.GetIsAromatic() for atom in mol.GetAtoms())
                    for mol, _, _ in items)
            and items[0][2] == 2 and items[0][0].HasSubstructMatch(ESTER)
            and sorted(o for _, _, o in items[1:]) == [1, 2]
            and any(o == 2 and mol.HasSubstructMatch(ACID) for mol, _, o in items[1:])
            and any(o == 1 and mol.HasSubstructMatch(ALCOHOL) for mol, _, o in items[1:])):
        return "short_chain_ester"
    return None


def chemical_sides(slots, structures):
    participants = tuple(side_participants(side) for side in slots)
    if None in participants:
        return None, "missing_unique_chebi_or_stoichiometry"
    first, second = (sum(coefficient for id_, coefficient in side if id_ == 15377) for side in participants)
    values = [[], []]
    missing = set()
    for records, side in zip(participants, values, strict=True):
        for id_, coefficient in records:
            canonical = canonical_molecule(structures.get(id_))
            if canonical is None:
                missing.add(f"CHEBI:{id_}")
            else:
                side.extend(canonical[0].split(".") * coefficient)
    if missing:
        return None, {"reason": "missing_or_generic_structure", "participants": sorted(missing)}
    sign = "RL" if second > first else "LR"
    left, right = values if sign == "LR" else values[::-1]
    return (left, right, sign), None


def commodity_sugar_isomerization(left, right):
    """Structural gate for common five- and six-carbon sugar interconversion."""
    if len(left) != 1 or len(right) != 1 or left == right:
        return False
    substrates = [component(value) for value in (left[0], right[0])]
    if any(item is None for item in substrates):
        return False
    for mol, carbon, oxygen in substrates:
        if (carbon not in (5, 6) or oxygen != carbon or not glycan_component(mol, carbon, oxygen)
                or Chem.GetFormalCharge(mol) != 0 or mol.GetRingInfo().NumRings() > 1):
            return False
        hydrogen = sum(atom.GetTotalNumHs() for atom in mol.GetAtoms())
        if hydrogen != 2 * carbon:
            return False
    return substrates[0][1:] == substrates[1][1:]


def fingerprint_smiles(left, right, family):
    """Normalize paired ester-hydrolysis carboxylate and hydron without changing stereo."""
    sides = [list(left), list(right)]
    if family in {"short_chain_ester", "aliphatic_lactone"}:
        for side in sides:
            for position, smiles in enumerate(side):
                if "[H+]" not in side or smiles == "[H+]":
                    continue
                mol = molecule(smiles)
                if Chem.GetFormalCharge(mol) == -1 and mol.HasSubstructMatch(ACID):
                    neutral = UNCHARGER.uncharge(mol)
                    if Chem.GetFormalCharge(neutral) == 0:
                        side[position] = Chem.MolToSmiles(neutral, isomericSmiles=True)
                        side.remove("[H+]")
                        break
    return ">>".join(".".join(sorted(side)) for side in sides)


def source_links(path, identifiers):
    links = defaultdict(lambda: defaultdict(set))
    for row in tsv(path):
        master = int(row["MASTER_ID"])
        if master in identifiers:
            links[master][row["ID"]].add(row["DIRECTION"])
    return links


def build_index(work):
    started = perf_counter()
    sources = {name: provenance(work / name) for name in SOURCES}
    archive_dates = {sources[name].get("last_modified") for name in SOURCES if name != CATALOGUE}
    if len(archive_dates) != 1 or None in archive_dates:
        raise ValueError("Rhea archive files lack a consistent release timestamp")
    catalog = load_catalog(work / CATALOGUE, sources[CATALOGUE]["sha256"])
    inventory = [int(row["Reaction identifier"].removeprefix("RHEA:")) for row in tsv(work / CATALOGUE)]
    directions = {int(row["RHEA_ID_MASTER"]): {sign: int(row[f"RHEA_ID_{sign}"]) for sign in ("LR", "RL", "BI")}
                  for row in tsv(work / DIRECTIONS)}
    if len(inventory) != len(set(inventory)):
        raise ValueError("Duplicate master reaction in official Rhea inventory")
    filename = work / STRUCTURES
    with filename.open(encoding="utf-8-sig", newline="") as handle:
        structures = {int(identifier.removeprefix("CHEBI:")): smiles
                      for identifier, smiles in csv.reader(handle, delimiter="\t")}
    dispositions = {}
    usable_structures = 0
    reactions = []
    for master in sorted(inventory):
        if master not in catalog or master not in directions:
            dispositions[master] = {"reason": "missing_parsed_reaction_or_directions"}
            continue
        equation, ec, left_slots, right_slots = catalog[master]
        sides, unavailable = chemical_sides((left_slots, right_slots), structures)
        if unavailable:
            dispositions[master] = unavailable if isinstance(unavailable, dict) else {"reason": unavailable}
            continue
        left, right, sign = sides
        if sorted(left) == sorted(right):
            dispositions[master] = {"reason": "identical_standardized_sides", "complete_structure": True}
            usable_structures += 1
            continue
        usable_structures += 1
        family = classify_hydrolysis(left, right)
        if (family is None and re.search(r"\bEC:5\.3\.1\.\d+", ec)
                and commodity_sugar_isomerization(left, right)):
            family = "commodity_sugar_isomerization"
        if family is None:
            dispositions[master] = {"reason": "no_net_water" if left.count("O") == right.count("O") else
                                   "outside_industrial_reaction_scope", "complete_structure": True}
            continue
        ids = directions[master]
        orientations = [(left, right, sign)]
        if family == "commodity_sugar_isomerization":
            orientations.append((right, left, "RL"))
        staged = []
        try:
            for first, second, direction in orientations:
                smiles, blocks = normalized_reaction(fingerprint_smiles(first, second, family))
                staged.append({
                    "master": master, "rhea": ids[direction], "direction": direction, "bidirectional": ids["BI"],
                    "opposite": ids["RL" if direction == "LR" else "LR"], "equation": equation,
                    "source_reaction_smiles": ">>".join(".".join(sorted(side)) for side in (first, second)),
                    "reaction_smiles": smiles, "family": family,
                    "ec_in_equation": sorted(set(re.findall(r"EC:([\d.-]+)", ec))),
                    "source": f"https://www.rhea-db.org/rhea/{ids[direction]}", **pack_fingerprints(blocks),
                })
        except ValueError as exc:
            dispositions[master] = {"reason": "fingerprint_unavailable", "detail": str(exc), "complete_structure": True}
            continue
        reactions.extend(staged)
        dispositions[master] = {"reason": "fingerprinted", "rhea": ids[sign], "family": family, "complete_structure": True}
    indexed = {item["master"] for item in reactions}
    protein_links = source_links(work / PROTEINS, indexed)
    ec_links = source_links(work / EC, indexed)
    for row in reactions:
        master, sign = row["master"], row["direction"]
        opposite = "RL" if sign == "LR" else "LR"
        row["ec_cross_references"] = [{"ec": code, "direction_codes": sorted(codes)}
                                      for code, codes in sorted(ec_links[master].items())]
        row["ec"] = sorted(set(row["ec_in_equation"]) | ec_links[master].keys())
        row["protein_annotations"] = [
            {"accession": accession, "direction_codes": sorted(codes),
             "direction_support": "explicit" if codes & {sign, "BI"} else
                                  "opposite_only" if opposite in codes else "unspecified"}
            for accession, codes in sorted(protein_links[master].items())
        ]
    coverage = {
        "catalogue_masters": len(inventory), "direction_table_masters": len(directions),
        "catalogue_missing_in_directions": len(set(inventory) - directions.keys()),
        "directions_missing_in_catalogue": len(directions.keys() - set(inventory)),
        "released_chebi_structures": len(structures),
        "masters_with_standardizable_participants": usable_structures,
        "indexed_masters": len(indexed),
        "indexed_directed_records": len(reactions),
        "by_disposition": dict(Counter(reason["reason"] for reason in dispositions.values())),
        "indexed_by_family": dict(Counter(row["family"] for row in reactions)),
        "indexed_with_ec": sum(bool(row["ec"]) for row in reactions),
        "indexed_with_protein_annotation": sum(bool(row["protein_annotations"]) for row in reactions),
    }
    return {"schema": 2, "scope": SCOPE, "rules_version": 3,
            "built_at_utc": now(), "build_seconds": perf_counter() - started,
            "tools": {name: version(name) for name in ("drfp", "rdkit")},
            "source_files": sources, "coverage": coverage, "reactions": reactions}, dispositions


def resolve_query(index, query):
    if index["schema"] != 2 or index["scope"] not in {SCOPE, LEGACY_SCOPE}:
        raise ValueError("Unsupported index scope")
    match = re.fullmatch(r"(?:RHEA:)?(\d+)", query.strip(), flags=re.I)
    found, reoriented = None, False
    if match:
        identifier = int(match[1])
        exact = next((rec for rec in index["reactions"] if identifier == rec["rhea"]), None)
        found = exact or next((rec for rec in index["reactions"] if identifier in
                               {rec["master"], rec["opposite"], rec["bidirectional"]}), None)
        if found is None:
            raise ValueError("Rhea reaction is outside the verified industrial chemistry index")
        smiles = found["reaction_smiles"]
        source_smiles = found.get("source_reaction_smiles", smiles)
        reoriented = identifier != found["rhea"]
    else:
        smiles, _ = normalized_reaction(query)
        left, right = (part.split(".") for part in smiles.split(">>"))
        if left.count("O") < right.count("O"):
            reoriented = True
            left, right = right, left
            smiles = f"{'.'.join(left)}>>{'.'.join(right)}"
        family = classify_hydrolysis(left, right)
        if family is None and index["scope"] == SCOPE and commodity_sugar_isomerization(left, right):
            family = "commodity_sugar_isomerization"
        if family is None:
            raise ValueError("Reaction is outside the verified industrial chemistry index")
        source_smiles = smiles
        smiles = fingerprint_smiles(left, right, family)
        same_reactions = [rec for rec in index["reactions"] if rec["reaction_smiles"] == smiles]
        found = same_reactions[0] if len(same_reactions) == 1 else None
    if found:
        source_smiles = found.get("source_reaction_smiles", source_smiles)
    return {"record": found, "reaction_smiles": smiles, "source_reaction_smiles": source_smiles,
            "hydrolysis_orientation_applied": reoriented}


def query_index(index, query, minimum):
    if not 0 <= minimum <= 1:
        raise ValueError("DRFP threshold must be between 0 and 1")
    started = perf_counter()
    resolved = resolve_query(index, query)
    record, smiles = resolved["record"], resolved["reaction_smiles"]
    master = record["master"] if record else None
    matches = matching_reactions({"master": master, "reaction_smiles": smiles}, index, minimum)
    associations = {}
    for row in matches:
        archived = row.pop("protein_annotations")
        row["proteins"] = []
        for entry in archived:
            if entry["direction_support"] == "opposite_only":
                continue
            accession = entry["accession"]
            url = f"https://www.uniprot.org/uniprotkb/{accession}/entry"
            evidence = {**entry, "protein_url": url, "association_evidence": "rhea_uniprot_swissprot_cross_reference",
                        "experimental_support": "not_evaluated"}
            row["proteins"].append(evidence)
            associations.setdefault(accession, {"accession": accession, "protein_url": url, "reaction_evidence": []})
            associations[accession]["reaction_evidence"].append({
                "rhea": row["rhea"], "rhea_source": row["source"], "ec": row["ec"],
                "drfp_tanimoto": row["drfp_tanimoto"], **evidence,
            })
        row["annotation_count"] = len(row["proteins"])
    matches.sort(key=lambda row: (-row["drfp_tanimoto"], row["rhea"]))
    return {"input": query, "query_smiles": smiles,
            "hydrolysis_orientation_applied": resolved["hydrolysis_orientation_applied"],
            "query_rhea_master": master, "query_rhea_direction": record["rhea"] if record else None,
            "index_scope": index["scope"], "searched_master_reactions": len({row["master"] for row in index["reactions"]}),
            "searched_directed_records": len(index["reactions"]),
            "minimum_drfp_tanimoto": minimum, "search_seconds": perf_counter() - started,
            "association_source": index["source_files"][PROTEINS], "ec_source": index["source_files"][EC],
            "matched_reactions": matches, "proteins": list(associations.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    build = sub.add_parser("build")
    build.add_argument("--sources", type=Path, default=ROOT / "data" / "drfp_expansion")
    build.add_argument("--output", type=Path, required=True)
    build.add_argument("--fetch", action="store_true")
    search = sub.add_parser("query")
    search.add_argument("reaction")
    search.add_argument("--index", type=Path, required=True)
    search.add_argument("--output", type=Path, required=True)
    search.add_argument("--minimum", type=float, default=0.30)
    search.add_argument("--live-uniprot", action="store_true",
                        help="Supplement archived associations using paginated UniProtKB annotations.")
    search.add_argument("--cache", type=Path, default=ROOT / "data" / "drfp_expansion" / "uniprot_pages")
    args = parser.parse_args()
    try:
        if args.command == "build":
            if args.fetch:
                fetch_sources(args.sources)
            index, inventory = build_index(args.sources)
            write_json(args.output / "reaction_index.json", index)
            write_json(args.output / "inventory.json", inventory)
            write_json(args.output / "source_receipt.json",
                       {key: val for key, val in index.items() if key != "reactions"} |
                       {"index_sha256": digest(args.output / "reaction_index.json"),
                        "inventory_sha256": digest(args.output / "inventory.json")})
            print(index["coverage"])
        else:
            index = read_json(args.index)
            report = query_index(index, args.reaction, args.minimum)
            report["index_sha256"] = digest(args.index)
            if args.live_uniprot:
                query = {"master": report["query_rhea_master"], "reaction_smiles": report["query_smiles"]}
                report["live_uniprot"] = reaction_retrieval(
                    query, {**index, "complete": True, "excluded": [], "versions": index["tools"]},
                    args.minimum, args.cache)
                for protein in report["live_uniprot"]["candidates"]:
                    for evidence in protein["evidence"]:
                        evidence["association_evidence"] = "uniprotkb_rhea_annotation"
                        evidence["experimental_support"] = (
                            "cited_for_source_reaction" if any(
                                annotation["experimental_pubmed_for_source_reaction"]
                                for annotation in evidence["catalytic_annotations"])
                            else "no_direct_pubmed_in_matching_annotation")
            write_json(args.output, report)
            print(f'{len(report["matched_reactions"])} similar reactions, {len(report["proteins"])} annotated proteins')
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
