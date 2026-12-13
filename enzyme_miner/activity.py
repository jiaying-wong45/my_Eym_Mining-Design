"""Resolve reaction-side chemistry for the local turnover-number model."""

import hashlib
import json
import re
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from html import unescape
from urllib.parse import quote

from .chemistry import structure_evidence
from .pipeline import read_json, verified_snapshot
from .reactions import ReactionCatalogUnavailable, equation_parts, load_catalog, verified_catalog
from .sources import QUERY_ONLY, RAW, fetch

CHEBI_ID = re.compile(r"chebi:(\d+)", re.I)
CHEBI_API = "https://www.ebi.ac.uk/chebi/backend/api/public/compound"
PUBCHEM_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name"
COMMON_REACTANT_IDS = {"h2o": 15377, "water": 15377, "o2": 15379, "oxygen": 15379, "dioxygen": 15379}


def compound_ids(slot):
    return {int(match[1]) for value in slot if (match := CHEBI_ID.fullmatch(value))}


@lru_cache(maxsize=2)
def compound_index(path, checksum):
    index = defaultdict(set)
    for _, _, left, right in load_catalog(path, checksum).values():
        for _, slot in left + right:
            ids = compound_ids(slot)
            for name in slot:
                index[name].update(ids)
    return index


def resolve_reactants(step):
    if "activity_reactants" in step:
        return [(f"ChEBI:{identifier}", identifier) for identifier in step["activity_reactants"]]
    reactants, _, _ = equation_parts(step["equation"])
    path = RAW / step.get("rhea_snapshot", "rhea-reactions.tsv")
    metadata = read_json(path.with_name(path.name + ".meta.json"), {})
    checksum = metadata.get("sha256")
    catalog = load_catalog(path, checksum) if path.is_file() and checksum else {}
    known_slots = [
        slot for identifier in step["rhea"] if identifier in catalog
        for _, slot in catalog[identifier][2] + catalog[identifier][3]
    ]
    index = compound_index(path, checksum) if catalog else {}
    compounds = []
    for _, name in reactants:
        explicit = CHEBI_ID.fullmatch(name)
        if not explicit and name in COMMON_REACTANT_IDS:
            compounds.append((name, COMMON_REACTANT_IDS[name]))
            continue
        ids = {int(explicit[1])} if explicit else set().union(*(compound_ids(slot) for slot in known_slots if name in slot))
        ids = ids or index.get(name, set())
        compounds.append((name, next(iter(ids)) if len(ids) == 1 else None))
    return compounds


def chebi_snapshot(identifier, sync):
    path = RAW / f"chebi_{identifier}.json"
    url = f"{CHEBI_API}/{identifier}/"
    doc = verified_snapshot(path)
    if doc is None and sync == QUERY_ONLY:
        from .compatibility.inputs import pull_interactive

        try:
            doc = json.loads(pull_interactive(url, "application/json")[0])
        except (OSError, ValueError):
            return None
    elif doc is None and sync:
        fetch(path.name, [url], "ChEBI public data", timeout=15)
        doc = verified_snapshot(path)
    if not isinstance(doc, dict) or doc.get("chebi_accession") != f"CHEBI:{identifier}":
        return None
    return doc


def chemical_record(identifier, sync):
    doc = chebi_snapshot(identifier, sync)
    if doc is None:
        return None
    structure = doc.get("default_structure") or {}
    smiles = structure.get("smiles")
    if structure.get("is_r_group") or not (evidence := structure_evidence(smiles)):
        return None
    name = unescape(re.sub(r"<[^>]*>", "", doc["name"]))
    formula = (doc.get("chemical_data") or {}).get("formula") or ""
    formula = unescape(re.sub(r"<[^>]*>", "", formula))
    return {
        "name": name, "chebi": doc["chebi_accession"], "smiles": smiles, "source": f"{CHEBI_API}/{identifier}/",
        "chemical_structure": evidence,
        "variable_polymer": bool(re.search(r"\)\s*[nm](?![a-z])", formula)),
    }


def pubchem_reactant(name, sync):
    if not name.isascii() or not 0 < len(name) <= 128 or CHEBI_ID.fullmatch(name):
        return None
    key = hashlib.sha256(name.encode("utf-8")).hexdigest()[:20]
    path = RAW / f"pubchem_reactant_{key}.json"
    url = f"{PUBCHEM_API}/{quote(name, safe='')}/property/Title,SMILES,InChIKey/JSON?name_type=complete"
    data = verified_snapshot(path)
    if data is None and sync == QUERY_ONLY:
        from .compatibility.inputs import pull_interactive

        try:
            data = json.loads(pull_interactive(url, "application/json")[0])
        except (OSError, ValueError):
            return None
    elif data is None and sync:
        fetch(path.name, [url], "PubChem public compound identifiers and structures", timeout=12)
        data = verified_snapshot(path)
    if not isinstance(data, dict):
        return None
    records = data.get("PropertyTable", {}).get("Properties", [])
    if len(records) != 1:
        return None
    record = records[0]
    cid, smiles = record.get("CID"), record.get("SMILES")
    stereo_requested = re.search(r"\(\d*[rs]\)|\b[dl]-", name, re.I)
    if not isinstance(cid, int) or not (evidence := structure_evidence(smiles)):
        return None
    if stereo_requested and not evidence["stereochemistry_specified"]:
        return None
    return {"name": record.get("Title") or name, "pubchem_cid": cid, "smiles": smiles,
            "source": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}", "chemical_structure": evidence}


def chemistry_name(name):
    if name == "pi":
        return "phosphate"
    # The position and the number of phosphates must be preserved.
    phos = re.fullmatch(r"(\((?:\d*[rs])\)-)?(.+?)[ -](\d+)[ -]((?:di|tri)?)phosphate", name)
    return f"{phos[1] or ''}{phos[3]}-{phos[4]}phospho{phos[2]}" if phos else name


def chemistry_side(terms, slots):
    matched = []
    positions = set()
    for count, name in terms:
        key = chemistry_name(name)
        exact, relaxed = [], []
        for position, (_, aliases) in enumerate(slots):
            if position in positions:
                continue
            keys = {chemistry_name(alias) for alias in aliases}
            if key in keys:
                exact.append(position)
            elif any(re.sub(r"^\((?:\d*[rs])\)-", "", alias) == key for alias in keys):
                relaxed.append(position)
        compatible = exact or relaxed
        if len(compatible) != 1:
            return None
        position, = compatible
        positions.add(position)
        ratio = Fraction(count, slots[position][0])
        matched.append((ratio, compound_ids(slots[position][1])))
    if any(position not in positions and "h(+)" not in aliases for position, (_, aliases) in enumerate(slots)):
        return None
    return matched


def reaction_structures(step, reactants, missing):
    if "activity_reactants" in step:
        return {}
    try:
        source = step["equation"] if step.get("rhea") else step.get("input_equation") or step["equation"]
        left, _, right = equation_parts(source)
        current, _, _ = equation_parts(step["equation"])
        if len(left) != len(current) or any(
            count != base or (term != value and not CHEBI_ID.fullmatch(value))
            for (count, term), (base, value) in zip(left, current, strict=True)
        ):
            return {}
        catalog = verified_catalog()
    except (ValueError, ReactionCatalogUnavailable):
        return {}
    found = defaultdict(set)
    for rhea_id, (_, _, a, b) in catalog.items():
        if step.get("rhea") and rhea_id not in step["rhea"]:
            continue
        for reference_left, reference_right in ((a, b), (b, a)):
            lhs = chemistry_side(left, reference_left)
            if lhs is None or (rhs := chemistry_side(right, reference_right)) is None:
                continue
            if len({ratio for ratio, _ in lhs + rhs}) != 1:
                continue
            for index in missing:
                name, identifier = reactants[index]
                input_name = left[index][1]
                if name != input_name and not (identifier is not None and CHEBI_ID.fullmatch(name)):
                    continue
                ids = lhs[index][1]
                found[index].add((rhea_id, next(iter(ids)) if len(ids) == 1 else None))
    return {index: next(iter(matches)) for index, matches in found.items() if len(matches) == 1}


def activity_context(step, stages, sync):
    reactants = resolve_reactants(step)
    if participants := step.get("rhea_participants"):
        ids = {row["name"]: row["chebi"] for row in participants[0] if row.get("chebi") and row.get("name")}
        reactants = [(name, ids.get(name, identifier)) for name, identifier in reactants]
    records = [chemical_record(identifier, sync) if identifier is not None else pubchem_reactant(name, sync)
               for name, identifier in reactants]
    missing = [index for index, record in enumerate(records) if record is None]
    if missing:
        exact_context = reaction_structures(step, reactants, missing)
        for index, (rhea_id, identifier) in exact_context.items():
            if identifier is not None and (record := chemical_record(identifier, sync)):
                records[index] = {**record, "reference_reaction": f"https://www.rhea-db.org/rhea/{rhea_id}"}
        for index in missing:
            name, identifier = reactants[index]
            alias = chemistry_name(name)
            if records[index] is None and identifier is None and alias != name:
                records[index] = pubchem_reactant(alias, sync)
    compounds = []
    issues = []
    for index, ((name, identifier), record) in enumerate(zip(reactants, records, strict=True)):
        if record is None:
            issues.append({"name": name, "reason": "missing_structure", "position": index,
                           "chebi": f"CHEBI:{identifier}" if identifier is not None else None})
        elif record.get("variable_polymer"):
            issues.append({"name": record["name"], "reason": "variable_polymer", "position": index})
        else:
            compounds.append({**record, "position": index})
    conditions = stages.get(str(step["stage"]), {})
    return {
        "reactants": compounds, "missing_reactants": [issue["name"] for issue in issues],
        "reactant_issues": issues,
        "substrate": ".".join(row["smiles"] for row in compounds) if not issues else "",
        "conditions": [conditions.get("temperature_C"), conditions.get("pH")],
    }


def activity_missing_message(context, equation=""):
    if not context:
        return "本步未取得活性模型所需的反应物输入"
    issues = context.get("reactant_issues")
    if issues is None:
        # Older runs stored the names only. Recover a variable polymer from the recorded equation.
        missing = context.get("missing_reactants", ())
        polymer = False
        if len(missing) == 1 and equation:
            try:
                reactants, _, _ = equation_parts(equation)
            except ValueError:
                reactants = ()
            polymer = any(re.search(r"\]\s*\([nm]\)", name) for _, name in reactants)
        reason = "variable_polymer" if polymer else "missing_structure"
        issues = [{"name": name, "reason": reason} for name in missing]
    messages = []
    for issue in issues:
        name = issue["name"]
        if issue["reason"] == "variable_polymer":
            messages.append(f"底物 {name} 是链长不固定的聚合物，活性模型需要确定的完整底物结构")
        else:
            messages.append(f"未取得反应物 {name} 可供活性模型使用的化学结构")
    return "。".join(messages) or "本步缺少可供活性模型编码的化学结构"
