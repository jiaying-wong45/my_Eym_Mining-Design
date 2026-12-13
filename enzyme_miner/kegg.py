"""Match Rhea misses against on-demand KEGG compound and reaction records."""

import hashlib
import re
from collections import defaultdict
from pathlib import Path
from threading import Lock
from time import monotonic, sleep
from urllib.parse import quote

from .compound_names import microspecies_index
from .pipeline import read_json
from .reactions import BOTH, ReactionNotFound, direction_groups, equation_parts, find_reaction, match_side, normalize
from .sources import QUERY_ONLY, RAW, digest, fetch

API = "https://rest.kegg.jp/"
COMPOUND = re.compile(r"(?:cpd:)?(C\d{5})")
REACTION = re.compile(r"(?:rn:)?(R\d{5})")
CHEBI = re.compile(r"chebi:(\d+)")
COMMON_COMPOUNDS = {
    "water": "C00001", "h2o": "C00001", "oxygen": "C00007", "o2": "C00007",
    "carbon dioxide": "C00011", "co2": "C00011", "ammonia": "C00014", "nh3": "C00014",
    "hydrogen peroxide": "C00027", "h2o2": "C00027",
}
EVIDENCE = read_json(Path(__file__).with_name("kegg_evidence.json"), {})
REQUEST_LOCK = Lock()
last_request = 0.0


def cached_text(path, url):
    try:
        metadata = read_json(path.with_name(path.name + ".meta.json"), {})
        if (metadata.get("requested_url") == url and path.stat().st_size <= 2_000_000
                and metadata.get("sha256") == digest(path)):
            text = path.read_text(encoding="utf-8")
            return "" if text.lstrip().startswith("<") else text
    except (OSError, ValueError, AttributeError):
        pass
    return ""


def snapshot(query, sync):
    global last_request
    url = API + query
    key = hashlib.sha256(url.encode()).hexdigest()[:20]
    path = RAW / f"kegg_{key}.txt"
    content = cached_text(path, url)
    if content or not sync:
        return content
    with REQUEST_LOCK:
        if content := cached_text(path, url):
            return content
        sleep(max(0, last_request + 0.35 - monotonic()))
        last_request = monotonic()
        if sync == QUERY_ONLY:
            from .compatibility.inputs import pull_interactive

            try:
                body, _ = pull_interactive(url, "text/plain")
                text = body.decode("utf-8")
                return "" if text.lstrip().startswith("<") else text
            except (OSError, ValueError):
                return ""
        fetch(path.name, [url], "KEGG API, for academic use", refresh=path.is_file(), timeout=12)
        return cached_text(path, url)


def pairs(data):
    for line in data.splitlines():
        first, separator, second = line.partition("\t")
        if separator:
            yield first, second


def compound_codes(terms, sync):
    codes = {term: {COMMON_COMPOUNDS[term]} if term in COMMON_COMPOUNDS else set() for term in terms}
    chemical_terms = {int(match[1]): term for term in terms if (match := CHEBI.fullmatch(term))}
    if chemical_terms:
        aliases = defaultdict(set)
        for identifier, term in chemical_terms.items():
            aliases[identifier].add(term)
        for identifier, canonical in microspecies_index(sync).items():
            if canonical in chemical_terms:
                aliases[identifier].add(chemical_terms[canonical])
        identifiers = sorted(aliases)
        for start in range(0, len(identifiers), 10):
            batch = identifiers[start:start + 10]
            query = "conv/compound/" + "+".join(f"chebi:{identifier}" for identifier in batch)
            for source, target in pairs(snapshot(query, sync)):
                if (reference := CHEBI.fullmatch(source)) and (code := COMPOUND.fullmatch(target)):
                    for term in aliases.get(int(reference[1]), ()):
                        codes[term].add(code[1])
    for term in sorted(codes):
        values = codes[term]
        if values or CHEBI.fullmatch(term) or not 0 < len(term) <= 180:
            continue
        for identifier, names in pairs(snapshot("find/compound/" + quote(term, safe=""), sync)):
            if (code := COMPOUND.fullmatch(identifier)) and term in {normalize(name) for name in names.split(";")}:
                values.add(code[1])
    return codes


def linked_reactions(codes, sync):
    compounds = sorted(set().union(*codes.values()))
    linked = defaultdict(set)
    for start in range(0, len(compounds), 10):
        batch = compounds[start:start + 10]
        content = snapshot("link/reaction/" + "+".join(batch), sync)
        if not content and len(batch) > 1:
            content = "\n".join(snapshot("link/reaction/" + code, sync) for code in batch)
        for source, target in pairs(content):
            if (code := COMPOUND.fullmatch(source)) and (reaction := REACTION.fullmatch(target)) and code[1] in batch:
                linked[code[1]].add(reaction[1])
    if not linked:
        return None
    return set.intersection(*(set().union(*(linked[code] for code in values)) for values in codes.values()))


def reaction_records(identifiers, sync):
    for start in range(0, len(identifiers), 10):
        batch = identifiers[start:start + 10]
        content = snapshot("get/" + "+".join(batch), sync)
        if not content and len(batch) > 1:
            content = "\n".join(snapshot("get/" + identifier, sync) for identifier in batch)
        for block in content.split("///"):
            fields = {}
            field = ""
            for line in block.splitlines():
                if key := line[:12].strip():
                    field = key
                if field and (value := line[12:].strip()):
                    fields[field] = f"{fields[field]} {value}" if field in fields else value
            entry = fields.get("ENTRY", "").split()
            if entry and (identifier := entry[0]) in batch:
                yield identifier, fields


def match_reaction(equation, sync):
    try:
        left, _, right = equation_parts(equation)
    except ValueError:
        return None, "invalid_equation"
    codes = compound_codes({name for _, name in [*left, *right]}, sync)
    if not codes or not all(codes.values()):
        return None, "compound_unresolved"
    common = set(COMMON_COMPOUNDS.values())
    anchors = {term: values for term, values in codes.items() if values.isdisjoint(common)}
    linked = linked_reactions(anchors or codes, sync)
    if linked is None:
        return None, "source_unavailable" if sync else "not_cached"
    matches = []
    for identifier, fields in reaction_records(sorted(linked), sync):
        try:
            reactants, _, products = equation_parts(fields.get("EQUATION", ""))
        except ValueError:
            continue
        reference_left, reference_right = (
            [(count, {term for term, values in codes.items() if code.upper() in values}) for count, code in side]
            for side in (reactants, products)
        )
        a, b = match_side(left, reference_left), match_side(right, reference_right)
        if a is not None and b is not None and len(set(a[0] + b[0])) == 1:
            matches.append((len(a[1]) + len(b[1]), identifier, fields))
    if not matches:
        return None, "no_match"
    missing = min(item[0] for item in matches)
    best = [item for item in matches if item[0] == missing]
    if len(best) != 1:
        return None, "ambiguous"
    _, identifier, fields = best[0]
    ecs = [value for value in fields.get("ENZYME", "").split() if re.fullmatch(r"\d+\.\d+\.\d+\.\d+", value)]
    evidence = EVIDENCE.get(identifier, {})
    chemical = evidence.get("chemical_source")
    if not ecs and not chemical:
        return None, "no_catalyst_evidence"
    return {"kegg_id": identifier, "kegg_url": f"https://www.kegg.jp/entry/{identifier}",
            "kegg_equation": fields.get("DEFINITION", fields["EQUATION"]),
            "ec": ecs, "lookup": ecs, "role": "chemical" if chemical else "core", **evidence}, "ok"


def reaction_confirmation(equation):
    """Offer a documented Rhea parent after matching a specific KEGG equation."""
    try:
        left, arrow, right = equation_parts(equation)
    except ValueError:
        return []
    choices = []
    for kegg_id, evidence in EVIDENCE.items():
        if not (link := evidence.get("confirmation")):
            continue
        aliases = link["participant_aliases"]
        query = [sorted((count, aliases.get(term, term)) for count, term in side) for side in (left, right)]
        reactants, _, products = equation_parts(link["equation"])
        expected = [sorted(reactants), sorted(products)]
        if query not in (expected, expected[::-1]):
            continue
        path = RAW / "rhea-directions.tsv"
        groups, directions = direction_groups(path, path.stat().st_mtime_ns if path.is_file() else None)
        forward = directions.get(link["parent_rhea_forward"])
        if forward is None or forward[1] == 2:
            continue
        master, direction = forward
        selected_direction = 2 if arrow in BOTH else 1 - direction if query != expected else direction
        rhea_id = master if arrow == "=" else groups[master][selected_direction]
        try:
            _, (reaction,), _ = find_reaction(f"RHEA:{rhea_id}")
        except ReactionNotFound:
            continue
        choices.append({"rhea_id": rhea_id, "record": reaction, "requires_confirmation": True,
                        "confirmation_scope": "generic_rhea", "kegg_id": kegg_id,
                        "specific_equation": link["equation"], "kegg_url": f"https://www.kegg.jp/entry/{kegg_id}",
                        "parent_kegg_url": f"https://www.kegg.jp/entry/{link['parent_kegg']}"})
    return choices


def recover_reactions(steps, sync, record):
    for step in steps:
        if not (step.get("seed_recoverable") and step.get("resolution_error")):
            continue
        match, status = match_reaction(step["equation"], sync)
        record("lookup_kegg_reaction", status, step=step["id"], kegg=match["kegg_id"] if match else None)
        if not match:
            continue
        step["reaction_lookup_note"] = step.pop("resolution_error")
        prefix, separator, _ = step["label"].partition(" · ")
        label = f"KEGG:{match['kegg_id']}"
        step.update(match, label=prefix + separator + label if separator else label,
                    source_case=f"seed_kegg_{match['kegg_id']}", source_step="reaction",
                    discovery_method="kegg", seed_recoverable=False)
