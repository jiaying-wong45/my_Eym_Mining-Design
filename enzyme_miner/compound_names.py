"""Resolve compound names and exact aliases to verified public identifiers."""

import csv
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from html import unescape
from time import time
from urllib.parse import urlencode

from .activity import CHEBI_API, CHEBI_ID, chebi_snapshot, chemical_record, compound_ids
from .pipeline import read_json, verified_snapshot
from .reactions import (
    ALIASES, CONFIRMATION_ALIASES, ReactionCatalogUnavailable, benzoic_position_names, components, normalize,
    separate_equations, split_reaction_arrows,
    verified_catalog,
)
from .sources import QUERY_ONLY, RAW, digest, fetch, report_download, rhea_table_job, write_json

WIKIDATA_API = "https://www.wikidata.org/w/api.php"
RHEA_SPARQL = "https://sparql.rhea-db.org/sparql"
CHEBI_SEARCH = "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/"
MICROSPECIES_TABLE = "chebi_pH7_3_mapping.tsv"
CHEBI_URI = re.compile(r"https?://purl\.obolibrary\.org/obo/CHEBI_(\d+)")
CHINESE = re.compile(r"[\u3400-\u9fff]")
CHEBI_NAME_ALIASES = {
    "l-对羟基苯甘氨酸": 31755,
    "l-4-羟基苯甘氨酸": 31755,
    "d-对羟基苯甘氨酸": 57475,
    "d-4-羟基苯甘氨酸": 57475,
    "4-羟基苯基乙醛酸": 58586,
    "对羟基苯乙醛酸": 58586,
    # The intermediate "keto-adipyl-7-ACA" in PMID 18623345 is the ChEBI 15838 acid.
    "α-ketoadipyl-7-aca": 15838,
    "alpha-ketoadipyl-7-aca": 15838,
    "keto-adipyl-7-aca": 15838,
}
MAX_REACTION_FORMS = 64
REACTION_IDENTITY_CACHE_AGE = 14 * 24 * 60 * 60


def identity_snapshot(url, sync, validate, *, accept="application/json", decode=json.loads, max_bytes=512 * 1024):
    """Cache bounded public lookups by source URL after checking the response."""
    key = hashlib.sha256(url.encode()).hexdigest()[:24]
    path = RAW / "reaction_identity" / f"{key}.json"
    cached = None
    try:
        cache = read_json(path, {})
        if cache.get("source") == url and validate(cache.get("data")):
            cached = cache["data"]
            if not sync or time() - path.stat().st_mtime < REACTION_IDENTITY_CACHE_AGE:
                return cached
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    if not sync:
        return cached

    from .compatibility.inputs import pull_interactive

    try:
        body, _ = pull_interactive(url, accept, max_bytes=max_bytes)
        data = decode(body)
    except (OSError, ValueError):
        return cached
    if not validate(data):
        return cached
    try:
        write_json(path, {"source": url, "data": data})
    except OSError:
        pass
    return data


def reaction_chebi_record(identifier, sync):
    accession = f"CHEBI:{identifier}"

    def valid(doc):
        return (isinstance(doc, dict) and isinstance(doc.get("name"), str)
                and doc.get("is_released") is not False
                and CHEBI_ID.fullmatch(doc.get("chebi_accession") or "")
                and (doc["chebi_accession"] == accession or accession in (doc.get("secondary_ids") or ())))

    local = chebi_snapshot(identifier, False)
    if valid(local):
        return local
    return identity_snapshot(f"{CHEBI_API}/{identifier}/", sync, valid)


def rhea_form_descendants(identifier, sync):
    """Look up only ChEBI subclasses that occur as small molecules in Rhea."""
    query = f"""
PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
PREFIX rh: <http://rdf.rhea-db.org/>
PREFIX CHEBI: <http://purl.obolibrary.org/obo/CHEBI_>
SELECT DISTINCT ?form WHERE {{
    ?form rdfs:subClassOf+ CHEBI:{identifier} .
    ?reaction rh:status rh:Approved ; rh:side/rh:contains/rh:compound/rh:chebi ?form .
    FILTER(STRSTARTS(STR(?form), "http://purl.obolibrary.org/obo/CHEBI_"))
}}
LIMIT {MAX_REACTION_FORMS + 1}"""
    url = RHEA_SPARQL + "?" + urlencode({"query": query, "format": "application/sparql-results+json"})

    def valid(doc):
        if not isinstance(doc, dict) or not isinstance(doc.get("results"), dict):
            return False
        rows = doc["results"].get("bindings")
        return isinstance(rows, list) and all(
            isinstance(row, dict) and isinstance(row.get("form"), dict)
            and CHEBI_URI.fullmatch(row["form"].get("value") or "") for row in rows
        )

    data = identity_snapshot(url, sync, valid)
    if data is None:
        return None, url
    return {int(CHEBI_URI.fullmatch(row["form"]["value"])[1]) for row in data["results"]["bindings"]}, url


def reaction_form_options(identifiers, sync, record):
    """Keep exact identities and evidence-backed subtypes distinct for whole-reaction matching."""
    numbers = sorted(set().union(*identifiers.values()))
    if not numbers:
        return {}

    def lookup(number):
        url = f"https://www.ebi.ac.uk/chebi/CHEBI:{number}"
        doc = reaction_chebi_record(number, sync)
        if not doc:
            return {number: {"relationship": "exact", "source": url}}, "source_unavailable" if sync else "not_cached"
        canonical = int(CHEBI_ID.fullmatch(doc["chebi_accession"])[1])
        options = {canonical: {"relationship": "exact", "source": url}}
        structure = doc.get("default_structure") or {}
        if structure.get("smiles") and not structure.get("is_r_group"):
            return options, "ok"
        options[canonical]["search_descendants"] = True
        relation = {"relationship": "is_a", "parent_chebi": canonical, "source": url}
        relations = (doc.get("ontology_relations") or {}).get("incoming_relations") or ()
        for row in relations:
            child = row.get("init_id")
            if row.get("relation_type") == "is a" and row.get("final_id") == canonical and type(child) is int:
                options.setdefault(child, relation)
        descendants, source = rhea_form_descendants(canonical, sync)
        if descendants is not None:
            for child in descendants:
                options.setdefault(child, {**relation, "source": source})
        if len(options) - 1 > MAX_REACTION_FORMS:
            return {canonical: options[canonical]}, "too_broad"
        return options, "source_unavailable" if descendants is None and sync else "ok"

    with ThreadPoolExecutor(max_workers=4) as pool:
        by_number = dict(zip(numbers, pool.map(lookup, numbers), strict=True))
    result = {}
    for name, values in identifiers.items():
        options = {}
        for number in sorted(values):
            forms, status = by_number[number]
            for form, evidence in forms.items():
                if form not in options or evidence["relationship"] == "exact":
                    options[form] = evidence
            if status in {"source_unavailable", "too_broad"}:
                record("lookup_chebi_forms", status, input_name=name, chebi=f"CHEBI:{number}")
        result[name] = options
    return result


def name_snapshot(kind, endpoint, parameters, sync, license_note, *, cache_identity=False):
    query = urlencode(parameters)
    identifier = hashlib.sha256(query.encode()).hexdigest()[:20]
    path = RAW / f"compound_{kind}_{identifier}.json"
    url = f"{endpoint}?{query}"
    data = verified_snapshot(path)
    if data is None and cache_identity:
        field = {"chebi_alias": "results", "rhea_alias": "results", "names": "search", "identifiers": "entities"}[kind]
        return identity_snapshot(url, sync, lambda doc: isinstance(doc, dict) and field in doc and "error" not in doc)
    if data is None and sync == QUERY_ONLY:
        from .compatibility.inputs import pull_interactive

        try:
            data = json.loads(pull_interactive(url, "application/json")[0])
        except (OSError, ValueError):
            return None
    elif data is None and sync:
        receipt = fetch(path.name, [url], license_note, timeout=15)
        report_download(receipt)
        data = verified_snapshot(path)
    return data if isinstance(data, dict) and "error" not in data else None


def wikidata_snapshot(kind, parameters, sync, *, cache_identity=False):
    return name_snapshot(kind, WIKIDATA_API, {**parameters, "format": "json"}, sync,
                         "Wikidata CC0 public identifiers", cache_identity=cache_identity)


def plain_name(name):
    return unescape(re.sub(r"<[^>]*>", "", name))


def review_compound_aliases(submissions, sync):
    """Return official identities for the user to compare with the submitted names."""
    entries = {}
    for name, value in submissions.items():
        match = re.fullmatch(r"(?:CHEBI:\s*)?([1-9][0-9]{0,11})", value.strip(), re.I)
        if match is None:
            raise ValueError(f"「{name}」请填写有效的 ChEBI 编号，例如 CHEBI:15361。")
        number = int(match[1])
        doc = reaction_chebi_record(number, sync)
        if doc is None:
            raise ValueError(f"暂时无法核验「{name}」的 CHEBI:{number}，请检查编号后重试。")
        structure = doc.get("default_structure") or {}
        entries[name] = {"number": int(CHEBI_ID.fullmatch(doc["chebi_accession"])[1]),
                         "name": plain_name(doc["name"]),
                         "specific": bool(structure.get("smiles") and not structure.get("is_r_group"))}
    return entries


@lru_cache(maxsize=2)
def read_microspecies(path, checksum):
    if digest(path) != checksum:
        return {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return {
            int(row["CHEBI"]): int(row["CHEBI_PH7_3"])
            for row in csv.DictReader(handle, delimiter="\t")
            if row["CHEBI"].isdigit() and row["CHEBI_PH7_3"].isdigit()
        }


def microspecies_index(sync):
    path = RAW / MICROSPECIES_TABLE
    meta = path.with_name(path.name + ".meta.json")
    for can_fetch in ((True, False) if sync and sync != QUERY_ONLY else (False,)):
        try:
            metadata = read_json(meta, {})
            if path.is_file() and metadata.get("sha256"):
                if mapping := read_microspecies(path, metadata["sha256"]):
                    return mapping
        except (OSError, ValueError, KeyError):
            pass
        if can_fetch:
            report_download(fetch(*rhea_table_job(path.name), timeout=18))
    return {}


def rhea_alias_records(name, sync, *, cache_identity=False):
    query = f"""
PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
PREFIX owl: <http://www.w3.org/2002/07/owl#>
PREFIX obo: <http://www.geneontology.org/formats/oboInOwl#>
PREFIX up: <http://purl.uniprot.org/core/>
SELECT DISTINCT ?chemical ?label ?alias WHERE {{
    ?chemical (rdfs:label|obo:hasSynonym|obo:hasExactSynonym|up:name) ?alias ; rdfs:label ?label .
    FILTER(LCASE(STR(?alias)) = {json.dumps(name, ensure_ascii=False)})
    FILTER(STRSTARTS(STR(?chemical), "http://purl.obolibrary.org/obo/CHEBI_"))
    FILTER(LANG(?label) = "" || LANGMATCHES(LANG(?label), "en"))
    FILTER NOT EXISTS {{ ?chemical owl:deprecated true }}
}}
LIMIT 21"""
    data = name_snapshot("rhea_alias", RHEA_SPARQL, {
        "query": query, "format": "application/sparql-results+json",
    }, sync, "Rhea and ChEBI CC BY 4.0", cache_identity=cache_identity)
    bindings = (data or {}).get("results", {}).get("bindings")
    if not isinstance(bindings, list):
        return None, "source_unavailable" if sync else "not_cached"
    if len(bindings) > 20:
        return None, "ambiguous"
    names = {}
    for row in bindings:
        identifier = CHEBI_URI.fullmatch(row.get("chemical", {}).get("value", ""))
        alias = row.get("alias", {}).get("value")
        label = row.get("label", {}).get("value")
        if identifier and alias and label and normalize(alias) == name:
            names[int(identifier[1])] = plain_name(label)
    return names, "ok" if names else "no_exact_name"


def chebi_alias_records(name, sync, *, cache_identity=False):
    data = name_snapshot("chebi_alias", CHEBI_SEARCH, {"term": name, "page": 1, "size": 6}, sync,
                         "ChEBI CC BY 4.0", cache_identity=cache_identity)
    results = (data or {}).get("results")
    if not isinstance(results, list):
        return None, "source_unavailable" if sync else "not_cached"
    hits = {}
    for row in results:
        candidate = row.get("_source", {})
        identifier = CHEBI_ID.fullmatch(candidate.get("chebi_accession", ""))
        if identifier and (label := candidate.get("name")):
            hits[int(identifier[1])] = plain_name(label)

    def verify(identifier):
        doc = reaction_chebi_record(identifier, sync) if cache_identity else chebi_snapshot(identifier, sync)
        if doc is None:
            return None
        if doc.get("is_released") is False:
            return False
        primary = [doc["name"], doc.get("ascii_name")]
        if any(normalize(plain_name(value)) == name for value in primary if value):
            return "primary"
        names = []
        for kind in ("SYNONYM", "IUPAC NAME", "UNIPROT NAME"):
            for entry in doc.get("names", {}).get(kind, ()):
                names.extend((entry.get("name"), entry.get("ascii_name")))
        return any(normalize(plain_name(value)) == name for value in names if value)

    with ThreadPoolExecutor(max_workers=3) as pool:
        if cache_identity:
            labels = [identifier for identifier, label in hits.items() if normalize(label) == name]
            if labels:
                verified = list(pool.map(verify, labels))
                if None in verified:
                    return None, "source_unavailable" if sync else "not_cached"
                primary = {identifier: hits[identifier] for identifier, kind in zip(labels, verified, strict=True)
                           if kind == "primary"}
                if primary:
                    return primary, "ok"
        confirmed = dict(zip(hits, pool.map(verify, hits), strict=True))
    if None in confirmed.values():
        return None, "source_unavailable" if sync else "not_cached"
    exact = {identifier: hits[identifier] for identifier, matched in confirmed.items() if matched}
    return exact, "ok" if exact else "no_exact_name"


def wikidata_compound(name, sync, *, candidates=None):
    cache_args = {"cache_identity": True} if candidates is not None else {}
    items = set()
    unavailable = False
    for term in dict.fromkeys((name, *benzoic_position_names(name))):
        result = wikidata_snapshot("names", {
            "action": "wbsearchentities", "search": term, "language": "zh", "uselang": "en", "limit": 10,
        }, sync, **cache_args)
        if result is None or "search" not in result:
            unavailable = True
            continue
        items.update(item["id"] for item in result["search"]
                     if re.fullmatch(r"Q\d+", item.get("id", ""))
                     and normalize(item.get("match", {}).get("text", "")) == name)
    if not items:
        if unavailable:
            return None, "source_unavailable" if sync else "not_cached"
        return None, "no_exact_name"
    details = wikidata_snapshot("identifiers", {
        "action": "wbgetentities", "ids": "|".join(sorted(items)), "props": "claims",
    }, sync, **cache_args)
    if details is None or "entities" not in details:
        return None, "source_unavailable" if sync else "not_cached"
    matches = set()
    for entry in details["entities"].values():
        for claim in entry.get("claims", {}).get("P683", []):
            value = claim.get("mainsnak", {}).get("datavalue", {}).get("value")
            if claim.get("rank") != "deprecated" and isinstance(value, str) and value.isdecimal():
                matches.add(int(value))
    if candidates is not None and matches:
        with ThreadPoolExecutor(max_workers=4) as pool:
            records = list(pool.map(lambda identifier: reaction_chebi_record(identifier, sync), sorted(matches)))
        if any(doc is None for doc in records):
            return None, "unverified_chebi_identifier"
        by_id = {doc["chebi_accession"]: doc for doc in records}
        candidates.update(int(identifier.split(":")[1]) for identifier in by_id)
        if len(by_id) == 1:
            identifier, doc = next(iter(by_id.items()))
            return {"chebi": identifier, "name": plain_name(doc["name"]),
                    "source": f"https://www.ebi.ac.uk/chebi/{identifier}"}, "ok"
        return None, "ambiguous"
    if len(matches) != 1:
        return None, "ambiguous" if matches else "no_chebi_identifier"
    compound = chemical_record(next(iter(matches)), sync)
    if not compound:
        return None, "unverified_chebi_identifier"
    return compound, "ok"


def resolve_compound_name(name, sync, *, microspecies=None, candidates=None):
    name = normalize(name)
    if identifier := CHEBI_NAME_ALIASES.get(name):
        compound = chemical_record(identifier, sync)
        return (compound, "ok") if compound else (None, "unverified_chebi_identifier")
    if CHINESE.search(name):
        cache_args = {"candidates": candidates} if candidates is not None else {}
        compound, status = wikidata_compound(name, sync, **cache_args)
        if compound or status == "ambiguous":
            return compound, status
    if candidates is not None:
        names, status = chebi_alias_records(name, sync, cache_identity=True)
        fallback = rhea_alias_records
        cache_args = {"cache_identity": True}
    else:
        names, status = rhea_alias_records(name, sync)
        fallback = chebi_alias_records
        cache_args = {}
    if not names and status != "ambiguous":
        alternative, alternate_status = fallback(name, sync, **cache_args)
        if alternative or status != "source_unavailable" or alternate_status != "no_exact_name":
            names, status = alternative, alternate_status
    if not names:
        return None, status
    mapping = microspecies or {}
    canonical = {mapping.get(identifier, identifier) for identifier in names}
    if candidates is not None:
        candidates.update(canonical)
    if len(canonical) != 1:
        return None, "ambiguous"
    identifier = next(iter(canonical))
    matched = identifier if identifier in names else min(names)
    return {"chebi": f"CHEBI:{identifier}", "name": names[matched], "matched_chebi": f"CHEBI:{matched}",
            "source": f"https://www.ebi.ac.uk/chebi/CHEBI:{matched}"}, "ok"


def matching_compound_aliases(expression, aliases):
    """Keep only aliases used as whole participants in this request."""
    if not aliases:
        return {}
    parts = [split_reaction_arrows(equation) for equation in separate_equations(expression) or [expression]]
    try:
        names = {name for equation in parts if len(equation) >= 3 for side in equation[::2]
                 for _, name in components(side)}
    except ValueError:
        return {}
    return {name: number for name, number in aliases.items() if name in names and type(number) is int and number > 0}


def normalize_reaction_names(expression, missing, sync, record, *, resolve_intermediates=False,
                             allow_snapshot_download=True, identifiers=None, compound_aliases=None):
    equations = [split_reaction_arrows(equation) for equation in separate_equations(expression) or [expression]]
    if any(len(parts) < 3 for parts in equations):
        return expression
    missing_parts = [split_reaction_arrows(query) for query in missing]
    terms = {name for parts in missing_parts if len(parts) >= 3 for side in parts[::2]
             for _, name in components(side) if len(name) <= 180}
    if not terms:
        return expression
    local = {}
    known_targets = set(ALIASES.values())
    try:
        catalog = verified_catalog()
    except ReactionCatalogUnavailable:
        catalog = {}
    for _, _, left, right in catalog.values():
        for _, names in left + right:
            for term in names & terms:
                if numbers := compound_ids(names):
                    local.setdefault(term, set()).update(numbers)
    unrecognized = terms - local.keys()
    if not resolve_intermediates and identifiers is None:
        unrecognized -= known_targets
    mapping = microspecies_index(sync and allow_snapshot_download) if unrecognized or resolve_intermediates else {}
    found = {}
    for name in sorted(terms):
        explicit = CHEBI_ID.fullmatch(name)
        if identifiers is not None:
            numbers = {int(explicit[1])} if explicit else local.get(name, ())
            if numbers:
                identifiers[name] = {mapping.get(number, number) for number in numbers}
        if explicit:
            identifier = int(explicit[1])
            mapped = mapping.get(identifier, identifier)
            if mapped != identifier:
                found[name] = f"CHEBI:{mapped}"
        elif resolve_intermediates and local.get(name):
            canonical = {mapping.get(identifier, identifier) for identifier in local[name]}
            if len(canonical) == 1:
                found[name] = f"CHEBI:{next(iter(canonical))}"
    aliases = sorted(terms if identifiers is not None else
                     (name for name in unrecognized if not CHEBI_ID.fullmatch(name)))

    def lookup(name):
        candidates = set()
        if name in unrecognized and (number := (compound_aliases or {}).get(name)):
            accession = f"CHEBI:{number}"
            return ({"chebi": accession, "name": name, "source": f"https://www.ebi.ac.uk/chebi/{accession}"},
                    "user_confirmed"), {number}
        if identifiers is None:
            return resolve_compound_name(name, sync, microspecies=mapping), candidates
        standard = CONFIRMATION_ALIASES.get(name, name)
        if explicit := CHEBI_ID.fullmatch(standard):
            number = int(explicit[1])
            mapped = mapping.get(number, number)
            if mapped != number or standard != name or name in local:
                return (None, "ok"), {number, mapped}
            if doc := reaction_chebi_record(number, sync):
                accession = doc["chebi_accession"]
                canonical = int(CHEBI_ID.fullmatch(accession)[1])
                if canonical != number:
                    return ({"chebi": accession, "name": plain_name(doc["name"]),
                             "source": f"https://www.ebi.ac.uk/chebi/{accession}"}, "ok"), {canonical}
            return (None, "ok"), {number}
        result, status = resolve_compound_name(standard, sync, microspecies=mapping, candidates=candidates)
        if result:
            candidates.add(int(CHEBI_ID.fullmatch(result["chebi"])[1]))
        return (result, status) if standard == name else (None, status), candidates

    with ThreadPoolExecutor(max_workers=4) as pool:
        outcomes = pool.map(lookup, aliases)
        for name, ((compound, status), candidates) in zip(aliases, outcomes, strict=True):
            fields = {"input_name": name}
            if compound:
                original = int(CHEBI_ID.fullmatch(compound["chebi"])[1])
                found[name] = f"CHEBI:{mapping.get(original, original)}"
                candidates.add(mapping.get(original, original))
                fields.update(english_name=compound["name"], chebi=found[name],
                              matched_chebi=compound.get("matched_chebi", compound["chebi"]), source=compound.get("source"))
            if candidates and identifiers is not None:
                identifiers[name] = candidates
                if name in found:
                    identifiers[found[name].lower()] = candidates
                fields["candidate_chebi"] = [f"CHEBI:{number}" for number in sorted(candidates)]
            record("resolve_compound_name", status, **fields)
    if not found:
        return expression
    for parts in equations:
        for index in range(0, len(parts), 2):
            parts[index] = " + ".join((f"{count} " if count != 1 else "") + found.get(name, name)
                                      for count, name in components(parts[index]))
    return "\n".join(" ".join(parts) for parts in equations)
