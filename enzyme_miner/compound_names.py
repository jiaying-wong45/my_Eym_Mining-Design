"""Resolve compound names and exact aliases to verified public identifiers."""

import csv
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from html import unescape
from urllib.parse import urlencode

from .activity import CHEBI_ID, chebi_snapshot, chemical_record, compound_ids
from .pipeline import read_json, verified_snapshot
from .reactions import (
    ALIASES, ReactionCatalogUnavailable, components, normalize, separate_equations, split_reaction_arrows,
    verified_catalog,
)
from .sources import QUERY_ONLY, RAW, digest, fetch, report_download, rhea_table_job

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


def name_snapshot(kind, endpoint, parameters, sync, license_note):
    query = urlencode(parameters)
    identifier = hashlib.sha256(query.encode()).hexdigest()[:20]
    path = RAW / f"compound_{kind}_{identifier}.json"
    url = f"{endpoint}?{query}"
    data = verified_snapshot(path)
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


def wikidata_snapshot(kind, parameters, sync):
    return name_snapshot(kind, WIKIDATA_API, {**parameters, "format": "json"}, sync, "Wikidata CC0 public identifiers")


def plain_name(name):
    return unescape(re.sub(r"<[^>]*>", "", name))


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


def rhea_alias_records(name, sync):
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
    }, sync, "Rhea and ChEBI CC BY 4.0")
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


def chebi_alias_records(name, sync):
    data = name_snapshot("chebi_alias", CHEBI_SEARCH, {"term": name, "page": 1, "size": 6}, sync, "ChEBI CC BY 4.0")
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
        doc = chebi_snapshot(identifier, sync)
        if doc is None:
            return None
        if doc.get("is_released") is False:
            return False
        names = [doc["name"], doc.get("ascii_name")]
        for kind in ("SYNONYM", "IUPAC NAME", "UNIPROT NAME"):
            for entry in doc.get("names", {}).get(kind, ()):
                names.extend((entry.get("name"), entry.get("ascii_name")))
        return any(normalize(plain_name(value)) == name for value in names if value)

    with ThreadPoolExecutor(max_workers=3) as pool:
        confirmed = dict(zip(hits, pool.map(verify, hits), strict=True))
    if None in confirmed.values():
        return None, "source_unavailable" if sync else "not_cached"
    exact = {identifier: hits[identifier] for identifier, matched in confirmed.items() if matched}
    return exact, "ok" if exact else "no_exact_name"


def wikidata_compound(name, sync):
    result = wikidata_snapshot("names", {
        "action": "wbsearchentities", "search": name, "language": "zh", "uselang": "en", "limit": 10,
    }, sync)
    if result is None or "search" not in result:
        return None, "source_unavailable" if sync else "not_cached"
    items = sorted({item["id"] for item in result["search"]
                    if re.fullmatch(r"Q\d+", item.get("id", ""))
                    and normalize(item.get("match", {}).get("text", "")) == name})
    if not items:
        return None, "no_exact_name"
    details = wikidata_snapshot("identifiers", {
        "action": "wbgetentities", "ids": "|".join(items), "props": "claims",
    }, sync)
    if details is None or "entities" not in details:
        return None, "source_unavailable" if sync else "not_cached"
    matches = set()
    for entry in details["entities"].values():
        for claim in entry.get("claims", {}).get("P683", []):
            value = claim.get("mainsnak", {}).get("datavalue", {}).get("value")
            if claim.get("rank") != "deprecated" and isinstance(value, str) and value.isdecimal():
                matches.add(int(value))
    if len(matches) != 1:
        return None, "ambiguous" if matches else "no_chebi_identifier"
    compound = chemical_record(next(iter(matches)), sync)
    if not compound:
        return None, "unverified_chebi_identifier"
    return compound, "ok"


def resolve_compound_name(name, sync, *, microspecies=None):
    name = normalize(name)
    if identifier := CHEBI_NAME_ALIASES.get(name):
        compound = chemical_record(identifier, sync)
        return (compound, "ok") if compound else (None, "unverified_chebi_identifier")
    if CHINESE.search(name):
        compound, status = wikidata_compound(name, sync)
        if compound or status == "ambiguous":
            return compound, status
    names, status = rhea_alias_records(name, sync)
    if not names and status != "ambiguous":
        names, status = chebi_alias_records(name, sync)
    if not names:
        return None, status
    mapping = microspecies or {}
    canonical = {mapping.get(identifier, identifier) for identifier in names}
    if len(canonical) != 1:
        return None, "ambiguous"
    identifier = next(iter(canonical))
    matched = identifier if identifier in names else min(names)
    return {"chebi": f"CHEBI:{identifier}", "name": names[matched], "matched_chebi": f"CHEBI:{matched}",
            "source": f"https://www.ebi.ac.uk/chebi/CHEBI:{matched}"}, "ok"


def normalize_reaction_names(expression, missing, sync, record, *, resolve_intermediates=False,
                             allow_snapshot_download=True):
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
                if identifiers := compound_ids(names):
                    local.setdefault(term, set()).update(identifiers)
    unrecognized = terms - local.keys()
    if not resolve_intermediates:
        unrecognized -= known_targets
    mapping = microspecies_index(sync and allow_snapshot_download) if unrecognized or resolve_intermediates else {}
    found = {}
    for name in sorted(terms):
        explicit = CHEBI_ID.fullmatch(name)
        if explicit:
            identifier = int(explicit[1])
            mapped = mapping.get(identifier, identifier)
            if mapped != identifier:
                found[name] = f"CHEBI:{mapped}"
        elif resolve_intermediates and local.get(name):
            canonical = {mapping.get(identifier, identifier) for identifier in local[name]}
            if len(canonical) == 1:
                found[name] = f"CHEBI:{next(iter(canonical))}"
    aliases = sorted(name for name in unrecognized if not CHEBI_ID.fullmatch(name))

    def lookup(name):
        return resolve_compound_name(name, sync, microspecies=mapping)

    with ThreadPoolExecutor(max_workers=4) as pool:
        outcomes = pool.map(lookup, aliases)
        for name, (compound, status) in zip(aliases, outcomes, strict=True):
            fields = {"input_name": name}
            if compound:
                original = int(CHEBI_ID.fullmatch(compound["chebi"])[1])
                found[name] = f"CHEBI:{mapping.get(original, original)}"
                fields.update(english_name=compound["name"], chebi=found[name],
                              matched_chebi=compound.get("matched_chebi", compound["chebi"]), source=compound["source"])
            record("resolve_compound_name", status, **fields)
    if not found:
        return expression
    for parts in equations:
        for index in range(0, len(parts), 2):
            parts[index] = " + ".join((f"{count} " if count != 1 else "") + found.get(name, name)
                                      for count, name in components(parts[index]))
    return "\n".join(" ".join(parts) for parts in equations)
