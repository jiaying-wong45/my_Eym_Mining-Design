"""Collect versioned NCBI candidates from Entrez searches and UniProt cross-references."""

import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
from time import monotonic, sleep
from urllib.error import HTTPError
from urllib.parse import urlencode

from .sources import RAW, digest, quoted_term, search_vocabulary, write_json
from .uniprot_paging import collect_pages, json_records, page_cache_path, request_page, write_page


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SVIEWER = "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?"
PROTEIN_ID = re.compile(r"(?:[A-Z]{2}_\d+|[A-Z]{3}\d+)(?:\.\d+)?")
PAGE_SIZE = 500
_request_lock = Lock()
_last_request = 0.0


def ncbi_request(url, accept):
    global _last_request
    with _request_lock:
        pause = _last_request + 0.36 - monotonic()
        if pause > 0:
            sleep(pause)
        _last_request = monotonic()
    return request_page(url, accept)[0]


def search_routes(step, species=""):
    if step.get("role") == "chemical":
        return {}
    ecs, words = search_vocabulary(step)
    labels = {
        "reaction": [f"{quoted_term(term)}[All Fields]" for term in words["substrates"]],
        "ec": [f"{quoted_term(ec)}[EC/RN Number]" for ec in ecs],
        "name": [f"{quoted_term(term)}[Title]" for term in words["names"]],
        "related_function": [*(f"{quoted_term(term)}[All Fields]" for term in words["function"]),
                             *(f"{quoted_term(term)}[Title]" for term in words["related_names"])],
    }
    labels["reaction"].extend(f'"Rhea:{identifier}"[All Fields]' for identifier in step.get("rhea", ()))
    suffix = " NOT txid10239[Organism:exp]"
    if species:
        suffix = f" AND {quoted_term(species)}[Organism]" + suffix
    return {label: "(" + " OR ".join(terms) + ")" + suffix for label, terms in labels.items() if terms}


def fasta_records(body):
    entries = {}
    accession = None
    for line in body.decode("utf-8").splitlines():
        if line.startswith(">"):
            header = line[1:].split(maxsplit=1)
            token = header[0] if header else ""
            parts = token.split("|")
            provider = parts[0] if len(parts) > 1 else "protein"
            accession = next((value for value in parts if PROTEIN_ID.fullmatch(value) and "." in value), None)
            if provider in {"sp", "tr"} and len(parts) > 1 and re.fullmatch(r"[A-Z0-9]{6,10}\.\d+", parts[1]):
                accession = parts[1]
            elif provider == "pdb" and len(parts) >= 3 and all(re.fullmatch(r"[A-Za-z0-9]+", item) for item in parts[1:3]):
                accession = "_".join(parts[1:3])
            if accession is None or accession in entries:
                raise ValueError("Missing, unversioned, or duplicate NCBI FASTA accession")
            title = header[1] if len(header) > 1 else ""
            name, sep, organism = title.rpartition(" [")
            entries[accession] = {"name": name if sep and organism.endswith("]") else title,
                                  "organism": organism[:-1] if sep and organism.endswith("]") else "",
                                  "archive_provider": provider, "sequence": ""}
        elif accession and line.strip():
            sequence = line.strip().upper()
            if not re.fullmatch(r"[A-Z*]+", sequence):
                raise ValueError("Invalid NCBI FASTA residues")
            entries[accession]["sequence"] += sequence
        elif line.strip():
            raise ValueError("Expected NCBI FASTA")
    for row in entries.values():
        row["sequence"] = row["sequence"].removesuffix("*")
    if not entries or any(not row["sequence"] for row in entries.values()):
        raise ValueError("Empty NCBI FASTA")
    return entries


def cached_records(cache, identity, download, *, refresh=False):
    path = page_cache_path(cache, identity)
    if path.exists() and not refresh:
        try:
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                return json.load(handle)
        except (OSError, ValueError, EOFError):
            pass
    records = download()
    write_page(path, records)
    return records


def entrez_search_url(query, *, history=True):
    return EUTILS + "esearch.fcgi?" + urlencode(
        {"db": "protein", "term": query, "retmode": "json", "retmax": 0,
         "usehistory": "y" if history else "n", "tool": "enzyme_miner"})


def verify_query_translation(query, result, zero_count):
    translated = result.get("querytranslation")
    atom = r'"[^"]+"\[[^\]]+\]'
    route = re.fullmatch(rf"\((?P<terms>{atom}(?: OR {atom})*)\)(?P<filters>.*)", query)

    def normalize(expression):
        # Provider parentheses can be omitted around a single atom. Preserve Boolean operators and quoted terms.
        return re.sub(r"^\((" + atom + r")\)(?=\s|$)", r"\1", expression.strip()).casefold()

    warnings = result.get("warninglist") or {}
    evidence = {"query_translation": translated, "query_warnings": warnings, "query_translation_verified": False,
                "zero_match_clauses": []}
    if not isinstance(translated, str):
        evidence["query_translation_status"] = "missing_provider_translation"
        return evidence
    if normalize(query) == normalize(translated) and not warnings.get("phrasesignored"):
        evidence.update(query_translation_verified=True, query_translation_status="equivalent")
        return evidence
    if route and not warnings.get("phrasesignored"):
        clauses = re.findall(atom, route["terms"])
        missing = [term for term in clauses if term.casefold() not in translated.casefold()]
        remaining = [term for term in clauses if term not in missing]
        filters = route["filters"]
        expected = "(" + " OR ".join(remaining) + ")" + filters
        explainable = (remaining and normalize(expected) == normalize(translated)) or (
            not remaining and int(result["count"]) == 0)
        if missing and explainable and all(zero_count(f"({term}){filters}") == 0 for term in missing):
            evidence.update(query_translation_verified=True, query_translation_status="zero_match_clauses_confirmed",
                            zero_match_clauses=missing)
            return evidence
    evidence["query_translation_status"] = "unexplained_translation_change"
    return evidence


def search_proteins(query, cache, *, request=ncbi_request, refresh_search=False):
    """Freeze an Entrez History result and check the full sequence count."""
    received = {}
    total = None
    cache.mkdir(parents=True, exist_ok=True)
    url = entrez_search_url(query)
    search_key = "entrez-protein-search:" + query
    translation = {}

    def zero_count(clause):
        check_url = entrez_search_url(clause, history=False)
        checked = cached_records(cache, check_url, lambda: json.loads(request(check_url, "application/json"))["esearchresult"],
                                 refresh=refresh_search)
        if checked.get("errorlist") or checked.get("warninglist", {}).get("phrasesignored"):
            return None
        return int(checked["count"])

    for refresh in ((True,) if refresh_search else (False, True)):
        received = {}
        try:
            result = cached_records(cache, search_key, lambda: json.loads(request(url, "application/json"))["esearchresult"],
                                    refresh=refresh)
            if result.get("errorlist"):
                raise ValueError(f"NCBI could not interpret the query: {result['errorlist']}")
            total = int(result["count"])
            translation = verify_query_translation(query, result, zero_count)
            if not translation["query_translation_verified"]:
                raise ValueError("NCBI changed the search expression without a verified explanation")
            for start in range(0, total, PAGE_SIZE):
                params = {"db": "protein", "query_key": result["querykey"], "WebEnv": result["webenv"],
                          "retstart": start, "retmax": PAGE_SIZE, "rettype": "fasta", "retmode": "text",
                          "tool": "enzyme_miner"}
                page_url = EUTILS + "efetch.fcgi?" + urlencode(params)
                expected = min(PAGE_SIZE, total - start)

                def download():
                    parsed = fasta_records(request(page_url, "text/plain"))
                    if len(parsed) != expected:
                        raise ValueError(f"NCBI returned {len(parsed)} proteins for a page of {expected}")
                    return parsed

                rows = cached_records(cache, page_url, download)
                if len(rows) != expected or received.keys() & rows.keys():
                    raise ValueError("NCBI result page cardinality or accession uniqueness changed")
                received.update(rows)
            return received, {"query": query, "database_matches": total, "downloaded": len(received), "complete": True,
                              **translation}
        except (HTTPError, ValueError, OSError, KeyError) as error:
            reason = str(error)
            # A stale Entrez History may reject an uncached page. A new history uses its own cache keys.
            if not refresh and translation.get("query_translation_verified"):
                continue
            break
    return received, {"query": query, "database_matches": total, "downloaded": len(received), "complete": False,
                      "error": reason, **translation}


def xref_links(record):
    links = set()
    for ref in record.get("uniProtKBCrossReferences", ()):
        provider = ref.get("database")
        fields = {item["key"]: item.get("value") for item in ref.get("properties", ())}
        if provider in {"RefSeq", "NCBI Protein", "GenPept"}:
            protein, nucleotide = ref.get("id"), fields.get("NucleotideSequenceId")
        elif provider in {"EMBL", "GenBank", "DDBJ"}:
            protein, nucleotide = fields.get("ProteinId"), ref.get("id")
        else:
            continue
        protein = protein if protein and PROTEIN_ID.fullmatch(protein) else None
        nucleotide = nucleotide if nucleotide and re.fullmatch(r"[A-Z0-9_]+(?:\.\d+)?", nucleotide) else None
        if protein or nucleotide:
            links.add((provider, protein, nucleotide))
    return sorted(links, key=lambda item: tuple(part or "" for part in item))


def matching_version(identifier, records):
    if identifier in records:
        return identifier
    if identifier and "." not in identifier:
        matches = [accession for accession in records if accession.partition(".")[0] == identifier]
        if len(matches) == 1:
            return matches[0]
    return None


def accession_batches(identifiers, cache, *, request=ncbi_request):
    records, failures = {}, {}
    ids = sorted(identifiers)
    for start in range(0, len(ids), 100):
        batch = ids[start:start + 100]
        joined = ",".join(batch)
        primary = EUTILS + "efetch.fcgi?" + urlencode(
            {"db": "protein", "id": joined, "rettype": "fasta", "retmode": "text", "tool": "enzyme_miner"})
        mirror = SVIEWER + urlencode({"db": "protein", "id": joined, "report": "fasta", "retmode": "text"})
        found = {}
        error = None
        for url in (primary, mirror):
            try:
                found.update(cached_records(cache, url, lambda: fasta_records(request(url, "text/plain"))))
                if all(matching_version(accession, found) for accession in batch):
                    break
            except (ValueError, OSError) as exc:
                error = str(exc)
        records.update(found)
        for accession in batch:
            if not matching_version(accession, found):
                failures[accession] = {"reason": "requested_protein_version_not_returned",
                                       "error": error, "returned_versions": sorted(
                                           item for item in found if item.partition(".")[0] == accession.partition(".")[0])}
    return records, failures


def cds_records(body):
    records = {}
    for record in ET.fromstring(body).findall(".//GBSeq"):
        nucleotide = record.findtext("GBSeq_accession-version")
        if not nucleotide:
            continue
        features = []
        for cds in record.findall(".//GBFeature"):
            if cds.findtext("GBFeature_key") != "CDS":
                continue
            qualifiers = {row.findtext("GBQualifier_name"): row.findtext("GBQualifier_value")
                          for row in cds.findall(".//GBQualifier")}
            protein = qualifiers.get("protein_id") or ""
            if not PROTEIN_ID.fullmatch(protein) or "." not in protein:
                continue
            features.append({"accession": protein, "name": qualifiers.get("product") or "",
                             "location": cds.findtext("GBFeature_location"),
                             "translation": "".join((qualifiers.get("translation") or "").split()).removesuffix("*"),
                             "organism": record.findtext("GBSeq_organism") or ""})
        records[nucleotide] = features
    if not records:
        raise ValueError("NCBI returned no nucleotide records")
    return records


def nucleotide_batches(identifiers, cache, *, request=ncbi_request):
    records, errors = {}, {}
    ids = sorted(identifiers)
    for start in range(0, len(ids), 30):
        batch = ids[start:start + 30]
        url = EUTILS + "efetch.fcgi?" + urlencode(
            {"db": "nuccore", "id": ",".join(batch), "rettype": "gb", "retmode": "xml", "tool": "enzyme_miner"})
        try:
            records.update(cached_records(cache, url, lambda: cds_records(request(url, "application/xml"))))
        except (OSError, ValueError, ET.ParseError) as error:
            errors.update(dict.fromkeys(batch, str(error)))
    return records, errors


def archive_links(candidates, cache):
    """Identify the same sequences in UniParc without requesting a similarity search."""
    checksums = {hashlib.md5(row["sequence"].encode("ascii"), usedforsecurity=False).hexdigest().upper()
                 for row in candidates.values() if row.get("archive_provider") != "pdb"}
    identifiers = sorted(checksums)
    batches = [identifiers[start:start + 45] for start in range(0, len(identifiers), 45)]

    def query(batch):
        url = "https://rest.uniprot.org/uniparc/search?" + urlencode(
            {"query": " OR ".join(f"checksum:{value}" for value in batch), "format": "json", "size": 500})
        return collect_pages(url, cache, "application/json", json_records, lambda row: row["uniParcId"])

    archived, errors = {}, []
    with ThreadPoolExecutor(max_workers=3) as workers:
        for records in workers.map(query, batches):
            if not records["complete"]:
                errors.append(records["error"])
            for row in records["records"]:
                sequence = row.get("sequence", {}).get("value")
                if sequence:
                    archived[sequence] = {"uniparc_id": row["uniParcId"],
                                          "linked_uniprot_accessions": sorted(row.get("uniProtKBAccessions", ())),
                                          "release": records["release"]}
    for row in candidates.values():
        if row["sequence"] in archived:
            row["uniparc_id"] = archived[row["sequence"]]["uniparc_id"]
    return ({"queries": len(batches), "sequences_found": len(archived), "failed_batches": errors},
            {record["uniparc_id"]: record for record in archived.values()})


def collect_ncbi(step, species, uniprot, cache, *, refresh_search=False):
    cache.mkdir(parents=True, exist_ok=True)
    channels = search_routes(step, species)
    with ThreadPoolExecutor(max_workers=2) as workers:
        results = list(workers.map(lambda query: search_proteins(query, cache, refresh_search=refresh_search), channels.values()))
    candidates, coverage = {}, {}
    for name, (records, counts) in zip(channels, results, strict=True):
        coverage[name] = counts
        for accession, row in records.items():
            found = candidates.setdefault(accession, {**row, "channels": [], "links": []})
            if found["sequence"] != row["sequence"]:
                raise ValueError(f"NCBI returned inconsistent sequences for {accession}")
            found["channels"].append(name)
    references = [(row["primaryAccession"], row.get("sequence", {}).get("value", ""), *link)
                  for row in uniprot for link in xref_links(row)]
    proteins, errors = accession_batches({protein for _, _, _, protein, _ in references if protein}, cache)
    need_cds = set()
    for _, canonical, _, identifier, nucleotide in references:
        version = matching_version(identifier, proteins)
        if nucleotide and (not version or proteins[version]["sequence"] != canonical):
            need_cds.add(nucleotide)
    cds, cds_errors = nucleotide_batches(need_cds, cache)
    mappings = []
    for parent, sequence, provider, protein, nucleotide in references:
        version = matching_version(protein, proteins)
        versioned_nt = matching_version(nucleotide, cds)
        annotations = cds.get(versioned_nt, ())
        selected = [item for item in annotations if item["accession"] == version or item["accession"] == protein]
        if not protein:
            selected = ([item for item in annotations if sequence and item["translation"] == sequence]
                        if len(annotations) > 1 else annotations)
        if version:
            row = proteins[version]
            origin = "NCBI Protein"
        elif len(selected) == 1 and selected[0]["translation"]:
            feature = selected[0]
            version = feature["accession"]
            row = {**feature, "sequence": feature["translation"]}
            origin = "GenBank CDS translation"
        detail = {"uniprot": parent, "cross_reference_database": provider, "requested_protein": protein,
                  "requested_nucleotide": nucleotide, "nucleotide": versioned_nt, "protein": version,
                  "protein_fetch_issue": errors.get(protein), "cds_fetch_issue": cds_errors.get(nucleotide)}
        if version:
            comparison = "same_sequence" if row["sequence"] == sequence else ("different_sequence" if sequence else "uniprot_sequence_missing")
            detail.update(status=comparison, sequence_origin=origin)
            if comparison == "different_sequence":
                detail.update(uniprot_length=len(sequence), ncbi_length=len(row["sequence"]),
                              difference="length_differs" if len(sequence) != len(row["sequence"]) else
                              "equal_length_residue_difference")
            if selected:
                detail["cds_comparison"] = ("same_translation" if selected[0]["translation"] == row["sequence"] else
                                            "different_translation" if selected[0]["translation"] else "translation_unavailable")
            elif nucleotide in need_cds:
                detail["cds_comparison"] = "matching_cds_not_found" if versioned_nt else "nucleotide_not_returned"
            found = candidates.setdefault(version, {**row, "channels": [], "links": []})
            if found["sequence"] != row["sequence"]:
                detail["status"] = "conflicting_ncbi_sequence_for_version"
            found["links"].append(detail)
        else:
            detail["status"] = ("ambiguous_cds" if not protein and len(annotations) > 1 else
                                "cds_translation_unavailable" if selected else "matching_cds_not_found" if versioned_nt
                                else "protein_and_cds_unavailable")
        mappings.append(detail)
    lookup, archive = archive_links(candidates, cache)
    return {"channels": coverage, "mappings": mappings, "candidates": candidates,
            "search_complete": all(row["complete"] for row in coverage.values()),
            "sequence_archive_lookup": lookup, "sequence_archive_records": archive}


def checkpoint_name(key, step):
    return f"{key}_{step['id']}_ncbi_retrieval.json"


def sync_ncbi(key, step, species="", *, raw=None, refresh_search=False):
    from .pipeline import verified_snapshot

    raw = RAW if raw is None else raw
    path = raw / checkpoint_name(key, step)
    uniprot = verified_snapshot(raw / f"{key}_{step['id']}_catalogue.json") or {}
    result = collect_ncbi(step, species, uniprot.get("results", ()), raw / "ncbi_candidate_pages",
                          refresh_search=refresh_search)
    write_json(path, result)
    write_json(path.with_name(path.name + ".meta.json"), {"sha256": digest(path)})
    return result
