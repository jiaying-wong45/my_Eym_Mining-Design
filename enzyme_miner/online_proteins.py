"""Read scoped public protein responses without creating source files."""

import csv
import json
import re
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from urllib.parse import urlencode

from .benchmarks import fingerprint
from .compatibility.inputs import pull, pull_interactive
from .long_sequence import valid_protein_sequence
from .ncbi_candidates import EUTILS, fasta_records, matching_version
from .pipeline import read_candidate
from .seeds import (NCBI_ID, NUCLEOTIDE_ID, UNIPROT_ID, accession_job, annotated_proteins,
                    normalize_ebi_protein, nucleotide_feature_job, protein_prefix_job)
from .sources import UNIPROT
from .uniprot_paging import NEXT, validate_next


def resolve_public_identifier(accession):
    if NUCLEOTIDE_ID.fullmatch(accession):
        _, (_, urls, _) = nucleotide_feature_job(accession)
        for url in urls:
            try:
                body, _ = pull(url, "text/plain")
                matched, proteins = annotated_proteins(body.decode().splitlines(), accession)
            except (OSError, ValueError):
                continue
            if matched and len(proteins) == 1:
                return proteins[0]
            if matched and len(proteins) > 1:
                raise ValueError(f"核酸编号 {accession} 对应多个蛋白，请填写所需的蛋白编号。")
        raise ValueError(f"暂未找到核酸编号 {accession} 对应的唯一蛋白。")
    if UNIPROT_ID.fullmatch(accession) or NCBI_ID.fullmatch(accession):
        return accession
    if not (lookup := protein_prefix_job(accession)):
        raise ValueError("本地未找到该示例酶名称。请填写蛋白编号或完整氨基酸序列。")
    provider, prefix, _, (_, urls, _) = lookup
    body, headers = pull(urls[0], "application/json")
    response = json.loads(body)
    if provider == "uniprot":
        count = headers.get("X-Total-Results")
        ids = [row.get("primaryAccession", "") for row in response.get("results", ())]
        valid = UNIPROT_ID
    else:
        search = response.get("esearchresult", {})
        count = search.get("count")
        ids = search.get("idlist", ())
        if search.get("errorlist") or search.get("warninglist"):
            count = None
        valid = NCBI_ID
    options = {value for value in ids if valid.fullmatch(value) and value.startswith(prefix)}
    if count == "1" and len(options) == 1:
        return options.pop()
    raise ValueError(f"无法确认示例酶编号 {accession} 的唯一完整记录，请补充完整编号。")


def query_protein_route(accession, url, *, read=None):
    is_uniprot = bool(UNIPROT_ID.fullmatch(accession))
    body, _ = (read or pull)(url, "application/json" if is_uniprot else "text/plain")
    if not is_uniprot:
        records = fasta_records(body)
        version = matching_version(accession, records)
        entry = records.get(version, {}) if version else {}
        sequence = entry.get("sequence")
        if not valid_protein_sequence(sequence):
            raise ValueError("该入口没有返回与编号及版本相符的序列。")
        return {**entry, "accession": version, "source": f"https://www.ncbi.nlm.nih.gov/protein/{version}"}
    doc = normalize_ebi_protein(json.loads(body))
    if accession not in {doc.get("primaryAccession"), *doc.get("secondaryAccessions", ())}:
        raise ValueError("返回的 UniProt 条目与所填编号不一致。")
    row = read_candidate(doc, {"rhea": []}, {}, None)
    if not row:
        raise ValueError("条目缺少可用的蛋白序列。")
    row["literature_citations"] = [{"title": citation["title"], "doi": links.get("DOI"), "pmid": links.get("PubMed")}
                                   for ref in doc.get("references", ())
                                   if (citation := ref.get("citation", {})).get("title")
                                   if (links := {item["database"]: item["id"]
                                                for item in citation.get("citationCrossReferences", ())})
                                   and (links.get("DOI") or links.get("PubMed"))][:12]
    return row


@lru_cache(maxsize=96)
def reference_entry(accession):
    return query_protein_route(accession, f"{UNIPROT}/{accession}.json", read=pull_interactive)


def verify_reference_entry(row):
    accession = row["accession"]
    if not UNIPROT_ID.fullmatch(accession):
        return row
    try:
        record = reference_entry(accession)
    except (OSError, ValueError, TypeError, KeyError, AttributeError) as error:
        return {**row, "reference_sequence_check": {"status": "source_unavailable", "reason": str(error)}}
    if record["sequence"] != row["sequence"]:
        return {**row, "reference_sequence_check": {"status": "sequence_version_mismatch",
                                                     "public_version": record.get("version")}}
    enriched = {**record, **row}
    for field in ("reactions", "active_sites", "experimental_site_annotations", "literature_citations", "version",
                  "reviewed", "pdb", "alphafold", "pfam", "interpro", "taxonomy_id"):
        if field in record:
            enriched[field] = record[field]
    enriched["reference_sequence_check"] = {"status": "exact_sequence", "public_version": record.get("version"),
                                             "source": record.get("source")}
    return enriched


def reference_examples(rows):
    """Prefer experimental evidence and keep distinct annotated families represented."""
    direct = [row for row in rows if row.get("evidence") == "A" and (row.get("pubmed") or row.get("literature_source"))]
    eligible = direct or [row for row in rows if row.get("evidence") == "B" and row.get("reviewed")
                          and row.get("exact_reaction_annotation") and not row.get("opposite_direction_only")]
    selected = {}
    for row in sorted(eligible, key=lambda item: (not item.get("pdb"), item["accession"])):
        key = row.get("sequence_id") or fingerprint(row["sequence"])
        families = tuple(sorted(set(re.findall(r"PF\d{5}", str(row.get("pfam") or "")))))
        if not families:
            families = tuple(sorted(set(re.findall(r"IPR\d{6}", str(row.get("interpro") or "")))))
        selected.setdefault(families, {**row, "sequence_id": key, "sequence_sha256": key,
                                      "reference_families": families})
    return list({row["sequence_id"]: row for row in selected.values()}.values())


def curated_reference_examples(step, sync, existing):
    """Find a directly curated reference for the reaction when chosen examples lack sites."""
    from .residues import mcsa_reference_accessions, mcsa_sites

    seen = {row["accession"] for row in existing}
    references = []
    for accession in mcsa_reference_accessions(step, sync):
        if accession in seen:
            continue
        try:
            row = verify_reference_entry(reference_entry(accession))
        except (OSError, ValueError, TypeError, KeyError, AttributeError):
            continue
        if mcsa_sites(row, step, sync):
            references.append({**row, "evidence": "B", "exact_reaction_annotation": True,
                               "reference_source": "M-CSA"})
    return reference_examples(references)


def query_protein(accession):
    accession = resolve_public_identifier(accession)
    _, (_, urls, _) = accession_job(accession)

    def attempt(url, identifier=accession):
        try:
            row = query_protein_route(identifier, url)
        except (OSError, ValueError, TypeError, KeyError, AttributeError) as error:
            return None, {"url": url, "status": "unavailable", "reason": str(error) or type(error).__name__}
        return row, {"url": url, "status": "verified", "accession": row["accession"],
                     "length": len(row["sequence"]), "sequence_sha256": fingerprint(row["sequence"])}

    with ThreadPoolExecutor(max_workers=len(urls)) as pool:
        results = list(pool.map(attempt, urls))
    selected = next((row for row, _ in results if row), None)
    if not selected:
        raise ValueError(f"各在线入口均未核验到 {accession} 的序列。"
                         + " ".join(f"{item['url'].split('/')[2]} · {item['reason']}" for _, item in results))
    crossrefs = [ref for ref in selected.get("ncbi", ()) if NCBI_ID.fullmatch(ref) and "." in ref]
    if crossrefs:
        ref = min(crossrefs, key=lambda value: ("_" not in value, value))
        _, (_, alternate_urls, _) = accession_job(ref)
        for url in alternate_urls:
            row, evidence = attempt(url, ref)
            results.append((row, evidence))
            if row:
                break
    expected = fingerprint(selected["sequence"])
    selected["sequence_lookups"] = [{**evidence, "matches_selected_sequence": evidence.get("sequence_sha256") == expected}
                                    for _, evidence in results]
    return selected


def query_frozen_annotations(records, reaction_ids, ecs, opposite):
    """Supplement missing local annotations with metadata for the frozen taxon view."""
    terms = [*(f"rhea:{identifier}" for identifier in reaction_ids), *(f"ec:{code}" for code in ecs)]
    taxa = {str(row.get("taxonomy_id", "")) for _, row in records}
    taxa = sorted(taxon for taxon in taxa if taxon.isdecimal())
    if not terms or not taxa:
        return {"status": "not_applicable"}, []
    versions = {}
    for key, row in records:
        version = str(row.get("sequence_version", ""))
        if version.isdecimal():
            versions.setdefault((row["accession"], int(version)), set()).add(key)
    expression = f"({' OR '.join(terms)}) AND ({' OR '.join(f'organism_id:{taxon}' for taxon in taxa)})"
    url = UNIPROT + "/search?" + urlencode({"query": expression, "format": "tsv", "size": 500,
                                             "fields": "accession,sequence_version,rhea"})
    current, expected, release = url, None, None
    seen, updates = set(), []
    directions = reaction_ids[:-1] if opposite is not None else reaction_ids
    try:
        while current:
            body, headers = pull(current, "text/tab-separated-values")
            total = int(headers["X-Total-Results"])
            version = headers["X-UniProt-Release"]
            if expected is None:
                expected, release = total, version
            elif (expected, release) != (total, version):
                raise ValueError("UniProt changed release or result count during lookup")
            for row in csv.DictReader(body.decode("utf-8-sig").splitlines(), delimiter="\t"):
                accession = row["Entry"]
                if accession in seen:
                    raise ValueError("UniProt returned the same accession twice")
                seen.add(accession)
                version_text = row["Sequence version"]
                if not version_text.isdecimal():
                    continue
                keys = versions.get((accession, int(version_text)), ())
                annotated = {int(value) for value in re.findall(r"\d+", row["Rhea ID"] or "")}
                if len(keys) == 1 and (opposite not in annotated or annotated.intersection(directions)):
                    updates.append((next(iter(keys)), accession, bool(annotated.intersection(reaction_ids))))
            link = NEXT.search(headers.get("Link", ""))
            current = validate_next(url, current, link[1]) if link else None
        if len(seen) != expected:
            raise ValueError("UniProt response count was incomplete")
    except (OSError, ValueError, TypeError, KeyError) as error:
        return {"status": "incomplete", "query": expression, "reason": str(error), "records": len(seen)}, updates
    return {"status": "complete", "query": expression, "release": release, "records": len(seen),
            "version_matched": len(updates)}, updates


def uniprot_query(expression, *, fields=None):
    params = {"query": expression, "format": "json", "size": 100}
    if fields:
        params["fields"] = fields
    url = UNIPROT + "/search?" + urlencode(params)
    page, signature = url, None
    rows = {}
    try:
        while page:
            body, headers = pull_interactive(page, "application/json")
            state = int(headers["X-Total-Results"]), headers["X-UniProt-Release"]
            if signature is not None and signature != state:
                raise ValueError("UniProt changed release or result count during lookup")
            signature = state
            for row in json.loads(body)["results"]:
                accession = row["primaryAccession"]
                if accession in rows:
                    raise ValueError("UniProt returned duplicate accessions")
                rows[accession] = row
            link = NEXT.search(headers.get("Link", ""))
            page = validate_next(url, page, link[1]) if link else None
        if len(rows) != signature[0]:
            raise ValueError("UniProt response count was incomplete")
    except (OSError, ValueError, TypeError, KeyError) as error:
        return list(rows.values()), {"status": "incomplete", "query": expression, "reason": str(error)}
    return list(rows.values()), {"status": "complete", "query": expression, "release": signature[1],
                                 "database_matches": signature[0]}


def reviewed_direction_lookup(identifiers):
    expression = "(" + " OR ".join(f"rhea:{number}" for number in identifiers) + ") AND reviewed:true"
    rows, receipt = uniprot_query(expression, fields="accession,cc_catalytic_activity")
    if receipt["status"] != "complete":
        raise ValueError(receipt["reason"])
    directions = {number: [] for number in identifiers}
    for doc in rows:
        for comment in doc.get("comments", ()):
            refs = [*comment.get("reaction", {}).get("reactionCrossReferences", ()),
                    *(item.get("reactionCrossReference", {}) for item in comment.get("physiologicalReactions", ()))]
            for ref in refs:
                if ref.get("database") == "Rhea" and (match := re.fullmatch(r"RHEA:(\d+)", ref.get("id", ""))):
                    if (number := int(match[1])) in directions:
                        directions[number].append(doc["primaryAccession"])
    return directions


def reaction_candidates(step, species=""):
    """Query reaction-scoped public annotations, keeping records in this run's memory."""
    identifiers = tuple(step.get("required_rhea_directions") or ())
    selected = step.get("rhea_direction_id")
    if not identifiers and step.get("rhea"):
        # Unspecified directions may have very broad matches, so use a verified equation
        # or a user-selected organism to scope those lookups.
        from .reactions import find_reaction

        try:
            _, (resolved,), _ = find_reaction(step["equation"])
        except (KeyError, ValueError):
            pass
        else:
            if set(resolved["rhea"]) == set(step["rhea"]):
                identifiers = tuple(resolved.get("required_rhea_directions") or ())
                selected = resolved.get("rhea_direction_id")
    codes = (step.get("ec_retrieval") or {}).get("used_ec") or step.get("ec", ())
    codes = [code for code in codes if re.fullmatch(r"(?:\d+\.){3}\d+", code)]
    terms = [f"rhea:{number}" for number in identifiers]
    if not terms and species:
        terms = [f"rhea:{number}" for number in step.get("rhea", ())] or [f"ec:{code}" for code in codes]
    if not terms:
        return [], {"status": "not_applicable", "reason": "需要有向 Rhea 记录或指定物种来限定公开查询。"}

    taxon = species.strip()
    folded_taxon = taxon.casefold()

    def in_species(organism, taxonomy=None):
        name = organism.casefold()
        return not taxon or str(taxonomy) == taxon or name == folded_taxon or name.startswith(folded_taxon + " ")

    expression = "(" + " OR ".join(terms) + ")"
    if taxon:
        label = taxon.replace('"', " ")
        expression += (f" AND organism_id:{taxon}" if taxon.isdecimal() else f' AND organism_name:"{label}"')
    if selected and not step.get("required_rhea_directions"):
        step = {**step, "required_rhea_directions": identifiers}
    masters = dict.fromkeys(identifiers, step["rhea"][0]) if step.get("rhea") else {}
    if step.get("opposite_rhea_id") and step.get("rhea"):
        masters[step["opposite_rhea_id"]] = step["rhea"][0]
    documents, uniprot = uniprot_query(expression, fields="accession,sequence,sequence_version,protein_name,organism_name,organism_id,"
                                         "reviewed,cc_catalytic_activity,xref_refseq,xref_embl,xref_pdb,xref_alphafolddb,"
                                         "xref_pfam,xref_interpro")
    rows = []
    for doc in documents:
        row = read_candidate(doc, step, masters, None)
        if not row or row.get("opposite_direction_only") or not in_species(row["organism"], row["taxonomy_id"]):
            continue
        if identifiers and not row["exact_reaction_annotation"]:
            continue
        row.update(database="UniProtKB", database_release=uniprot.get("release"),
                   sequence_version=row["version"].get("sequenceVersion") or doc["sequence"].get("version"),
                   sequence_sha256=fingerprint(row["sequence"]),
                   retrieval_evidence=[{"scope": "live_reaction_query", "query": expression, "source": row["source"]}])
        rows.append(row)

    # Entrez uses explicit reaction annotations, plus a full EC in a selected organism.
    ncbi_terms = [f'"Rhea:{number}"[All Fields]' for number in (identifiers or step.get("rhea", ()))]
    if not identifiers and taxon and codes:
        ncbi_terms.extend(f'"{code}"[EC/RN Number]' for code in codes)
    ncbi_expression = "(" + " OR ".join(ncbi_terms) + ") AND srcdb_refseq[PROP]" if ncbi_terms else ""
    if taxon and ncbi_expression:
        ncbi_expression += (f" AND txid{taxon}[Organism:exp]" if taxon.isdecimal()
                           else f' AND "{taxon.replace(chr(34), " ")}"[Organism]')
    ncbi = {"status": "not_applicable"}
    if ncbi_expression:
        ncbi = {"status": "complete", "query": ncbi_expression}
        try:
            entries, total = {}, None
            start = 0
            while total is None or start < total:
                query = urlencode({"db": "protein", "term": ncbi_expression, "retmode": "json",
                                   "retmax": 100, "retstart": start, "idtype": "acc"})
                url = EUTILS + "esearch.fcgi?" + query
                body, _ = pull_interactive(url, "application/json")
                result = json.loads(body)["esearchresult"]
                number = int(result["count"])
                translated = result.get("querytranslation", "").casefold()
                ncbi["query_translation"] = translated
                if number and (result.get("errorlist") or result.get("warninglist", {}).get("phrasesignored")
                               or "srcdb_refseq" not in translated
                               or not any(term.split('"')[1].casefold() in translated for term in ncbi_terms)):
                    raise ValueError("NCBI could not verify the scoped query")
                if total is not None and total != number:
                    raise ValueError("NCBI result count changed during lookup")
                total = number
                page = result["idlist"]
                if len(page) != min(100, total - start) or entries.keys() & set(page):
                    raise ValueError("NCBI response count was incomplete")
                entries.update(dict.fromkeys(page, None))
                start += 100
            for accession in entries:
                try:
                    _, (_, urls, _) = accession_job(accession)
                    entry = query_protein_route(accession, urls[0])
                except (OSError, ValueError, TypeError, KeyError) as error:
                    ncbi.setdefault("unavailable_accessions", {})[accession] = str(error)
                    continue
                if not in_species(entry["organism"]):
                    continue
                version = entry["accession"]
                row = read_candidate({"primaryAccession": version, "sequence": {"value": entry["sequence"]},
                                      "organism": {"scientificName": entry["organism"]},
                                      "proteinDescription": {"recommendedName": {"fullName": {"value": entry["name"]}}}},
                                     step, masters, None)
                if row:
                    row.update(source=entry["source"], database="NCBI", reviewed=None, ncbi=[version],
                               sequence_version=version.rsplit(".", 1)[-1], sequence_sha256=fingerprint(row["sequence"]),
                               reason="NCBI 检索相关条目，目标催化方向待核验。",
                               retrieval_evidence=[{"scope": "live_reaction_query", "query": ncbi_expression,
                                                    "source": entry["source"], "accession": version}])
                    rows.append(row)
            ncbi["database_matches"] = total
            if ncbi.get("unavailable_accessions"):
                ncbi["status"] = "incomplete"
        except (OSError, ValueError, TypeError, KeyError) as error:
            ncbi.update(status="incomplete", reason=str(error))
    status = "incomplete" if "incomplete" in {uniprot["status"], ncbi["status"]} else "complete"
    return rows, {"status": status, "scope": "interactive_public_reaction", "uniprot": uniprot, "ncbi": ncbi}


def merge_reaction_candidates(rows, added):
    """Keep public provenance and distinct sequence versions in the interactive pool."""
    by_sequence = {row["sequence"]: row for row in rows}
    accessions = {row["accession"] for row in rows}
    for row in added:
        if existing := by_sequence.get(row["sequence"]):
            existing.setdefault("retrieval_evidence", []).extend(row["retrieval_evidence"])
            existing["exact_sequence_accessions"] = sorted(
                set(existing.get("exact_sequence_accessions", ())) | {row["accession"]})
        else:
            if row["accession"] in accessions:
                suffix = str(row.get("sequence_version") or row["sequence_sha256"][:12])
                alternative = f'{row["accession"]}.{suffix}'
                if alternative in accessions:
                    alternative = f'{row["accession"]}.{row["sequence_sha256"][:12]}'
                row = {**row, "accession": alternative, "original_accession": row["accession"]}
            by_sequence[row["sequence"]] = row
            accessions.add(row["accession"])
            rows.append(row)
    return rows
