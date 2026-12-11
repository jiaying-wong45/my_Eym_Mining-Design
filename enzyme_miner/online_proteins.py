"""Read scoped public protein responses without creating source files."""

import csv
import json
import re
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode

from .benchmarks import fingerprint
from .compatibility.inputs import pull
from .long_sequence import valid_protein_sequence
from .ncbi_candidates import fasta_records, matching_version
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


def query_protein_route(accession, url):
    is_uniprot = bool(UNIPROT_ID.fullmatch(accession))
    body, _ = pull(url, "application/json" if is_uniprot else "text/plain")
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
