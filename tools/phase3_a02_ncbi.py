"""Verify NCBI annotation evidence on the frozen, label-blind Huang 2015 roster."""

import argparse
from collections import defaultdict
import hashlib
from itertools import batched
import json
from pathlib import Path
import re
from time import sleep
from urllib.parse import urlencode
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.ncbi_candidates import EUTILS, PROTEIN_ID, matching_version, xref_links
from enzyme_miner.sources import digest, write_json
from tools.phase3_a02_retrieval import BENCHMARK, PANEL_ENTRY, sha, verified_download
from tools.phase3_ablation import write_csv


def fixed_uniprot(path, receipt):
    index = defaultdict(list)
    for page in receipt["uniprot_pages"]:
        source = path / page["file"]
        if digest(source) != page["sha256"]:
            raise ValueError(f"UniProt page hash disagrees with retrieval receipt: {source.name}")
        for entry in read_json(source)["results"]:
            accessions = {entry["primaryAccession"], *entry.get("secondaryAccessions", [])}
            for alias in accessions.intersection(page["requested_accessions"]):
                index[alias].append(entry)
    return index


def archived_links(key, entries, cache, online):
    identifiers = {e.get("extraAttributes", {}).get("uniParcId", "") for e in entries}
    links, pages, statuses = defaultdict(set), [], []
    for identifier in sorted(identifiers):
        if not re.fullmatch(r"UPI[0-9A-F]+", identifier):
            continue
        path = cache / f"{identifier}.json"
        try:
            meta = verified_download(path, f"https://rest.uniprot.org/uniparc/{identifier}.json", online)
            data = read_json(path)
            pages.append({"uniparc": identifier, "sha256": meta["sha256"], "url": meta["url"]})
        except (OSError, ValueError) as exc:
            statuses.append({"uniparc": identifier, "status": "fetch_failed", "detail": str(exc)})
            continue
        if data["uniParcId"] != identifier or sha(data["sequence"]["value"]) != key:
            statuses.append({"uniparc": identifier, "status": "different_sequence"})
            continue
        matches = defaultdict(set)
        for record in data["uniParcCrossReferences"]:
            if record["active"] is not True or record["database"] not in {"RefSeq", "EMBL", "EMBL_CON", "EMBLWGS"}:
                continue
            accession = record["id"]
            if "." not in accession and re.fullmatch(r"\d+", str(record.get("version", ""))):
                accession += "." + str(record["version"])
            if PROTEIN_ID.fullmatch(accession):
                matches[record["database"]].add(accession)
        # Primary assembly accessions take precedence over redundant whole-genome shotgun aliases.
        tier = ("RefSeq",) if matches["RefSeq"] else ("EMBL", "EMBL_CON") if matches["EMBL"] or matches["EMBL_CON"] else ("EMBLWGS",)
        for database in tier:
            for accession in matches[database]:
                links[accession].add(f"UniParc active {database}")
        statuses.append({"uniparc": identifier, "status": "verified", "queried_tier": list(tier),
            "eligible_links_by_database": {provider: len(items) for provider, items in sorted(matches.items()) if items}})
    return links, pages, statuses


def gbseq_rows(path):
    root = ET.parse(path).getroot()
    if root.tag != "GBSet":
        raise ValueError(f"Unexpected NCBI response: {root.tag}")
    return root.findall("GBSeq")


def feature_qualifiers(feature):
    qualifiers = defaultdict(set)
    for field in feature.findall(".//GBQualifier"):
        qualifiers[field.findtext("GBQualifier_name")].add(field.findtext("GBQualifier_value") or "")
    return qualifiers


def function_qualifiers(qualifiers):
    return {"complete_ec": sorted(q for q in qualifiers["EC_number"] if re.fullmatch(r"\d+\.\d+\.\d+\.\d+", q)),
            "reaction_xrefs": sorted(x for x in qualifiers["db_xref"] if re.fullmatch(r"Rhea:\d+", x, re.I))}


def protein_records(path):
    records = {}
    for row in gbseq_rows(path):
        accession = row.findtext("GBSeq_accession-version") or ""
        sequence = "".join((row.findtext("GBSeq_sequence") or "").split()).upper().removesuffix("*")
        if not PROTEIN_ID.fullmatch(accession) or "." not in accession or not sequence:
            raise ValueError("NCBI returned an incomplete protein record")
        if accession in records:
            raise ValueError(f"Repeated accession/version in NCBI response: {accession}")
        records[accession] = {"sequence_sha256": sha(sequence),
            **function_qualifiers(feature_qualifiers(row)),
            "record_pmids": sorted({x.text for x in row.findall(".//GBReference_pubmed") if x.text}),
            "updated": row.findtext("GBSeq_update-date")}
    return records


def ncbi_batches(accessions, cache, online, *, database="protein", parse=protein_records):
    result, sources = {}, []
    for chunk in batched(sorted(accessions), 40):
        url = EUTILS + "efetch.fcgi?" + urlencode({"db": database, "id": ",".join(chunk),
            "rettype": "gp" if database == "protein" else "gb", "retmode": "xml", "tool": "enzyme_miner"})
        path = cache / f"ncbi_{sha(url)[:16]}.xml"
        try:
            sleep(.36)
            receipt = verified_download(path, url, online)
            batch = parse(path)
        except (OSError, ValueError, ET.ParseError) as error:
            sources.append({"accessions": list(chunk), "url": url, "status": "failed", "detail": str(error)})
            continue
        result.update(batch)
        sources.append({"accessions": list(chunk), "url": url, "sha256": receipt["sha256"],
            "file": path.name, "status": "parsed", "returned_versions": len(batch),
            "unresolved_versions": [key for key in chunk if matching_version(key, batch) is None]})
    return result, sources


def run(retrieval, test_archive, online):
    previous = read_json(retrieval / "receipt.json")
    with ZipFile(test_archive) as archive:
        raw = archive.read(PANEL_ENTRY)
    if hashlib.sha256(raw).hexdigest() != previous["panel_sha256"]:
        raise ValueError("Wrong Huang panel release")
    panel = json.loads(raw)
    cache = retrieval / "ncbi_sources"
    entries = fixed_uniprot(retrieval / "sources", previous)
    links, pages, archived_status = defaultdict(lambda: defaultdict(set)), [], {}
    for protein in panel["proteins"]:
        accession, key = protein["accession"], protein["sequence_sha256"]
        current = entries[accession]
        for entry in current:
            sequence = entry.get("sequence", {}).get("value")
            if sequence and sha(sequence) == key:
                for database, linked, _ in xref_links(entry):
                    if linked:
                        links[key][linked].add(f"UniProtKB {database}")
        if not links[key]:
            recovered, raw_pages, statuses = archived_links(key, current, cache, online)
            for linked, providers in recovered.items():
                links[key][linked].update(providers)
            pages.extend(raw_pages)
            archived_status[key] = statuses
    all_ids = {accession for group in links.values() for accession in group}
    primary_ids = {accession for group in links.values() for accession, sources in group.items()
                   if any(s.startswith("UniProtKB ") or s == "UniParc active RefSeq" for s in sources)}
    records, batches = ncbi_batches(primary_ids, cache, online)
    additional_records, additional_batches = ncbi_batches(all_ids - primary_ids, cache, online)
    records.update(additional_records)
    batches.extend(additional_batches)
    mappings, exact = [], defaultdict(dict)
    for protein in panel["proteins"]:
        key = protein["sequence_sha256"]
        verified = {}
        mismatches, unresolved = [], []
        for accession in sorted(links[key]):
            version = matching_version(accession, records)
            if version is None:
                unresolved.append(accession)
            elif records[version]["sequence_sha256"] != key:
                mismatches.append(version)
            else:
                verified.setdefault(version, set()).update(links[key][accession])
        exact[key] = {version: {**records[version], "link_sources": sorted(providers)}
                      for version, providers in sorted(verified.items())}
        mappings.append({"panel_accession": protein["accession"], "sequence_sha256": key,
            "source_links": len(links[key]), "exact_version_records": len(verified),
            "matched_versions": ";".join(sorted(verified)), "different_sequence_versions": ";".join(sorted(set(mismatches))),
            "unresolved_accessions": ";".join(unresolved),
            "mapping_status": ("exact" if verified else "no_link" if not links[key]
                               else "no_exact_version_in_returned_records" if mismatches else "unresolved_version"),
            "uniparc_fallback": json.dumps(archived_status.get(key, []), ensure_ascii=False)})
    assay_results = {}
    for assay, entry in previous["assays"].items():
        directions = entry["rhea_direction"] or {}
        matching_rhea = {"RHEA:" + directions[d] for d in ("RHEA_ID_MASTER", "RHEA_ID_LR", "RHEA_ID_BI") if d in directions}
        target_ec = set(entry["matching_ecs"])
        matches = {}
        for key, returned in exact.items():
            evidence = []
            for version, record in returned.items():
                ec = sorted(target_ec.intersection(record["complete_ec"]))
                rhea = sorted(matching_rhea.intersection(x.upper() for x in record["reaction_xrefs"]))
                if ec or rhea:
                    evidence.append({"accession_version": version, "matching_ecs": ec, "matching_rhea": rhea,
                        "source": record["link_sources"], "record_pmids": record["record_pmids"],
                        "citation_scope": "record_only_not_linked_to_functional_qualifier"})
            if evidence:
                matches[key] = evidence
        assay_results[assay] = {"rhea": entry["rhea"], "matching_ecs": sorted(target_ec), "candidates": matches,
            "status": "accession_linked_scope" if matching_rhea else "no_exact_rhea_or_ec_mapping"}
    output = retrieval / "ncbi_annotation_receipt.json"
    write_csv(retrieval / "ncbi_mapping.csv", mappings)
    write_json(output, {"protocol": "UniProtKB-linked NCBI Protein and UniParc active RefSeq, EMBL or WGS tier fallback",
        "parent_sha256": digest(retrieval / "receipt.json"), "roster_sha256": previous["roster_sha256"],
        "roster_count": len(mappings), "linked_protein_accessions": len(all_ids),
        "resolved_requested_accessions": sum(matching_version(accession, records) is not None for accession in all_ids),
        "panel_with_accession_links": sum(bool(group) for group in links.values()),
        "panel_with_exact_annotation_records": sum(bool(versions) for versions in exact.values()),
        "uniparc_sources": pages, "ncbi_sources": batches, "mapping_sha256": digest(retrieval / "ncbi_mapping.csv"),
        "assays": assay_results})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retrieval", type=Path, default=BENCHMARK / "fixed_a02")
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()
    run(args.retrieval, args.test_archive, args.online)
