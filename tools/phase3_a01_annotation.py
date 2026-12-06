"""Audit accession-linked annotations for the complete Esterase 2018 fixed panel."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from zipfile import ZipFile

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue
from enzyme_miner.ncbi_candidates import PROTEIN_ID, matching_version
from enzyme_miner.sources import digest, write_json
from tools.phase3_a02_ncbi import (archived_links, feature_qualifiers, function_qualifiers, gbseq_rows, ncbi_batches)
from tools.phase3_a02_retrieval import BENCHMARK, sha, verified_download
from tools.phase3_ablation import write_csv
from tools.phase3_assay_labels import named
from tools.phase3_fixed_similarity import panel_keys


NUCLEOTIDE_ID = re.compile(r"[A-Z]{1,2}\d{5,8}(?:\.\d+)?")
SEQUENCE_READ_ARCHIVE = re.compile(r"(?:[SED]R[APRSXZ])\d+")


def nucleotide_cds(path):
    records = {}
    for entry in gbseq_rows(path):
        version = entry.findtext("GBSeq_accession-version")
        if not version or version in records:
            raise ValueError("Missing or repeated NCBI nucleotide accession/version")
        annotations = []
        for feature in entry.findall(".//GBFeature"):
            if feature.findtext("GBFeature_key") != "CDS":
                continue
            fields = feature_qualifiers(feature)
            protein, *extra = sorted(fields["protein_id"]) or [None]
            translation, *variants = sorted(fields["translation"]) or [None]
            if not protein or extra or not PROTEIN_ID.fullmatch(protein) or not translation or variants:
                continue
            sequence = "".join(translation.upper().split()).removesuffix("*")
            annotations.append({"protein": protein, "sequence_sha256": sha(sequence), "nucleotide_version": version,
                                **function_qualifiers(fields)})
        records[version] = annotations
    return records


def checksum_recovery(protein, cache, online):
    key = protein["sequence_sha256"]
    checksum = hashlib.md5(protein["sequence"].encode("ascii"), usedforsecurity=False).hexdigest().upper()
    url = "https://rest.uniprot.org/uniparc/search?" + urlencode({"query": f"checksum:{checksum}", "format": "json", "size": 500})
    path = cache / f"checksum_{checksum}.json"
    try:
        receipt = verified_download(path, url, online)
        values = read_json(path)["results"]
        if receipt["link"] or receipt["total"] is None or int(receipt["total"]) != len(values):
            raise ValueError("Unverified UniParc checksum pagination")
        verified = [r for r in values if sha(r["sequence"]["value"]) == key]
        entries = [{"extraAttributes": {"uniParcId": r["uniParcId"]}} for r in verified]
        links, sources, status = archived_links(key, entries, cache, online)
        return links, {"checksum": checksum, "source_sha256": receipt["sha256"], "file": path.name,
                       "status": "exact_uniparc" if verified else "no_exact_uniparc",
                       "archived_sources": sources, "linked_archive_statuses": status}
    except (OSError, ValueError) as exc:
        return {}, {"checksum": checksum, "status": "checksum_query_failed", "detail": str(exc)}


def annotation_matches(records, neighbours):
    associations = {}
    for key, entries in records.items():
        for reaction in neighbours:
            rhea_ids = {f"RHEA:{reaction[field]}" for field in ("rhea", "master", "bidirectional")}
            for source in entries:
                ecs = sorted(set(reaction["ec"]) & set(source["complete_ec"]))
                annotated_rhea = {value.upper() for value in source["reaction_xrefs"]}
                rheas = sorted(rhea_ids & annotated_rhea)
                if f"RHEA:{reaction['opposite']}" in annotated_rhea and not rheas:
                    continue
                if ecs or rheas:
                    associations.setdefault(key, []).append({"source_reaction": reaction["rhea"],
                        "drfp_tanimoto": reaction.get("similarity"), "protein_accession": source["protein"],
                        "nucleotide_version": source.get("nucleotide_version"),
                        "matched_ec": ecs, "matched_rhea": rheas, "citation_scope": "functional_qualifier_citation_unknown"})
    return associations


def run(output, archive_path, fixed_r1_path, online):
    with ZipFile(archive_path) as archive:
        raw = archive.read(named(archive, "esterase2018_screening.local.json"))
        panel = json.loads(raw)
        label_blind_roster = panel_keys(archive, panel, "A01")
    cache = output / "sources"
    frozen = read_json(fixed_r1_path)
    if hashlib.sha256(raw).hexdigest() != frozen["panels"]["A01"]["panel_sha256"] or digest(DEFAULT) != frozen["catalogue_sha256"]:
        raise ValueError("A01 panel or reference chemistry catalogue differs from the R1 replay")
    by_source = {r["sequence_sha256"]: (r["source_accession"] or "").strip() for r in panel["proteins"]}
    nuc_ids = {s for s in by_source.values() if NUCLEOTIDE_ID.fullmatch(s)}
    aa_ids = {s for s in by_source.values() if PROTEIN_ID.fullmatch(s) and not SEQUENCE_READ_ARCHIVE.fullmatch(s)}
    nucleotide, nuc_receipts = ncbi_batches(nuc_ids, cache, online, database="nuccore", parse=nucleotide_cds)
    linked, evidence = defaultdict(set), defaultdict(list)
    for key, identifier in by_source.items():
        if identifier in aa_ids:
            linked[key].add(identifier)
        version = matching_version(identifier, nucleotide)
        for record in nucleotide.get(version, []):
            if record["sequence_sha256"] == key:
                evidence[key].append(record)
                linked[key].add(record["protein"])
    protein_ids = set().union(*linked.values())
    proteins, protein_receipts = ncbi_batches(protein_ids, cache, online)
    for key, identifiers in linked.items():
        for identifier in sorted(identifiers):
            version = matching_version(identifier, proteins)
            if version and proteins[version]["sequence_sha256"] == key:
                evidence[key].append({**proteins[version], "protein": version})
    rescue, lookup = {}, {}
    for item in panel["proteins"]:
        key = item["sequence_sha256"]
        if evidence[key]:
            continue
        rescue[key], lookup[key] = checksum_recovery(item, cache, online)
    archive_ids = set().union(*(set(ids) for ids in rescue.values())) - protein_ids
    recovered, recovery_receipts = ncbi_batches(archive_ids, cache, online)
    recovered.update(proteins)
    for key, identifiers in rescue.items():
        for identifier in sorted(identifiers):
            version = matching_version(identifier, recovered)
            if version and recovered[version]["sequence_sha256"] == key:
                evidence[key].append({**recovered[version], "protein": version, "link_sources": sorted(identifiers[identifier])})
    mappings = [{"panel_accession": item["accession"], "sequence_sha256": key, "reported_source": by_source[key],
        "ncbi_target_type": ("protein" if by_source[key] in aa_ids else "nucleotide" if by_source[key] in nuc_ids
                             else "sequence_read_archive" if SEQUENCE_READ_ARCHIVE.fullmatch(by_source[key]) else "other_or_missing"),
        "record_mapping": "exact" if evidence[key] else "unresolved_exact_sequence",
        "matched_protein_versions": ";".join(sorted({r["protein"] for r in evidence[key]})),
        "matched_nucleotide_versions": ";".join(sorted({r["nucleotide_version"] for r in evidence[key] if r.get("nucleotide_version")})),
        "checksum_status": lookup.get(key, {}).get("status")}
        for item in panel["proteins"] if (key := item["sequence_sha256"]) in label_blind_roster]
    catalogue = {r["rhea"]: r for r in read_catalogue(DEFAULT)["reactions"]}
    assays = {}
    for query in panel["queries"]:
        assay = query["id"]
        neighbours = [{**catalogue[r["rhea"]], "similarity": r["similarity"]}
                      for r in frozen["panels"]["A01"]["assays"][assay]["approved_neighbours"]]
        r1 = annotation_matches(evidence, neighbours)
        target = [catalogue[58149]] if assay == "ethyl_acetate_hydrolysis" else []
        assays[assay] = {"reaction_smiles": query["reaction_smiles"],
            "r1_association_reactions": [r["rhea"] for r in neighbours], "r1_ncbi_candidates": r1,
            "r0_status": "exact_rhea_and_ec" if target else "no_exact_rhea_mapping",
            "r0_ncbi_candidates": annotation_matches(evidence, target),
            "strict_evidence_status": "no_independent_functional_qualifier_citation_audit"}
    write_csv(output / "mapping.csv", mappings)
    write_json(output / "receipt.json", {"panel_sha256": hashlib.sha256(raw).hexdigest(),
        "fixed_r1_receipt_sha256": digest(fixed_r1_path), "mapping_sha256": digest(output / "mapping.csv"),
        "roster_count": len(label_blind_roster), "exact_mapped_sequences": sorted(key for key, entries in evidence.items() if entries),
        "sources": {"ncbi_nucleotide": nuc_receipts, "ncbi_protein": protein_receipts, "ncbi_fallback_protein": recovery_receipts,
                    "uniparc_checksum": lookup}, "assays": assays})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BENCHMARK / "fixed_a01_ncbi")
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    parser.add_argument("--fixed-r1", type=Path, default=BENCHMARK / "fixed_r1_receipt.json")
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()
    run(args.output, args.test_archive, args.fixed_r1, args.online)
