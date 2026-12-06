"""Replay exact annotation and reference homology on the frozen Huang 2015 roster."""

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import gzip
import hashlib
from itertools import batched
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from zipfile import ZipFile

from enzyme_miner.compatibility.inputs import ACCESSION, provenance, pull, read_json, rows
from enzyme_miner.mining_homology import homology_retrieval
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import write_csv


RHEA = ROOT / "data/drfp_expansion"
RELATED_PUBLICATIONS = {"25848029", "25513739"}
BENCHMARK = ROOT / "results/phase3_ablation_final"
PANEL_ENTRY = "A02_Phosphatase/project_reproduction/huang2015_screening.local.json"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
INTERPRO_PFAM = "https://www.ebi.ac.uk/interpro/api/entry/pfam/"


def sha(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def verified_download(path, url, online):
    meta_path = path.with_name(path.name + ".meta.json")
    if path.is_file() and meta_path.is_file():
        metadata = provenance(path)
        if metadata["url"] != url:
            raise ValueError(f"Input URL differs for {path.name}")
        return metadata
    if not online:
        raise FileNotFoundError(path)
    body, headers = pull(url)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(body)
    metadata = {
        "url": url, "sha256": digest(path), "bytes": len(body),
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "release": headers.get("X-UniProt-Release"),
        "release_date": headers.get("X-UniProt-Release-Date"),
        "total": headers.get("X-Total-Results"), "link": headers.get("Link"),
    }
    write_json(meta_path, metadata)
    return metadata


def annotations(accessions, source, online):
    records = defaultdict(list)
    receipts = []
    if not all(ACCESSION.fullmatch(accession) for accession in accessions):
        raise ValueError("Unexpected identifier in the UniProt accession requests")
    for batch in batched(sorted(accessions), 24):
        terms = [f"(accession:{a} OR sec_acc:{a})" for a in batch]
        url = UNIPROT_SEARCH + "?" + urlencode({"query": " OR ".join(terms), "format": "json", "size": 500})
        path = source / ("uniprot_" + sha(url)[:16] + ".json")
        meta = verified_download(path, url, online)
        entries = read_json(path)["results"]
        if meta["link"] or meta["total"] is None or int(meta["total"]) != len(entries):
            raise ValueError(f"Unverified pagination for UniProt batch {path.name}")
        for entry in entries:
            for acc in ({entry["primaryAccession"], *entry.get("secondaryAccessions", [])} & set(batch)):
                records[acc].append(entry)
        receipts.append({**meta, "requested_accessions": list(batch), "file": path.name, "records": len(entries)})
    if not receipts[0]["release"] or len({r["release"] for r in receipts}) != 1:
        raise ValueError("UniProt responses do not have a consistent release")
    return records, receipts


def pfam_inputs(source, pfam, online):
    url = INTERPRO_PFAM + pfam + "/"
    verified_download(source / f"{pfam}.json", url, online)
    archive = source / f"{pfam}.hmm.gz"
    receipt = verified_download(archive, url + "?annotation=hmm", online)
    content = gzip.decompress(archive.read_bytes())
    if not content.startswith(b"HMMER3/"):
        raise ValueError(f"InterPro did not supply an HMMER profile for {pfam}")
    profile = source / f"{pfam}.hmm"
    profile.write_bytes(content)
    write_json(profile.with_name(profile.name + ".meta.json"),
               {"sha256": digest(profile), "bytes": len(content), "download": receipt})


def catalytic_evidence(entry, query, directions):
    if not query["rhea"]:
        return []
    valid = {directions["RHEA_ID_MASTER"], directions["RHEA_ID_LR"], directions["RHEA_ID_BI"]}
    valid = {"RHEA:" + value for value in valid}
    results = []
    for comment in entry.get("comments", []):
        if comment["commentType"] != "CATALYTIC ACTIVITY":
            continue
        reaction = comment["reaction"]
        identifiers = {r["id"] for r in reaction.get("reactionCrossReferences", []) if r["database"] == "Rhea"}
        directional = {r["reactionCrossReference"]["id"] for r in comment.get("physiologicalReactions", [])
                       if r.get("reactionCrossReference")}
        if identifiers & valid and (not directional or directional & valid):
            pubs = {ev["id"] for ev in reaction.get("evidences", []) if ev.get("source") == "PubMed"}
            direct = {ev["id"] for ev in reaction.get("evidences", [])
                      if ev.get("source") == "PubMed" and ev["evidenceCode"] == "ECO:0000269"}
            results.append({"rhea": sorted(identifiers), "directional_rhea": sorted(directional),
                            "direction_evidence": "explicit" if directional else "master_only",
                            "pubmed": sorted(pubs), "direct_pubmed": sorted(direct)})
    return results


def run(output, test_archive, *, online=False):
    from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue, search_catalogue
    from enzyme_miner.multichannel import DRFP_INDEX

    with ZipFile(test_archive) as archive:
        panel_bytes = archive.read(PANEL_ENTRY)
    panel = json.loads(panel_bytes)
    source = output / "sources"
    inputs = ("rhea-directions", "rhea2uniprot_sprot", "rhea2ec", "rhea-reactions")
    rhea_receipts = {name: provenance(RHEA / (name + ".tsv")) for name in inputs}
    directions = {row["RHEA_ID_MASTER"]: row for row in rows(RHEA / "rhea-directions.tsv", "\t")}
    masters = {str(query["rhea"]) for query in panel["queries"] if query["rhea"]}
    ec = defaultdict(set)
    for row in rows(RHEA / "rhea2ec.tsv", "\t"):
        if row["MASTER_ID"] in masters and row["DIRECTION"] in {"UN", "LR", "BI"}:
            ec[row["MASTER_ID"]].add(row["ID"])
    references = defaultdict(set)
    for row in rows(RHEA / "rhea2uniprot_sprot.tsv", "\t"):
        if row["MASTER_ID"] in masters and row["DIRECTION"] in {"UN", "LR", "BI"}:
            references[row["MASTER_ID"]].add(row["ID"])
    proteins = {r["sequence_sha256"]: {"sequence": r["sequence"], "sequence_id": r["sequence_sha256"],
                "length": len(r["sequence"]), "accession": r["accession"]} for r in panel["proteins"]}
    aliases = {r["accession"] for r in panel["proteins"]}
    if len(proteins) != len(panel["proteins"]) or any(sha(p["sequence"]) != key for key, p in proteins.items()):
        raise ValueError("Invalid fixed roster")
    combined, uniprot = annotations(aliases | set().union(*references.values()), source, online)
    mappings, exact = [], {}
    for key, protein in proteins.items():
        accession = protein["accession"]
        found = combined[accession]
        sequenced = [e for e in found if e.get("sequence", {}).get("value")]
        exact[key] = [e for e in sequenced if sha(e["sequence"]["value"]) == key]
        mappings.append({"accession": accession, "sequence_sha256": key,
            "status": ("exact" if exact[key] else "different_sequence" if sequenced else
                       "inactive_or_no_sequence" if found else "not_returned"),
            "returned_accessions": ";".join(sorted({e["primaryAccession"] for e in found})),
            "inactive_reasons": ";".join(sorted({e["inactiveReason"]["inactiveReasonType"]
                                                 for e in found if e.get("inactiveReason")})),
            "exact_matches": len(exact[key])})
    write_csv(output / "uniprot_mapping.csv", mappings)
    reference_audit, results = [], {}
    config = read_json(ROOT / "experiments/phase3_multispecies_hydrolysis.json")
    thresholds = config["sequence_thresholds"]
    similarity_threshold = config["minimum_drfp_tanimoto"]
    catalogue = read_catalogue(DEFAULT)
    curated = {r["rhea"] for r in read_json(DRFP_INDEX)["reactions"]}
    for query in panel["queries"]:
        master, assay = str(query["rhea"]), query["id"]
        target = directions.get(master)
        annotation_hits = {}
        for key, entries in exact.items():
            for entry in entries:
                evidence = catalytic_evidence(entry, query, target)
                declared_ecs = set()
                for description in entry.get("proteinDescription", {}).values():
                    names = description if isinstance(description, list) else [description]
                    declared_ecs.update(value["value"] for name in names if isinstance(name, dict)
                                        for value in name.get("ecNumbers", []))
                matching_ecs = sorted(declared_ecs & ec[master])
                if evidence or matching_ecs:
                    annotation_hits.setdefault(key, []).append({"accession": entry["primaryAccession"],
                        "reaction_evidence": evidence, "matching_ecs": matching_ecs,
                        "reviewed": entry["entryType"].startswith("UniProtKB reviewed")})
        seeds, pfams = {}, defaultdict(list)
        for accession in sorted(references[master]):
            entries = combined[accession]
            if len(entries) != 1 or not entries[0].get("sequence", {}).get("value"):
                reference_audit.append({"assay_id": assay, "accession": accession, "status": "unresolved_accession"})
                continue
            entry = entries[0]
            sequence = entry["sequence"]["value"]
            key = sha(sequence)
            evidence = catalytic_evidence(entry, query, target)
            direct = {p for row in evidence if row["direction_evidence"] == "explicit" for p in row["direct_pubmed"]}
            independent = sorted(direct - RELATED_PUBLICATIONS)
            if key in proteins or accession in aliases or entry["primaryAccession"] in aliases:
                status = "fixed_roster_exclusion"
            elif not independent:
                status = "no_independent_directional_experimental_citation"
            else:
                status = "included"
                seeds[accession] = {"accession": accession, "sequence": sequence, "sequence_sha256": key,
                                    "publication": independent, "reference_reaction": "RHEA:" + master}
                for ref in entry.get("uniProtKBCrossReferences", []):
                    if ref["database"] == "Pfam":
                        pfams[ref["id"]].append(accession)
            reference_audit.append({"assay_id": assay, "accession": accession, "sequence_sha256": key,
                                    "status": status, "explicit_direction_pmids": ";".join(sorted(direct))})
        result = {"rhea": query["rhea"], "rhea_direction": target, "matching_ecs": sorted(ec[master]),
                  "reaction_smiles": query["reaction_smiles"], "annotation_hits": annotation_hits,
                  "annotation_status": "complete_uniprot_accession_query" if target else "no_exact_rhea_or_ec_mapping",
                  "seed_status": "available" if seeds else "no_independent_reference",
                  "reference_profiles": dict(pfams), "homology": None}
        lookup = search_catalogue(catalogue, query["reaction_smiles"], similarity_threshold)
        matches = [r for r in lookup["matched_reactions"] if r["master"] != query["rhea"]
                   and r["reaction_smiles"] != lookup["query_smiles"]]
        result["drfp"] = {"threshold": similarity_threshold,
                          "searched_directional_records": lookup["searched_directional_records"],
                          "full_matches": len(lookup["matched_reactions"]), "strict_structural_matches": len(matches),
                          "strict_curated_matches": [{"rhea": r["rhea"], "score": r["drfp_tanimoto"]} for r in matches
                                                     if r["rhea"] in curated]}
        if seeds:
            for pfam in pfams:
                if not re.fullmatch(r"PF\d{5}", pfam):
                    raise ValueError(f"Unrecognized Pfam profile {pfam}")
                pfam_inputs(source, pfam, online)
            result["homology"] = homology_retrieval(seeds, pfams, {"proteins": proteins, "complete": True},
                ROOT / "data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe", source, output / assay,
                hmmer_deps=ROOT / "data/tools/sequence_audit_sources/deps", **thresholds)
            for candidate in result["homology"]["candidates"]:
                candidate.pop("sequence")
        results[assay] = result
    write_csv(output / "reference_audit.csv", reference_audit)
    write_json(output / "receipt.json", {"panel_sha256": hashlib.sha256(panel_bytes).hexdigest(), "roster_count": len(proteins),
        "roster_sha256": sha("\n".join(sorted(proteins))),
        "exact_uniprot_mappings": sum(bool(entries) for entries in exact.values()), "rhea_sources": rhea_receipts,
        "uniprot_pages": uniprot, "related_publications_excluded": sorted(RELATED_PUBLICATIONS),
        "sequence_thresholds": thresholds, "coverage": "Rhea and UniProt accession based fixed-roster replay",
        "drfp_catalogue_sha256": digest(DEFAULT), "curated_index_sha256": digest(DRFP_INDEX),
        "assays": results})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BENCHMARK / "fixed_a02")
    parser.add_argument("--test-archive", type=Path, default=BENCHMARK / "testset_audit/测试集.zip")
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()
    run(args.output, args.test_archive, online=args.online)
