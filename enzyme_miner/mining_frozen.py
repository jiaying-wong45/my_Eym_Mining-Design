"""Project retrieval evidence onto a versioned full-sequence search universe."""

from collections import defaultdict
from functools import lru_cache
import re
import os
import json
from pathlib import Path

from .sources import ROOT, digest


CURRENT_LIBRARY = ROOT / "results/phase3_final/library_v2/protein_library.json.gz"
CURRENT_SHA256 = "3f40d3a020c6cb4bd836861bac07c480177df734a7edeb233db57ea6b8bda5fa"
RHEA_ID = re.compile(r"(?:RHEA:)?(\d+)", re.I)
COMPLETE_EC = re.compile(r"\d+\.\d+\.\d+\.\d+")


def snapshot_path():
    value = os.environ.get("ENZYME_MINER_LIBRARY_OVERLAY")
    return Path(value).resolve() if value else None


def retrieval_revision():
    legacy = os.environ.get("ENZYME_MINER_LONGSEQ_RUN") in {"R00", "R10", "G00", "M00"}
    path = snapshot_path()
    return ["original" if legacy else "exact-v1", digest(path) if path else None]


def apply_overlay(library, sha, path):
    """Overlay annotations only. All sequence-based indices still require the original hash."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["schema"] != 1 or data["base_sha256"] != sha or not data["receipts"] or not all(
            r["complete"] and r["total"] == r["received"] > 0 for r in data["receipts"]):
        raise ValueError("Mismatched protein index or incomplete provider pages")
    records = data["records"].copy()
    for sid, protein in library["proteins"].items():
        for record in protein["records"]:
            if record.get("database") != "UniProtKB":
                continue
            x = records.pop(record["accession"], None)
            if (not x or x["sequence_id"] != sid or x["taxon"] != str(record["taxonomy_id"])
                    or str(x["version"]) != str(record["entry_version"])):
                raise ValueError("Mismatched sequence, taxon or entry version")
            refs = x["xrefs"]
            record["uniprot_aliases"] = sorted(set(x["secondary"]) | set(record.get("uniprot_aliases", [])))
            record["pdb"] = sorted(set(refs.get("PDB", [])) | set(record.get("pdb", [])))
            aliases = set(filter(None, (record.get("refseq") or "").split(";")))
            record["refseq"] = ";".join(sorted(aliases | set(refs.get("RefSeq", []))))
            for attr, db in (("interpro", "InterPro"), ("pfam", "Pfam")):
                record[attr] = list(dict.fromkeys([*record.get(attr, []), *refs.get(db, [])]))
    if records:
        raise ValueError("Overlay contains unknown accessions")


def link_exact(row, library, accepts=None):
    """Use records from other sources only on equal full sequences within scope."""
    protein = library["proteins"].get(row["sequence_id"])
    if not protein or protein["sequence"] != row["sequence"]:
        return row
    records = [r for r in protein["records"] if not accepts or accepts(r)]
    if not records:
        return row
    return {**row, "records": [*row.get("records", ()), *records]}


def library_context(path):
    from .ezhit_full_worker import read_library

    library, sha = read_library(path)
    extra = {}
    version = library["source"].get("release")
    if (overlay := snapshot_path()) and Path(path).resolve() == CURRENT_LIBRARY.resolve():
        apply_overlay(library, sha, overlay)
        extra = {"snapshot_sha256": digest(overlay)}
        version += "+" + extra["snapshot_sha256"][:12]
    return library, {**extra, "version": version, "sha256": sha,
                     "manifest_sha256": digest(path), "sequences": len(library["proteins"]),
                     "source_records": library["accessions"], "complete": library["complete"]}


def in_library(result, library, metadata):
    """Keep external evidence for exact matches, with frozen records as the sequence authority."""
    rows, outside = [], 0
    for row in result["candidates"]:
        sequence = library["proteins"].get(row["sequence_id"])
        if sequence is None:
            outside += 1
            continue
        external = {key: value for key, value in row.items() if key != "records"}
        rows.append({**external, **sequence, "records": [*sequence["records"], *row.get("records", ())],
                     "retrieval_accession": row["accession"]})
    return {**result, "database": metadata, "candidates": rows, "out_of_scope_records": outside}


@lru_cache(maxsize=1)
def annotation_index(path, sha):
    """Keep separate accession records for each exact-sequence annotation."""
    from .ezhit_full_worker import read_library

    library, observed = read_library(path)
    if observed != sha:
        raise ValueError("Frozen annotation index library hash differs")
    rhea, ec = defaultdict(list), defaultdict(list)
    for key, protein in library["proteins"].items():
        for record in protein["records"]:
            for identifier in RHEA_ID.findall(record.get("rhea") or ""):
                rhea[int(identifier)].append((key, record))
            for code in COMPLETE_EC.findall(record.get("ec") or ""):
                ec[code].append((key, record))
    return rhea, ec


def annotation_links(annotations, identifiers, codes=(), *, opposite=None):
    rhea, ec = annotations
    links = {}
    for code in codes:
        for key, record in ec.get(code, ()):
            links[key, record.get("record_id", record["accession"])] = (record, False)
    for identifier in identifiers:
        for key, record in rhea.get(identifier, ()):
            links[key, record.get("record_id", record["accession"])] = (record, True)
    directional = identifiers[:-1] if opposite is not None else identifiers
    for (key, _), (record, exact) in links.items():
        annotated = {int(value) for value in RHEA_ID.findall(record.get("rhea") or "")}
        if opposite not in annotated or annotated.intersection(directional):
            yield key, record, exact


def similarity_candidates(matches, library, annotations, archived_directions):
    """Collect curated industrial associations from the same frozen sequences as the other channels."""
    from .mining_similarity import catalytic_annotation

    combined, queries = {}, []
    for match in matches:
        identifiers = (match["rhea"], match["bidirectional"], match["master"])
        codes = match["ec"]
        if match["rhea"] not in archived_directions:
            queries.append({"rhea": match["rhea"], "status": "structure_only", "ec": codes})
            continue
        linked = list(annotation_links(annotations, identifiers, codes, opposite=match["opposite"]))
        for key, record, exact in linked:
            row = combined.setdefault(key, {**library["proteins"][key], "evidence": []})
            row["evidence"].append({"source_rhea": match["rhea"], "source": match["source"],
                                    "source_database": record.get("database"), "accession": record["accession"],
                                    "refseq": record.get("refseq"), "genbank": record.get("genbank"),
                                    "ec": codes, "direction": match["direction"],
                                    "drfp_tanimoto": match["drfp_tanimoto"],
                                    "reaction_smiles": match["reaction_smiles"],
                                    "match_type": "rhea_annotation" if exact else "full_ec_annotation",
                                    "catalytic_annotations": catalytic_annotation(record.get("catalytic_activity") or "", match)})
        queries.append({"rhea": match["rhea"], "status": "frozen_annotations", "ec": codes,
                        "records_matched": len(linked), "query_rhea": list(identifiers)})
    return list(combined.values()), queries
