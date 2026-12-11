"""Project retrieval evidence onto a versioned full-sequence search universe."""

from collections import defaultdict
from functools import lru_cache
import re

from .sources import ROOT, digest


CURRENT_LIBRARY = ROOT / "results/phase3_final/library_v2/protein_library.json.gz"
CURRENT_SHA256 = "3f40d3a020c6cb4bd836861bac07c480177df734a7edeb233db57ea6b8bda5fa"
RHEA_ID = re.compile(r"(?:RHEA:)?(\d+)", re.I)
COMPLETE_EC = re.compile(r"\d+\.\d+\.\d+\.\d+")


def library_context(path):
    from .ezhit_full_worker import read_library

    library, sha = read_library(path)
    return library, {"version": library["source"].get("release"), "sha256": sha,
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
