"""Freeze label-free protein libraries for independent retrieval."""

from pathlib import Path
from urllib.parse import urlencode

from .benchmarks import fingerprint
from .long_sequence import sequence_metadata, valid_protein_sequence
from .screening_retrieval import FIELDS, PAGE_SIZE, tsv_records
from .sources import UNIPROT, digest
from .uniprot_paging import collect_pages


def freeze_uniprot_library(expression, cache, *, refresh=False):
    """Fetch an explicit source scope without any reaction or protein length filter."""
    url = UNIPROT + "/search?" + urlencode({"query": expression, "fields": FIELDS, "format": "tsv", "size": PAGE_SIZE})
    result = collect_pages(url, cache, "text/tab-separated-values", tsv_records, lambda row: row["Entry"],
                           refresh=refresh)
    return library_from_uniprot({"query": expression, **result})


def library_from_uniprot(source):
    """Index distinct full sequences while retaining accession and version associations."""
    proteins, excluded = {}, []
    for row in source["records"]:
        accession, sequence = row["Entry"], row["Sequence"]
        if not valid_protein_sequence(sequence):
            excluded.append({"accession": accession, "reason": "missing_or_invalid_protein_sequence"})
            continue
        key = fingerprint(sequence)
        protein = proteins.setdefault(key, {"sequence_id": key, "accession": accession, "sequence": sequence,
                                           "length": len(sequence), "records": []})
        protein["records"].append({
            "accession": accession, "database": "UniProtKB", "reviewed": row["Reviewed"] == "reviewed",
            "taxonomy_id": row["Organism (ID)"], "refseq": row["RefSeq"],
            "genbank": row["EMBL"], **sequence_metadata(sequence, flag=row["Fragment"],
                                                      partial=row["Fragment"].casefold() == "fragment"),
        })
        flags = {item["sequence_completeness"] for item in protein["records"]}
        protein["sequence_completeness"] = "complete" if "complete" in flags else (
            "fragment" if flags == {"fragment"} else "unreported")
        protein["fragment"] = {"complete": False, "fragment": True, "unreported": None}[protein["sequence_completeness"]]
    return {"schema": 1, "source": {key: value for key, value in source.items() if key != "records"},
            "complete": source["complete"] and source["total"] == len(source["records"]),
            "accessions": len(source["records"]), "proteins": proteins, "excluded": excluded}


def verify_library(library):
    accessions = [alias.get("record_id", alias["accession"]) for row in library["proteins"].values() for alias in row["records"]]
    accessions.extend(row.get("record_id", row["accession"]) for row in library["excluded"])
    counts = len(set(accessions))
    if (library["schema"] != 1 or counts != library["accessions"] or
            counts != len(accessions) or (library["complete"] and
            (not library["source"]["complete"] or library["source"]["total"] != counts)) or
            any(key != row["sequence_id"] or not valid_protein_sequence(row["sequence"])
                or key != fingerprint(row["sequence"]) or row["length"] != len(row["sequence"])
                for key, row in library["proteins"].items())):
        raise ValueError("Protein library manifest is inconsistent")
    return library


def manifest_receipt(path, manifest):
    return {"manifest_sha256": digest(Path(path)), "complete": manifest["complete"],
            "accessions": manifest["accessions"], "distinct_sequences": len(manifest["proteins"]),
            "excluded": manifest["excluded"], "source": manifest["source"]}
