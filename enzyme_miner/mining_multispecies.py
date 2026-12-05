"""Freeze complete strain references from UniProtKB and versioned RefSeq assemblies."""

import csv
from datetime import datetime, timezone
import gzip
import hashlib
import re
import shutil
from urllib.parse import urlencode
from urllib.request import build_opener, ProxyHandler, Request

from .benchmarks import fingerprint
from .compatibility.inputs import provenance, pull
from .long_sequence import sequence_metadata, valid_protein_sequence
from .mining_library import library_from_uniprot, verify_library
from .screening_retrieval import FIELDS, PAGE_SIZE, TSV_FIELDS
from .sources import UNIPROT, digest, https_proxy, write_json
from .uniprot_paging import collect_pages


ENRICHED_FIELDS = FIELDS + ",organism_name,protein_name,xref_interpro,sequence_version,version"
ENRICHED_HEADERS = (*TSV_FIELDS, "Organism", "Protein names", "InterPro", "Sequence version", "Entry version")


def parse_uniprot(body):
    reader = csv.DictReader(body.decode("utf-8-sig").splitlines(), delimiter="\t")
    if tuple(reader.fieldnames or ()) != ENRICHED_HEADERS:
        raise ValueError("Unexpected UniProtKB annotation fields")
    rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError("Incomplete TSV rows from UniProtKB")
    return rows


def fetch_refseq_fasta(url, path, expected_md5):
    partial = path.with_suffix(path.suffix + ".part")

    def verified():
        if not partial.is_file():
            return False
        with partial.open("rb") as handle:
            return hashlib.file_digest(handle, lambda: hashlib.md5(usedforsecurity=False)).hexdigest() == expected_md5

    if not verified():
        offset = partial.stat().st_size if partial.is_file() else 0
        headers = {"Range": f"bytes={offset}-"} if offset else {}
        proxy = https_proxy()
        opener = build_opener(ProxyHandler({"https": proxy})) if proxy else build_opener()
        with opener.open(Request(url, headers=headers), timeout=30) as response:
            if response.status == 206:
                if not response.headers.get("Content-Range", "").startswith(f"bytes {offset}-"):
                    raise ValueError("RefSeq returned a different resume offset")
                mode = "ab"
            elif response.status == 200:
                mode = "wb"
            else:
                raise ValueError(f"Unexpected RefSeq transfer status {response.status}")
            with partial.open(mode) as handle:
                shutil.copyfileobj(response, handle)
            modified = response.headers.get("Last-Modified")
    else:
        modified = None
    if not verified():
        raise ValueError("RefSeq FASTA differs from the official assembly checksum. Partial bytes were retained.")
    partial.replace(path)
    return modified


def refseq_archive(assembly, work):
    name = assembly["assembly"]
    if not re.fullmatch(r"GCF_\d{9}\.\d+_[\w.-]+", name):
        raise ValueError("Expected a versioned RefSeq assembly archive")
    work.mkdir(parents=True, exist_ok=True)
    prefix = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{name[4:7]}/{name[7:10]}/{name[10:13]}/{name}"
    filename = f"{name}_protein.faa.gz"
    path = work / filename
    url = f"{prefix}/{filename}"
    if not path.is_file() or not path.with_name(filename + ".meta.json").is_file():
        manifest, _ = pull(f"{prefix}/md5checksums.txt")
        checksums = dict(line.split(maxsplit=1)[::-1] for line in manifest.decode().splitlines() if line.strip())
        expected = checksums["./" + filename]
        modified = fetch_refseq_fasta(url, path, expected)
        write_json(path.with_name(filename + ".meta.json"), {
            "sha256": digest(path), "provider_md5": expected, "url": url,
            "annotation_last_modified": modified,
            "retrieved_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), **assembly,
        })
    receipt = provenance(path)
    if receipt["url"] != url or receipt["taxonomy_id"] != assembly["taxonomy_id"]:
        raise ValueError("RefSeq cache provenance disagrees with the frozen strain")
    return path, receipt


def fasta_proteins(path):
    accession, title, chunks = None, "", []
    with gzip.open(path, "rt", encoding="utf-8") as fasta:
        for line in fasta:
            if line.startswith(">"):
                if accession is not None:
                    yield accession, title, "".join(chunks)
                accession, _, title = line[1:].strip().partition(" ")
                chunks = []
            else:
                chunks.append(line.strip())
        if accession is not None:
            yield accession, title, "".join(chunks)


def freeze_multispecies(config, workspace, *, refresh=False):
    query = config["protein_library_query"]
    url = UNIPROT + "/search?" + urlencode({"query": query, "fields": ENRICHED_FIELDS, "format": "tsv", "size": PAGE_SIZE})
    result = collect_pages(url, workspace / "multispecies_pages", "text/tab-separated-values", parse_uniprot,
                           lambda row: row["Entry"], refresh=refresh)
    library = library_from_uniprot({"query": query, **result})
    records = {row["Entry"]: row for row in result["records"]}
    for protein in library["proteins"].values():
        for alias in protein["records"]:
            raw = records[alias["accession"]]
            alias.update(organism=raw["Organism"], protein_name=raw["Protein names"],
                         pfam=raw["Pfam"].split(";") if raw["Pfam"] else [],
                         interpro=raw["InterPro"].split(";") if raw["InterPro"] else [],
                         rhea=raw["Rhea ID"], ec=raw["EC number"], catalytic_activity=raw["Catalytic activity"],
                         sequence_version=raw["Sequence version"], entry_version=raw["Entry version"],
                         database_release=result["release"])
    sources = {"UniProtKB": {"query": query, "release": result["release"], "downloaded": len(records),
                              "provider_total": result["total"], "complete": library["complete"],
                              "pages": len(result["pages"]), "cache_pages": result["cached_pages"]}, "RefSeq": []}
    seen = set(records)
    for assembly in config.get("refseq_assemblies", ()):
        try:
            path, receipt = refseq_archive(assembly, workspace / "refseq")
            incoming = list(fasta_proteins(path))
            ids = {row[0] for row in incoming}
            if not ids or len(ids) != len(incoming) or ids.intersection(seen):
                raise ValueError("Duplicate accession or empty RefSeq protein archive")
        except (OSError, ValueError, KeyError) as error:
            sources["RefSeq"].append({"assembly": assembly["assembly"], "complete": False, "error": str(error)})
            library["complete"] = False
            continue
        overlap = 0
        for accession, title, sequence in incoming:
            if not valid_protein_sequence(sequence):
                library["excluded"].append({"accession": accession, "reason": "missing_or_invalid_protein_sequence"})
                continue
            key = fingerprint(sequence)
            overlap += key in library["proteins"]
            flags = sequence_metadata(sequence, flag=title if "partial" in title.lower() else "")
            row = library["proteins"].setdefault(key, {
                "sequence_id": key, "accession": accession, "sequence": sequence, "records": [], **flags,
            })
            row["records"].append({
                "accession": accession, "database": "RefSeq", "refseq": accession, "protein_name": title,
                "taxonomy_id": assembly["taxonomy_id"], "organism": assembly["organism"],
                "assembly": assembly["assembly"], "database_release": receipt["annotation_last_modified"],
                "sequence_version": accession.rpartition(".")[2], "reviewed": None, **flags,
            })
        seen.update(ids)
        library["accessions"] += len(incoming)
        sources["RefSeq"].append({**receipt, "complete": True, "downloaded": len(incoming),
                                 "merged_exact_sequence": overlap})
    library["source"].update({"total": library["accessions"] if library["complete"] else None,
                              "complete": library["complete"],
                              "providers": sources, "frozen_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                              "uniref50_90": "not_materialized"})
    return verify_library(library)
