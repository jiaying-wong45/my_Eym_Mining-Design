"""Freeze an incremental, provider-scoped protein-library release."""

import argparse
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlencode

from .benchmarks import fingerprint
from .compatibility.inputs import read_json
from .ezhit_full_worker import read_library
from .long_sequence import sequence_metadata, valid_protein_sequence
from .mining_library import verify_library
from .mining_multispecies import freeze_multispecies
from .sources import ROOT, digest, write_json
from .uniprot_paging import collect_pages, json_records


BASELINE = ROOT / "experiments" / "phase3_multispecies_protein_library.json.gz"
DEFAULT_SOURCES = ROOT / "data" / "phase3_expansion"
UNIREF = "https://rest.uniprot.org/uniref/search"


def uniref_release(taxonomy, identity, cache):
    query = f"(identity:{identity}) AND (taxonomy_id:{taxonomy})"
    url = UNIREF + "?" + urlencode({"query": query, "format": "json", "size": 500})
    result = collect_pages(url, cache, "application/json", json_records, lambda row: row["id"])
    records = result.pop("records")
    accepted, exclusions = [], []
    database = {"0.9": "UniRef90", "0.5": "UniRef50"}[identity]
    for cluster in records:
        accession = cluster["id"]
        rep = cluster.get("representativeMember", {})
        sequence = rep.get("sequence", {}).get("value", "")
        if not accession.startswith(database + "_"):
            raise ValueError(f"Unexpected clustering level for {accession}")
        if str(rep.get("organismTaxId")) != str(taxonomy):
            exclusions.append({"accession": accession, "reason": "representative_outside_frozen_taxon",
                               "representative_taxonomy": rep.get("organismTaxId")})
            continue
        if not valid_protein_sequence(sequence) or rep.get("sequenceLength") != len(sequence):
            exclusions.append({"accession": accession, "reason": "missing_or_invalid_representative_sequence"})
            continue
        crossrefs = {name: rep[name] for name in ("uniref50Id", "uniref90Id", "uniref100Id", "uniparcId") if rep.get(name)}
        accepted.append((sequence, {"accession": accession, "database": database, "database_release": result["release"],
                                    "cluster_updated": cluster.get("updated"), "cluster_size": cluster.get("memberCount"),
                                    "taxonomy_id": str(taxonomy), "organism": rep.get("organismName"), "reviewed": None,
                                    "uniprot_accessions": rep.get("accessions", []), "uniref": list(crossrefs.values()),
                                    "representative_crossrefs": crossrefs, "protein_name": rep.get("proteinName"),
                                    "source": f"https://www.uniprot.org/uniref/{accession}",
                                    **sequence_metadata(sequence)}))
    return accepted, {key: result.get(key) for key in ("release", "total", "complete", "pages", "cached_pages", "error")} | {
        "query": query, "database": database, "downloaded": len(records), "included": len(accepted),
        "excluded_representatives": exclusions,
    }


def record_key(record):
    return (record.get("database"), record["accession"], record.get("sequence_version"), record.get("database_release"))


def versions_by_accession(lookup, record, sequence_id):
    key = (record.get("database") or "unspecified", record["accession"])
    lookup.setdefault(key, set()).add(sequence_id)


def merge_additions(parent, proteins, exclusions):
    """An accession with a changed sequence gets a separate record and retains its original ID."""
    identities, accession_versions, known = {}, {}, set(parent["proteins"])
    for key, row in parent["proteins"].items():
        for record in row["records"]:
            identities[record_key(record)] = key
            versions_by_accession(accession_versions, record, key)
    for sequence, entry in proteins:
        key = fingerprint(sequence)
        identity = record_key(entry)
        previous = identities.get(identity)
        if previous == key:
            record = next(item for item in parent["proteins"][key]["records"] if record_key(item) == identity)
            context = {field: entry[field] for field in ("assembly", "organism", "taxonomy_id", "source") if field in entry}
            if any(record.get(field) != value for field, value in context.items()):
                sources = record.setdefault("additional_sources", [])
                if context not in sources:
                    sources.append(context)
            continue
        if previous is not None:
            raise ValueError(f"A provider release reports two sequences for {entry['accession']}")
        row = parent["proteins"].setdefault(key, {"sequence_id": key, "accession": entry["accession"],
                                             "sequence": sequence, "records": [], **sequence_metadata(sequence)})
        row["records"].append(entry)
        identities[identity] = key
        versions_by_accession(accession_versions, entry, key)
    parent["excluded"].extend(exclusions)
    # Namespace provider records and preserve multiple source versions of identical or divergent sequences.
    for key, row in parent["proteins"].items():
        for record in row["records"]:
            record["record_id"] = fingerprint(json.dumps([*record_key(record), key]))
    for record in parent["excluded"]:
        record["record_id"] = fingerprint(json.dumps([*record_key(record), "excluded"]))
    parent["accessions"] = len(identities) + len(parent["excluded"])
    return {"new_distinct_sequences": len(parent["proteins"].keys() - known),
            "accessions_with_multiple_sequences": [{"database": db, "accession": accession,
                                                     "sequence_ids": sorted(keys)}
                                                    for (db, accession), keys in sorted(accession_versions.items())
                                                    if len(keys) > 1]}


def freeze(parent_path, config, source, output):
    parent, parent_hash = read_library(parent_path)
    if not parent["complete"]:
        raise ValueError("The parent library is incomplete")
    if (output / "protein_library.json.gz").exists():
        raise ValueError("This version already exists. Use it as the parent of a new release.")
    parent_count = len(parent["proteins"])
    added = freeze_multispecies(config, source)
    source_receipts = {"proteomes": added["source"]["providers"], "clusters": []}
    arrivals = [(row["sequence"], record) for row in added["proteins"].values() for record in row["records"]]
    ready = added["complete"] and added["accessions"] > 0
    for taxonomy in config["uniref_taxonomy"]:
        for level in ("0.9", "0.5"):
            records, receipt = uniref_release(taxonomy, level, source / "uniref_pages")
            arrivals.extend(records)
            source_receipts["clusters"].append(receipt)
            ready = ready and receipt["complete"] and bool(records)
    write_json(output / "source_receipt.json", {"complete": ready, **source_receipts})
    if not ready:
        raise ValueError("An upstream sequence scope was incomplete or empty. Cached pages were retained.")
    delta = merge_additions(parent, arrivals, added["excluded"])
    parent["source"] = {"total": parent["accessions"], "complete": True, "release": config["version"],
                        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
                        "parent_sha256": parent_hash, "parent_sequences": parent_count,
                        "scopes": source_receipts}
    verify_library(parent)
    library_path = output / "protein_library.json.gz"
    with NamedTemporaryFile(dir=output, prefix=".protein-library-", delete=False) as temporary:
        pending = Path(temporary.name)
        try:
            with gzip.GzipFile(fileobj=temporary, filename="", mtime=0) as payload:
                payload.write(json.dumps(parent, ensure_ascii=False, sort_keys=True).encode("utf-8"))
        except OSError:
            temporary.close()
            pending.unlink(missing_ok=True)
            raise
    pending.replace(library_path)
    _, content_sha = read_library(library_path)
    report = {**delta, "complete": True, "version": config["version"], "parent_sha256": parent_hash,
              "parent_sequences": parent_count, "distinct_sequences": len(parent["proteins"]),
              "records": parent["accessions"], "library_sha256": content_sha, "gzip_sha256": digest(library_path),
              "taxonomy_ids": sorted({str(alias["taxonomy_id"]) for row in parent["proteins"].values()
                                      for alias in row["records"] if alias.get("taxonomy_id")})}
    write_json(output / "library_receipt.json", report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, default=BASELINE)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--sources", type=Path, default=DEFAULT_SOURCES)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(freeze(args.parent, read_json(args.config), args.sources, args.output), ensure_ascii=False))


if __name__ == "__main__":
    main()
