"""Merge only identical full-length protein sequences and retain source evidence."""

import json

from .benchmarks import fingerprint


FIELDS = ("organism", "taxonomy_id", "reviewed", "ec", "rhea", "reactions", "pfam", "interpro",
          "sequence_version", "entry_version", "database_release", "refseq", "genbank", "ncbi")


def values(value):
    return value if isinstance(value, (list, tuple)) else [] if value is None or value == "" else [value]


def distinct(items):
    return list({json.dumps(item, sort_keys=True, ensure_ascii=False): item for item in items}.values())


def source_record(row):
    """Keep identifiers and annotations attached to the record which supplied them."""
    return {key: row[key] for key in ("accession", "record_id", "database", "source", "protein_name", "name", "assembly",
                                      "sequence_completeness", "fragment", "uniref", "uniprot_aliases", "pdb", "alphafold",
                                      "uniprot_accessions", "representative_crossrefs", "version", "catalytic_activity",
                                      "evidence", "exact_reaction_annotation",
                                      *FIELDS) if key in row}


def channel_evidence(channel, row):
    if channel == "annotation":
        return {key: row[key] for key in ("retrieval_evidence", "exact_reaction_annotation", "opposite_direction_only",
                                          "related_reaction_ids", "pubmed", "source_file", "ncbi_exact_sequence",
                                          "reason") if key in row}
    return row.get("evidence")


def versions(channel, receipt):
    fields = {"annotation": (), "reaction_similarity": ("index_sha256", "versions"),
              "homology": ("library_size",), "ezhit": ("score_provenance",)}
    selected = {field: receipt[field] for field in fields.get(channel, ()) if receipt.get(field) is not None}
    if channel == "annotation":
        for name, data in receipt.get("provider_runs", {}).items():
            selected[name] = {key: value for key, value in data.items() if key in {"release", "sha256", "file", "date", "version"}}
    if channel == "reaction_similarity":
        selected["uniprot_releases"] = sorted({query["release"] for query in receipt.get("queries", ())
                                                if query.get("release")})
    if channel == "homology":
        selected.update({tool: {key: value for key, value in data.items() if key in {"version", "pyhmmer_version",
                         "executable_sha256", "profile_database_release"}} for tool, data in receipt.get("tools", {}).items()})
    return selected


def candidate_union(channels):
    merged = {}
    metadata = {channel: versions(channel, receipt) for channel, receipt in channels.items()}
    for channel, receipt in channels.items():
        for row in receipt.get("candidates", ()):
            sequence = row["sequence"]
            key = fingerprint(sequence)
            if row.get("sequence_id", key) != key or row.get("length", len(sequence)) != len(sequence):
                raise ValueError(f"Candidate sequence integrity check failed for {row['accession']}")
            item = merged.setdefault(key, {"sequence_id": key, "sequence_sha256": key, "accession": row["accession"],
                                       "sequence": sequence, "length": len(sequence), "channels": [],
                                       "accessions": [], "source_records": {}, "channel_evidence": {}})
            if channel not in item["channels"]:
                item["channels"].append(channel)
            aliases = [source_record(record) for record in row.get("records", ())]
            record = source_record(row)
            records = aliases or [record]
            item["source_records"].setdefault(channel, []).extend(records)
            item["accessions"].extend([row["accession"], *(alias["accession"] for alias in records),
                                       *row.get("exact_sequence_accessions", ())])
            if evidence := channel_evidence(channel, row):
                item["channel_evidence"].setdefault(channel, []).extend(values(evidence))
    for row in merged.values():
        row["source_records"] = {channel: distinct(records) for channel, records in row["source_records"].items()}
        records = [record for aliases in row["source_records"].values() for record in aliases]
        row["accessions"] = sorted(set(row["accessions"]))
        row["identifiers"] = {"UniProtKB": [], "NCBI": [], "RefSeq": [], "UniRef90": [], "UniRef50": []}
        for record in records:
            provider = record.get("database") or record.get("source")
            if isinstance(provider, str) and "uniprot.org/uniprotkb/" in provider:
                provider = "UniProtKB"
            if isinstance(provider, str) and provider in row["identifiers"] and record.get("accession"):
                row["identifiers"][provider].append(record["accession"])
            for field in ("uniprot_aliases", "uniprot_accessions"):
                row["identifiers"]["UniProtKB"].extend(value for value in values(record.get(field)) if isinstance(value, str))
            for field, database in (("refseq", "RefSeq"), ("ncbi", "NCBI")):
                for aliases in values(record.get(field)):
                    if isinstance(aliases, str):
                        row["identifiers"][database].extend(value.strip() for value in aliases.split(";") if value.strip())
            row["identifiers"]["RefSeq"].extend(identifier for identifier in row["identifiers"]["NCBI"]
                                                if len(identifier) > 3 and identifier[:2] in {"AP", "NP", "WP", "XP", "YP"}
                                                and identifier[2] == "_")
            for cluster in values(record.get("uniref")):
                if isinstance(cluster, str) and cluster.split("_", 1)[0] in {"UniRef90", "UniRef50"}:
                    row["identifiers"][cluster.split("_", 1)[0]].append(cluster)
        row["identifiers"] = {db: sorted(set(items)) for db, items in row["identifiers"].items()}
        for field in FIELDS:
            row[field] = distinct(value for record in records for value in values(record.get(field)))
        evidence = row["channel_evidence"]
        row["source_versions"] = {channel: metadata[channel] for channel in row["channels"] if metadata[channel]}
        row["evidence_status"] = {channel: "available" if channel in evidence else
                                  "missing" if channel in row["channels"] else
                                  "not_detected" if result.get("complete") else "channel_incomplete"
                                  for channel, result in channels.items()}
        row["annotation_status"] = {name: "available" if row[name] else "missing" for name in FIELDS}
    return list(merged.values())
