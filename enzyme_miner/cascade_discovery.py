"""Find sequence-supported candidates for a cascade step with verified reference enzymes."""

from collections import defaultdict
from collections.abc import Mapping
from math import isfinite
from pathlib import Path
import re
from subprocess import SubprocessError
from tempfile import TemporaryDirectory

from .benchmarks import fingerprint
from .compatibility.inputs import read_json
from .long_sequence import valid_protein_sequence
from .mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256, library_context
from .mining_homology import search_sequences
from .sources import ROOT


DATABASES = ROOT / "results/phase3_final/expanded_homology/mmseqs_databases"
ACCESSION = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}")


def _verified_seeds(seeds):
    grouped, rejected = defaultdict(dict), []
    for row in seeds:
        accession = row.get("accession") if isinstance(row, Mapping) else None
        if not isinstance(accession, str) or not ACCESSION.fullmatch(accession):
            rejected.append({"reason": "invalid_seed_accession"})
            continue
        sequence = row.get("sequence")
        if (not valid_protein_sequence(sequence) or row.get("fragment") is True or
                row.get("sequence_completeness") == "fragment" or row.get("length", len(sequence)) != len(sequence)):
            rejected.append({"accession": accession, "reason": "invalid_full_seed_sequence"})
            continue
        sequence_hash = fingerprint(sequence)
        supplied_hash = row.get("sequence_sha256") or row.get("sequence_id")
        if supplied_hash is not None and supplied_hash != sequence_hash:
            rejected.append({"accession": accession, "reason": "seed_sequence_checksum_mismatch"})
            continue
        grouped[accession].setdefault(sequence_hash, {
            "sequence": sequence, "sequence_sha256": sequence_hash, "source": row.get("source"),
            "reference_reaction": row.get("reference_reaction"),
            "publication": row.get("publication") or row.get("literature_source"),
        })
    verified = {}
    for accession, sequences in sorted(grouped.items()):
        if len(sequences) == 1:
            verified[accession], = sequences.values()
        else:
            rejected.append({"accession": accession, "reason": "conflicting_seed_sequences"})
    return verified, rejected


def _candidate(key, protein, records, evidence):
    record = min(records, key=lambda row: (not row.get("reviewed", False), row["accession"], row.get("record_id", "")))
    accession = record["accession"]
    aliases = sorted({row["accession"] for row in records})
    anchor = "https://www.uniprot.org/uniprotkb" if record.get("database") == "UniProtKB" else None
    return {
        "accession": accession, "name": record.get("protein_name") or record.get("name") or accession,
        "organism": record.get("organism") or "", "taxonomy_id": record.get("taxonomy_id"),
        "sequence": protein["sequence"], "sequence_id": key, "sequence_sha256": key, "length": protein["length"],
        "fragment": protein.get("fragment"), "sequence_completeness": protein.get("sequence_completeness"),
        "reviewed": bool(record.get("reviewed")), "source": f"{anchor}/{accession}/entry" if anchor else record.get("source") or "frozen_protein_library",
        "exact_sequence_accessions": aliases, "cluster_members": aliases, "exact_sequence_records": records,
        "evidence": "C", "reason": "与本步骤参考酶有序列同源证据；底物及反应方向仍待核验。",
        "exact_reaction_annotation": False, "opposite_direction_only": False, "related_reaction_ids": [],
        "retrieval_evidence": evidence, "discovery_method": "seed_mmseqs_homology", "performance": {}, "conditions": [],
    }


def search_seed_candidates(seeds, species, work=None, *, directed=False):
    """Search the pinned frozen library using already vetted references for this step."""
    from .multichannel import AGENT_CONFIG, agent_options, matching_taxon

    seeds, rejected = _verified_seeds(seeds)
    species = species.casefold().strip()
    receipt = {
        "status": "not_run", "complete": False, "method": "MMseqs2", "evidence_scope": "sequence_homology",
        "candidate_count": 0, "species": species, "rejected_seeds": rejected,
        "seeds": {key: {field: value for field, value in row.items() if field != "sequence"} for key, row in seeds.items()},
    }
    if not seeds:
        return [], {**receipt, "reason": "no_verified_step_seed"}
    executable = agent_options(None, online=False).mmseqs
    if not executable.is_file():
        return [], {**receipt, "reason": "mmseqs_unavailable"}
    try:
        library, metadata = library_context(CURRENT_LIBRARY)
        if metadata["sha256"] != CURRENT_SHA256 or not library["proteins"]:
            raise ValueError("Frozen protein library checksum or contents differ")
        thresholds = read_json(AGENT_CONFIG)["sequence_thresholds"]
        options = (thresholds if directed else
                   {**thresholds, "identity": max(0.35, thresholds["identity"]),
                    "coverage": max(0.75, thresholds["coverage"])})
    except (OSError, TypeError, ValueError, KeyError) as error:
        return [], {**receipt, "reason": "unverified_frozen_library_or_settings", "detail": str(error)}
    receipt.update(database=metadata, library_size=len(library["proteins"]), thresholds=options)
    try:
        if work is not None:
            work = Path(getattr(work, "directory", work))
            work.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=work, prefix="cascade-homology-") as directory:
            matches, tool = search_sequences(seeds, library, executable, Path(directory), indexed=True,
                                             database_folder=DATABASES, **options)
    except (OSError, TypeError, ValueError, KeyError, SubprocessError) as error:
        return [], {**receipt, "status": "partial", "reason": "mmseqs_search_failed", "detail": str(error)}

    seed_keys = {seed["sequence_sha256"] for seed in seeds.values()}
    rows = []
    for key, alignments in sorted(matches.items()):
        protein = library["proteins"][key]
        if key in seed_keys or protein.get("fragment") is True:
            continue
        records = [row for row in protein["records"] if row.get("fragment") is not True
                   and (not species or matching_taxon(row, species))]
        if not records:
            continue
        record_ids = sorted({row["record_id"] for row in records if row.get("record_id")})
        evidence = []
        for match in alignments:
            identity, query, target, evalue, bits = (match[name] for name in (
                "identity", "query_coverage", "target_coverage", "evalue", "bitscore"))
            if (all(map(isfinite, (identity, query, target, evalue, bits))) and
                    options["identity"] <= identity <= 1 and options["coverage"] <= min(query, target) <= max(query, target) <= 1
                    and 0 <= evalue <= options["evalue"] and bits >= 0):
                evidence.append({**match, "seed_sequence_sha256": seeds[match["seed"]]["sequence_sha256"],
                                 "seed_source": seeds[match["seed"]]["source"], "target_sequence_sha256": key,
                                 "exact_target_records": record_ids, "association_scope": "sequence_only"})
        if evidence:
            rows.append(_candidate(key, protein, records, evidence))

    complete = bool(metadata["complete"] and not rejected)
    return rows, {**receipt, "status": "complete" if complete else "partial", "complete": complete,
                  "tools": {"mmseqs": tool}, "candidate_count": len(rows), "matched_sequences": len(matches)}
