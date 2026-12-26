"""Compare and predict properties for the protein sequences returned by retrieval."""

from collections import Counter
import re

from .benchmarks import fingerprint
from .long_sequence import valid_protein_sequence
from .mining_frozen import annotation_links
from .mining_union import values
from .models import ECOLI_EXPRESSION_HOST, predict_baselines
from .pipeline import performance_order, score, weights_valid
from .residues import prepare_sites, sites_by_reference
from .seeds import submitted_sequence
from .sources import QUERY_ONLY
from .structures import (
    STRUCTURE_POLICY_VERSION, StructureSearch, full_length_structure_score, independent_structure_score, structure_priority,
)

PROPERTIES = ("kcat", "tm", "solubility")
STRUCTURE_FIELDS = ("structure_pairs", "structure_status", "structure_alignment", "coordinate_source", "structure_lookup", "modeling_status")
PREDICTION_FIELDS = ("performance", "performance_evidence", "prediction_status", "prediction_missing_reasons",
                     "prediction_risks")


def save_reference_predictions(mining, examples):
    """Attach predictions to the displayed references by exact sequence identity."""
    by_sequence = {row["sequence_id"]: row for row in examples}
    submitted = mining.get("submitted_reference_review") or {}
    for row in submitted.get("examples", ()):
        if source := by_sequence.get(row.get("sequence_id")):
            row.update({field: source[field] for field in PREDICTION_FIELDS if field in source})
    fields = ("accession", "name", "organism", "evidence", "pubmed", "reference_families", "length", "source",
              "sequence_id", "version", "reference_sequence_check", "reference_source", *PREDICTION_FIELDS)
    mining["reference_selection"]["proteins"] = [
        {field: row[field] for field in fields if field in row} for row in examples
    ]


def resolve_examples(entries, plan, library, annotations, cached_lookup, *, online_lookup=None):
    """Resolve the exact submitted sequence independently of its reaction annotation."""
    proteins = library["proteins"]
    linked = set()
    if plan:
        _, (step,), _ = plan
        ids = tuple(step.get("required_rhea_directions") or ()) + tuple(step["rhea"])
        linked.update(key for key, _, _ in annotation_links(
            annotations, ids, step.get("ec", ()), opposite=step.get("opposite_rhea_id"),
        ))
    wanted = {entry.casefold() for entry in entries if not submitted_sequence(entry)}
    indexed = {entry: set() for entry in wanted}
    if wanted:
        for key, row in proteins.items():
            for record in row["records"]:
                for field in ("accession", "genbank", "ncbi", "refseq", "protein_name", "name", "uniprot_aliases",
                              "uniprot_accessions"):
                    for text in values(record.get(field)):
                        if not isinstance(text, str):
                            continue
                        for name in text.split(";"):
                            if (alias := name.strip().casefold()) in indexed:
                                indexed[alias].add(key)
    examples, unresolved = [], []
    for number, entry in enumerate(entries, 1):
        example_id = f"example_{number}"
        sequence = submitted_sequence(entry)
        cached = {}
        if sequence is None:
            matches = indexed[entry.casefold()]
            if len(matches) > 1:
                unresolved.append({"example_id": example_id, "submitted": entry, "status": "ambiguous",
                                   "reason": "该输入对应多个不同序列。请填写带版本的编号或提供完整序列。"})
                continue
            if matches:
                key = next(iter(matches))
                row = proteins[key]
                accession, sequence, source = row["accession"], row["sequence"], "frozen_library"
                try:
                    cached = cached_lookup(accession)
                except (OSError, ValueError):
                    pass
            else:
                try:
                    source = "local_cache"
                    try:
                        cached = cached_lookup(entry)
                    except (OSError, ValueError):
                        if online_lookup is None:
                            raise
                        source = "public_lookup"
                        cached = online_lookup(entry)
                except (OSError, ValueError) as error:
                    unresolved.append({"example_id": example_id, "submitted": entry, "status": "unavailable",
                                       "reason": str(error)})
                    continue
                accession, sequence = cached["accession"], cached.get("sequence")
        else:
            accession = entry.splitlines()[0][1:] if entry.startswith(">") else f"提交序列 {number}"
            source = "user_supplied"
        if not valid_protein_sequence(sequence):
            unresolved.append({"example_id": example_id, "submitted": accession, "status": "unsupported_input",
                               "reason": "需要有效的氨基酸序列。"})
            continue
        key = fingerprint(sequence)
        records = proteins.get(key, {}).get("records", ())
        primary = next((record for record in records if record["accession"] == accession), {})
        metadata = {"name": primary.get("protein_name") or accession, "organism": primary.get("organism") or "",
                    "taxonomy_id": primary.get("taxonomy_id"),
                    "pubmed": re.findall(r"PubMed:(\d+)", primary.get("catalytic_activity") or "")}
        if cached.get("sequence") == sequence:
            metadata.update({field: cached[field] for field in ("name", "organism", "taxonomy_id", "pubmed", "pdb",
                             "alphafold", "gene_names", "functional_features", "catalytic_activity", "literature_citations",
                             "reviewed", "reactions", "active_sites", "experimental_site_annotations")
                             if field in cached})
            if cached.get("source"):
                metadata["source_url"] = cached["source"]
            if cached.get("sequence_lookups"):
                metadata["sequence_lookups"] = cached["sequence_lookups"]
        examples.append({**metadata, "example_id": example_id, "accession": accession, "sequence_id": key,
                         "sequence_sha256": key, "sequence": sequence, "length": len(sequence), "source": source,
                         "matches_reaction_annotation": key in linked})
    return {"status": "matched" if any(row["matches_reaction_annotation"] for row in examples) else "unmatched",
            "submitted_count": len(entries), "examples": examples, "unresolved": unresolved,
            "matched_accessions": sorted({row["accession"] for row in examples if row["matches_reaction_annotation"]})}


def prediction_rows(union, examples, reaction, expression_host, *, batch_report=None, candidate_report=None,
                    checkpoints=None):
    rows = {row["sequence_id"]: row for row in union}
    for example in examples:
        rows.setdefault(example["sequence_id"], example)
    for row in rows.values():
        row.setdefault("performance", {})
        if any(record.get("fragment") is True for records in row.get("source_records", {}).values()
               for record in records):
            row["fragment"] = True
    left, _, right = (reaction.get("smiles") or "").partition(">>")
    activity = {"substrate": left, "conditions": [None, None]} if left and right else None
    expression_host = expression_host or ECOLI_EXPRESSION_HOST
    missing = {}
    models = predict_baselines(list(rows.values()), PROPERTIES, activity=activity, expression_host=expression_host,
                               missing_reasons=missing, batch_report=batch_report, candidate_report=candidate_report,
                               **({"checkpoints": checkpoints} if checkpoints is not None else {}))
    for example in examples:
        source = rows[example["sequence_id"]]
        for field in PREDICTION_FIELDS:
            example[field] = source.get(field, {})
    coverage = {metric: dict(Counter(row.get("prediction_status", {}).get(metric, "missing") for row in union))
                for metric in PROPERTIES}
    predicted = sum(counts.get("predicted", 0) for counts in coverage.values())
    status = "complete" if union and predicted == len(union) * len(PROPERTIES) else "partial" if predicted else "unavailable"
    return {"status": status, "candidate_count": len(union), "model_coverage": coverage, "models": models,
            "missing_reasons": missing, "requested_expression_host": expression_host, "activity_context": activity}


def structure_pending(screening):
    status = screening.get("status")
    if status in {"no_reference_structure", "aligner_unavailable", "failed"}:
        return True
    if any(attempt.get("status") == "source_unavailable"
           for gap in screening.get("structure_gaps", ()) for attempt in gap.get("lookup", {}).get("attempts", ())):
        return True
    if screening.get("failed_pairs"):
        return True
    if status != "no_eligible_alignment":
        return False
    counts = screening.get("statuses", {})
    if any(counts.get(key) for key in ("below_threshold", "shared_template", "template_dependent")):
        return False
    return bool(counts.get("alignment_failed"))


def compare_candidate_structures(rows, examples, *, online=False, checkpoints=None, progress=None):
    """Enrich candidate records using coordinate sources scoped to their exact sequences."""
    from .structure_cache import prior_sources
    prior = prior_sources()
    candidates = []
    for row in rows:
        records = [record for group in row.get("source_records", {}).values() for record in group]
        records.extend(row.get("exact_sequence_records", ()))
        channels = values(row.get("channel_evidence", {}).get("annotation"))
        opposite = row.get("opposite_direction_only") or any(item.get("opposite_direction_only") for item in channels)
        exact = row.get("exact_reaction_annotation") or any(record.get("exact_reaction_annotation") for record in records)
        reviewed = any(values(row.get("reviewed"))) or any(record.get("reviewed") for record in records)
        accessions = [*row.get("identifiers", {}).get("UniProtKB", ()), *values(row.get("alphafold")),
                      *values(row.get("exact_sequence_accessions"))]
        source = row.get("source") or next((record["source"] for record in records if record.get("source")), None)
        candidates.append({"accession": row["accession"], "name": row.get("name") or row["accession"],
                           "sequence": row["sequence"], "evidence": row["evidence"], "reviewed": reviewed,
                           "exact_reaction_annotation": exact, "opposite_direction_only": opposite,
                           "prior_coordinate_source": row.get("coordinate_source") or prior.get(row.get("sequence_id")),
                           "source": source, "taxonomy_id": next(iter(values(row.get("taxonomy_id"))), None),
                           "pdb": list(dict.fromkeys(ref for record in (row, *records) for ref in values(record.get("pdb")))),
                           "alphafold": list(dict.fromkeys(accessions))})
    reference_sequences = {row["accession"]: row["sequence"] for row in examples}
    accession_counts = Counter(row["accession"] for row in candidates)
    for row in candidates:
        accession, sequence = row["accession"], row["sequence"]
        if accession_counts[accession] > 1 or reference_sequences.get(accession, sequence) != sequence:
            row["accession"] += f".{fingerprint(sequence)[:16]}"
    search = StructureSearch(sync=QUERY_ONLY if online else False)
    search.cache_alignment_inputs = True
    search.progress = progress
    search.checkpoints = checkpoints
    structural = search.score(candidates, examples, cached_only=True, fill_missing=True)
    for row, candidate in zip(rows, candidates, strict=True):
        for field in STRUCTURE_FIELDS:
            if field in candidate:
                row[field] = candidate[field]
            else:
                row.pop(field, None)
    summary = {**structural, "policy_version": STRUCTURE_POLICY_VERSION}
    summary["failed_pairs"] = sum(pair["status"] == "alignment_failed" for item in rows for pair in item.get("structure_pairs", ()))
    summary["compared_count"] = sum(bool(row.get("structure_alignment")) for row in rows)
    summary["independent_alignments"] = sum(independent_structure_score(row.get("structure_alignment")) is not None
                                            for row in rows)
    return summary


def screen_candidates(union, examples, step, weights, *, submitted_literature=None, structure_lookup_online=False,
                      literature_lookup_online=False, reference_basis="provided", literature=None, checkpoints=None,
                      progress=None):
    """Collect literature and compare whole structures independently of site inspection."""
    if not union:
        return [], {"status": "no_candidates", "literature_status": "no_candidates", "excluded": []}
    for row in union:
        records = [record for group in row.get("source_records", {}).values() for record in group]
        exact_experiment = any(record.get("evidence") == "A" and record.get("exact_reaction_annotation")
                               for record in records)
        row["evidence"] = "A" if exact_experiment else "B" if "annotation" in row["channels"] else "C"
    if step and examples and literature is None:
        literature = prepare_sites({**step, "seed_records": examples}, weights,
                                   QUERY_ONLY if literature_lookup_online else False, reference_basis=reference_basis,
                                   submitted_literature=submitted_literature)
    rules = sites_by_reference(literature)
    structural = compare_candidate_structures(union, examples, online=structure_lookup_online,
                                              checkpoints=checkpoints, progress=progress)
    for row in union:
        row["screening_status"] = "retained"
    return union, {**structural, "reference_basis": reference_basis,
                      "sequence_site_comparisons": 0,
                      "literature_status": "sites_available" if rules else "no_verified_sites" if examples else "no_reference",
                      "literature": literature, "excluded": [], "retained_count": len(union)}


def integrated_rank(rows, ranking, requested_weights, prediction):
    weights = weights_valid({metric: (requested_weights or {}).get(metric, 1) for metric in PROPERTIES})
    evidence_rank = {item["sequence_id"]: item["rank"] for item in ranking["ranking"]}
    for row in rows:
        row.setdefault("performance", {})
        row.setdefault("evidence", "B" if "annotation" in row["channels"] else "C")
    rows = score(rows, weights, include_pareto=False,
                 tiebreaker=lambda row: (evidence_rank.get(row["sequence_id"], float("inf")), row["accession"]))
    similarities = {row["sequence_id"]: full_length_structure_score(row.get("structure_alignment")) for row in rows}

    def priority(row):
        structural = similarities[row["sequence_id"]] if structure_priority(row)[0] == 0 else None
        return row["evidence"] != "A", performance_order(row), structural is None, -(structural or 0)

    rows.sort(key=priority)
    complete_scores = sum(row["performance_score"] is not None for row in rows)
    if prediction is not None:
        prediction["complete_scores"] = complete_scores
    ordered = []
    for position, row in enumerate(rows, 1):
        row["overall_rank"] = position
        ordered.append({"rank": position, "accession": row["accession"], "sequence_id": row["sequence_id"],
                        "performance_score": row["performance_score"],
                        "structure_similarity": similarities[row["sequence_id"]]})
    return {"weights": weights, "complete_scores": complete_scores, "structure_priority": "tiebreak",
            "manual_site_review": True, "ranking": ordered}
