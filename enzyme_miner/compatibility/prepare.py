"""Generate a checksummed, immutable data bundle without fitting a model."""

import argparse
import csv
import json
import os
import random
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from rdkit import rdBase

from ..sources import RAW, ROOT, digest
from .chemistry import quiet_parsers, reference_reactions
from .dataset import METHOD, annotation_rows, identifier, measured_pairs, uniprot_pool
from .inputs import CATPRED_REVISION, CHEBI_SDF, author_sources, exact_family_search, provenance, restore_chebi, rows

DEFAULT_CACHE = ROOT / "data" / "compatibility_stage2" / "sources"
DEFAULT_OUTPUT = ROOT / "results" / "compatibility_stage2"
POOL_SIZE_PER_STRATUM = 24
PAIR_FIELDS = ("pair_id", "sequence_id", "reaction_id", "label", "measurements", "condition_groups", "license_state")
MEASUREMENT_FIELDS = (
    "record_id", "source_row", "source_dataset", "source_group", "source_sequence_tag", "source_uniprot",
    "pair_id", "reaction_id", "sequence_id", "label", "raw_reactants", "raw_products", "raw_reaction",
    "canonical_reactants", "canonical_products", "source_layout_check", "source_identity_check",
    "chemistry_source_id", "record_kcat_s_inv", "source_log10_kcat", "source_temperature", "source_pH",
    "temperature_C", "pH", "condition_group_id", "condition_completeness", "paper_or_original_assay",
    "parallel_measurement_group_id", "exact_duplicate_of", "license_source_id", "license_state",
    "train_permission", "model_release_permission", "redistribution_permission", "review_reasons",
)
UNKNOWN_FIELDS = ("pair_id", "sequence_id", "reaction_id", "label", "pool_id", "stratum", "uniprot_ids",
                  "candidate_source_files", "license_source_id", "license_state", "train_permission",
                  "model_release_permission", "redistribution_permission")
REACTION_FIELDS = ("reaction_id", "canonical_reactants", "canonical_products", "canonical_reaction",
                   "ec", "stereo_specified", "stereo_unspecified", "rhea_same_layout", "rhea_reverse_layout", "chebi_by_component",
                   "license_source_id", "license_state")
ANNOTATION_FIELDS = ("sequence_id", "rhea_id", "rhea_master_id", "label", "basis", "reviewed", "pmids",
                     "primary_article_verified", "evidence", "sources", "accessions", "reaction_equations",
                     "license_source_id")
PROTEIN_FIELDS = ("sequence_id", "sequence", "uniprot_ids", "verified_uniprot_ids", "source_files", "pfam_ids",
                  "interpro_ids", "protein_family_annotations", "domain_annotations", "active_site_positions",
                  "domains_overlapping_annotated_active_site", "family_sources", "family_mapping_status",
                  "catpred_sequence_cluster40", "catpred_sequence_cluster40_status", "sequence_license_source_id")
N_FIELDS = ("pair_id", "sequence_id", "reaction_id", "label", "evidence_level", "measurement_conditions",
            "positive_control", "detection_limit", "source_record", "license_source_id")
LICENSES = [
    ("catpred_kcat", "CatPred-DB combined snapshot", "mixed; row review required", "row-dependent", "row-dependent", "row-dependent",
     "https://huggingface.co/datasets/RosettaCommons/CatPred-DB/blob/main/README.md"),
    ("catpred_brenda", "BRENDA 2022.2-derived measurement, inferred from pinned publisher pipeline", "CC BY 4.0 with attribution",
     "when sequence and chemistry sources are verified", "attribution required on cleared inputs", "cleared rows with attribution",
     "https://www.brenda-enzymes.org/license.php"),
    ("catpred_sabio", "SABIO-RK-derived measurement, inferred from pinned publisher pipeline", "internal non-commercial research terms",
     "held pending project-specific confirmation", "held pending rights", "held pending rights",
     "https://doi.org/10.1093/nar/gkag1118"),
    ("catpred_unresolved", "Mixed or unresolved assay source / inferred sequence", "unknown", "held", "held", "held",
     "https://github.com/maranasgroup/CatPred-DB/blob/main/scripts/processing/README.md"),
    ("catpred_chemistry_unverified", "CatPred chemical participant not independently matched to Rhea/ChEBI", "row provenance unresolved",
     "held", "held", "held", "https://pubchem.ncbi.nlm.nih.gov/assay/assaydownload.cgi"),
    ("uniprot", "UniProtKB sequence, function annotations and released family cross-references", "CC BY 4.0",
     "with attribution", "with attribution", "with attribution", "https://sparql.uniprot.org/.well-known/void"),
    ("rhea_chebi", "Rhea equation participating ChEBI chemical structures", "CC BY 4.0", "with attribution", "with attribution",
     "with attribution", "https://www.ebi.ac.uk/chebi/about"),
    ("chebi", "ChEBI independent canonical compound structure", "CC BY 4.0", "with attribution", "with attribution",
     "with attribution", "https://www.ebi.ac.uk/chebi/about"),
    ("brenda_chebi", "BRENDA derived directed reaction with independently sourced ChEBI participants", "CC BY 4.0",
     "with attribution", "with attribution", "with attribution", "https://www.brenda-enzymes.org/license.php"),
    ("interpro_pfam", "InterPro and Pfam downloadable family data", "CC0", "allowed", "allowed", "allowed",
     "https://interpro-documentation.readthedocs.io/en/latest/license.html"),
]


def serialize(value):
    if isinstance(value, set):
        value = sorted(value)
    if isinstance(value, (tuple, list, dict)):
        return json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    return value


def write_records(path, fields, records):
    count = 0
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            writer.writerow({name: serialize(record.get(name, "")) for name in fields})
            count += 1
    return count


def protein_rows(proteins):
    for sid, protein in sorted(proteins.items()):
        domains = [domain for domain in sorted(protein["domains"])
                   if 1 <= domain[0] <= domain[1] <= len(protein["sequence"])]
        active_sites = {pos for pos in protein["active_positions"] if 1 <= pos <= len(protein["sequence"])}
        catalytic_domains = [domain for domain in domains if any(domain[0] <= pos <= domain[1] for pos in active_sites)]
        clusters = protein["clusters"] - {""}
        yield {"sequence_id": sid, "sequence": protein["sequence"], "uniprot_ids": protein["accessions"],
               "verified_uniprot_ids": protein["exact_accessions"], "source_files": protein["sources"],
               "pfam_ids": protein["pfam"], "interpro_ids": protein["interpro"],
               "protein_family_annotations": protein["families"], "domain_annotations": domains,
               "active_site_positions": active_sites, "domains_overlapping_annotated_active_site": catalytic_domains,
               "family_sources": protein["annotation_sources"],
               "family_mapping_status": "exact_sequence" if (protein["pfam"] or protein["interpro"]) else "unmapped",
               "catpred_sequence_cluster40": clusters,
               "catpred_sequence_cluster40_status": "author_cluster" if len(clusters) == 1 else "conflict" if clusters else "unassigned",
               "sequence_license_source_id": "uniprot" if protein["exact_accessions"] else "catpred_unresolved"}


def reaction_license(reaction):
    if reaction["rhea_same_layout"] or reaction["rhea_reverse_layout"]:
        return "rhea_chebi"
    if reaction["licensed_brenda_reaction"]:
        return "brenda_chebi"
    return "catpred_chemistry_unverified"


def reaction_rows(table):
    for _, reaction in sorted(table.items()):
        left, right = (".".join(reaction[name]) for name in ("left", "right"))
        source = reaction_license(reaction)
        yield {**reaction, "canonical_reactants": left, "canonical_products": right,
               "canonical_reaction": left + ">>" + right,
               "license_source_id": source,
               "license_state": "cleared_with_attribution" if source != "catpred_chemistry_unverified" else "quarantined"}


def frozen_pools(dataset, proteins, annotations, negatives):
    """Sample deterministically before removing known or potentially supported associations."""
    universe = sorted(sid for sid, p in proteins.items() if p["reviewed_accessions"] and p["ec"] and not p["virus"])
    universe_id = identifier(METHOD, universe)
    by_class, annotation_blocks = defaultdict(set), defaultdict(set)
    for sid in universe:
        for ec in proteins[sid]["ec"]:
            by_class[ec[0]].add(sid)
    for annotation in annotations.values():
        if annotation["rhea_master_id"] != "":
            annotation_blocks[annotation["rhea_master_id"]].add(annotation["sequence_id"])
    link_file = RAW / "rhea2uniprot_sprot.tsv"
    provenance(link_file)
    accessions = defaultdict(set)
    for sid in universe:
        for accession in proteins[sid]["reviewed_accessions"]:
            accessions[accession].add(sid)
    for link in rows(link_file, "\t"):
        if ids := accessions.get(link["ID"]):
            annotation_blocks[int(link["MASTER_ID"])].update(ids)
    unknown, pools = [], []
    excluded = Counter()
    for rid, reaction in sorted(dataset["reactions"].items()):
        classes = {ec[0] for ec in reaction["ec"]}
        focused = set().union(*(by_class[c] for c in classes))
        rng = random.Random(int(rid, 16))
        focus_selection = rng.sample(sorted(focused), min(POOL_SIZE_PER_STRATUM, len(focused)))
        alternatives = sorted(set(universe) - focused)
        alternate_selection = rng.sample(alternatives, min(POOL_SIZE_PER_STRATUM, len(alternatives)))
        chosen = [(sid, "same_ec_class") for sid in focus_selection]
        chosen.extend((sid, "other_or_unassigned_ec_class") for sid in alternate_selection)
        pool_id = identifier(universe_id, rid, chosen)
        rhea_ids = reaction["rhea_same_layout"] | reaction["rhea_reverse_layout"]
        associated = set().union(*(annotation_blocks[x] for x in rhea_ids))
        source = reaction_license(reaction)
        permitted = source != "catpred_chemistry_unverified"
        kept = 0
        for sid, stratum in chosen:
            if sid in dataset["positive_blocks"][rid]:
                excluded["known_positive_or_reverse"] += 1
            elif (sid, rid) in negatives:
                excluded["reliable_negative"] += 1
            elif sid in associated:
                excluded["rhea_annotation"] += 1
            elif sid in dataset["substrate_blocks"][reaction["left"]] or reaction["ec"] & (
                    proteins[sid]["ec"] | dataset["ec_associations"][sid]):
                excluded["potential_support_same_ec_or_incomplete_positive"] += 1
            else:
                p = proteins[sid]
                unknown.append({"pair_id": identifier(sid, rid), "sequence_id": sid, "reaction_id": rid,
                    "label": "U", "pool_id": pool_id, "stratum": stratum, "uniprot_ids": p["reviewed_accessions"],
                    "candidate_source_files": {name for name in p["sources"] if name.endswith(".json")},
                    "license_source_id": source,
                    "license_state": "cleared_with_attribution" if permitted else "quarantined",
                    "train_permission": "allowed_as_unlabeled_with_attribution" if permitted else "held",
                    "model_release_permission": "attribution_required" if permitted else "held",
                    "redistribution_permission": "allowed_with_attribution" if permitted else "held"})
                kept += 1
        pools.append({"pool_id": pool_id, "reaction_id": rid, "universe_id": universe_id,
                      "candidate_count_before_evidence": len(chosen), "unknown_count": kept, "selection": chosen,
                      "license_state": "cleared_with_attribution" if permitted else "quarantined"})
    return unknown, pools, universe_id, universe, excluded


def partition_rows(out, filename, fields, records):
    counts = {}
    for folder, allowed in ((out, True), (out / "quarantine", False)):
        role = "cleared" if allowed else "quarantined"
        counts[role] = write_records(folder / filename, fields, (
            row for row in records if (row["license_state"] == "cleared_with_attribution") == allowed))
    return counts


def write_bundle(out, dataset, proteins, annotations, negatives, positive, unknown, pools):
    (out / "quarantine").mkdir()
    statistics = {}
    for file, fields, data in (
        ("P.csv", PAIR_FIELDS, positive), ("P_measurements.csv", MEASUREMENT_FIELDS, dataset["measurements"]),
        ("U.csv", UNKNOWN_FIELDS, unknown), ("reactions.csv", REACTION_FIELDS, list(reaction_rows(dataset["reactions"]))),
        ("proteins.csv", PROTEIN_FIELDS, [
            {**row, "license_state": "cleared_with_attribution" if row["sequence_license_source_id"] == "uniprot" else "quarantined"}
            for row in protein_rows(proteins)]),
        ("candidate_pools.csv", ("pool_id", "reaction_id", "universe_id", "candidate_count_before_evidence", "unknown_count",
                                "selection", "license_state"), pools),
    ):
        statistics[file] = partition_rows(out, file, fields, data)
    statistics["N.csv"] = write_records(out / "N.csv", N_FIELDS, negatives.values())
    statistics["A.csv"] = write_records(out / "A.csv", ANNOTATION_FIELDS, annotation_rows(annotations))
    statistics["exclusions.csv"] = write_records(out / "quarantine" / "exclusions.csv", (
        "record_id", "source_row", "source_dataset", "source_group", "source_sequence_tag", "source_uniprot",
        "raw_reactants", "raw_products", "raw_reaction", "reason"), dataset["rejected"])
    legal_fields = ("source_id", "source", "license_status", "train", "publish_model", "redistribute", "official_url")
    write_records(out / "licenses.csv", legal_fields, (dict(zip(legal_fields, row, strict=True)) for row in LICENSES))
    return statistics


def build(out, cache, *, online=False):
    quiet_parsers()
    catpred = RAW / "kcat.csv"
    catpred_meta = provenance(catpred)
    if CATPRED_REVISION not in catpred_meta["requested_url"]:
        raise ValueError("A changed CatPred revision requires reviewing the source inference rules")
    source_rows = list(rows(catpred))
    family_lookup, family_errors, family_releases = exact_family_search(
        (row["uniprot"].upper().strip() for row in source_rows), cache, online=online)
    try:
        author_chain = author_sources(cache, online=online)
    except OSError:
        author_chain = {}
    try:
        restore_chebi(cache, online=online)
    except (OSError, ValueError) as error:
        print(f"ChEBI archive unavailable ({type(error).__name__}). Continuing with verified individual snapshots.", flush=True)
    rhea_index, to_master, chebi_structures, chebi_count, bulk_chebi = reference_reactions(cache)
    print(f"Loaded {len(family_lookup):,} family-query records and {len(rhea_index):,} ChEBI-backed Rhea equations", flush=True)
    proteins = {}
    annotations = uniprot_pool(proteins, to_master)
    dataset = measured_pairs(source_rows, proteins, family_lookup, rhea_index, chebi_structures,
                             author_chain_verified=bool(author_chain))
    if dataset["phase_one"] != 17112:
        raise ValueError(f"Phase-one cohort mismatch: {dataset['phase_one']}")
    if len(dataset["measurements"]) + len(dataset["rejected"]) != len(source_rows):
        raise ValueError("The source rows are not reconciled")
    # The public snapshots contain no curated negative assays with usable controls and limits.
    negatives = {}
    cleared_measurements, cleared_conditions, held_conditions = Counter(), defaultdict(set), defaultdict(set)
    for measurement in dataset["measurements"]:
        if measurement["license_state"] == "cleared_with_attribution":
            pair_id = measurement["pair_id"]
            cleared_measurements[pair_id] += 1
            cleared_conditions[pair_id].add(measurement["condition_group_id"])
        else:
            held_conditions[measurement["pair_id"]].add(measurement["condition_group_id"])
    pairs = []
    for pid, pair in sorted(dataset["pairs"].items()):
        if cleared_measurements[pid]:
            pairs.append({**pair, "measurements": cleared_measurements[pid], "condition_groups": len(cleared_conditions[pid]),
                          "license_state": "cleared_with_attribution"})
        if (count := dataset["measurement_counts"][pid] - cleared_measurements[pid]):
            pairs.append({**pair, "measurements": count, "condition_groups": len(held_conditions[pid]),
                          "license_state": "quarantined"})
    unknown, pools, universe_id, universe, excluded = frozen_pools(dataset, proteins, annotations, negatives)
    if any((row["pair_id"] in dataset["pairs"] or row["label"] != "U") for row in unknown):
        raise ValueError("An experimental pairing leaked into the unknown pool")
    if sum(len(x["selection"]) for x in pools) != len(unknown) + sum(excluded.values()):
        raise ValueError("Candidate pool exclusions do not reconcile")
    counts = write_bundle(out, dataset, proteins, annotations, negatives, pairs, unknown, pools)
    (out / "candidate_universe.json").write_text(json.dumps({"universe_id": universe_id, "sequence_ids": universe},
        indent=2), encoding="utf-8")
    chemistry_inputs = [path for path in sorted(RAW.glob("chebi_[0-9]*.json")) if path.stem[6:].isdecimal()]
    if bulk_chebi:
        chemistry_inputs.append(cache / CHEBI_SDF)
    inputs = {path.name: provenance(path) for path in [catpred, RAW / "rhea-reactions.tsv", RAW / "rhea-directions.tsv",
        RAW / "rhea2uniprot_sprot.tsv",
        *chemistry_inputs]}
    inputs["uniprot_local"] = {name: provenance(RAW / name) for name in sorted(
        {name for p in proteins.values() for name in p["sources"] if name.endswith(".json")})}
    inputs["uniprot_family_batches"] = {name: digest(cache / name) for name in sorted({item[0] for item in family_lookup.values()})}
    (out / "source_manifest.json").write_text(json.dumps({"inputs": inputs, "catpred_author_git_blobs": author_chain,
        "catpred_revision": CATPRED_REVISION, "uniprot_releases": family_releases}, ensure_ascii=False, indent=2), encoding="utf-8")
    positive_sequences = {pair["sequence_id"] for pair in dataset["pairs"].values()}
    report = {
        "method": METHOD, "rdkit_version": rdBase.rdkitVersion, "input_rows": len(source_rows),
        "phase_one_rows": dataset["phase_one"], "unique_normalized_pairs": len(dataset["pairs"]), "outputs": counts,
        "measurements_by_origin": dict(Counter(m["license_source_id"] for m in dataset["measurements"])),
        "quarantine_reasons": dict(Counter(x for m in dataset["measurements"] for x in m["review_reasons"])),
        "input_exclusions": dict(Counter(r["reason"] for r in dataset["rejected"])),
        "source_direction_check": dict(Counter(m["source_layout_check"] for m in dataset["measurements"])),
        "sequences_with_repeat_measurements": len({p["sequence_id"] for p in dataset["pairs"].values()
                                                   if dataset["measurement_counts"][p["pair_id"]] > 1}),
        "pairs_with_multiple_measurements": sum(n > 1 for n in dataset["measurement_counts"].values()),
        "pairs_with_multiple_condition_groups": sum(len(x) > 1 for x in dataset["condition_counts"].values()),
        "exact_duplicate_rows": sum(bool(x["exact_duplicate_of"]) for x in dataset["measurements"]),
        "reactions_with_unassigned_stereo": sum(bool(r["stereo_unspecified"]) for r in dataset["reactions"].values()),
        "candidate_universe_size": len(universe), "candidate_pool_count": len(pools), "candidate_exclusions": dict(excluded),
        "uniProt_annotation_evidence": dict(Counter(row["basis"] for row in annotation_rows(annotations))),
        "family_lookup_failures": family_errors, "family_lookup_records": len(family_lookup),
        "positive_sequence_count": len(positive_sequences),
        "positive_sequences_with_family": sum(bool(proteins[sid]["pfam"] or proteins[sid]["interpro"]) for sid in positive_sequences),
        "candidate_universe_without_catpred_cluster40": sum(not (proteins[sid]["clusters"] - {""}) for sid in universe),
        "rhea_structure_pairs": len(rhea_index), "chebi_structure_records": chebi_count, "bulk_chebi": bulk_chebi,
    }
    (out / "quality_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    files = {path.relative_to(out).as_posix(): digest(path) for path in sorted(out.rglob("*")) if path.is_file()}
    (out / "sha256.json").write_text(json.dumps(files, indent=2), encoding="utf-8")
    print(json.dumps(report["outputs"], ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--online", action="store_true", help="retrieve missing UniProt, ChEBI and publisher sources")
    args = parser.parse_args()
    output = args.out.resolve()
    if output.exists():
        parser.error(f"Output already exists. Choose a new directory: {output}")
    args.cache.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent, prefix=".compatibility-") as temporary:
        staged = Path(temporary) / "bundle"
        staged.mkdir()
        build(staged, args.cache, online=args.online)
        os.rename(staged, output)


if __name__ == "__main__":
    main()
