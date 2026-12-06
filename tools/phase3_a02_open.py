"""Prepare and score the frozen-library replay of the Huang sugar phosphate panel."""

import argparse
from collections import defaultdict
import json
import shutil
from time import perf_counter

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.ezhit_remote import configured_profile, run_cci
from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import locate_archive
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256, annotation_index, library_context
from enzyme_miner.mining_pfam_cache import load_scan
from enzyme_miner.multichannel import AGENT_CONFIG, DRFP_INDEX, full_similarity
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_a02_retrieval import BENCHMARK, sha
from tools.phase3_ablation import budget_metrics, checkpoint_metrics, scores_by_channel, write_csv
from tools.phase3_assay_evaluation import eligible, evaluate_ranks, fixed_family_coverage, fixed_set_ablation, metric
from tools.phase3_li_compare import csv_rows
from tools.phase3_li_open import frozen_annotations, put_candidates, read_candidates, run_homology


FIXED_ARCHIVE = "phase3-assay-a02-sugar-panel"
WORK = ROOT / "data/agent_multichannel/expansion/phase3-a02-open-frozen-v2"
REPORT = BENCHMARK / "fixed_a02/open_frozen_v2"
FIXED = BENCHMARK / "fixed_a02/receipt.json"


def prepare():
    """Verify the fixed run before carrying any sequence scores into the open run."""
    library, context = library_context(CURRENT_LIBRARY)
    fixed = read_json(FIXED)
    archive = locate_archive(FIXED_ARCHIVE)
    if archive is None:
        raise FileNotFoundError("The completed fixed Huang score archive is unavailable")
    scores, queries, contract = read_full_scores(archive)
    expected_queries = {name: assay["reaction_smiles"] for name, assay in fixed["assays"].items()}
    if (not context["complete"] or context["sha256"] != CURRENT_SHA256
            or queries != expected_queries or len(scores) != fixed["roster_count"]
            or sha("\n".join(sorted(scores))) != fixed["roster_sha256"]):
        raise ValueError("The fixed Huang roster, input reactions, or production library differ")

    reuse = WORK / "verified_fixed_scores"
    reuse.mkdir(parents=True, exist_ok=True)
    for filename in ("status.json", "resume_validation.json", "scores.sqlite3"):
        path = reuse / filename
        if not path.is_file():
            shutil.copyfile(archive / filename, path)
        if digest(path) != digest(archive / filename):
            raise ValueError("An existing fixed-score reuse input differs from the published archive")

    frozen = WORK / "reactions.json"
    query_rows = [{"id": name, "reaction_smiles": smiles} for name, smiles in sorted(queries.items())]
    if frozen.is_file():
        if read_json(frozen) != query_rows:
            raise ValueError("An existing Huang open run must keep the same exact query inputs")
    else:
        write_json(frozen, query_rows)
    REPORT.mkdir(parents=True, exist_ok=True)
    write_json(REPORT / "input_receipt.json", {
        "database": context,
        "fixed_receipt_sha256": digest(FIXED),
        "fixed_score_database_sha256": contract["database_sha256"],
        "query_sha256": digest(frozen),
        "expected_reuse_count": len(scores.keys() & library["proteins"].keys()),
        "query_ids": list(sorted(queries)),
        "experimental_label_usage": "After retrieval only. Join on full sequence SHA-256 and exact reaction input.",
    })
    return frozen, reuse


def score():
    frozen, reuse = prepare()
    profile = configured_profile()
    if profile is None:
        raise ValueError("The CCI profile required by this run is unavailable")
    code, _, _ = run_cci(profile, WORK, CURRENT_LIBRARY, frozen, WORK / "inference.log",
                         lambda *_, **info: print(info["url"], flush=True) if "url" in info else None,
                         reuse_full=reuse)
    return code


def retrieve():
    from enzyme_miner.drfp_catalogue import DEFAULT

    prepare()
    library, context = library_context(CURRENT_LIBRARY)
    fixed = read_json(FIXED)
    sources = FIXED.parent / "sources"
    config = read_json(AGENT_CONFIG)
    if (digest(DEFAULT) != fixed["drfp_catalogue_sha256"] or digest(DRFP_INDEX) != fixed["curated_index_sha256"]
            or config["sequence_thresholds"] != fixed["sequence_thresholds"]):
        raise ValueError("Huang retrieval differs from the frozen catalogue or sequence settings")
    reference_entries = {}
    for source in sources.glob("uniprot_*.json"):
        if source.name.endswith(".meta.json"):
            continue
        receipt = read_json(source.with_name(source.name + ".meta.json"))
        if receipt["sha256"] != digest(source):
            raise ValueError("A Huang reference source has changed")
        reference_entries.update({entry["primaryAccession"]: entry for entry in read_json(source)["results"]})
    prior, _, _ = read_full_scores(locate_archive(FIXED_ARCHIVE))
    catalogue = read_json(DRFP_INDEX)
    annotation = annotation_index(CURRENT_LIBRARY, context["sha256"])
    scan = load_scan(library, context["sha256"])
    outcomes = {}
    for name, assay in fixed["assays"].items():
        folder = REPORT / name
        folder.mkdir(parents=True, exist_ok=True)
        direction = assay["rhea_direction"]
        item = {"rhea": assay["rhea"], "query_sha256": sha(assay["reaction_smiles"])}
        if direction:
            forward, reverse, both, master = (int(direction[f"RHEA_ID_{key}"]) for key in ("LR", "RL", "BI", "MASTER"))
            target = {"rhea": forward, "opposite": reverse, "master": master, "bidirectional": both,
                      "ec": assay["matching_ecs"]}
            start = perf_counter()
            r0 = frozen_annotations(target, annotation)
            item["R0"] = {**put_candidates(folder / "r0.json.gz", r0), "complete": True,
                          "status": "complete_frozen_annotation_scope", "seconds": perf_counter() - start,
                          "directions": [forward, both, master], "ec": target["ec"]}
        else:
            item["R0"] = {"complete": False, "status": "no_exact_catalogue_mapping"}
        native = assay["homology"]
        if not native:
            item["R2"] = {"complete": False, "status": "no_verified_independent_reference"}
        else:
            refs = {}
            for accession, row in native["seeds"].items():
                sequence = reference_entries[accession]["sequence"]["value"]
                key = sha(sequence)
                if key != row["sequence_sha256"] or key in prior or not row["publication"]:
                    raise ValueError("A Huang reference is unverifiable or is an exact fixed-panel sequence")
                refs[accession] = {**row, "sequence": sequence}
            start = perf_counter()
            r2 = run_homology(refs, assay["reference_profiles"], library, sources, folder, scan,
                              fixed["sequence_thresholds"])
            receipt = folder / "homology_receipt.json"
            results = {row["sequence_id"]: {field: item for field, item in row.items()
                                          if field not in ("sequence", "records")} for row in r2.pop("candidates")}
            write_json(receipt, r2)
            item["R2"] = {**put_candidates(folder / "r2.json.gz", results), "complete": r2["complete"],
                          "status": r2["status"], "receipt_sha256": digest(receipt),
                          "seconds": perf_counter() - start}
        outcomes[name] = item
    excluded_reference_count = len(prior)
    del scan, annotation, reference_entries, prior
    annotation_index.cache_clear()
    for name, assay in fixed["assays"].items():
        folder = REPORT / name
        direction = assay["rhea_direction"]
        excluded = {int(value) for value in direction.values()} if direction else set()
        start = perf_counter()
        r1 = full_similarity({"index_query": assay["reaction_smiles"], "structure_only": not direction},
                             str(assay["rhea"]), config["minimum_drfp_tanimoto"], library, context, catalogue)
        evidence = {row["sequence_id"]: {"evidence": hits} for row in r1.pop("candidates")
                    if (hits := [record for record in row["evidence"] if record["source_rhea"] not in excluded])}
        receipt = folder / "drfp_receipt.json"
        write_json(receipt, r1)
        outcomes[name]["R1"] = {**put_candidates(folder / "r1.json.gz", evidence), "complete": True,
            "status": r1["status"], "association_scope": r1["association_scope"],
            "structural_matches": sum(row["rhea"] not in excluded for row in r1["matched_reactions"]),
            "receipt_sha256": digest(receipt), "seconds": perf_counter() - start}
    write_json(REPORT / "retrieval_receipt.json", {"database": context, "fixed_receipt_sha256": digest(FIXED),
               "assays": outcomes, "reference_exclusion_sequences": excluded_reference_count})


def label_rows(names):
    audit = BENCHMARK / "testset_audit"
    observations = audit / "observations.jsonl"
    payload = REPORT / "frozen_assay_evidence.json"
    manifest = REPORT / "frozen_assay_evidence_receipt.json"
    if payload.is_file() and manifest.is_file():
        receipt = read_json(manifest)
        if receipt["evidence_sha256"] != digest(payload) or receipt["fixed_receipt_sha256"] != digest(FIXED):
            raise ValueError("Frozen Huang assay evidence is inconsistent")
        return read_json(payload)
    exposure = audit / "leakage_audit.csv"
    homology = audit / "training_homology.csv"
    exposure_rows = {row["experiment_id"]: row for row in csv_rows(exposure) if row["dataset_id"] == "A02"}
    archive_homologs = {row["assay_sequence_sha256"] for row in csv_rows(homology) if row["status"] == "observed"}
    labelled = defaultdict(list)
    with observations.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith('{"dataset_id": "A02"'):
                continue
            row = json.loads(line)
            if row["historical_subset"] and row["historical_query"] in names:
                exposed = exposure_rows[row["experiment_id"]]
                fields = ("sequence_sha256", "reaction_smiles", "enzyme_id", "status", "measurement", "family", "units")
                labelled[row["historical_query"]].append({**{field: row[field] for field in fields},
                    "training_exposure": exposed["training_exposure"],
                    "prior_canonical_reaction_rows": exposed["prior_canonical_reaction_rows"],
                    "literal_reaction_rows": exposed["literal_reaction_rows"],
                    "exact_sequence_rows": exposed["exact_sequence_rows"],
                    "prior_canonical_pair_rows": exposed["prior_canonical_pair_rows"],
                    "archive_sequence_neighbor": row["sequence_sha256"] in archive_homologs})
    if labelled.keys() != names.keys():
        raise ValueError("Missing audited Huang reaction")
    write_json(payload, labelled)
    write_json(manifest, {"evidence_sha256": digest(payload), "fixed_receipt_sha256": digest(FIXED),
                          "source_files_sha256": {path.name: digest(path) for path in (observations, exposure, homology)}})
    return labelled


def evaluate():
    library, context = library_context(CURRENT_LIBRARY)
    scope = library["proteins"].keys()
    retrieval = read_json(REPORT / "retrieval_receipt.json")
    inputs = read_json(REPORT / "input_receipt.json")
    prior, expected_queries, original = read_full_scores(locate_archive(FIXED_ARCHIVE))
    archive = locate_archive(WORK.name, WORK / "cci_result")
    if archive is None:
        raise FileNotFoundError("The complete open Huang scoring archive has not arrived")
    scores, queries, model = read_full_scores(archive)
    reuse = read_json(archive / "cross_library_reuse.json")
    if (retrieval["database"] != context or inputs["database"] != context or scores.keys() != scope
            or queries != expected_queries or model["source_library_sha256"] != context["sha256"]
            or retrieval["fixed_receipt_sha256"] != digest(FIXED)
            or reuse["source"]["database_sha256"] != original["database_sha256"]):
        raise ValueError("Huang candidate channels, fixed scores, and open scores use different inputs")
    reused_keys = {key for key, row in scores.items() if row.get("reused_full_score_database_sha256")}
    if (reused_keys != (prior.keys() & scope) or len(reused_keys) != reuse["matching_complete_sequences"]
            or any(prior[key]["scores"] != scores[key]["scores"] for key in reused_keys)):
        raise ValueError("Huang open scoring did not preserve the expected fixed outputs")
    data = label_rows(queries)
    tables = defaultdict(list)
    threshold = read_json(AGENT_CONFIG)["minimum_ezhit_probability"]
    for name, item in retrieval["assays"].items():
        raw = data[name]
        if (item["query_sha256"] != sha(queries[name]) or {row["sequence_sha256"] for row in raw} != prior.keys()
                or {row["reaction_smiles"] for row in raw} != {queries[name]}):
            raise ValueError("Huang labels and fixed experimental roster or reaction differ")
        known = eligible(raw)
        labels = {key: row for key, row in known.items() if key in scope}
        all_positives = {key for key, row in known.items() if row["status"] == "detected"}
        positives = all_positives & scope
        meta = {"mode": "open", "dataset_id": "A02", "scope": context["version"],
                "assay_id": name, "rhea": item["rhea"], "exposure": "retrospective"}
        tables["assay_search_space_audit"].append({**meta, "scope_proteins": len(scope),
            "historical_positives": len(all_positives), "measured_in_library": len(labels),
            "positive_in_library": len(positives), "positive_outside_library": len(all_positives - scope)})
        selected = {}
        folder = REPORT / name
        for channel in ("R0", "R1", "R2"):
            entry = item[channel]
            tables["channel_completion"].append({**meta, "method": channel, **entry})
            if entry["complete"]:
                report_name = {"R1": "drfp_receipt.json", "R2": "homology_receipt.json"}.get(channel)
                if report_name and digest(folder / report_name) != entry["receipt_sha256"]:
                    raise ValueError(f"Verified retrieval evidence changed for {name}/{channel}")
                selected[channel] = read_candidates(folder, entry, scope)
        native_scores = {key: row["scores"][name] for key, row in scores.items()}
        ranking = scores_by_channel({"R1": selected.get("R1", {}), "R2": selected.get("R2", {})}, native_scores, scope)
        selected["R3"] = {key for key, value in ranking["R3"].items() if value >= threshold}
        tables["channel_completion"].append({**meta, "method": "R3", "complete": True,
            "status": "complete_native_checkpoints", "scored_proteins": len(scope),
            "candidates": len(selected["R3"])})
        sets = {channel: set(candidates) for channel, candidates in selected.items()}
        reaction_exposed = any(int(row["prior_canonical_reaction_rows"] or 0)
                               or int(row["literal_reaction_rows"] or 0) for row in raw)
        excluded = {key for key, row in labels.items() if row["archive_sequence_neighbor"]
                    or row["training_exposure"] == "observed"}
        sensitivity_labels = {key: row for key, row in labels.items() if key not in excluded}
        sensitivity_positives = positives - excluded
        for method, hits in sets.items():
            audit = {**meta, "method": method, "excluded_assay_sequences": len(excluded),
                     "reaction_exposed": reaction_exposed}
            if reaction_exposed:
                audit["status"] = "not_estimable_observed_training_reaction"
            else:
                audit.update(status="known_exposure_removed_residual_unknown",
                             **metric(hits - excluded, sensitivity_labels, sensitivity_positives))
            tables["training_exposure_sensitivity"].append(audit)
        fixed_set_ablation(tables, meta, sets, {method: method for method in ("R0", "R1", "R2", "R3")}, labels, positives)
        if sets.keys() == {"R0", "R1", "R2", "R3"}:
            budget_metrics(tables, meta, sets, ranking, {key: labels[key] for key in positives})
        for method, hits in sets.items():
            others = set().union(*(found for code, found in sets.items() if code != method))
            tables["experimental_hit_rate"].append({**meta, "method": method, **metric(hits, labels, positives),
                "unique_candidates": len(hits - others), "unique_detected": len((hits - others) & positives)})
        fixed_family_coverage(tables, meta, sets, labels, positives, "observed_sfld_subgroup_coverage")
        for method, values in ranking.items():
            if method == "R3" or (method == "R1" and "R1" in selected) or (method.startswith("R2") and "R2" in selected):
                evaluate_ranks(tables, meta, method, values, labels, positives)
        checkpoint_metrics(tables, meta, native_scores, scope,
                           {key: {"accession": labels[key]["enzyme_id"], "family": labels[key]["family"]}
                            for key in sorted(positives)})
        for key, row in sorted(known.items()):
            tables["historical_assay_labels"].append({**meta, "sequence_sha256": key, "enzyme_id": row["enzyme_id"],
                "family": row["family"], "status": row["status"], "in_frozen_library": key in scope,
                "training_exposure": row["training_exposure"],
                "archive_sequence_neighbor": row["archive_sequence_neighbor"],
                "exact_training_sequence_rows": row["exact_sequence_rows"],
                "training_reaction_rows": row["prior_canonical_reaction_rows"],
                "literal_training_reaction_rows": row["literal_reaction_rows"],
                "training_pair_rows": row["prior_canonical_pair_rows"]})
    files = {}
    for name, rows in tables.items():
        path = REPORT / f"{name}.csv"
        write_csv(path, rows)
        files[path.name] = digest(path)
    write_json(REPORT / "evaluation_receipt.json", {"database": context,
        "assay_evidence_receipt_sha256": digest(REPORT / "frozen_assay_evidence_receipt.json"),
        "retrieval_sha256": digest(REPORT / "retrieval_receipt.json"), "model": model,
        "fixed_database_sha256": original["database_sha256"], "exact_score_reuse_sequences": len(reused_keys),
        "status": "retrospective", "files": files})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "score", "retrieve", "evaluate"))
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare()
    elif args.stage == "score":
        raise SystemExit(score())
    elif args.stage == "retrieve":
        retrieve()
    else:
        evaluate()
