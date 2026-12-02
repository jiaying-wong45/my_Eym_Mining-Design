"""Replay the fixed submission comparison on measured assay rosters."""

import argparse
import json
from collections import Counter
from pathlib import Path
from statistics import mean

from .screening import (audit_property_overlap, evaluate, exact_property_exposure, local_pu_scores, property_scores, rank,
                        read_panel, reuse_specificity, sequence_property_scorer, without_candidates,
                        without_ezhit_exposure, without_property_homologs)
from .screening_panels import PANELS
from .screening_policy import sequence_key
from .sources import digest, write_json


PROTOCOL = {
    "methods": ["specificity", "kcat_only", "property_fusion", "fixed_fusion", "fixed_budget", "adaptive"],
    "top_k": 5,
    "auxiliary_candidates_per_query": 12,
    "development_top_k": 2,
    "development_auxiliary_candidates_per_query": 2,
    "primary_endpoint": "number of detected candidates in the deployed Top-K",
    "paired_contrast": "adaptive versus fixed_budget",
    "quantitative_endpoint": "mean observed assay readout in the deployed Top-K, within assay only",
    "cache": "Each method starts empty, reuses successful fixed-host sequence-only scores within a study, "
             "and evaluates kcat per reaction. Specificity is inferred once for the shared roster.",
    "scope": "Historical measured rosters. Study-level and query-level descriptive statistics only.",
}
EZHIT_EXPOSURE_MODES = {"ezhit_exact_and_property_homology": False, "ezhit_neighbors_and_reaction_equivalence": True}


def mean_defined(records, metric):
    values = [row[metric] for row in records if row.get(metric) is not None]
    return {"mean": mean(values) if values else None, "n": len(values)}


def compare(panel_name, engine, path=None, *, property_audit=None, exclude_exact=False, exclude_local_training=False,
            exclude_ezhit_training=False, exclude_ezhit_scope=False, evidence_out=None, cold_cache=False):
    panel, proteins = read_panel(panel_name)
    sensitivity = None
    if property_audit:
        if exclude_local_training and engine != "local_pu":
            raise ValueError("Local specificity exposure exclusion requires the corresponding local model")
        if (exclude_ezhit_training or exclude_ezhit_scope) and engine != "ezhit":
            raise ValueError("EzHit exposure exclusion requires the corresponding model")
        target_ids = {query["id"] for query in panel["queries"]}
        if exclude_ezhit_training or exclude_ezhit_scope:
            panel, proteins, excluded = without_ezhit_exposure(panel, proteins, panel_name, property_audit,
                                                             extended=exclude_ezhit_scope)
            mode = "ezhit_neighbors_and_reaction_equivalence" if exclude_ezhit_scope else "ezhit_exact_and_property_homology"
        else:
            panel, proteins, excluded = without_property_homologs(panel, proteins, panel_name, property_audit,
                                                                 include_local_pu=exclude_local_training)
            mode = "local_models_homology_and_exact_reactions" if exclude_local_training else "exact_or_homology"
        sensitivity = {"mode": mode,
                       "audit_sha256": digest(property_audit), "excluded": excluded,
                       "excluded_query_ids": sorted(target_ids - {query["id"] for query in panel["queries"]})}
    elif exclude_exact:
        panel, proteins, excluded = without_candidates(panel, proteins, exact_property_exposure(proteins))
        sensitivity = {"mode": "exact_only", "excluded": excluded}
    development = panel_name == "gao2014"
    top_k = PROTOCOL["development_top_k" if development else "top_k"]
    budget = PROTOCOL["development_auxiliary_candidates_per_query" if development else "auxiliary_candidates_per_query"]
    if not top_k <= budget <= len(proteins):
        raise ValueError("Retained roster is too small for the fixed comparison")
    if engine == "ezhit":
        scores, provenance = reuse_specificity(path, panel_name, panel, proteins)
    else:
        scores, provenance = local_pu_scores(panel, proteins)

    methods = PROTOCOL["methods"]
    scorers = {name: property_scores if cold_cache else sequence_property_scorer() for name in methods}
    fingerprints = {key: sequence_key(row) for key, row in proteins.items()} if evidence_out else {}
    evidence = []
    by_query = {}
    for query in panel["queries"]:
        query_id = query["id"]
        per_candidate = {identifier: scores[query_id, identifier] for identifier in proteins}
        inputs = {key: query[key] for key in ("reaction_smiles", "temperature_c", "ph")}
        observations = query["observations"]
        by_method = by_query[query_id] = {}
        full_properties = {}
        for method in methods:
            result = rank(method, inputs, proteins, per_candidate, top_k, budget, scorer=scorers[method])
            row = by_method[method] = {"status": result["status"], "cost": result["trace"]}
            if row["status"] != "scored":
                continue
            if evidence_out and method == "fixed_fusion":
                full_properties = {candidate["accession"]: candidate["predicted_properties"]
                                   for candidate in result["ranked"]}
            row["metrics"] = evaluate(query, result["ranked"], top_k)
            top = [candidate["accession"] for candidate in result["top_k"]]
            row["top_accessions"] = top
            counts = Counter(observations[identifier] for identifier in top)
            if set(observations.values()) <= {"detected", "not_detected"}:
                row["top_k_detected"] = counts["detected"]
                row["top_k_precision"] = counts["detected"] / top_k
                if total := row["metrics"]["detected"]:
                    row["top_k_recall"] = counts["detected"] / total
            readout = query.get("assay_readout", {})
            if set(top) <= readout.keys():
                row["top_k_measured_mean"] = mean(readout[identifier] for identifier in top)
        if any(by_method[method]["cost"]["allocated_candidate_metric_calls"] != 3 * budget
               for method in ("fixed_budget", "adaptive")):
            raise ValueError(f"Candidate-metric allocation differs from the fixed protocol for {query_id}")
        if cold_cache and any(
            by_method[method]["cost"]["requested_candidate_metric_calls"] != 3 * budget
            or sum(by_method[method]["cost"]["available"].values()) != 3 * budget
            for method in ("fixed_budget", "adaptive")
        ):
            raise ValueError(f"Cold-cache comparison needs equal and complete inference for {query_id}")
        if evidence_out:
            if full_properties.keys() != proteins.keys() or set(observations.values()) - {"detected", "not_detected"}:
                raise ValueError(f"The independent table replay requires a fully measured and scored roster: {query_id}")
            evidence.append({"id": query_id, "assay_unit": query.get("assay_readout_unit"), "candidates": {
                fingerprints[key]: {"specificity": per_candidate[key], "properties": full_properties[key],
                                    "detected": observations[key] == "detected",
                                    "readout": query.get("assay_readout", {}).get(key)} for key in proteins
            }})

    if evidence_out:
        write_json(evidence_out, {"schema": 1, "panel": panel_name, "engine": engine,
                                  "panel_sha256": digest(PANELS[panel_name]), "source_doi": panel["source"]["doi"],
                                  "specificity_provenance": {key: value for key, value in provenance.items() if key != "wall_seconds"},
                                  "methods": methods, "k": top_k, "budget": budget,
                                  "analysis": sensitivity["mode"] if sensitivity else None,
                                  "training_audit_sha256": sensitivity.get("audit_sha256") if sensitivity else None,
                                  "family_count": len({row["family"] for row in proteins.values()}), "queries": evidence})

    summary, paired = {}, {}
    endpoint_names = ("top_k_detected", "top_k_precision", "top_k_recall", "AUROC", "AUPRC_AP")
    cost_names = ("allocated_candidate_metric_calls", "requested_candidate_metric_calls", "cache_hits", "wall_seconds")
    for method in methods:
        runs = [by_method[method] for by_method in by_query.values()]
        summary[method] = {
            "status_counts": dict(Counter(run["status"] for run in runs)),
            "endpoints": {key: mean_defined([{**row, **row.get("metrics", {})} for row in runs], key)
                          for key in endpoint_names},
            "auxiliary_cost": {key: sum(run["cost"].get(key, 0) for run in runs) for key in cost_names},
        }

    for query_id, results in by_query.items():
        adaptive, fixed = (results[method] for method in ("adaptive", "fixed_budget"))
        paired[query_id] = {
            key: adaptive[key] - fixed[key]
            for key in ("top_k_detected", "top_k_measured_mean") if key in adaptive and key in fixed
        }
        paired[query_id]["requested_candidate_metric_calls"] = (
            adaptive["cost"]["requested_candidate_metric_calls"] - fixed["cost"]["requested_candidate_metric_calls"]
        )
    protocol = {**PROTOCOL, "cache": "No auxiliary score reuse. Each metric is scored once on its selected batch per query. "
                                   "Specificity is inferred once for the shared roster."} if cold_cache else PROTOCOL
    return {"protocol": protocol, "panel": panel_name, "panel_sha256": digest(PANELS[panel_name]),
            "source": panel["source"], "study_role": "development" if development else "external_replay",
            "query_order": list(by_query), "top_k": top_k, "budget": budget, "n_candidates": len(proteins),
            "assay_counts": dict(Counter(value for query in panel["queries"] for value in query["observations"].values())),
            "families": dict(Counter(candidate["family"] for candidate in proteins.values())),
            "specificity": provenance, "property_exact_training_audit": audit_property_overlap(proteins),
            "property_homology_sensitivity": sensitivity,
            "readout_units_by_query": {q["id"]: q.get("assay_readout_unit") for q in panel["queries"]},
            "cost_interpretation": "Auxiliary calls are candidate-metric misses and include failed attempts. "
                                   "Specificity cost is shared. Warm-process wall seconds are descriptive.",
            "macro": summary, "paired_query_differences": paired,
            "mean_paired_detected_difference": mean_defined(paired.values(), "top_k_detected"), "by_query": by_query}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", required=True, choices=PANELS)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--evidence-out", type=Path, help="Export scored inputs and measured outcomes for clean table replay")
    parser.add_argument("--cold-cache", action="store_true",
                        help="Disable auxiliary score reuse and require equal complete fixed/adaptive inference")
    exclusion = parser.add_mutually_exclusive_group()
    exclusion.add_argument("--exclude-property-homologs", type=Path)
    exclusion.add_argument("--exclude-property-exact", action="store_true")
    exclusion.add_argument("--exclude-local-training", type=Path,
                           help="Exclude local model sequence neighbors and known local specificity reactions")
    exclusion.add_argument("--exclude-ezhit-training", type=Path,
                           help="Exclude documented EzHit exact exposures and local property training neighbors")
    exclusion.add_argument("--exclude-ezhit-scope", type=Path,
                           help="Also exclude EzHit sequence neighbors and charge-normalized target matches")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--ezhit-scores", type=Path)
    source.add_argument("--local-pu", action="store_true")
    args = parser.parse_args()
    try:
        report = compare(args.panel, "local_pu" if args.local_pu else "ezhit", args.ezhit_scores,
                         property_audit=(args.exclude_property_homologs or args.exclude_local_training
                                         or args.exclude_ezhit_training or args.exclude_ezhit_scope),
                         exclude_exact=args.exclude_property_exact, exclude_local_training=bool(args.exclude_local_training),
                         exclude_ezhit_training=bool(args.exclude_ezhit_training),
                         exclude_ezhit_scope=bool(args.exclude_ezhit_scope),
                         evidence_out=args.evidence_out, cold_cache=args.cold_cache)
        write_json(args.out, report)
    except (KeyError, OSError, ValueError, ImportError) as error:
        parser.error(str(error))
    print(json.dumps({"panel": args.panel, "paired": report["mean_paired_detected_difference"]}))


if __name__ == "__main__":
    main()
