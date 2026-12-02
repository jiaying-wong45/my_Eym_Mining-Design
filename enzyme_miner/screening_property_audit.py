"""Audit the frozen property estimators without fitting or changing them."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from .benchmarks import fingerprint
from .models import (classification_metrics, feature_matrix, measurements, numeric, prediction_model,
                     regression_metrics)
from .screening import property_scores, read_panel
from .screening_audit import audit_property_homology, reaction_key
from .screening_panels import PANELS
from .screening_policy import METRICS
from .sources import RAW, ROOT, digest, write_json


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def model_rows(kind, folder, card):
    records = {}
    for name, expected in card["sources"].items():
        if digest(RAW / name) != expected:
            raise ValueError(f"Model source changed: {name}")
        for row in measurements(name, kind, set()):
            key = hashlib.sha256(repr((row["sequence"], row["substrate"], row["conditions"])).encode()).hexdigest()
            records[name, key] = row
    splits = defaultdict(list)
    for entry in read_csv(folder / "split.csv"):
        row = records[entry["source"], entry["record_key"]]
        if fingerprint(row["sequence"]) != entry["sequence_sha256"] or row["group"] != entry["group"]:
            raise ValueError(f"Split row does not match the source for {kind}")
        splits[entry["split"]].append(row)
    if {key: len(rows) for key, rows in splits.items()} != {
        split: card[f"n_{split}"] for split in ("train", "validation", "test")
    }:
        raise ValueError(f"Unexpected frozen split counts for {kind}")
    return splits


def regression_report(actual, estimates, radius):
    if not len(actual):
        return None
    residual = actual - estimates
    return {**regression_metrics(actual, estimates), "mean_prediction_minus_observed": -float(residual.mean()),
            "interval_radius": radius, "covered": int(np.sum(np.abs(residual) <= radius)),
            "n": len(actual)}


def audit_model(kind, mmseqs):
    folder = ROOT / "results" / "models" / kind
    card = json.loads((folder / "metrics.json").read_text(encoding="utf-8"))
    splits = model_rows(kind, folder, card)
    test, valid = splits["test"], splits["validation"]
    development = splits["train"] + valid
    fitted = prediction_model((folder / "model.joblib", card), kind)
    if fitted is None:
        raise ValueError(f"Cannot load checksum-verified frozen model for {kind}")
    estimator, _ = fitted
    test_x = feature_matrix(test, kind)
    actual = np.array([row["value"] for row in test])
    estimates = estimator.predict_proba(test_x)[:, list(estimator.classes_).index(1)] if kind == "solubility" else estimator.predict(test_x)
    published = read_csv(folder / "test_predictions.csv")
    if len(published) != len(test) or any(
        row["sequence_sha256"] != fingerprint(item["sequence"]) or row["group"] != item["group"] or
        float(row["observed"]) != y or not math.isclose(float(row["prediction"]), score, abs_tol=1e-10, rel_tol=1e-10)
        for row, item, y, score in zip(published, test, actual, estimates, strict=True)
    ):
        raise ValueError(f"Stored predictions disagree with frozen inference for {kind}")
    test_sequences = {fingerprint(row["sequence"]): row["sequence"] for row in test}
    near = audit_property_homology(mmseqs, test_sequences, {key: [key] for key in test_sequences}, kinds=(kind,))[kind]
    neighbors = {hit["assay_candidates"][0] for hit in near["best_hits"]}
    clean = np.array([fingerprint(row["sequence"]) not in neighbors for row in test])
    metrics = {"all_test": {}, "without_train_validation_neighbors": {}}
    calibration = None
    if kind == "solubility":
        metrics["all_test"] = {**classification_metrics(actual, estimates), "n": len(actual),
                               "prevalence": float(actual.mean())}
        if len(set(actual[clean])) == 2:
            metrics["without_train_validation_neighbors"] = {
                **classification_metrics(actual[clean], estimates[clean]), "n": int(clean.sum()),
                "prevalence": float(actual[clean].mean())}
    else:
        valid_actual = np.array([row["value"] for row in valid])
        valid_residual = np.abs(valid_actual - estimator.predict(feature_matrix(valid, kind)))
        radius = float(np.quantile(valid_residual, 0.90))
        if not math.isclose(radius, card["validation_absolute_residual_p90"], abs_tol=1e-10, rel_tol=1e-10):
            raise ValueError(f"Stored interval radius disagrees with frozen inference for {kind}")
        metrics["all_test"] = regression_report(actual, estimates, radius)
        metrics["without_train_validation_neighbors"] = regression_report(actual[clean], estimates[clean], radius)
        calibration = {"validation_n": len(valid), "reported_p90_radius": radius,
                       "validation_empirical_coverage": float(np.mean(valid_residual <= radius)),
                       "kind": "approximate marginal residual interval; no test labels fitted"}
    chemistry = None
    if kind == "kcat":
        substrates = {row["substrate"] for row in development}
        chemistry = {"test_records_with_seen_exact_substrate_string": sum(row["substrate"] in substrates for row in test),
                     "test_records_with_missing_temperature_or_ph": sum(None in row["conditions"] for row in test)}
    return {"target": card["target"], "grouping": card["grouping"], "architecture": card["architecture"],
            "encoder": card["encoder"], "artifact_sha256": card["artifact_sha256"],
            "split_sha256": digest(folder / "split.csv"), "test_predictions_sha256": digest(folder / "test_predictions.csv"),
            "sources_sha256": card["sources"],
            "source_rows_per_split": {split: dict(Counter(row["file"] for row in rows)) for split, rows in splits.items()},
            "training_validation_group_overlap": len({row["group"] for row in splits["train"]} & {row["group"] for row in valid}),
            "training_validation_exact_sequence_overlap": len({r["sequence"] for r in splits["train"]} & {r["sequence"] for r in valid}),
            "test_development_exact_sequence_overlap": len({row["sequence"] for row in development} & set(test_sequences.values())),
            "test_development_reported_group_overlap": len({row["group"] for row in development} & {row["group"] for row in test}),
            "homology_rule": near["search_arguments"], "unique_test_sequences": len(test_sequences),
            "test_sequences_with_neighbor": len(neighbors), "test_rows_with_neighbor": int((~clean).sum()),
            "test_metrics": metrics, "constant_baseline": card["constant_baseline"],
            "calibration": calibration, "chemistry": chemistry}


def audit_gao_turnover(audit_path, kcat):
    panel, proteins = read_panel("gao2014")
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    if audit["panels"]["gao2014"]["sha256"] != digest(PANELS["gao2014"]):
        raise ValueError("Stale Gao 2014 exposure audit")
    neighbors = {candidate for hit in audit["property_model_homology"]["kcat"]["best_hits"]
                 for study, _, candidate in hit["assay_candidates"] if study == "gao2014"}
    folder = ROOT / "results" / "models" / "kcat"
    development = {row["record_key"] for row in read_csv(folder / "split.csv") if row["split"] != "test"}
    rows = read_csv(RAW / "kcat.csv")
    by_query = {}
    for query in panel["queries"]:
        if not (measured := query.get("kcat_s_inv")):
            continue
        target = reaction_key(query["reaction_smiles"])
        substrate = query["reaction_smiles"].split(">>")[0].split(".")[0]
        if target is None:
            raise ValueError(f"Unsupported Gao reaction key: {query['id']}")
        chemistry = Counter({"all_source_rows_matching_exact_normalized_reaction": 0,
                             "train_validation_records_matching_exact_normalized_reaction": 0})
        matching_records = set()
        for row in rows:
            if reaction_key(row["reaction_smiles"]) != target:
                continue
            conditions = [numeric(row.get(key)) for key in ("temperature", "ph")]
            key = hashlib.sha256(repr((row["sequence"].strip().upper(), row["reactant_smiles"], conditions)).encode()).hexdigest()
            chemistry["all_source_rows_matching_exact_normalized_reaction"] += 1
            if key in development:
                matching_records.add(key)
        chemistry["train_validation_records_matching_exact_normalized_reaction"] = len(matching_records)
        values, trace = property_scores(query, proteins, measured, ("kcat",))
        if trace["available"].get("kcat") != len(measured) or trace["models"]["kcat"] != kcat["artifact_sha256"]:
            raise ValueError("Gao prediction coverage or model checksum differs")
        comparisons = [{"accession": key, "observed_s_inv": value, "predicted_s_inv": values[key]["kcat"],
                        "with_train_validation_neighbor": key in neighbors, "family": proteins[key]["family"]}
                       for key, value in measured.items()]
        def summarize(selected):
            return regression_report(np.log10([row["observed_s_inv"] for row in selected]),
                                     np.log10([row["predicted_s_inv"] for row in selected]),
                                     kcat["calibration"]["reported_p90_radius"])
        by_query[query["id"]] = {"substrate_smiles": substrate, "ph": query["ph"], "temperature_c": query["temperature_c"],
                                 "reaction_exposure_counts": dict(chemistry),
                                 "rows": comparisons, "all": summarize(comparisons),
                                 "without_known_sequence_neighbors": summarize(
                                     [row for row in comparisons if not row["with_train_validation_neighbor"]])}
    return {"source_doi": panel["source"]["doi"], "exposure_audit_sha256": digest(audit_path),
            "by_query": by_query,
            "independent_calibration_status": "descriptive checks only; no case-level calibration fitted"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mmseqs", type=Path, required=True)
    parser.add_argument("--exposure-audit", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    audits = {kind: audit_model(kind, args.mmseqs) for kind in METRICS}
    write_json(args.out, {"properties": audits,
                          "gao_turnover": audit_gao_turnover(args.exposure_audit, audits["kcat"])})


if __name__ == "__main__":
    main()
