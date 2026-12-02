"""Rebuild submission tables from frozen scores and assay outcomes using Python alone."""

import argparse
import csv
import json
import math
import re
from collections import Counter
from itertools import groupby
from pathlib import Path
from statistics import mean

from .screening_policy import rank_candidates, sequence_property_scorer


METHODS = ("specificity", "kcat_only", "property_fusion", "fixed_fusion", "fixed_budget", "adaptive")


def ranking_auc(ranking, observations):
    positives = sum(observations.values())
    negatives = len(observations) - positives
    if not positives or not negatives:
        return None, None
    tp = fp = pairs = 0
    ap = 0.0
    for _, group in groupby(ranking, key=lambda row: row["score"]):
        labels = [observations[row["accession"]] for row in group]
        active = sum(labels)
        inactive = len(labels) - active
        tp += active
        fp += inactive
        pairs += active * (2 * (negatives - fp) + inactive)
        ap += (active / positives) * (tp / (tp + fp))
    return pairs / (2 * positives * negatives), ap


def candidate_metrics(inputs, proteins, selected, metrics):
    values = {key: {metric: inputs["properties"][key][metric] for metric in metrics
                    if metric in inputs["properties"][key]} for key in selected}
    available = Counter(metric for value in values.values() for metric in value)
    trace = {"requested_candidate_metric_calls": len(selected) * len(metrics), "wall_seconds": 0.0,
             "available": dict(available), "models": {}, "missing": {}}
    return values, trace


def observe(result, outcomes):
    labels = {key: values["detected"] for key, values in outcomes.items()}
    if any(type(label) is not bool for label in labels.values()):
        raise ValueError("Independent replay requires observed binary outcomes")
    top = [row["accession"] for row in result["top_k"]]
    active = sum(labels[key] for key in top)
    readouts = [outcomes[key]["readout"] for key in top]
    auc, ap = ranking_auc(result["ranked"], labels)
    return {"detected": active, "recall": active / sum(labels.values()) if any(labels.values()) else None,
            "mean_measured": mean(readouts) if None not in readouts else None, "auroc": auc, "average_precision": ap,
            "allocated_calls": result["trace"]["allocated_candidate_metric_calls"],
            "physical_calls": result["trace"]["requested_candidate_metric_calls"]}


def replay(study):
    if study["schema"] != 1 or tuple(study["methods"]) != METHODS:
        raise ValueError("Unrecognized table replay protocol")
    k, budget = study["k"], study["budget"]
    reactions = study["queries"]
    first = reactions[0]["candidates"]
    if not all(re.fullmatch(r"[0-9a-f]{64}", key) for key in first) or not 1 <= k <= budget <= len(first):
        raise ValueError("Invalid roster or allocation budget")
    proteins = {key: {"sequence_sha256": key, "family": None, "source_accession": key} for key in first}
    scorers = {method: sequence_property_scorer(candidate_metrics) for method in METHODS}
    by_method = {method: [] for method in METHODS}
    paired = []
    seen_queries = set()
    for query in reactions:
        outcomes = query["candidates"]
        if first.keys() != outcomes.keys() or query["id"] in seen_queries:
            raise ValueError("Roster or query ID changed between reactions")
        seen_queries.add(query["id"])
        specificity = {key: row["specificity"] for key, row in outcomes.items()}
        inputs = {"properties": {key: row["properties"] for key, row in outcomes.items()}}
        for method in METHODS:
            result = rank_candidates(method, inputs, proteins, specificity, k, budget, scorer=scorers[method])
            if result["status"] != "scored":
                raise ValueError(f"Incomplete ranking in {query['id']}/{method}")
            by_method[method].append(observe(result, outcomes))
        adaptive, fixed = (by_method[name][-1] for name in ("adaptive", "fixed_budget"))
        if any(row["allocated_calls"] != 3 * budget for row in (adaptive, fixed)):
            raise ValueError("Unmatched auxiliary budget")
        paired.append({"panel": study["panel"], "query": query["id"], "adaptive_detected": adaptive["detected"],
                       "fixed_detected": fixed["detected"], "adaptive_measured_mean": adaptive["mean_measured"],
                       "fixed_measured_mean": fixed["mean_measured"], "assay_readout_unit": query["assay_unit"]})
    output = []
    for method, rows in by_method.items():
        def average(metric):
            defined = [row[metric] for row in rows if row[metric] is not None]
            return mean(defined) if defined else None

        context = {"analysis": study["analysis"]} if study["analysis"] else {}
        output.append({**context, "panel": study["panel"], "method": method, "top_k": k, "queries": len(reactions),
                       "candidates": len(proteins), "mean_detected": average("detected"),
                       "mean_recall": average("recall"), "auroc": average("auroc"),
                       "average_precision": average("average_precision"),
                       "allocated_calls": sum(row["allocated_calls"] for row in rows),
                       "physical_calls": sum(row["physical_calls"] for row in rows)})
    return output, paired


def write_tsv(path, records):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def verify_table(observed, expected):
    with observed.open(encoding="utf-8", newline="") as left, expected.open(encoding="utf-8", newline="") as right:
        actual, reference = (csv.DictReader(handle, delimiter="\t") for handle in (left, right))
        if actual.fieldnames != reference.fieldnames:
            raise ValueError(f"Column order differs for {expected.name}")
        for index, (actual_row, reference_row) in enumerate(zip(actual, reference, strict=True), 2):
            for key, value in reference_row.items():
                if actual_row[key] == value:
                    continue
                try:
                    if math.isclose(float(actual_row[key]), float(value), rel_tol=1e-12, abs_tol=1e-14):
                        continue
                except ValueError:
                    pass
                raise ValueError(f"{expected.name} row {index} differs at {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", nargs="+", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--check", type=Path, help="Independently generated reference table directory")
    args = parser.parse_args()
    try:
        tables = {"main_results.tsv": [], "paired_queries.tsv": [], "sensitivity_results.tsv": [],
                  "external_ezhit_results.tsv": [], "external_ezhit_paired.tsv": []}
        for path in args.evidence:
            study = json.loads(path.read_text(encoding="utf-8"))
            rows, pairs = replay(study)
            if study["analysis"]:
                tables["sensitivity_results.tsv"].extend(rows)
            elif study["engine"] == "ezhit" and study["panel"] != "gao2014":
                tables["external_ezhit_results.tsv"].extend(rows)
                tables["external_ezhit_paired.tsv"].extend(pairs)
            else:
                tables["main_results.tsv"].extend(rows)
                tables["paired_queries.tsv"].extend(pairs)
        args.out.mkdir(parents=True, exist_ok=True)
        for name, rows in tables.items():
            if rows:
                output = args.out / name
                write_tsv(output, rows)
                if args.check:
                    verify_table(output, args.check / name)
                print(f"{name}: {len(rows)} rows")
    except (IndexError, KeyError, OSError, TypeError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
