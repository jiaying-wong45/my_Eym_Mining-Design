"""Replay the frozen property checkpoints by length and report long-input pilots."""

import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from time import perf_counter

from .benchmarks import fingerprint
from .models import (
    classification_metrics, composition_eligibility, csv_rows, partition, predict_composition, prediction_model,
    regression_metrics,
)
from .pipeline import read_json, retrieve, snapshot_key, verified_snapshot
from .screening import evaluate, official_scores, property_scores, read_panel
from .sources import RAW, ROOT, digest, fetch, uniprot_search, write_json


WORK = ROOT / "results" / "ismb2027_screening"
LENGTH_BINS = ((1, 34), (35, 500), (501, 1022), (1023, 1500), (1501, 3000), (3001, 5000), (5001, None))


def length_bin(length):
    return next(f"{lo}–{hi}" if hi else f"≥{lo}" for lo, hi in LENGTH_BINS
                if lo <= length and (hi is None or length <= hi))


def by_length(rows, predictions, kind):
    groups = {length_bin(lo): [] for lo, _ in LENGTH_BINS}
    for index, row in enumerate(rows):
        groups[length_bin(len(row["sequence"]))].append(index)
    summary = {}
    for name, indexes in groups.items():
        measured = [index for index in indexes if index in predictions]
        labels = [rows[index]["value"] for index in measured]
        values = [predictions[index] for index in measured]
        metrics = None
        if measured:
            if kind != "solubility":
                metrics = regression_metrics(labels, values)
            elif len(set(labels)) == 2:
                metrics = classification_metrics(labels, values)
            else:
                metrics = {"auroc": None, "auprc": None,
                           "brier": sum((score - label) ** 2 for label, score in zip(labels, values)) / len(labels)}
        summary[name] = {"labels": len(indexes), "scored": len(measured),
                         "coverage": len(measured) / len(indexes) if indexes else None, "metrics": metrics}
    return summary


def property_validation(kind, model_root):
    _, test, source = partition(kind)
    folder = model_root / kind
    card = read_json(folder / "metrics.json")
    loaded = prediction_model((folder / "model.joblib", card), kind)
    if loaded is None:
        raise ValueError(f"Frozen {kind} estimator unavailable")
    estimator, _ = loaded
    if len(test) != card["n_test"]:
        raise ValueError(f"Unexpected {kind} held-out measurement count")
    archived = folder / "test_predictions.csv"
    with archived.open(encoding="utf-8", newline="") as handle:
        reference = list(csv.DictReader(handle))
    if len(reference) != len(test) or any(
        row["sequence_sha256"] != fingerprint(item["sequence"]) or float(row["observed"]) != item["value"]
        for row, item in zip(reference, test, strict=True)
    ):
        raise ValueError("Frozen test records changed")

    def replay(rows):
        started = perf_counter()
        output = {index: float(value) for index, value, error in predict_composition(estimator, rows, kind)
                  if not error and value is not None and math.isfinite(value)}
        return output, perf_counter() - started

    full, seconds = replay(test)
    prefixes = [{**row, "sequence": row["sequence"][:1022]} for row in test]
    truncated, truncated_seconds = replay(prefixes)
    max_delta = max((abs(full[index] - float(reference[index]["prediction"])) for index in full), default=None)
    failed = [
        {"accession": row["accession"], "length": len(row["sequence"]), "sequence_sha256": fingerprint(row["sequence"])}
        for index, row in enumerate(test) if index not in full
    ]
    return {
        "split": source, "source_sha256": card["sources"], "model_sha256": card["artifact_sha256"],
        "archived_predictions_sha256": digest(archived), "max_absolute_delta_from_archived_prediction": max_delta,
        "full_sequence": {"wall_seconds": seconds, "peak_gpu_bytes": None, "bins": by_length(test, full, kind)},
        "prefix_1022_sensitivity": {"wall_seconds": truncated_seconds, "peak_gpu_bytes": None,
                                    "bins": by_length(test, truncated, kind)},
        "failed_test_records": failed,
    }


def panel_validation(case):
    panel, proteins = read_panel(case)
    scores = []
    for query in panel["queries"]:
        measured = {key: value for key, value in proteins.items()
                    if query["observations"][key] in {"detected", "not_detected"}}
        bins = {}
        for name in dict.fromkeys(length_bin(len(protein["sequence"])) for protein in measured.values()):
            roster = {key: protein for key, protein in measured.items() if length_bin(len(protein["sequence"])) == name}
            values, trace = property_scores(query, proteins, list(roster), ("kcat",))
            ranked = sorted(({"accession": key, "score": values[key]["kcat"]}
                             for key in roster if "kcat" in values[key]),
                            key=lambda row: (-row["score"], fingerprint(roster[row["accession"]]["sequence"])))
            outcome = evaluate(query, ranked, min(5, len(roster)))
            kept = [key for key in roster if query["observations"][key] == "detected"]
            bins[name] = {"eligible_labeled_pairs": len(roster), "scored": len(ranked),
                          "measured_positives": len(kept), "top_k": outcome, "wall_seconds": trace["wall_seconds"]}
        scores.append({"query": query["id"], "by_length": bins})
    return {"unique_proteins": len(proteins), "length_histogram": dict(Counter(
        length_bin(len(row["sequence"])) for row in proteins.values())), "queries": scores}


def run_ezhit_pilot(work, model_dir, python):
    long = next(row for row in csv_rows(RAW / "kcat_ood40.csv")
                if row["uniprot"] == "Q02401" and len(row["sequence"]) > 1022 and row["product_smiles"])
    panel, roster = read_panel("gao2014")
    query = next(query for query in panel["queries"] if query["id"] == "cellobiose_hydrolysis")
    controls = [next(key for key, value in query["observations"].items() if value == label)
                for label in ("detected", "not_detected")]
    proteins = {key: roster[key] for key in controls}
    proteins["Q02401"] = {"accession": "Q02401", "sequence": long["sequence"]}
    queries = [{"id": query["id"], "reaction_smiles": query["reaction_smiles"]},
               {"id": "pyridoxine_glucoside_hydrolysis", "reaction_smiles": long["reaction_smiles"]}]
    for mode in ("author", "full_sequence", "window_reconstruction"):
        try:
            scores, provenance = official_scores(
                {"queries": queries}, proteins, model_dir, python, "cpu", "float32", 2200, False,
                offload_encoder=True, sequence_mode=mode,
            )
        except (OSError, ValueError, RuntimeError) as error:
            result = {"status": "failed", "error": str(error)}
        else:
            matched = [(query["id"], key) for key in controls] + [(queries[-1]["id"], "Q02401")]
            result = {"provenance": provenance, "gpu_peak_bytes": None, "measured_pairs": [
                {"query_id": qid, "accession": key, "length": len(proteins[key]["sequence"]),
                 "sequence_sha256": fingerprint(proteins[key]["sequence"]), "score": scores[qid, key][0],
                 "ensemble_sd": scores[qid, key][1], "experimental_observation":
                     query["observations"][key] if key in controls else "detected_kcat",
                 "kcat_s_inv": float(long["value"]) if key == "Q02401" else query.get("kcat_s_inv", {}).get(key)}
                for qid, key in matched
            ]}
        write_json(work / f"sequence_ezhit_{mode}.local.json", result)


def run_domain_pilot(work, profiles):
    import pyhmmer

    from .domain_evidence import scan_pfam

    panel, roster = read_panel("gao2014")
    query = next(query for query in panel["queries"] if query["id"] == "cellobiose_hydrolysis")
    key = snapshot_key("rhea_30680", "Cellulomonas fimi")
    source = verified_snapshot(RAW / f"{key}_reaction_catalogue.json")
    if source is None:
        raise ValueError("The verified C. fimi cellobiose snapshot is required for the domain pilot")
    records = {row["primaryAccession"]: row for row in source["results"]}
    longest = max((accession for accession in records if accession not in roster),
                  key=lambda accession: records[accession]["sequence"]["length"])
    sequences = {key: row["sequence"] for key, row in roster.items()}
    sequences[longest] = records[longest]["sequence"]["value"]
    start = perf_counter()
    hits = scan_pfam(sequences, profiles)
    write_json(work / "sequence_domain_pilot.local.json", {
        "implementation": f"PyHMMER {pyhmmer.__version__}",
        "scan_wall_seconds": perf_counter() - start, "used_for_scoring": False,
        "profiles": {path.stem: {"sha256": digest(path),
                     "url": f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{path.stem}?annotation=hmm"}
                     for path in profiles},
        "measurements": [
            {"accession": accession, "length": len(sequence),
             "assay_observation": query["observations"].get(accession, "unmeasured"),
             "database_xrefs": [{"source": ref["database"], "accession": ref["id"]}
                                for ref in records.get(accession, {}).get("uniProtKBCrossReferences", [])
                                if ref["database"] in {"Pfam", "InterPro"}],
             "hits": hits[accession]}
            for accession, sequence in sequences.items()
        ],
    })


def run_large_fixture(work):
    # An independent retrieval boundary test. Titin is outside the enzyme assay cohort.
    key = "sequence_length_validation"
    url = uniprot_search("accession:Q8WZ42", 500)
    receipt = fetch(f"{key}_fixture_catalogue.json", [url], "UniProt CC BY 4.0", refresh=True)
    rows, coverage = retrieve(key, {"id": "fixture", "role": "core", "rhea": []}, {}, "")
    if not receipt["complete"] or len(rows) != 1 or rows[0]["length"] <= 5000:
        raise ValueError("Could not verify the oversized UniProt fixture")
    row, = rows
    write_json(work / "sequence_large_api_fixture.local.json", {
        "test": "Engineering fixture outside the reaction assay",
        "accession": row["accession"], "query_url": url, "length": row["length"],
        "sequence_sha256": fingerprint(row["sequence"]),
        "inference_status": composition_eligibility(row), "complete_query": coverage["retrieval_complete"],
        "catalogue_sha256": receipt["sha256"],
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=WORK / "sequence_compatibility_validation.json")
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--models", type=Path, default=ROOT / "results" / "models")
    parser.add_argument("--ezhit-dir", type=Path, help="Run three explicitly labelled EzHit pilot modes")
    parser.add_argument("--ezhit-python", type=Path)
    parser.add_argument("--pfam-profile", type=Path, action="append", default=[])
    parser.add_argument("--live-length-fixture", action="store_true")
    args = parser.parse_args()
    if args.ezhit_dir:
        if not args.ezhit_python:
            parser.error("--ezhit-dir requires --ezhit-python")
        run_ezhit_pilot(args.work, args.ezhit_dir, args.ezhit_python)
    if args.pfam_profile:
        run_domain_pilot(args.work, args.pfam_profile)
    if args.live_length_fixture:
        run_large_fixture(args.work)
    pilots = {mode: read_json(args.work / f"sequence_ezhit_{mode}.local.json", {"status": "not_run"})
              for mode in ("author", "full_sequence", "window_reconstruction")}
    for pilot in pilots.values():
        for pair in pilot.get("measured_pairs", ()):
            pair.pop("kcat_s_inv", None)
    report = {
        "hardware": "CPU-only", "prediction_devices": {"composition": "CPU", "ezhit_pilot": "CPU"},
        "length_bins": LENGTH_BINS,
        "property_results": {kind: property_validation(kind, args.models) for kind in ("kcat", "tm", "solubility")},
        "panel_screening_kcat_only": {case: panel_validation(case) for case in ("gao2014", "esterase2018", "huang2015")},
        "ezhit_pilot": pilots,
        "pfam_interpro_hmmer_pilot": read_json(args.work / "sequence_domain_pilot.local.json", {"status": "not_run"}),
        "uniprot_large_sequence_fixture": read_json(args.work / "sequence_large_api_fixture.local.json", {"status": "not_run"}),
    }
    for scope in ("global", "scoped"):
        path = args.work / f"sequence_candidate_pool_{scope}.local.json"
        if path.is_file():
            pool = read_json(path)
            records = pool.pop("records")
            report[f"{scope}_candidate_pool"] = {**pool, "receipt_sha256": digest(path), "audited_records": len(records)}
            if scope == "global":
                write_json(args.out.with_name("sequence_prediction_unavailable.json"), records)
    write_json(args.out, report)
    print(f"Sequence compatibility evidence saved to {args.out}", flush=True)


if __name__ == "__main__":
    main()
