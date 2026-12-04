"""Replay the frozen property checkpoints by length and report long-input pilots."""

import argparse
import csv
import gzip
import io
import json
import math
import os
from collections import Counter
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter

from .benchmarks import fingerprint
from .models import (
    ALPHABET, COMPOSITION_TRAINING_RANGES, classification_metrics, composition_eligibility, csv_rows, load_estimator,
    partition, predict_baselines, predict_composition, prediction_model, regression_metrics,
)
from .pipeline import ec_retrieval_plan, load_directions, read_json, resolve, retrieve, snapshot_key, verified_snapshot
from .screening import evaluate, official_scores, property_scores, read_panel
from .sources import RAW, ROOT, digest, fetch, uniprot_search, write_json


WORK = ROOT / "results" / "ismb2027_screening"
LENGTH_BINS = ((1, 34), (35, 500), (501, 1022), (1023, 1500), (1501, 3000), (3001, 5000), (5001, None))
GLOBAL_METRICS = ("kcat", "tm", "solubility")


def length_bin(length):
    return next(f"{lo}–{hi}" if hi else f"≥{lo}" for lo, hi in LENGTH_BINS
                if lo <= length and (hi is None or length <= hi))


def write_global_predictions(path, rows, hashes):
    fields = ["accession", "sequence_sha256", "length", "completeness", "fragment", "noncanonical_residues",
              "kcat_s_inv", "tm_c", "solubility_probability"]
    fields += [f"{kind}_{item}" for kind in GLOBAL_METRICS for item in ("status", "reason", "risks")]
    with NamedTemporaryFile(dir=path.parent, delete=False) as staged:
        temporary = Path(staged.name)
        try:
            with gzip.GzipFile(filename="", fileobj=staged, mode="wb", mtime=0) as archive:
                writer = csv.writer(io.TextIOWrapper(archive, encoding="utf-8", newline="", write_through=True),
                                    lineterminator="\n")
                writer.writerow(fields)
                for row, fingerprint_ in zip(rows, hashes, strict=True):
                    writer.writerow([
                        row["accession"], fingerprint_, row["length"], row["sequence_completeness"], row["fragment"],
                        "".join(sorted(set(row["sequence"]) - set(ALPHABET))),
                        *[row["performance"].get(kind) for kind in GLOBAL_METRICS],
                        *[item for kind in GLOBAL_METRICS
                          for item in (row["prediction_status"][kind], row.get("prediction_missing_reasons", {}).get(kind),
                                       "|".join(row.get("prediction_risks", {}).get(kind, ())))],
                    ])
        except BaseException:
            staged.close()
            temporary.unlink(missing_ok=True)
            raise
    os.replace(temporary, path)


def run_global_prediction(work):
    from .activity import activity_context

    work.mkdir(parents=True, exist_ok=True)
    results = work / "sequence_global_predictions.csv.gz"
    log_path = work / "sequence_global_prediction.log"
    with log_path.open("w", encoding="utf-8", newline="\n") as log:
        def event(name, **detail):
            line = json.dumps({"event": name, **detail}, ensure_ascii=False, allow_nan=False)
            log.write(line + "\n")
            log.flush()
            if name != "batch":
                print(line, flush=True)

        started = perf_counter()
        key, (step,), _ = resolve("RHEA:30680")
        step["ec_retrieval"] = ec_retrieval_plan(step)
        source = RAW / f"{key}_{step['id']}_catalogue.json"
        metadata = read_json(source.with_name(source.name + ".meta.json"), {})
        event("start", reaction="RHEA:30680", uniprot_cached_catalogue=source.name, catalogue_sha256=metadata.get("sha256"))
        rows, coverage = retrieve(key, step, load_directions(), "")
        hashes = [fingerprint(row["sequence"]) for row in rows]
        if len(rows) != 49_732 or len(set(hashes)) != len(rows) or not coverage["retrieval_complete"]:
            raise ValueError("The frozen global catalogue does not match the expected 49,732 unique candidates")
        context = activity_context(step, {}, False)
        ncbi_path = RAW / coverage["ncbi_evidence_file"]
        ncbi_receipt = read_json(ncbi_path.with_name(ncbi_path.name + ".meta.json"))
        pool_sha256 = fingerprint("\n".join(sorted(hashes)))
        event("candidate_pool", candidates=len(rows), sequence_set_sha256=pool_sha256,
              uniprot_complete=coverage["retrieval_complete"], ncbi_complete=coverage["ncbi_search_complete"],
              ncbi_checkpoint_sha256=ncbi_receipt["sha256"], retrieval_wall_seconds=perf_counter() - started)
        metrics = {}
        for kind in GLOBAL_METRICS:
            count = 0
            def batch(**detail):
                nonlocal count
                count += 1
                event("batch", **detail)

            before = load_estimator.cache_info()
            event("model_start", kind=kind)
            model_started = perf_counter()
            reasons = {}
            models = predict_baselines(rows, {kind: 1}, activity=context, expression_host="Escherichia coli",
                                       missing_reasons=reasons, batch_report=batch)
            after = load_estimator.cache_info()
            statuses = Counter(row["prediction_status"][kind] for row in rows)
            missing = Counter(reason for row in rows if (reason := row.get("prediction_missing_reasons", {}).get(kind)))
            risks = Counter(risk for row in rows for risk in row.get("prediction_risks", {}).get(kind, ()))
            by_bin = {length_bin(lo): Counter() for lo, _ in LENGTH_BINS}
            for row in rows:
                by_bin[length_bin(row["length"])][row["prediction_status"][kind]] += 1
            metrics[kind] = {
                "success": statuses["predicted"], "unavailable": len(rows) - statuses["predicted"],
                "statuses": dict(statuses), "failure_reasons": dict(missing), "risk_counts": dict(risks),
                "wall_seconds": perf_counter() - model_started, "batches": count,
                "estimator_cache_hits": after.hits - before.hits, "estimator_cache_misses": after.misses - before.misses,
                "prediction_cache_hits": 0, "model": models.get(kind), "model_missing_reason": reasons.get(kind),
                "by_length": {name: {"total": sum(counts.values()), "scored": counts["predicted"],
                                     "coverage": counts["predicted"] / sum(counts.values()) if counts else None,
                                     "statuses": dict(counts)} for name, counts in by_bin.items()},
            }
            event("model_end", kind=kind, **metrics[kind])
        write_global_predictions(results, rows, hashes)
        report = {"reaction": "RHEA:30680", "sequence_count": len(rows), "sequence_set_sha256": pool_sha256,
                  "uniprot_catalogue_sha256": metadata["sha256"], "ncbi_checkpoint_sha256": ncbi_receipt["sha256"],
                  "provider_coverage": {k: coverage[k] for k in ("retrieval_complete", "ncbi_search_complete",
                                                                    "database_matches", "downloaded")},
                  "activity_context": context, "prediction_executed": any(m["batches"] for m in metrics.values()),
                  "prediction_cache": "disabled", "feature_cache": "disabled", "metrics": metrics,
                  "prediction_file": results.name, "prediction_sha256": digest(results)}
        event("complete", sequence_count=len(rows), prediction_sha256=report["prediction_sha256"],
              wall_seconds=perf_counter() - started)
    report.update(log_file=log_path.name, log_sha256=digest(log_path))
    write_json(work / "sequence_global_prediction.json", report)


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
    training = COMPOSITION_TRAINING_RANGES.get(card["artifact_sha256"])
    outside = [] if training is None else [index for index, row in enumerate(test)
                                          if not training["min_length"] <= len(row["sequence"]) <= training["max_length"]]
    return {
        "split": source, "source_sha256": card["sources"], "model_sha256": card["artifact_sha256"],
        "archived_predictions_sha256": digest(archived), "max_absolute_delta_from_archived_prediction": max_delta,
        "full_sequence": {"wall_seconds": seconds, "peak_gpu_bytes": None, "bins": by_length(test, full, kind)},
        "prefix_1022_sensitivity": {"wall_seconds": truncated_seconds, "peak_gpu_bytes": None,
                                    "bins": by_length(test, truncated, kind)},
        "training_length_range": training,
        "held_outside_training_length": {
            "labels": len(outside) if training is not None else None,
            "bins": by_length([test[index] for index in outside],
                              {new: full[index] for new, index in enumerate(outside) if index in full}, kind),
        },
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


def ezhit_pilot_cohort():
    proteins, queries, observations = {}, [], {}
    for case, query_id in (("gao2014", "cellobiose_hydrolysis"), ("esterase2018", "ethyl_acetate_hydrolysis")):
        panel, roster = read_panel(case)
        query = next(query for query in panel["queries"] if query["id"] == query_id)
        labels = {key: label for key, label in query["observations"].items() if label in {"detected", "not_detected"}}
        if case == "esterase2018":
            longest = [max((key for key in labels if labels[key] == label), key=lambda key: len(roster[key]["sequence"]))
                       for label in ("detected", "not_detected")]
            labels = {key: labels[key] for key in longest}
        queries.append({"id": query_id, "reaction_smiles": query["reaction_smiles"]})
        proteins.update({key: roster[key] for key in labels})
        observations.update({(query_id, key): (label, case) for key, label in labels.items()})
    for file, accession in (("kcat_ood40.csv", "O60346"), ("kcat_ood40.csv", "Q02401"), ("kcat.csv", "Q2M2H8")):
        row = next(row for row in csv_rows(RAW / file) if row["uniprot"] == accession
                   and row["product_smiles"] and len(row["sequence"]) > 1022 and float(row["value"]) > 0)
        proteins[accession] = {"accession": accession, "sequence": row["sequence"]}
        query_id = f"measured_hydrolysis_{accession}"
        queries.append({"id": query_id, "reaction_smiles": row["reaction_smiles"]})
        observations[query_id, accession] = ("detected_kcat", file)
    return {"queries": queries}, proteins, observations


def run_ezhit_pilot(work, model_dir, python):
    panel, proteins, observations = ezhit_pilot_cohort()
    lengths = [len(row["sequence"]) for row in proteins.values()]
    modes = ("author", "full_sequence", "window_reconstruction")
    work.mkdir(parents=True, exist_ok=True)
    prior = {}
    for mode in modes:
        log = work / f"sequence_ezhit_{mode}.log"
        print(f"Starting EzHit {mode}", flush=True)
        try:
            scores, provenance = official_scores(
                panel, proteins, model_dir, python, "cpu", "float32", 2200, False,
                offload_encoder=True, sequence_mode=mode, run_log=log,
            )
            trace = [json.loads(line.removeprefix("EZHIT_INPUT ")) for line in log.read_text(encoding="utf-8").splitlines()
                     if line.startswith("EZHIT_INPUT ")]
            observed = sorted(length for event in trace if event["type"] == "encoder_batch" for length in event["residues"])
            expected = sorted(min(length, 1022) if mode == "author" else length for length in lengths)
            if observed != expected:
                raise ValueError("The author encoder token trace does not match the declared sequence mode")
            proofs = [event for event in trace if event["type"] == "reconstruction"]
            if mode == "window_reconstruction":
                valid = [p for p in proofs if p["covered"] == p["residues"] == p["shape"][0]
                         and p["finite"] and p["terminal_eos"] and p["overlap_positions"] > 0]
                if sorted(p["residues"] for p in valid) != sorted(n for n in lengths if n > 1022):
                    raise ValueError("The EzHit trace did not verify all long reconstructed inputs")
        except (OSError, ValueError, RuntimeError) as error:
            result = {"status": "failed", "error": str(error)}
        else:
            cohort = [{"query_id": qid, "accession": key, "length": len(proteins[key]["sequence"]),
                       "sequence_sha256": fingerprint(proteins[key]["sequence"]), "score": scores[qid, key][0],
                       "ensemble_sd": scores[qid, key][1], "experimental_observation": label, "label_source": source}
                      for (qid, key), (label, source) in observations.items()]
            short = {pair: scores[pair][0] for pair in observations if len(proteins[pair[1]]["sequence"]) <= 1022}
            if mode == "author":
                prior = short
            result = {"status": "executed", "provenance": provenance, "gpu_peak_bytes": None,
                      "encoder_input_residue_lengths": observed, "window_reconstruction": proofs, "measured_pairs": cohort,
                      "assessment_by_reaction": pilot_evaluation(cohort),
                      "short_control_max_abs_difference_from_author": max(
                          (abs(value - prior[pair]) for pair, value in short.items()), default=None) if prior else None}
        if log.exists():
            result.update(log_file=log.name, log_sha256=digest(log))
        write_json(work / f"sequence_ezhit_{mode}.local.json", result)
        print(f"EzHit {mode}: {result['status']}", flush=True)


def pilot_evaluation(pairs):
    groups = {}
    for pair in pairs:
        groups.setdefault(pair["query_id"], []).append(pair)
    result = {}
    for query_id, group in groups.items():
        labels = {row["accession"]: row["experimental_observation"] for row in group}
        if {"detected", "not_detected"} <= set(labels.values()):
            ranked = sorted(group, key=lambda row: -row["score"])
            result[query_id] = evaluate({"observations": labels}, ranked, min(5, len(ranked)))
        else:
            result[query_id] = {
                "positives": sum(label != "not_detected" for label in labels.values()),
                "experimentally_negative": sum(label == "not_detected" for label in labels.values()),
                "AUROC": None, "AUPRC_AP": None,
            }
    return result


def audit_ezhit_pilot_training(work, archive):
    from .screening_audit import audit_training_archive, reaction_key

    panel, proteins, _ = ezhit_pilot_cohort()
    reactions = {reaction_key(row["reaction_smiles"]): row["id"] for row in panel["queries"]}
    if None in reactions or len(reactions) != len(panel["queries"]):
        raise ValueError("Cannot verify the exact reaction identities of the EzHit pilot")
    sequences = {row["sequence"]: accession for accession, row in proteins.items()}
    result = audit_training_archive(archive, ("internal-training-test-set/train.csv",
                                             "internal-training-test-set/valid.csv"), sequences, reactions)
    result["interpretation"] = "Exact published training/validation matches. No claim of complete low-similarity exclusion."
    write_json(work / "sequence_ezhit_pilot_training_audit.json", result)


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
    parser.add_argument("--ezhit-training-archive", type=Path, help="Audit exact sequence and reaction exposure")
    parser.add_argument("--pfam-profile", type=Path, action="append", default=[])
    parser.add_argument("--live-length-fixture", action="store_true")
    parser.add_argument("--global-prediction", action="store_true", help="Run three property models on the frozen global pool")
    args = parser.parse_args()
    if args.ezhit_dir:
        if not args.ezhit_python:
            parser.error("--ezhit-dir requires --ezhit-python")
        run_ezhit_pilot(args.work, args.ezhit_dir, args.ezhit_python)
    if args.ezhit_training_archive:
        audit_ezhit_pilot_training(args.work, args.ezhit_training_archive)
    if args.pfam_profile:
        run_domain_pilot(args.work, args.pfam_profile)
    if args.live_length_fixture:
        run_large_fixture(args.work)
    if args.global_prediction:
        run_global_prediction(args.work)
    pilots = {mode: read_json(args.work / f"sequence_ezhit_{mode}.local.json", {"status": "not_run"})
              for mode in ("author", "full_sequence", "window_reconstruction")}
    training = read_json(args.work / "sequence_ezhit_pilot_training_audit.json")
    for pilot in pilots.values():
        pairs = pilot.get("measured_pairs", [])
        for pair in pilot.get("measured_pairs", ()):
            pair.pop("kcat_s_inv", None)
        if pairs:
            raw_bins = {}
            for pair in pairs:
                raw_bins.setdefault(length_bin(pair["length"]), Counter())[pair["experimental_observation"]] += 1
            pilot["label_counts_by_length"] = {name: dict(counts) for name, counts in raw_bins.items()}
            pilot["assessment_by_reaction"] = pilot_evaluation(pairs)
        if pairs and training:
            for pair in pairs:
                sequence_hit = any(pair["accession"] in file["sequence_overlap"] for file in training["files"])
                reaction_hit = any(pair["query_id"] in file["reaction_overlap"] for file in training["files"])
                pair["training_sequence_exact_match"] = sequence_hit
                pair["training_reaction_exact_match"] = reaction_hit
            unexposed = [row for row in pairs if not row["training_sequence_exact_match"]
                         and not row["training_reaction_exact_match"]]
            pilot["assessment_after_exact_training_exclusions"] = pilot_evaluation(unexposed)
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
    if global_run := read_json(args.work / "sequence_global_prediction.json"):
        previous = report.get("global_candidate_pool", {})
        prior_audit = {key: previous[key] for key in ("eligibility_counts", "audited_records", "prediction_executed",
                       "receipt_sha256", "prediction") if key in previous}
        report["global_candidate_pool"] = {key: value for key, value in previous.items() if key not in prior_audit}
        report["global_candidate_pool"].update(**global_run, prior_input_gate_audit=prior_audit)
        results = args.work / global_run["prediction_file"]
        if digest(results) != global_run["prediction_sha256"]:
            raise ValueError("The global prediction CSV does not match its run receipt")
        if digest(args.work / global_run["log_file"]) != global_run["log_sha256"]:
            raise ValueError("The global prediction log does not match its run receipt")
        unavailable = []
        with gzip.open(results, "rt", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                missing = {kind: {"status": row[f"{kind}_status"], "reason": row[f"{kind}_reason"]}
                           for kind in GLOBAL_METRICS if row[f"{kind}_status"] != "predicted"}
                if missing:
                    unavailable.append({"accession": row["accession"], "sequence_sha256": row["sequence_sha256"],
                                        "length": int(row["length"]), "unavailable": missing})
        write_json(args.out.with_name("sequence_prediction_unavailable.json"), unavailable)
    if training:
        report["ezhit_pilot_training_audit"] = training
    write_json(args.out, report)
    print(f"Sequence compatibility evidence saved to {args.out}", flush=True)


if __name__ == "__main__":
    main()
