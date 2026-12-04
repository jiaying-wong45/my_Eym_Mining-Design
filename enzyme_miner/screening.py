"""Retrospective screening on a frozen historical assay panel."""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from collections import Counter
from itertools import groupby
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
from time import perf_counter
from types import SimpleNamespace

from .benchmarks import fingerprint
from .compatibility.pu_evaluation import pool_metrics
from .models import predict_baselines
from .screening_assets import ASSETS, CHECKPOINTS, REVISIONS, verify_assets
from .screening_panels import PANELS
from .screening_policy import METRICS, PROPERTY_LIMITS, auxiliary_delta, rank_candidates
from .screening_policy import sequence_property_scorer as cached_property_scorer
from .sources import ROOT, digest, write_json


SNAPSHOTS = ROOT / "results" / "compatibility_stage5_audit"
PROPERTY_ORDER = ("kcat", "solubility", "tm")
METHODS = ("specificity", "kcat_only", "property_fusion", "fixed_fusion", "fixed_budget",
           "adaptive", "adaptive_kcat")
PAIRED_COMPARISONS = (("fixed_fusion", "specificity"), ("fixed_budget", "fixed_fusion"),
                      ("adaptive", "specificity"), ("adaptive", "fixed_fusion"), ("adaptive", "fixed_budget"),
                      ("adaptive_kcat", "adaptive"))


def read_panel(panel_name="gao2014"):
    path = PANELS[panel_name]
    panel = json.loads(path.read_text(encoding="utf-8"))
    proteins = {}
    for protein in panel["proteins"]:
        accession = protein["accession"]
        if accession in proteins:
            raise ValueError(f"Invalid or duplicate accession: {accession}")
        if "snapshot" in protein:
            snapshot = SNAPSHOTS / protein["snapshot"]
            if digest(snapshot) != protein["sha256"]:
                raise ValueError(f"Sequence snapshot checksum mismatch: {snapshot.name}")
            record, = json.loads(snapshot.read_text(encoding="utf-8"))["results"]
            if record["primaryAccession"] != accession:
                raise ValueError(f"Unexpected accession in {snapshot.name}")
            sequence = record["sequence"]["value"]
        else:
            sequence = protein["sequence"]
            if fingerprint(sequence) != protein["sequence_sha256"]:
                raise ValueError(f"Sequence checksum mismatch for {accession}")
        proteins[accession] = {"accession": accession, "family": protein["family"],
                               "sequence": sequence, "source_accession": protein.get("source_accession", accession)}
    if len({protein["sequence"] for protein in proteins.values()}) != len(proteins):
        raise ValueError("Assayed roster includes duplicate native sequences")
    query_ids = set()
    for query in panel["queries"]:
        if not query["id"] or query["id"] in query_ids:
            raise ValueError(f"Invalid or duplicate query: {query['id']}")
        query_ids.add(query["id"])
        if query["assay"] not in panel["source"]["protocols"]:
            raise ValueError(f"Missing assay provenance for {query['id']}")
        if query["observations"].keys() != proteins.keys():
            raise ValueError(f"Incomplete assay roster for {query['id']}")
        if set(query["observations"].values()) - {"detected", "not_detected", "unresolved", "unmeasured"}:
            raise ValueError(f"Unsupported assay status for {query['id']}")
        kinetics = query.get("kcat_s_inv", {})
        if any(query["observations"].get(key) != "detected" or not math.isfinite(value) or value <= 0
               for key, value in kinetics.items()):
            raise ValueError(f"Invalid measured kcat for {query['id']}")
        threshold = query.get("assay_detection_threshold", 0.0)
        if not math.isfinite(threshold):
            raise ValueError(f"Invalid assay detection threshold for {query['id']}")
        for identifier, value in query.get("assay_readout", {}).items():
            expected = "detected" if value > threshold else "not_detected"
            if (not math.isfinite(value) or (value < 0 and "assay_detection_threshold" not in query)
                    or query["observations"].get(identifier) != expected):
                raise ValueError(f"Invalid assay readout for {query['id']}: {identifier}")
    return panel, proteins


def audit_property_overlap(proteins):
    sequences = {fingerprint(row["sequence"]): key for key, row in proteins.items()}
    checks = {}
    for metric in METRICS:
        split = ROOT / "results" / "models" / metric / "split.csv"
        if not split.is_file():
            checks[metric] = {"status": "split_manifest_unavailable"}
            continue
        with split.open(encoding="utf-8", newline="") as handle:
            exposed = {sequences[row["sequence_sha256"]] for row in csv.DictReader(handle)
                       if row["split"] in {"train", "validation"} and row["sequence_sha256"] in sequences}
        checks[metric] = {"status": "exact_sequence_only", "train_or_validation_overlaps": sorted(exposed),
                          "manifest_sha256": digest(split)}
    return checks


def official_scores(panel, proteins, model_dir, python, device, encoder_dtype, max_tokens, cpu_fp32_linear,
                    *, encoder_cache=None, offload_encoder=False, sequence_mode="author", window_overlap=128,
                    run_log=None):
    """Invoke the publisher's unmodified predictor on label-free input."""
    model_dir = model_dir.resolve()
    verify_assets(model_dir)
    if sequence_mode not in {"author", "full_sequence", "window_reconstruction"}:
        raise ValueError("Unknown EzHit sequence mode")
    if sequence_mode == "window_reconstruction" and (encoder_dtype == "upstream" or not 0 < window_overlap < 1022):
        raise ValueError("Window reconstruction requires the EzHit wrapper and a valid overlap")
    length_limit = 1022 if sequence_mode == "author" else max(len(row["sequence"]) for row in proteins.values())
    length_order = sorted(proteins.values(), key=lambda row: (len(row["sequence"]), fingerprint(row["sequence"])))
    pairs = [(query["id"], protein["accession"], protein["sequence"], query["reaction_smiles"])
             for query in panel["queries"] for protein in length_order]
    with TemporaryDirectory(prefix="enzhit-") as temp:
        source, output = Path(temp) / "input.csv", Path(temp) / "scores.csv"
        columns = ["query_id", "accession", "protein_sequence", "CANO_RXN_SMILES"]
        with source.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(columns)
            writer.writerows(pairs)
        command = [str(Path(python).resolve())]
        if encoder_dtype != "upstream":
            command.extend([str(Path(__file__).with_name("ezhit_worker.py")), encoder_dtype, str(int(cpu_fp32_linear))])
        command.extend([str(model_dir / "predict.py"), "--input_csv", str(source),
                   "--output_csv", str(output), "--prott5_model", str(model_dir / "prott5"),
                   "--ckpt_paths", *(str(model_dir / name) for name in CHECKPOINTS),
                   "--device", device, "--max_tokens", str(max_tokens), "--standardize_smiles",
                   "--max_len", str(length_limit), "--uncharge", "--filter_charged_single_atom"])
        started = perf_counter()
        environment = {**os.environ, "HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1"}
        environment.pop("ENZYME_MINER_EZHIT_CACHE", None)
        environment.pop("ENZYME_MINER_EZHIT_NAMESPACE", None)
        environment.pop("ENZYME_MINER_EZHIT_OFFLOAD", None)
        environment.pop("ENZYME_MINER_EZHIT_WINDOW_OVERLAP", None)
        environment.pop("ENZYME_MINER_EZHIT_INPUT_TRACE", None)
        if sequence_mode == "window_reconstruction":
            environment["ENZYME_MINER_EZHIT_WINDOW_OVERLAP"] = str(window_overlap)
            environment["PYTHONPATH"] = str(ROOT)
        if offload_encoder:
            environment["ENZYME_MINER_EZHIT_OFFLOAD"] = str(Path(temp) / "encoder_weights")
        if encoder_cache:
            namespace = json.dumps({"encoder_dtype": encoder_dtype, "cpu_fp32_linear": cpu_fp32_linear,
                                    "assets": {asset.name: asset.sha256 for asset in ASSETS},
                                    "offload_encoder": offload_encoder,
                                    "worker": digest(Path(__file__).with_name("ezhit_worker.py"))}, sort_keys=True)
            environment["ENZYME_MINER_EZHIT_CACHE"] = str(encoder_cache.resolve())
            environment["ENZYME_MINER_EZHIT_NAMESPACE"] = fingerprint(namespace)
        if (deps := model_dir / "deps").is_dir():
            environment["PYTHONPATH"] = os.pathsep.join((str(deps), str(ROOT)))
        if run_log is None:
            process = subprocess.run(command, cwd=model_dir, check=False, env=environment)
        else:
            environment["ENZYME_MINER_EZHIT_INPUT_TRACE"] = "1"
            environment["PYTHONIOENCODING"] = "utf-8"
            with run_log.open("wb") as log:
                process = subprocess.run(command, cwd=model_dir, check=False, env=environment,
                                         stdout=log, stderr=subprocess.STDOUT)
        elapsed = perf_counter() - started
        if process.returncode:
            raise ValueError(f"EzHit inference failed (exit code {process.returncode})")
        with output.open(encoding="utf-8", newline="") as handle:
            predicted = list(csv.DictReader(handle))
    scores = {}
    for row, pair in zip(predicted, pairs, strict=True):
        if tuple(row[key] for key in columns) != pair:
            raise ValueError("EzHit output differs from submitted candidate pairs")
        point = float(row["EZHit_probability"])
        spread = float(row["EZHit_probability_std"])
        if not 0 <= point <= 1 or not 0 <= spread <= 1:
            raise ValueError(f"Invalid EzHit score for {pair[:2]}")
        scores[pair[:2]] = (point, spread)
    return scores, {"model": "EzHit general ensemble", "revisions": REVISIONS,
                    "asset_sha256": {asset.name: asset.sha256 for asset in ASSETS},
                    "device": device, "encoder_dtype": encoder_dtype, "max_tokens": max_tokens,
                    "cpu_fp32_linear": cpu_fp32_linear, "encoder_batch_checkpoints": bool(encoder_cache),
                    "encoder_disk_offload": offload_encoder,
                    "sequence_mode": sequence_mode, "encoder_input_limit": length_limit,
                    "author_truncated_accessions": [row["accession"] for row in length_order
                                                    if sequence_mode == "author" and len(row["sequence"]) > length_limit],
                    "window_overlap": window_overlap if sequence_mode == "window_reconstruction" else None,
                    "formal_author_baseline": sequence_mode == "author",
                    "wall_seconds": elapsed, "candidate_pairs": len(pairs),
                    "calibrated_on_panel": False, "training_overlap": "unverified"}


def reuse_specificity(path, panel_name, panel, proteins):
    report = json.loads(path.read_text(encoding="utf-8"))
    model = report["specificity_model"]
    if model.get("sequence_mode", "author") != "author" or model.get("formal_author_baseline") is False:
        raise ValueError("Experimental sequence modes cannot be reused as the author EzHit benchmark")
    if (report.get("panel") != panel_name or report["panel_sha256"] != digest(PANELS[panel_name])
            or model.get("revisions") != REVISIONS
            or model.get("asset_sha256") != {asset.name: asset.sha256 for asset in ASSETS}):
        raise ValueError("Specificity scores do not match the pinned panel and model")
    cached = {}
    for query in panel["queries"]:
        qid = query["id"]
        baseline = report["by_query"][qid]["specificity"]
        if baseline["status"] != "scored":
            raise ValueError(f"No specificity scores for {qid}")
        rows = baseline["ranked"]
        identifiers = {row["accession"] for row in rows}
        if len(rows) != len(identifiers) or not proteins.keys() <= identifiers:
            raise ValueError(f"Cached specificity roster differs for {qid}")
        for row in rows:
            if row["accession"] not in proteins:
                continue
            point, spread = row["specificity"], row["ensemble_std"]
            if not 0 <= point <= 1 or not 0 <= spread <= 1:
                raise ValueError(f"Invalid cached specificity score for {qid}")
            cached[qid, row["accession"]] = (point, spread)
    return cached, {**model, "reused_scores_from_sha256": digest(path)}


def local_pu_scores(panel, proteins):
    """Replay two frozen local PU checkpoints as a separate exploratory baseline."""
    import numpy as np
    from scipy.special import expit

    from .compatibility.feature_probe import reaction_blocks
    from .compatibility.stage4_execution import checkpoint_scores
    from .models import feature_matrix

    start = perf_counter()
    archive = ROOT / "results" / "compatibility_stage4_execution"
    manifest = json.loads((archive / "artifacts_sha256.json").read_text(encoding="utf-8"))
    checkpoints = [f"03_feature_ablation/B1_{loss}/weights.pt" for loss in ("ranking", "nnpu")]
    for name in checkpoints:
        if digest(archive / name) != manifest[name]:
            raise ValueError(f"Local PU checkpoint checksum mismatch: {name}")
    chemistry = []
    for query in panel["queries"]:
        left, right = query["reaction_smiles"].split(">>")
        blocks = reaction_blocks(left, right)
        stereo = np.array(blocks["stereo"]).ravel()
        chemistry.append(np.concatenate([blocks[name] for name in ("drfp", "reactants", "products", "signed_change")]
                                        + [np.array([blocks["direction"]]), stereo]))
    chemistry = np.asarray(chemistry, dtype=np.int8)
    pairs = [(si, ri) for ri, _ in enumerate(panel["queries"]) for si, _ in enumerate(proteins)]
    data = SimpleNamespace(sequence=feature_matrix(list(proteins.values()), "compatibility"),
                           reaction=chemistry, pairs=np.array(pairs, dtype=np.int32),
                           members=range(len(pairs)), positive=None)
    predictions = np.array([checkpoint_scores(archive / name, data, {"main": chemistry})["main"] for name in checkpoints])
    signals = expit(predictions)
    score = {(panel["queries"][ri]["id"], accession): (float(point), float(spread))
             for (_, ri), accession, point, spread in zip(
                 pairs, list(proteins) * len(panel["queries"]), signals.mean(axis=0), signals.std(axis=0), strict=True)}
    return score, {"model": "Local PU B1 (ranking + nnPU)", "training_overlap": "unverified_for_local_PU",
                   "calibrated_on_panel": False, "checkpoint_sha256": {name: manifest[name] for name in checkpoints},
                   "wall_seconds": perf_counter() - start, "candidate_pairs": len(pairs)}


def without_property_homologs(panel, proteins, panel_name, path, *, include_local_pu=False):
    audit = json.loads(path.read_text(encoding="utf-8"))
    previous = audit["panels"][panel_name]
    if previous["sha256"] != digest(PANELS[panel_name]) or previous["property_exposure"] != audit_property_overlap(proteins):
        raise ValueError("Homology audit does not describe this panel and the current model splits")
    local = audit["property_model_homology"]
    excluded = {accession for kind in METRICS for row in local[kind]["best_hits"]
                for source, _, accession in row["assay_candidates"] if source == panel_name}
    excluded.update(exact_property_exposure(proteins))
    if include_local_pu:
        pu_homology = audit["local_pu_homology"]
        pu_exposure = audit["local_pu_exposure"]
        for relative, checksum in {**pu_homology["inputs_sha256"], **pu_exposure["inputs_sha256"]}.items():
            if digest(ROOT / relative) != checksum:
                raise ValueError("Local specificity training source changed since the audit")
        excluded.update(accession for row in pu_homology["best_hits"]
                        for source, _, accession in row["assay_candidates"] if source == panel_name)
        known_targets = {target for fold in pu_exposure["folds"].values() for target in fold["exact_reaction_overlap"]}
        queries = [query for query in panel["queries"] if f"{panel_name}/{query['id']}" not in known_targets]
        if not queries:
            raise ValueError("All panel reactions appear in the known local specificity scope")
        panel = {**panel, "queries": queries}
    return without_candidates(panel, proteins, excluded)


def without_ezhit_exposure(panel, proteins, panel_name, path, *, extended=False):
    audit = json.loads(path.read_text(encoding="utf-8"))
    upstream = audit["ezhit_upstream"]
    if upstream["status"] != "exact_checks_on_verified_archive_members" or not upstream["files"]:
        raise ValueError("EzHit exclusion requires the verified training archive audit")
    panel, proteins, property_excluded = without_property_homologs(panel, proteins, panel_name, path)
    exposed_sequences = {identifier for file in upstream["files"] for hit in file["sequence_overlap"]
                         for identifier in hit.split(" / ")}
    exposed_reactions = {identifier for file in upstream["files"] for hit in file["reaction_overlap"]
                         for identifier in hit.split(" / ")}
    prefix = f"{panel_name}:"
    if extended:
        scope = audit["ezhit_scope_extension"]
        if scope["panel"] != panel_name:
            raise ValueError("Extended EzHit audit does not cover this measured cohort")
        exposed_sequences.update(prefix + accession for hit in scope["best_hits"]
                                 for source, _, accession in hit["assay_candidates"] if source == panel_name)
        exposed_reactions.update(f"{panel_name}/{query}" for member in scope["files"]
                                 for query in member["charge_normalized_reaction_overlap"])
    excluded = {identifier[len(prefix):] for identifier in exposed_sequences if identifier.startswith(prefix)}
    queries = [query for query in panel["queries"] if f"{panel_name}/{query['id']}" not in exposed_reactions]
    if not queries:
        raise ValueError("No queries remain after excluding documented EzHit training reactions")
    filtered, retained, extra = without_candidates({**panel, "queries": queries}, proteins, excluded & proteins.keys())
    return filtered, retained, sorted(set(property_excluded) | set(extra))


def exact_property_exposure(proteins):
    checks = audit_property_overlap(proteins)
    if any(row["status"] != "exact_sequence_only" for row in checks.values()):
        raise ValueError("Exact exclusion requires all three property training split manifests")
    return {accession for row in checks.values() for accession in row["train_or_validation_overlaps"]}


def without_candidates(panel, proteins, excluded):
    if not excluded <= proteins.keys():
        raise ValueError("Exclusion list contains unexpected assay candidates")
    retained = {key: row for key, row in proteins.items() if key not in excluded}
    observations = ("observations", "kcat_s_inv", "assay_readout")
    queries = [
        {**query, **{field: {key: value for key, value in query[field].items() if key in retained}
                     for field in observations if field in query}}
        for query in panel["queries"]
    ]
    return {**panel, "queries": queries}, retained, sorted(excluded)


def property_scores(query, proteins, selected, metrics):
    start = perf_counter()
    rows = [{**proteins[accession], "performance": {}} for accession in selected]
    missing = {}
    models = predict_baselines(rows, dict.fromkeys(metrics, 1),
                               activity={"substrate": query["reaction_smiles"].split(">>")[0].split(".")[0],
                                         "conditions": [query["temperature_c"], query["ph"]]},
                               expression_host="Escherichia coli", missing_reasons=missing)
    values = {row["accession"]: row["performance"] for row in rows}
    trace = {"requested_candidate_metric_calls": len(selected) * len(metrics), "wall_seconds": perf_counter() - start,
             "available": dict(Counter(metric for value in values.values() for metric in value)),
             "missing": missing, "models": {key: info["model_sha256"] for key, info in models.items()}}
    return values, trace


def sequence_property_scorer():
    return cached_property_scorer(property_scores)


def certify_property_top_k(query, proteins, k, *, scorer=None):
    """Skip an auxiliary prediction only when its bounds rule out a Top-K finish."""
    hashes = {accession: fingerprint(row["sequence"]) for accession, row in proteins.items()}
    live = sorted(proteins, key=hashes.get)
    properties = {accession: {} for accession in live}
    stages = []
    scores = {}
    score_properties = scorer or property_scores
    for index, metric in enumerate(PROPERTY_ORDER):
        values, trace = score_properties(query, proteins, live, (metric,))
        for accession in live:
            properties[accession].update(values[accession])
        certified = all("kcat" in value for value in properties.values())
        scores = {accession: sum(auxiliary_delta(properties[accession]).values()) for accession in live}
        remainder = sum(PROPERTY_LIMITS[key] for key in PROPERTY_ORDER[index + 1:])
        cutoff = sorted((value - remainder for value in scores.values()), reverse=True)[k - 1]
        retained = live
        if certified and remainder:
            # Allow for score rounding in the full-pool ranker.
            retained = [key for key in live if scores[key] + remainder + 1e-9 >= cutoff]
        stages.append({"metric": metric, "considered": len(live), "retained": len(retained),
                       "remaining_bound": remainder, "trace": trace})
        live = retained
    complete = all(properties.values())
    top = sorted(live, key=lambda key: (-round(scores[key], 10), hashes[key]))[:k] if complete else []
    return {"status": "certified" if complete else "incomplete_properties", "stages": stages,
            "top_k": [{"accession": key, "score": round(scores[key], 10),
                       "predicted_properties": properties[key]} for key in top]}


def compare_certified(query, proteins, top, full, *, scorer=None):
    outcome = certify_property_top_k(query, proteins, top, scorer=scorer)
    reference = [(row["accession"], row["score"]) for row in full.get("top_k", ())]
    observed = [(row["accession"], row["score"]) for row in outcome["top_k"]]
    if observed != reference or (outcome["status"] == "certified") != (full["status"] == "scored"):
        raise ValueError("Bounded property ranking disagreed with full-pool Top-K")
    outcome["verified_against_full_pool"] = outcome["status"] == "certified"
    outcome["calls"] = sum(stage["trace"]["requested_candidate_metric_calls"] for stage in outcome["stages"])
    outcome["full_pool_calls"] = full["trace"]["requested_candidate_metric_calls"]
    return outcome


def rank(method, query, proteins, specificity, k, budget, *, scorer=None):
    return rank_candidates(method, query, proteins, specificity, k, budget,
                           scorer=scorer or property_scores)


def evaluate(query, ranked, k):
    from sklearn.metrics import average_precision_score, ndcg_score, roc_auc_score

    labels = {"detected": 1, "not_detected": 0}
    known = [(row["score"], labels[obs]) for row in ranked
             if (obs := query["observations"][row["accession"]]) in labels]
    scores, observed = zip(*known) if known else ((), ())
    result = {"phenotyped": len(known), "detected": sum(observed), "assay_non_detections": len(known) - sum(observed),
              "AUROC": None, "AUPRC_AP": None, "kcat_ndcg": None}
    if 0 < sum(observed) < len(observed):
        result["AUROC"] = roc_auc_score(observed, scores)
        result["AUPRC_AP"] = average_precision_score(observed, scores)
    if sum(observed) and k <= len(known) and len(known) == len(ranked):
        blocks = [[label for _, label in group] for _, group in groupby(known, key=lambda item: item[0])]
        result.update({key: value for key, value in pool_metrics(blocks, k_values=(k,)).items()
                       if key in ("MRR", f"Hit@{k}", f"Recall@{k}")})
        result[f"ExpectedActives@{k}"] = result[f"Recall@{k}"] * sum(observed)
        result[f"Precision@{k}"] = result[f"ExpectedActives@{k}"] / k
    for endpoint, metric in (("kcat_s_inv", "kcat_ndcg"), ("assay_readout", "assay_readout_ndcg")):
        measured = query.get(endpoint, {})
        comparable = [row for row in ranked if row["accession"] in measured]
        values = [measured[row["accession"]] for row in comparable]
        if len(comparable) >= max(k, 2) and min(values) >= 0 and any(values):
            result[metric] = ndcg_score([values], [[row["score"] for row in comparable]], k=k)
        if endpoint == "assay_readout" and len(comparable) == len(ranked) >= k:
            groups = groupby(comparable, key=lambda row: row["score"])
            remaining, expected_sum = k, 0.0
            for _, group in groups:
                group_values = [measured[row["accession"]] for row in group]
                taking = min(remaining, len(group_values))
                expected_sum += taking * mean(group_values)
                remaining -= taking
                if remaining == 0:
                    break
            result["top_k_mean_assay_readout"] = expected_sum / k
    return result


def run(args):
    panel, proteins = read_panel(args.panel)
    excluded = []
    if args.exclude_property_homologs:
        panel, proteins, excluded = without_property_homologs(panel, proteins, args.panel, args.exclude_property_homologs)
    if not 1 <= args.top <= len(proteins) or not 0 <= args.budget <= len(proteins):
        raise ValueError("Top-K and auxiliary candidate budget must fit the assay roster")
    scores, provenance = ({}, {"status": "unavailable", "reason": "EzHit asset directory was not supplied"})
    if args.model_dir:
        scores, provenance = official_scores(panel, proteins, args.model_dir, args.model_python, args.device,
                                             args.encoder_dtype, args.max_tokens, args.cpu_fp32_linear,
                                             encoder_cache=getattr(args, "encoder_cache", None),
                                             offload_encoder=getattr(args, "offload_encoder", False))
    elif args.reuse_specificity:
        scores, provenance = reuse_specificity(args.reuse_specificity, args.panel, panel, proteins)
    elif args.local_pu:
        scores, provenance = local_pu_scores(panel, proteins)
    buckets = {}
    assays = {}
    certificates = {}
    reuse_sequence_properties = getattr(args, "reuse_sequence_properties", False)
    certificate_scorer = sequence_property_scorer() if reuse_sequence_properties else None
    families = sorted({row["family"] for row in proteins.values()})
    for query in panel["queries"]:
        qid = query["id"]
        spec = {key: scores[qid, key] for key in proteins} if scores else {}
        assays[qid] = {key: value for key, value in query.items() if key != "id"}
        predictors_input = {key: query[key] for key in ("reaction_smiles", "temperature_c", "ph")}
        buckets[qid] = {}
        for method in METHODS:
            result = rank(method, predictors_input, proteins, spec, args.top, args.budget)
            if result is None:
                result = {"status": "specificity_unavailable"}
            if result["status"] == "scored":
                result["metrics"] = evaluate(query, result["ranked"], args.top)
                if args.panel == "esterase2018":
                    result["within_family"] = {
                        family: evaluate(query, [row for row in result["ranked"] if row["family"] == family], args.top)
                        for family in families
                    }
            buckets[qid][method] = result
        if getattr(args, "certify_property_top_k", False):
            certificates[qid] = compare_certified(predictors_input, proteins, args.top, buckets[qid]["property_fusion"],
                                                   scorer=certificate_scorer)
        null = [{"accession": key, "score": 0.0} for key in proteins]
        buckets[qid]["random_expected"] = {"status": "scored", "metrics": evaluate(query, null, args.top)}
    macro = {}
    for method in (*METHODS, "random_expected"):
        runs = [query[method] for query in buckets.values()]
        values = [row["metrics"] for row in runs if row["status"] == "scored"]
        macro[method] = {
            metric: {"mean": mean(defined), "n_queries": len(defined)}
            for metric in sorted(set().union(*(entry.keys() for entry in values))
                                 - {"phenotyped", "detected", "assay_non_detections"})
            if (defined := [entry[metric] for entry in values if entry.get(metric) is not None])
        }
        if traces := [row["trace"] for row in runs if "trace" in row]:
            macro[method]["auxiliary_cost"] = {key: sum(trace[key] for trace in traces)
                                               for key in ("requested_candidate_metric_calls", "wall_seconds")}
    paired = {}
    for method, baseline in PAIRED_COMPARISONS:
        entries = [(qid, data[method]["metrics"], data[baseline]["metrics"])
                   for qid, data in buckets.items() if data[method]["status"] == data[baseline]["status"] == "scored"]
        if entries:
            paired[f"{method}_vs_{baseline}"] = {
                metric: {"mean_difference": mean(deltas.values()), "by_query": deltas}
                for metric in ("AUROC", "AUPRC_AP", f"ExpectedActives@{args.top}", "assay_readout_ndcg", "kcat_ndcg")
                if (deltas := {qid: current[metric] - earlier[metric] for qid, current, earlier in entries
                               if current.get(metric) is not None and earlier.get(metric) is not None})
            }
    report = {"scope": panel["scope"], "source": panel["source"], "panel": args.panel,
              "panel_sha256": digest(PANELS[args.panel]),
              "accessions": sorted(proteins), "assay_families": families,
              "status_counts": dict(Counter(obs for query in panel["queries"] for obs in query["observations"].values())),
              "query_count": len(buckets), "top_k": args.top, "auxiliary_budget_per_query": args.budget,
              "specificity_model": provenance, "property_model_overlap": audit_property_overlap(proteins),
              "homology_sensitivity": ({"audit_sha256": digest(args.exclude_property_homologs),
                                        "excluded_accessions": excluded} if args.exclude_property_homologs else None),
              "evaluation": {
                  "unit": "assay and reaction",
                  "binary_outcome": "detection under the reported protocol",
                  "ranking_ties": "metrics average over uniform tie breaks; decisions and displayed order use sequence hashes",
                  "unknown_labels": "omit from AUROC/AP and withhold whole-pool Top-K metrics",
                  "matched_kcat": "nDCG@K on the subset with measured kinetic values",
                  "assay_readout": "nDCG@K and tie-averaged mean of the reported readout within the assay",
                  "cost": "requested candidate × property scores and local warm-cache wall time; "
                          "EzHit wall time is recorded once for the shared cohort",
              },
              "assays": assays, "macro": macro, "paired_differences": paired, "by_query": buckets}
    if certificates:
        report["property_top_k_certification"] = {
            "by_query": certificates, "verified_queries": sum(row["verified_against_full_pool"] for row in certificates.values()),
            "reused_sequence_properties": reuse_sequence_properties,
            "calls": sum(row["calls"] for row in certificates.values()),
            "full_pool_calls": sum(row["full_pool_calls"] for row in certificates.values()),
        }
    write_json(args.out, report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--panel", choices=PANELS, default="gao2014")
    parser.add_argument("--top", type=int, default=2)
    parser.add_argument("--budget", type=int, default=2)
    parser.add_argument("--exclude-property-homologs", type=Path, metavar="AUDIT_JSON")
    parser.add_argument("--certify-property-top-k", action="store_true")
    parser.add_argument("--reuse-sequence-properties", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--model-dir", type=Path, help="Local EzHit code and verified assets")
    mode.add_argument("--reuse-specificity", type=Path, help="Replay a report from the same pinned panel and model")
    mode.add_argument("--local-pu", action="store_true", help="Use the frozen local PU checkpoints for an exploratory replay")
    parser.add_argument("--model-python", default=sys.executable, help="Interpreter for the isolated EzHit environment")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--encoder-dtype", choices=("upstream", "float32", "float16", "bfloat16"), default="upstream")
    parser.add_argument("--offload-encoder", action="store_true",
                        help="Use Accelerate disk offload for limited-memory FP32 CPU inference")
    parser.add_argument("--cpu-fp32-linear", action=argparse.BooleanOptionalAction, default=None,
                        help="Compute CPU encoder linear operations in FP32 while storing parameters in FP16")
    parser.add_argument("--max-tokens", type=int, default=4000)
    parser.add_argument("--encoder-cache", type=Path,
                        help="Resume saved ProtT5 CPU batches with a selected encoder dtype")
    args = parser.parse_args()
    if args.max_tokens < 1:
        parser.error("--max-tokens must be positive")
    if args.reuse_sequence_properties and not args.certify_property_top_k:
        parser.error("--reuse-sequence-properties requires --certify-property-top-k")
    cpu_fp16 = args.device == "cpu" and args.encoder_dtype == "float16"
    if args.cpu_fp32_linear is None:
        args.cpu_fp32_linear = cpu_fp16
    if args.cpu_fp32_linear and not cpu_fp16:
        parser.error("--cpu-fp32-linear requires the CPU and a float16 encoder")
    if args.encoder_cache and (not args.model_dir or args.device != "cpu" or args.encoder_dtype == "upstream"):
        parser.error("--encoder-cache requires local EzHit on CPU with an explicit encoder dtype")
    if args.offload_encoder and (not args.model_dir or args.device != "cpu" or args.encoder_dtype != "float32"):
        parser.error("--offload-encoder requires local EzHit on CPU with --encoder-dtype float32")
    try:
        report = run(args)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(f"{report['scope']}: {report['query_count']} queries, {len(report['accessions'])} enzymes -> {args.out}")


if __name__ == "__main__":
    main()
