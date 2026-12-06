"""Recompute Phase 3 channel ablations from verified frozen runs and score archives."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import mean, pstdev

import numpy as np
from scipy.stats import rankdata

from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import DELTA_ARCHIVE, LYXOSE_ARCHIVE, historical_archive, locate_archive
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
from enzyme_miner.multichannel import matching_taxon
from enzyme_miner.retrieval_acceptance import positives_for
from enzyme_miner.sources import ROOT, digest, write_json


SOURCE = ROOT / "results/phase3_integration_v2"
HELDOUT_ARCHIVE = "6202ff0a0d98785adcb62215f7c31e979375d32908bb27833c2815efd9920da8"
CHANNELS = {"R0": "annotation", "R1": "reaction_similarity", "R2": "homology", "R3": "ezhit"}
CASES = {"30680": "纤维二糖", "58149": "乙酸乙酯", "14202": "D-来苏糖", "10441": "葡糖酸内酯"}
KS = (10, 50, 100, 500)


def load(path):
    return json.loads(path.read_bytes())


def unpack(path, checksum, plain_checksum):
    data = gzip.decompress(path.read_bytes())
    if digest(path) != checksum or sha256(data).hexdigest() != plain_checksum:
        raise ValueError(f"Frozen archive checksum differs at {path}")
    return json.loads(data)


def write_csv(path, rows):
    headers = list(dict.fromkeys(field for row in rows for field in row))
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, headers, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def scoped_keys(proteins, species):
    if not species:
        return set(proteins)
    term = species.casefold()
    taxons = {str(row["taxonomy_id"]) for protein in proteins.values() for row in protein["records"]
              if row.get("taxonomy_id") and matching_taxon(row, term)}
    return {key for key, protein in proteins.items() if any(matching_taxon(row, term) or
            str(row.get("taxonomy_id")) in taxons for row in protein["records"])}


def indexed(rows, proteins, scope):
    result = {}
    for row in rows:
        key = row["sequence_id"]
        if key not in scope or row["sequence"] != proteins[key]["sequence"] or key in result:
            raise ValueError(f"Out-of-scope, duplicate or inconsistent sequence {key}")
        result[key] = row
    return result


def read_case(identifier, manifest, proteins, output):
    case = manifest["cases"][identifier]
    path = SOURCE / "cases" / identifier
    statuses, inputs = {}, {}
    for code, name in CHANNELS.items():
        item = case["channels"][name]
        status = path / item["status_file"]
        if digest(status) != item["status_sha256"]:
            raise ValueError(f"Channel status checksum differs at {status}")
        statuses[code] = load(status)
        if statuses[code]["database"] != manifest["database"] or not statuses[code]["complete"]:
            raise ValueError(f"Unverified channel database or completion for {identifier}/{code}")
        inputs[code] = unpack(path / item["file"], item["sha256"], item["uncompressed_sha256"])
        if len(inputs[code]) != item["candidate_count"]:
            raise ValueError(f"Candidate count does not match {identifier}/{code}")
    species = statuses["R0"]["species"]
    if species != ("Cellulomonas fimi" if identifier == "30680" else ""):
        raise ValueError(f"Unexpected frozen species view for {identifier}")
    scope = scoped_keys(proteins, species)
    candidates = {code: indexed(rows, proteins, scope) for code, rows in inputs.items()}
    item = case["union"]
    union = indexed(unpack(path / item["file"], item["sha256"], item["uncompressed_sha256"]), proteins, scope)
    if set(union) != set().union(*[set(rows) for rows in candidates.values()]):
        raise ValueError("Frozen union and independent candidates disagree")
    if species:
        receipt = load(SOURCE / f"regression_{identifier}.json")
        before = {}
        archived = output / "cellobiose_before_species_filter.json.gz"
        saved = json.loads(gzip.decompress(archived.read_bytes())) if archived.is_file() else {}
        for code, name in CHANNELS.items():
            raw = ROOT / receipt["artifact_directory"] / name / identifier / "candidates.json"
            data = raw.read_bytes() if raw.is_file() else saved[code].encode("utf-8")
            if sha256(data).hexdigest() != statuses[code]["candidate_sha256"]:
                raise ValueError(f"Original pre-view hash differs for {code}")
            full = indexed(json.loads(data), proteins, proteins.keys())
            before[code] = data.decode("utf-8")
            if set(full) & scope != candidates[code].keys():
                raise ValueError(f"Species projection differs for {code}")
        archived.write_bytes(gzip.compress(json.dumps(before, ensure_ascii=False).encode(), mtime=0))
    return species or "global", scope, candidates, statuses, union


def score_archive(path, archives):
    if path not in archives:
        scores, queries, provenance = read_full_scores(path)
        status = load(path / "status.json")
        for name in ("fusion.tsv", "checkpoints.tsv", "batches.json"):
            if status["files_sha256"][name] != digest(path / name):
                raise ValueError(f"EzHit export hash differs for {path.name}/{name}")
        archives[path] = scores, queries, provenance
    return archives[path]


def case_scores(identifier, status, proteins, archives):
    if identifier == "10441":
        paths = [locate_archive(HELDOUT_ARCHIVE)]
    else:
        base = locate_archive(LYXOSE_ARCHIVE) if identifier == "14202" else historical_archive(identifier)
        paths = [base, locate_archive(DELTA_ARCHIVE)]
    if any(path is None for path in paths):
        raise FileNotFoundError(f"Missing published scoring archives for {identifier}")
    merged = {}
    for path in paths:
        entries, queries, _ = score_archive(path, archives)
        if queries[identifier] != status["reaction_input"]["reaction_smiles"] or merged.keys() & entries.keys():
            raise ValueError("Different reaction or overlapping EzHit archive inputs")
        merged.update({key: entry["scores"][identifier] for key, entry in entries.items()
                       if entry["encoded_length"] == proteins[key]["length"]})
    if merged.keys() != proteins.keys() or status["evaluated"] != len(merged):
        raise ValueError("EzHit archive and frozen library coverage differ")
    return merged


def scores_by_channel(candidates, scores, scope):
    values = {"R1": {key: max(e["drfp_tanimoto"] for e in row["evidence"]) for key, row in candidates["R1"].items()},
              "R2a": {}, "R2b": {}, "R3": {key: scores[key]["ensemble"] for key in scope}}
    for key, row in candidates["R2"].items():
        for e in row["evidence"]:
            kind = {"MMseqs2": "R2a", "Pfam/HMMER": "R2b"}[e["type"]]
            values[kind][key] = max(e["bitscore"], values[kind].get(key, -float("inf")))
    return values


def ordered_groups(scores):
    groups = defaultdict(set)
    for key, value in scores.items():
        groups[value].add(key)
    return [groups[score] for score in sorted(groups, reverse=True)]


def take(groups, budget):
    seen = set()
    for group in groups:
        if len(seen) + len(group) > budget:
            return seen, len(group) if len(seen) < budget else 0
        seen |= group
    return seen, 0


def best_reciprocal(groups, positives):
    low = 1
    for group in groups:
        found = len(group & positives)
        if found:
            # Bounds on reciprocal rank of the first known positive within the best tied group.
            return 1 / (low + len(group) - found), 1 / low
        low += len(group)
    return 0, 0


def label_result(hits, truth):
    if not truth:
        return {"eligible_positives": 0, "positive_status": "not_evaluable"}
    found = set(truth) & hits
    return {"eligible_positives": len(truth), "positive_hits": len(found), "known_positive_recall": len(found) / len(truth),
            "positive_families": len({truth[key]["family"] for key in found}), "positive_status": "evaluated"}


def evidence_counts(keys, union):
    counts = Counter()
    for key in keys:
        row = union[key]
        evidence = row["channel_evidence"]
        annotation = evidence.get("annotation", [])
        counts["direct_annotation"] += any(item.get("exact_reaction_annotation") and
            not item.get("opposite_direction_only") for item in annotation)
        counts["similar_reaction_evidence"] += bool(evidence.get("reaction_similarity"))
        counts["sequence_evidence"] += any(item["type"] == "MMseqs2" for item in evidence.get("homology", []))
        counts["related_family_evidence"] += any(item["type"] == "Pfam/HMMER" for item in evidence.get("homology", []))
        counts["ezhit_evidence"] += bool(evidence.get("ezhit"))
        counts["any_pfam_domain"] += bool(row["pfam_full_domains"])
    return {key: counts[key] for key in ("direct_annotation", "similar_reaction_evidence", "sequence_evidence",
            "related_family_evidence", "ezhit_evidence", "any_pfam_domain")}


def set_metrics(tables, meta, sets, statuses, union, truth):
    total = set(union)
    patterns = Counter(tuple(code for code in CHANNELS if key in sets[code]) for key in total)
    for size in range(1, 5):
        for pattern in combinations(CHANNELS, size):
            tables["upset_data"].append({**meta, "pattern": "+".join(pattern), "degree": size, "count": patterns[pattern]})
    for code, hits in sets.items():
        parent = code if code in CHANNELS else "R2"
        neighbors = set().union(*(sets[k] for k in CHANNELS if k != parent))
        if parent != code:
            neighbors |= sets["R2b" if code == "R2a" else "R2a"]
        raw = statuses[parent]["candidate_count"] if code in CHANNELS else None
        tables["independent_channel_results"].append({**meta, "channel": code, "raw_before_species": raw,
            "raw_alignment_or_domain_records_in_view": (sum(e["type"] == ("MMseqs2" if code == "R2a" else "Pfam/HMMER")
                for row in union.values() for e in row["channel_evidence"].get("homology", [])) if parent != code else None),
            "candidates": len(hits), "unique": len(hits - neighbors), "shared": len(hits & neighbors),
            "retrieval_wall_seconds": statuses[parent]["elapsed_seconds"] if parent == code else None,
            "structural_reactions": len(statuses["R1"]["matched_reactions"]) if code == "R1" else None,
            "uniprot_records_downloaded": statuses["R0"]["coverage"].get("downloaded") if code == "R0" else None,
            "ncbi_records_downloaded": statuses["R0"]["coverage"].get("ncbi_accessions_downloaded") if code == "R0" else None,
            **evidence_counts(hits, union), **label_result(hits, truth)})
    for left in CHANNELS:
        for right in CHANNELS:
            common, either = sets[left] & sets[right], sets[left] | sets[right]
            tables["overlap_matrix"].append({**meta, "left": left, "right": right, "intersection": len(common)})
            tables["jaccard_matrix"].append({**meta, "left": left, "right": right,
                                            "jaccard": len(common) / len(either) if either else None})
    for index, (left, right) in enumerate(combinations(CHANNELS, 2), 1):
        a, b = sets[left], sets[right]
        tables["pairwise_ablation"].append({**meta, "id": f"C{index}", "pair": f"{left}+{right}", "union": len(a | b),
            "new_vs_better_single": min(len(a-b), len(b-a)), "left_only": len(a-b), "right_only": len(b-a),
            "intersection": len(a&b), "summed_recorded_wall_seconds": statuses[left]["elapsed_seconds"] + statuses[right]["elapsed_seconds"],
            **{f"with_{provider}": sum(bool(union[key]["identifiers"].get(provider)) for key in a | b)
               for provider in ("UniProtKB", "NCBI", "RefSeq", "UniRef90", "UniRef50")},
            **label_result(a | b, truth)})
    for remove in (None, *CHANNELS):
        remaining = set().union(*(sets[k] for k in CHANNELS if k != remove))
        lost = total - remaining
        all_labels, kept_labels = label_result(total, truth), label_result(remaining, truth)
        tables["leave_one_out"].append({**meta, "ablation": "Full" if remove is None else f"w/o {remove}",
            "retained_candidates": len(remaining), "lost_candidates": len(lost), "unique_candidates_lost": len(lost),
            "rediscovered_from_removed_channel": len(sets[remove] & remaining) if remove else None,
            "lost_positive_accessions": ";".join(sorted(truth[key]["accession"] for key in lost & truth.keys())),
            "positive_families_lost": all_labels["positive_families"] - kept_labels["positive_families"] if truth else None,
            "positive_delta": kept_labels["positive_hits"] - all_labels["positive_hits"] if truth else None, **kept_labels})
    a, b = sets["R2a"], sets["R2b"]
    tables["r2_overlap"].append({**meta, "mmseqs_only": len(a-b), "pfam_only": len(b-a), "both": len(a&b), "union": len(a|b),
                                 "jaccard": len(a&b)/len(a|b) if a or b else None})


def budget_metrics(tables, meta, sets, ranking, truth):
    groups = {code: ordered_groups(scores) for code, scores in ranking.items()}
    groups["R3_thresholded"] = ordered_groups({key: v for key, v in ranking["R3"].items() if key in sets["R3"]})

    def select(code, budget):
        if code == "R2":
            a, ta = take(groups["R2a"], (budget + 1)//2)
            b, tb = take(groups["R2b"], budget//2)
            return a | b, len(a)+len(b), ta+tb
        selected, tied = take(groups[code], budget)
        return selected, len(selected), tied

    for method in ("R0", "R1", "R2a", "R2b", "R2", "R3", "R3_thresholded", *("+".join(p) for p in combinations(CHANNELS, 2))):
        pair = method.split("+")
        for k in KS:
            row = {**meta, "method": method, "top_k": k}
            if "R0" in pair:
                tables["topk_comparison"].append({**row, "ranking_status": "no_native_R0_order", "eligible_positives": len(truth)})
                continue
            quota = [k] if len(pair) == 1 else [k//2, k//2]
            if len(pair) == 2:
                pair = ["R3_thresholded" if code == "R3" else code for code in pair]
            picks = [select(code, q) for code, q in zip(pair, quota, strict=True)]
            hits = set().union(*(item[0] for item in picks))
            rr = (best_reciprocal((group for group in groups[method] if group <= hits), set(truth))
                  if method in groups and truth else (None, None))
            tables["topk_comparison"].append({**row, "ranking_status": "native" if method in groups else "equal_quota_unordered",
                "budget_used_before_dedup": sum(item[1] for item in picks), "unique_candidates": len(hits),
                "boundary_tie_omitted": sum(item[2] for item in picks), "rr_at_k_low": rr[0], "rr_at_k_high": rr[1],
                **label_result(hits, truth)})


def checkpoint_metrics(tables, meta, scores, scope, truth, stream=None):
    keys = sorted(scope)
    members = {Path(name).stem.rsplit("seed", 1)[1]: name for name in sorted(next(iter(scores.values()))["members"])}
    series = {f"seed{seed}": [scores[key]["members"][name]["probability"] for key in keys] for seed, name in members.items()}
    series["fusion"] = [scores[key]["ensemble"] for key in keys]
    rankings = {code: rankdata(-np.array(values), method="min") for code, values in series.items()}
    averages = [rankdata(values) for values in series.values()]
    correlations = np.corrcoef(averages)
    groups = {code: ordered_groups(dict(zip(keys, values, strict=True))) for code, values in series.items()}
    tops = {code: {k: take(groups[code], k)[0] for k in KS} for code in series}
    stats = {code: (mean(values), pstdev(values), min(values), max(values)) for code, values in series.items()}
    for i, left in enumerate(series):
        average, spread, lo, hi = stats[left]
        for j, right in enumerate(series):
            for k in KS:
                a, b = tops[left][k], tops[right][k]
                tables["ezhit_checkpoint_ablation"].append({**meta, "left": left, "right": right, "top_k": k,
                    "left_mean": average, "left_sd": spread, "left_min": lo, "left_max": hi,
                    "spearman": float(correlations[i,j]), "left_n": len(a), "right_n": len(b), "intersection": len(a&b),
                    "left_only": len(a-b), "right_only": len(b-a), "jaccard": len(a&b)/len(a|b) if a or b else None,
                    "left_exclusive_all_checkpoint_lists": len(a - set().union(*(top[k] for label, top in tops.items()
                                                                   if label != left and label != "fusion"))) if left != "fusion" else None})
    if stream is not None:
        for i, key in enumerate(keys):
            stream.writerow([meta["rhea"], meta["scope"], key, *[values[i] for values in series.values()],
                             *[int(values[i]) for values in rankings.values()]])
    for key, protein in truth.items():
        idx = keys.index(key)
        for code, ranks in rankings.items():
            value = series[code][idx]
            tables["positive_ezhit_ranks"].append({**meta, "accession": protein["accession"], "family": protein["family"],
                "model": code, "score": value, "rank_low": int(ranks[idx]),
                "rank_high": int(ranks[idx]) + series[code].count(value) - 1})


def cost_logs(tables, archives):
    for path, (_, queries, _) in archives.items():
        status = load(path / "status.json")
        batches = load(path / "batches.json")
        samples = [item.get(phase, {}) or {} for item in batches for phase in ("memory_before", "memory_after", "sampled_peak")]
        gpus = [item["gpu"] for item in samples if item.get("gpu")]
        cpu_rss = [item["rss"] for item in samples if item.get("rss") is not None]
        recorded = sum(item.get("seconds", 0) or 0 for item in batches)
        stage = "new_full" if set(queries) == {"10441"} else "expansion_delta" if path.name == DELTA_ARCHIVE else "historical"
        tables["retrieval_cost"].append({"rhea": ";".join(queries), "channel": "R3", "stage": stage,
            "batch_wall_seconds_sum": recorded, "batch_count": len(batches), "proteins": status["full_length_scored"],
            "batch_wall_seconds_per_1000": recorded*1000/status["full_length_scored"],
            "peak_sampled_rss_bytes": max(cpu_rss, default=None),
            "peak_cuda_reserved_bytes": max((item.get("peak_reserved") or 0 for item in gpus), default=None),
            "score_database_bytes": (path / "scores.sqlite3").stat().st_size, "cpu_seconds": None, "gpu_active_seconds": None,
            "source_sha256": digest(path / "batches.json"), "source": f"{path.name}/batches.json"})


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    manifest = load(SOURCE / "frozen_results.json")
    library, context = library_context(CURRENT_LIBRARY)
    if context != manifest["database"]:
        raise ValueError("Ablation source is not the current frozen library")
    proteins = library["proteins"]
    tables, archives, summary = defaultdict(list), {}, {}
    columns = ["seed40", "seed41", "seed42", "seed43", "seed44", "fusion"]
    rank_file = output / "ezhit_rankings.csv.gz"
    with gzip.open(rank_file, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["rhea", "scope", "sequence_sha256", *columns, *[name+"_rank_low" for name in columns]])
        for identifier in CASES:
            species, scope, candidates, statuses, union = read_case(identifier, manifest, proteins, output)
            meta = {"rhea": identifier, "scope": species, "scope_proteins": len(scope)}
            scores = case_scores(identifier, statuses["R3"], proteins, archives)
            if {key for key in scope if scores[key]["ensemble"] >= statuses["R3"]["minimum_probability"]} != candidates["R3"].keys():
                raise ValueError(f"R3 thresholded candidates disagree with the verified scores for {identifier}")
            ranking = scores_by_channel(candidates, scores, scope)
            sets = {code: set(rows) for code, rows in candidates.items()}
            sets.update({code: set(ranking[code]) for code in ("R2a", "R2b")})
            if sets["R2a"] | sets["R2b"] != sets["R2"]:
                raise ValueError("R2 independent evidence split and union disagree")
            panel = {"30680": "cellobiose", "58149": "ethyl_acetate"}.get(identifier)
            measured = positives_for(panel) if panel else {}
            measured_hashes = {sha256(protein["sequence"].encode()).hexdigest() for protein in measured.values()}
            seed_hashes = {row["sequence_sha256"] for row in statuses["R2"]["seeds"].values()}
            truth = {}
            for accession, protein in measured.items():
                key = sha256(protein["sequence"].encode()).hexdigest()
                eligible = key in scope and key not in seed_hashes
                if eligible:
                    truth[key] = {**protein, "accession": accession}
                tables["positive_recall_audit"].append({**meta, "accession": accession, "family": protein["family"],
                    "sequence_sha256": key, "in_frozen_database": key in proteins, "in_evaluation_scope": key in scope,
                    "exact_seed_overlap": key in seed_hashes, "recall_eligible": eligible,
                    "status": "eligible" if eligible else "absent_from_frozen_library" if key not in proteins else "not_eligible",
                    **{code: key in sets[code] if eligible else None for code in sets}})
            for accession, row in statuses["R2"]["seeds"].items():
                tables["seed_audit"].append({**meta, "accession": accession, "sequence_sha256": row["sequence_sha256"],
                    "in_scope": row["sequence_sha256"] in scope, "publication": row.get("publication"),
                    "exact_measured_positive_overlap": (row["sequence_sha256"] in measured_hashes if panel else None), "role": "reference_seed"})
            if not measured:
                tables["positive_recall_audit"].append({**meta, "status": "no_independent_assay_labels", "recall_eligible": False})
            set_metrics(tables, meta, sets, statuses, union, truth)
            budget_metrics(tables, meta, sets, ranking, truth)
            checkpoint_metrics(tables, meta, scores, scope, truth, writer)
            for code, status in statuses.items():
                tables["retrieval_cost"].append({**meta, "channel": code, "stage": "current_retrieval_or_cache_read",
                    "retrieval_wall_seconds": status["elapsed_seconds"], "source": f"cases/{identifier}/{CHANNELS[code]}_status.json",
                    "cache_reuse_fraction": status["prediction_reused"]/status["evaluated"] if code == "R3" else None,
                    "cpu_seconds": None, "gpu_active_seconds": None, "peak_sampled_rss_bytes": None,
                    "peak_cuda_reserved_bytes": None, "download_bytes": None})
            summary[identifier] = {**meta, "eligible_positives": len(truth), "hist_positives": len(measured),
                "union": len(union), "sets": {code: len(keys) for code, keys in sets.items()},
                "drfp_structural_matches": len(statuses["R1"]["matched_reactions"]),
                "r3_exclusive": len(sets["R3"] - sets["R0"] - sets["R1"] - sets["R2"])}
            reference_profiles = statuses["R2"]["tools"]["hmmer"]["reference_profiles"]
            sequence_seeds = {e["seed"] for row in candidates["R2"].values() for e in row["evidence"] if e["type"] == "MMseqs2"}
            pfam_seeds = {seed for seeds in reference_profiles.values() for seed in seeds}
            rhea_matches = {e["source_rhea"] for row in candidates["R1"].values() for e in row["evidence"]}
            tables["evidence_dependencies"].append({**meta, "R0_R1_shared_annotation_sources": "Rhea; UniProt and linked references",
                "R1_distinct_associated_source_reactions": len(rhea_matches), "R2a_seeds_with_hits": len(sequence_seeds),
                "R2b_reference_seeds": len(pfam_seeds), "R2_seed_overlap": len(sequence_seeds & pfam_seeds),
                "R3_training_overlap_with_evaluation_or_other_channel_annotations": "unverified",
                "R3_shared_checkpoint_architecture": "EzHit author ensemble", "scope": species})
    cost_logs(tables, archives)
    pfam = SOURCE.parent / "phase3_final/pfam_full"
    try:
        status = load(pfam / "status.json")
    except PermissionError:
        pfam = ROOT / "github_publish/my_Eym_Mining-Design/results/phase3_final/pfam_full"
        status = load(pfam / "status.json")
    scan = load(SOURCE.parent / "phase3_final/pfam_scan_verification.json")
    if scan["status_sha256"] != digest(pfam / "status.json") or status["files_sha256"]["domains.jsonl.gz"] != digest(pfam / "domains.jsonl.gz"):
        raise ValueError("Full Pfam scan receipt differs")
    tables["retrieval_cost"].append({"channel": "R2b", "stage": "historical_pfam_full_scan", "proteins": status["proteins"],
        "retrieval_wall_seconds": status["wall_seconds"], "batch_wall_seconds_per_1000": status["wall_seconds"]*1000/status["proteins"],
        "score_database_bytes": (pfam/"domains.jsonl.gz").stat().st_size, "source_sha256": scan["status_sha256"]})
    drfp = SOURCE.parent / "phase3_final/drfp_catalogue/catalogue.json.gz"
    tables["retrieval_cost"].append({"channel": "R1", "stage": "frozen_drfp_index_storage", "index_storage_bytes": drfp.stat().st_size,
                                     "source_sha256": digest(drfp)})
    mmseqs = load(SOURCE / "cases/30680/homology_status.json")["tools"]["mmseqs"]["sequence_database"]
    local_index = SOURCE.parent / "phase3_final/expanded_homology/mmseqs_databases" / mmseqs["database_signature"] / "target_db.idx"
    tables["retrieval_cost"].append({"channel": "R2a", "stage": "frozen_mmseqs_index_storage",
        "index_storage_bytes": local_index.stat().st_size if local_index.is_file() else None,
        "source_sha256": mmseqs["files_sha256"].get("target_db.idx")})
    for name, rows in tables.items():
        write_csv(output / f"{name}.csv", rows)
    write_json(output / "scope_and_inputs.json", {"database": context, "frozen_results_sha256": digest(SOURCE / "frozen_results.json"),
        "cases": summary, "archive_shas": {path.name: receipt["database_sha256"] for path, (_, _, receipt) in archives.items()}})
    return summary, tables


def figures(output, tables):
    import sys

    plot_deps = ROOT / "data/tools/phase3_ablation_plot"
    if plot_deps.is_dir():
        sys.path.append(str(plot_deps))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def matrix_plot(table, path, field, labels, title, use_log=False):
        fig, axes = plt.subplots(2, 2, figsize=(9.4, 8.3), layout="constrained")
        for identifier, axis in zip(CASES, axes.flat, strict=True):
            values = {(row["left"], row["right"]): row[field] for row in tables[table]
                      if row["rhea"] == identifier and row.get("top_k", 100) == 100}
            matrix = np.array([[values[a,b] if values[a,b] is not None else np.nan for b in labels] for a in labels])
            colors = np.log1p(matrix) if use_log else matrix
            axis.imshow(colors, cmap="Blues", vmin=0, vmax=None if use_log else 1)
            axis.set_xticks(range(len(labels)), labels, rotation=35, ha="right")
            axis.set_yticks(range(len(labels)), labels)
            axis.set_title(f"RHEA:{identifier}" + (" · C. fimi" if identifier == "30680" else " · global"))
            midpoint = np.nanmax(colors) * .65 if use_log else .65
            for i, j in np.ndindex(matrix.shape):
                value = matrix[i, j]
                text = (f"{int(value):,}" if use_log else f"{value:.2f}") if np.isfinite(value) else "NA"
                axis.text(j, i, text, ha="center", va="center", color="white" if colors[i,j] > midpoint else "#122637", fontsize=8)
        fig.suptitle(title, fontsize=14)
        fig.savefig(output / path, dpi=165)
        plt.close(fig)

    matrix_plot("overlap_matrix", "overlap_matrix.png", "intersection", list(CHANNELS), "Candidate intersections · color on log(1 + n) scale", True)
    matrix_plot("jaccard_matrix", "jaccard_matrix.png", "jaccard", list(CHANNELS), "Candidate set Jaccard similarity")
    heads = ["seed40", "seed41", "seed42", "seed43", "seed44", "fusion"]
    matrix_plot("ezhit_checkpoint_ablation", "ezhit_spearman.png", "spearman", heads, "EzHit · Spearman rank correlation")
    matrix_plot("ezhit_checkpoint_ablation", "ezhit_top100_overlap.png", "jaccard", heads, "EzHit · Top 100 Jaccard similarity")
    fig = plt.figure(figsize=(10, 6.8), layout="constrained")
    panels = fig.subfigures(2, 2).flat
    for identifier, sub in zip(CASES, panels, strict=True):
        bars, dots = sub.subplots(2, 1, height_ratios=(3, 1.5), sharex=True)
        patterns = sorted((row for row in tables["upset_data"] if row["rhea"] == identifier and row["count"]),
                          key=lambda row: (-row["count"], row["pattern"]))
        for index, pattern in enumerate(patterns):
            count = pattern["count"]
            height = np.log10(1+count)
            bars.bar(index, height, color="#2c6384", width=.68)
            bars.text(index, height, f"{count:,}", ha="center", va="bottom", fontsize=8)
            members = [i for i, label in enumerate(CHANNELS) if label in pattern["pattern"].split("+")]
            dots.scatter([index]*4, range(4), color="#d9e3ea", s=16)
            dots.scatter([index]*len(members), members, color="#183951", s=20)
            dots.plot([index,index], [min(members),max(members)], color="#183951", linewidth=1)
        bars.set_ylabel("log10(1 + count)")
        bars.margins(y=.23)
        dots.set_yticks(range(4), list(CHANNELS))
        dots.set_xticks([])
        dots.set_ylim(3.55, -.55)
        sub.suptitle(f"RHEA:{identifier}" + (" · C. fimi" if identifier == "30680" else " · global"))
    fig.suptitle("UpSet · exact four-channel membership per reaction", fontsize=14)
    fig.savefig(output / "upset.png", dpi=165)
    plt.close(fig)


def report(output, summary, tables):
    lines = ["# 第三阶段四通道检索贡献消融", "",
        "数据来自当前冻结库、已封存的检索文件和 EzHit 五检查点评分。分母按反应的冻结视图确定，物种视图只用于纤维二糖。全部集合以完整序列 SHA-256 比较。候选贡献由集合统计给出，真实催化召回以独立实验阳性审计为准。", "",
        "## 候选覆盖与互补", "",
        "| 反应 | 范围蛋白数 | R0/R1/R2/R3 候选量 | 完整并集 | 缺 R0/R1/R2/R3 各损失 | 两两组合最大净增 | 与其他通道共同发现最多 |",
        "| --- | ---: | --- | ---: | --- | --- | --- |"]
    for identifier, data in summary.items():
        alone = {row["channel"]: row for row in tables["independent_channel_results"] if row["rhea"] == identifier}
        drop = {row["ablation"]: row["lost_candidates"] for row in tables["leave_one_out"] if row["rhea"] == identifier}
        pairs = [row for row in tables["pairwise_ablation"] if row["rhea"] == identifier]
        gain = max(row["new_vs_better_single"] for row in pairs)
        best_pairs = "、".join(row["pair"] for row in pairs if row["new_vs_better_single"] == gain)
        overlap = max(alone[code]["shared"] for code in CHANNELS)
        most_shared = "、".join(code for code in CHANNELS if alone[code]["shared"] == overlap)
        sizes = "/".join(str(data["sets"][code]) for code in CHANNELS)
        losses = "/".join(str(drop[f"w/o {code}"]) for code in CHANNELS)
        lines.append(f"| {CASES[identifier]} | {data['scope_proteins']:,} | {sizes} | {data['union']:,} | {losses} | {best_pairs}，+{gain} | {most_shared}，{overlap} 条 |")
    lines.extend(["", "两两互补按两通道并集相对较大单通道的净增计算。这个口径要求双方都有贡献，避免把大通道接到任意小通道就认定互补。单通道与其他通道的重叠按不同序列计数。同一蛋白可拥有多种来源证据；R0 与 R1 共享反应和蛋白注释来源，R2a 与 R2b 共享部分参考酶，五个 EzHit 检查点共享模型框架。训练数据重叠仍未核实。", "",
        "## 实验标签支持", ""])
    cell = [row for row in tables["positive_recall_audit"] if row["rhea"] == "30680" and row["recall_eligible"]]
    fusion = {row["accession"]: row for row in tables["positive_ezhit_ranks"] if row["model"] == "fusion"}
    for item in cell:
        rank, providers = fusion[item["accession"]], "、".join(code for code in CHANNELS if item[code])
        position = str(rank["rank_low"]) if rank["rank_low"] == rank["rank_high"] else f"{rank['rank_low']}–{rank['rank_high']}"
        lines.append(f"- **{item['accession']}（{item['family']}）**由 {providers} 找回。EzHit 在纤维二糖物种视图内的融合排名为第 {position}，原始分数为 {rank['score']:.4f}。")
    ethyl = summary["58149"]
    lines.extend([f"- 乙酸乙酯的 {ethyl['hist_positives']} 条历史阳性均在冻结库之外，因此本实验的召回率与阳性排名为不可评价。{ethyl['sets']['R3']:,} 条 EzHit 高分候选中有 {ethyl['r3_exclusive']:,} 条只由 EzHit 找到，{ethyl['sets']['R3']-ethyl['r3_exclusive']} 条与其他通道重合。",
        "- D-来苏糖和葡糖酸内酯缺少独立实验阳性面板。公开文献参考酶在审计中记录为种子，独立评价只计入经登记的实测阳性。", "",
        "## 排序、预算和检查点", "",
        "同预算比较采用 Top-10、50、100 和 500。R1 按来源反应最高 DRFP 相似度，R2a 和 R2b 分别按各自最高 Bitscore。R3 同时报全范围排序和已发布阈值候选排序。两通道给相同名额，R2 的配额按 MMseqs2 与 Pfam 均分，奇数时 MMseqs2 多一个。组合中的 R3 使用冻结阈值候选。合并后重复候选只计一次，空余名额不转移。预算边界的同分组仅在可整组纳入时计入，表内记录被省略的并列组。R0 缺少冻结的全序排名。组合表使用集合召回，RR 仅适用于带原生排序并有可评价阳性的任务，当前一个任务的 MRR 等于其 RR。", "",
        "| 反应 | 五检查点 Spearman 范围 | Top-100 两两 Jaccard 范围 |",
        "| --- | ---: | ---: |"])
    for identifier in CASES:
        rows = [row for row in tables["ezhit_checkpoint_ablation"] if row["rhea"] == identifier and row["top_k"] == 100
                and row["left"] < row["right"] and "fusion" not in (row["left"], row["right"])]
        ranges = [(min(row[key] for row in rows), max(row[key] for row in rows)) for key in ("spearman", "jaccard")]
        lines.append(f"| {CASES[identifier]} | {ranges[0][0]:.3f}–{ranges[0][1]:.3f} | {ranges[1][0]:.3f}–{ranges[1][1]:.3f} |")
    lines.extend(["", "检查点重叠用于解释候选清单稳定性。各头的原始分数和融合排名、两两独有候选、Top-K 交集以及分数分布均可单独核对。", "",
        "## 通道保留建议", "",
        "- R0 和 R2 都值得保留。纤维二糖两条实测阳性由这两路找回，能互为替补。R0 补充的是注释证据，R2 还提供独立可审计的序列比对与结构域位置。",
        "- R1 继续作为化学证据通道。它在本轮只有少量蛋白候选，结构近邻的覆盖体现在反应记录，与蛋白候选增量分别报告。",
        "- R3 继续作为高覆盖发现通道。独有候选的数量体现检索覆盖，当前真实活性证据来自已有实验标签。", "",
        "## 成本和复现", "",
        "通道耗时来自原始状态收据。EzHit 的历史推理、新反应全库推理、增量推理和读取缓存分别记账。批次秒数来自运行日志，表示批次实际墙钟秒数之和；多反应共享批次按整作业计，避免重复计费。峰值 RAM 用归档采样的进程 RSS，峰值显存用 CUDA reserved。CPU 累计时间、GPU 实际活动时间和下载字节缺记录时留空。已保存纤维二糖的当前版物种过滤前检索快照，R0 在上游已使用物种限制。", "",
        "[独立通道](independent_channel_results.csv) · [两两组合](pairwise_ablation.csv) · [逐通道移除](leave_one_out.csv) · [相同预算对比](topk_comparison.csv) · [阳性审计](positive_recall_audit.csv) · [运行成本](retrieval_cost.csv)", "",
        "[UpSet 图](upset.png) · [重叠图](overlap_matrix.png) · [Jaccard 图](jaccard_matrix.png) · [EzHit 排名一致性](ezhit_spearman.png) · [EzHit Top-100 重叠](ezhit_top100_overlap.png)", "",
        "运行 `python -m tools.phase3_ablation --output results/phase3_ablation` 可从原始归档重建。绘图环境需安装 Matplotlib，分析使用 NumPy 和 SciPy。"])
    (output / "ablation_summary.md").write_text("\n".join(lines)+"\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/phase3_ablation")
    args = parser.parse_args()
    summary, tables = run(args.output)
    figures(args.output, tables)
    report(args.output, summary, tables)
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
