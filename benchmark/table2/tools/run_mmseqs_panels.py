"""Evaluate MMseqs2 on the frozen sequence-disjoint substrate panels."""

import argparse
from bisect import bisect_left
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
from statistics import mean
import subprocess
import time


ROOT = Path(__file__).resolve().parents[1]
BINARY = ROOT / "tools/mmseqs2-20-ae60e/mmseqs"
INPUT = ROOT / "manifests/fixed_substrate_panels.tsv.gz"
CONFIG = ROOT / "source/experiments/phase3_multispecies_hydrolysis.json"
OUTPUT = ROOT / "runs/cpu_formal/R2"
BUDGETS = (10, 50, 100, 500)


def load_panels():
    datasets = defaultdict(lambda: defaultdict(lambda: {"reference": {}, "evaluation": {}}))
    with gzip.open(INPUT, "rt", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            target = datasets[row["dataset"]][row["substrate"]]
            name = "reference" if row["partition"] == "development_reference" else "evaluation"
            target[name][row["sequence_sha256"]] = (row["sequence"], row["label"])
    return datasets


def fasta(path, records):
    with path.open("w", encoding="ascii") as f:
        for key, (sequence, _) in sorted(records.items()):
            f.write(f">{key}\n{sequence}\n")


def metrics(matches, labels):
    known = {key for key, (_, label) in labels.items() if label == "detected"}
    return rank_metrics(matches, known, len(labels))


def rank_metrics(matches, known, pool_size):
    counts = {"candidate_pool": pool_size, "known_positive": len(known), "retrieved": len(matches)}
    scores = sorted(matches.values())
    ranks = [len(scores) - bisect_left(scores, matches[key]) for key in known & matches.keys()]
    counts["reciprocal_rank"] = 1 / min(ranks) if ranks else 0.0
    for k in BUDGETS:
        counts[f"recall_at_{k}"] = sum(rank <= k for rank in ranks) / len(known)
    return counts


def search(out, references, candidates, threads, settings):
    out.mkdir(parents=True, exist_ok=True)
    inputs = out / "references.fasta", out / "candidates.fasta"
    fasta(inputs[0], references)
    fasta(inputs[1], candidates)
    hits_file = out / "hits.tsv"
    command = [str(BINARY), "easy-search", str(inputs[0]), str(inputs[1]), str(hits_file), str(out / "tmp"),
               "--min-seq-id", str(settings["identity"]), "-c", str(settings["coverage"]),
               "--cov-mode", "0", "-e", str(settings["evalue"]), "--max-seqs", str(len(candidates)),
               "--threads", str(threads), "--format-output", "query,target,bits", "--remove-tmp-files", "1"]
    with (out / "mmseqs.log").open("w", encoding="utf-8") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    hits = defaultdict(dict)
    with hits_file.open(encoding="utf-8") as f:
        for seed, hit, score in csv.reader(f, delimiter="\t"):
            hits[seed][hit] = max(float(score), hits[seed].get(hit, 0.0))
    return hits


def run_panel(dataset, panel, threads, settings):
    out = OUTPUT / dataset
    references = {key: row for data in panel.values() for key, row in data["reference"].items()}
    candidates = {key: row for data in panel.values() for key, row in data["evaluation"].items()}
    if set(references) & candidates.keys():
        raise ValueError(f"Reference and evaluation proteins overlap in {dataset}")
    first = time.monotonic()
    hits = search(out, references, candidates, threads, settings)
    per_query = []
    for target, data in sorted(panel.items()):
        selected = {}
        for reference in data["reference"]:
            for key in data["evaluation"].keys() & hits[reference].keys():
                selected[key] = max(hits[reference][key], selected.get(key, 0.0))
        per_query.append({"target_substrate": target, "seeds": len(data["reference"]),
                          **metrics(selected, data["evaluation"])})
    score_keys = [f"recall_at_{k}" for k in BUDGETS] + ["reciprocal_rank"]
    summary = {"method": "R2 MMseqs2", "dataset": dataset, "protocol": "held-out fixed substrate candidates",
               "queries": len(per_query), "qualifying_proteins": len(candidates), "seed_proteins": len(references),
               "duration_seconds": round(time.monotonic() - first, 3), "settings": settings,
               **{key: mean(row[key] for row in per_query) for key in score_keys}}
    (out / "per_query.json").write_text(json.dumps(per_query, indent=2) + "\n", encoding="utf-8")
    pending = out / "summary.tmp"
    pending.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    pending.replace(out / "summary.json")
    print(dataset, len(per_query), summary["recall_at_100"], summary["recall_at_500"], flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    settings = json.loads(CONFIG.read_text(encoding="utf-8"))["sequence_thresholds"]
    panels = load_panels()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = {dataset: pool.submit(run_panel, dataset, panel, args.threads, settings)
                for dataset, panel in sorted(panels.items())}
        failures = {}
        for dataset, job in jobs.items():
            try:
                job.result()
            except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
                failures[dataset] = str(error)
                print(dataset, type(error).__name__, error, flush=True)
    if failures:
        raise SystemExit(f"{len(failures)} fixed panels failed. Review their logs.")


if __name__ == "__main__":
    main()
