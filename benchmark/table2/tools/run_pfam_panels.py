"""Run seed-guided Pfam searches using official gathering thresholds."""

from collections import defaultdict
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import file_digest, sha256
import json
from statistics import mean
import time

from pyhmmer import easel, hmmer, plan7

from enzyme_miner.compatibility.batching import batched
from run_mmseqs_panels import BUDGETS, ROOT, load_panels, rank_metrics
from run_mmseqs_public import esibank, orphan, reactzyme, seed_table


PFAM = ROOT / "models/Pfam/39.0/Pfam-A.hmm.gz"
CHECKSUM = "277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e"
OUTPUT = ROOT / "runs/cpu_formal/R3"


def decode(value):
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def digital(records):
    alphabet = easel.Alphabet.amino()
    sequences = []
    skipped = set()
    for key, (sequence, _) in records.items():
        try:
            sequences.append(easel.TextSequence(name=key.encode(), sequence=sequence).digitize(alphabet))
        except ValueError:
            skipped.add(key)
    return easel.DigitalSequenceBlock(alphabet, sequences), skipped


def included(profiles, sequences, threads):
    for profile, hits in zip(profiles, hmmer.hmmsearch(profiles, sequences, cpus=threads,
                                                     bit_cutoffs="gathering"), strict=True):
        values = {}
        for hit in hits:
            if hit.included:
                bits = [domain.score for domain in hit.domains if domain.included]
                if bits:
                    values[decode(hit.name)] = max(bits)
        if values:
            yield profile, values


def seed_profiles(references, threads):
    proteins, rejected = digital(references)
    families = defaultdict(set)
    retained = []
    with gzip.open(PFAM, "rb") as archive, plan7.HMMFile(archive) as profiles:
        scanned = 0
        for batch in batched(profiles, 256):
            scanned += len(batch)
            for profile, hits in included(batch, proteins, threads):
                retained.append(profile)
                for key in hits:
                    families[key].add(decode(profile.accession))
            if scanned // 4096 != (scanned - len(batch)) // 4096:
                print("Pfam scanned profiles", scanned, "selected", len(retained), flush=True)
    if scanned != 53275:
        raise ValueError(f"Wrong Pfam profile count: {scanned}")
    return families, retained, rejected


def fixed_tasks():
    for dataset, panel in load_panels().items():
        candidates, refs, queries = {}, {}, []
        for target, data in sorted(panel.items()):
            candidates.update(data["evaluation"])
            refs.update(data["reference"])
            pool = set(data["evaluation"])
            positive = {key for key in pool if data["evaluation"][key][1] == "detected"}
            queries.append(("fixed_substrate_panel", target, set(data["reference"]), pool, positive))
        yield dataset, candidates, refs, queries, "sequence-disjoint fixed measured substrate panels"


def public_tasks(limit):
    for dataset, loader in {"D01": reactzyme, "D02": orphan, "D04": esibank}.items():
        by_split, seeds = seed_table(dataset)
        candidates, selected, queries = {}, {}, []
        for split, catalogue, group in loader(by_split):
            targets = sorted(group, key=lambda key: sha256(key.encode()).digest())[:limit] if limit else sorted(group)
            entire_catalogue = False
            for target in targets:
                pool, true = group[target]
                refs = by_split[split][target]
                eligible = true & pool - refs
                if not eligible:
                    continue
                queries.append((split, target, refs, pool, eligible))
                selected.update({key: seeds[key] for key in refs})
                if len(pool) == len(catalogue):
                    entire_catalogue = True
                else:
                    candidates.update({key: catalogue[key] for key in pool})
            if entire_catalogue:
                candidates.update(catalogue)
        protocol = "seed-supported author pools; matched R2 evaluation queries and positives"
        if limit:
            protocol += f"; up to {limit} prespecified queries per split"
        yield dataset, candidates, selected, queries, protocol


def evaluate(task, families, profiles, threads):
    dataset, candidates, _, queries, protocol = task
    started = time.monotonic()
    selected_profiles = {profile for _, _, refs, _, _ in queries for key in refs for profile in families.get(key, ())}
    block, rejected = digital(candidates)
    model_hits = {decode(profile.accession): results for profile, results in included(
        [hmm for hmm in profiles if decode(hmm.accession) in selected_profiles], block, threads)} if selected_profiles else {}
    per_query = []
    for split, target, refs, pool, positive in queries:
        selected = {profile for key in refs for profile in families.get(key, ())}
        matches = {}
        for profile in selected:
            for key, score in model_hits.get(profile, {}).items():
                if key in pool and key not in refs:
                    matches[key] = max(matches.get(key, 0.0), score)
        per_query.append({"split": split, "query": target, "profiles": len(selected),
                          **rank_metrics(matches, positive, len(pool) - len(refs & pool))})
    metrics = [f"recall_at_{k}" for k in BUDGETS] + ["reciprocal_rank"]
    summary = {"dataset": dataset, "method": "R3 HMMER + Pfam-A 39.0", "queries": len(per_query),
               "protocol": protocol, "selected_profiles": len(selected_profiles), "invalid_candidate_sequences": len(rejected),
               "duration_seconds": round(time.monotonic() - started, 3),
               **{name: mean(row[name] for row in per_query) for name in metrics}}
    out = OUTPUT / dataset
    out.mkdir(parents=True, exist_ok=True)
    (out / "per_query.json").write_text(json.dumps(per_query) + "\n", encoding="utf-8")
    pending = out / "summary.tmp"
    pending.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    pending.replace(out / "summary.json")
    print(dataset, json.dumps(summary), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--public-queries-per-split", type=int, help="Apply a deterministic per-split query cap")
    parser.add_argument("--public-only", action="store_true", help="Keep the completed fixed-panel results")
    args = parser.parse_args()
    if args.public_queries_per_split is not None and args.public_queries_per_split < 1:
        parser.error("--public-queries-per-split must be positive")
    with PFAM.open("rb") as f:
        if file_digest(f, "sha256").hexdigest() != CHECKSUM:
            raise ValueError("Pfam release checksum differs from the frozen release")
    tasks = list(public_tasks(args.public_queries_per_split))
    if not args.public_only:
        tasks.extend(fixed_tasks())
    references = {key: value for _, _, refs, _, _ in tasks for key, value in refs.items()}
    print("Pfam evaluation plan", {dataset: len(queries) for dataset, _, _, queries, _ in tasks},
          "independent references", len(references), flush=True)
    families, profiles, rejected = seed_profiles(references, 32)
    print("Independent references", len(references), "unparseable", len(rejected), "matched profiles", len(profiles), flush=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        jobs = [pool.submit(evaluate, task, families, profiles, 6) for task in tasks if task[3]]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
