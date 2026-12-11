"""Re-score channel ablations on the frozen Table 2 pools and on matched structure subsets."""

import argparse
from collections import Counter, defaultdict
import csv
from math import isclose
from statistics import mean

import numpy as np
from rdkit import RDLogger

from enzyme_miner.sources import digest
from sync_cpu_results import DATASETS, RUNS
from table2_files import read, write


METRICS = ("recall_at_10", "recall_at_50", "recall_at_100", "reciprocal_rank")
CHANNELS = ("R0", "R1", "R2", "R3", "R4")
OFFSET = 60
OUT = RUNS / "channel_ablation"
STAGE = RUNS / "gpu_preparation"
CAGE_SPLITS = {"D02 author candidate pool": "Orphan-335", "D03 author candidate pool": "Enzyme-405"}


def reciprocal(values):
    values = np.asarray(values, dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite retrieval evidence")
    ranks = len(values) + 1 - np.searchsorted(np.sort(values), values, side="right")
    return 1.0 / (OFFSET + ranks)


def contributions(keys, model, evidence):
    positions = {key: i for i, key in enumerate(keys)}
    groups = {}
    for name in CHANNELS[:-1]:
        seen = [(positions[key], value) for key, value in evidence[name].items() if key in positions]
        group = np.zeros(len(keys), dtype=np.float64)
        if seen:
            indices, values = zip(*seen)
            group[list(indices)] = reciprocal(values)
        groups[name] = group
    groups["R4"] = reciprocal(model)
    return groups, positions


def rankings(channels, cage=None):
    r0, r1, r2, r3, r4 = (channels[name] for name in CHANNELS)
    homology = np.maximum(r2, r3)
    choices = {**channels, "R7": r0 + r1 + homology + r4,
               "omit_R0": r1 + homology + r4,
               "omit_R1": r0 + homology + r4,
               "omit_R2": r0 + r1 + r3 + r4,
               "omit_R0_R1": homology + r4,
               "omit_R0_R1_R2": r3 + r4, "R2_R4": r2 + r4}
    if cage is not None:
        r5 = reciprocal(cage)
        choices.update(R5=r5, R4_R5=r4 + r5, R3_R4_R5=r3 + r4 + r5, R7_R5=choices["R7"] + r5)
    return choices


def evaluate(choices, positive):
    out = {}
    for label, values in choices.items():
        ordered = np.sort(values[values > 0])
        found = values[positive]
        ranks = len(ordered) - np.searchsorted(ordered, found[found > 0], side="left")
        out[label] = {**{f"recall_at_{k}": float(np.count_nonzero(ranks <= k) / len(positive)) for k in (10, 50, 100)},
                      "reciprocal_rank": float(1 / ranks.min()) if len(ranks) else 0.0}
    return out


def frozen_evidence(dataset):
    from run_r7_extensions import INPUT_FILES

    fusion = RUNS / "gpu_formal/R7" / dataset
    baseline = read(fusion / "summary.json")
    scope = STAGE / "R7" / dataset
    receipt = read(scope / "shared_scope_receipt.json")
    shared = scope / receipt.get("file", "shared_scope.json.gz")
    subset = baseline["ezhit_scope"] == "shared subset"
    prepared = STAGE / "R4" / dataset
    if subset:
        prepared = STAGE / "R4/fusion_subsets" / dataset
    model = RUNS / ("cpu_supplemental/R4_fusion_subsets" if subset else "gpu_formal/R4") / dataset
    scores_file = model / "pair_scores.npy"
    inputs = {"shared_scope": digest(shared), "ezhit_contract": digest(model / "input_contract.json"),
              "ezhit_scores": digest(scores_file)}
    if (any(baseline["fusion_inputs"][name] != value for name, value in inputs.items())
            or digest(fusion / "per_query.json") != baseline["per_query_sha256"]):
        raise ValueError(f"{dataset} frozen R7 evidence differs from the completed run")
    contract = read(model / "input_contract.json")
    if any(digest(prepared / name) != contract[name] for name in INPUT_FILES):
        raise ValueError(f"{dataset} prepared inputs differ from the completed EzHit run")
    proteins, queries, pools, features = (read(prepared / name) for name in INPUT_FILES)
    pool_keys = [[proteins[i][0] for i in pool] for pool in pools]
    index, offset = {}, 0
    for i, query in enumerate(queries):
        if query["reaction"] in features["row"]:
            pool_id = query["pool"]
            index[query["query_index"] if subset else i] = query, offset, pool_id
            offset += len(pool_keys[pool_id])
    model_scores = np.load(scores_file, mmap_mode="r", allow_pickle=False)
    if len(model_scores) != offset:
        raise ValueError(f"{dataset} EzHit scores do not cover the frozen inputs")
    return inputs, shared, read(fusion / "per_query.json"), index, pool_keys, model_scores


def cage_evidence(dataset):
    from run_snapshot_baselines import directed

    stage = STAGE / "R5/structure_overlap" / dataset / "scoring_input.json.gz"
    output = RUNS / "gpu_formal/R5" / dataset
    receipt = read(output / "summary.json")
    stage_hash = digest(stage)
    if receipt["input_sha256"] != stage_hash:
        raise ValueError(f"{dataset} EnzymeCAGE predictions differ from the frozen scoring scope")
    score_path = output / "candidates_epoch_19.csv"
    data = read(stage)
    proteins = {key: row["sequence_sha256"] for key, row in data["proteins"].items()}
    predictions = defaultdict(dict)
    with score_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            key, prediction = proteins[row["UniprotID"][1:]], float(row["pred"])
            row_scores = predictions[int(row["table2_query"])]
            if key in row_scores or not 0 <= prediction <= 1:
                raise ValueError(f"Invalid EnzymeCAGE prediction for {dataset}")
            row_scores[key] = prediction
    by_reaction = defaultdict(list)
    for i, query in enumerate(data["queries"]):
        reaction = directed(query["CANO_RXN_SMILES"])
        pool = {proteins[str(key)] for key in data["pools"][str(query["pool"])]}
        positives = {proteins[str(key)] for key in query["positive"]}
        if predictions[i].keys() != pool or not positives <= pool:
            raise ValueError(f"EnzymeCAGE candidate identities differ from verified scope in {dataset}")
        if reaction:
            split = CAGE_SPLITS.get(query["split"], query["split"])
            by_reaction[split, reaction].append((i, predictions[i], positives))
    return {"cage_scope": stage_hash, "cage_scores": digest(score_path)}, by_reaction


def compare_cage(options, keys, model, shared, known):
    index = {key: i for i, key in enumerate(keys)}
    compatible = []
    rejects = Counter()
    for qi, scores, gold in options:
        common = sorted(index.keys() & scores.keys())
        target = known.intersection(common)
        if target != gold.intersection(common):
            rejects["label_disagreement"] += 1
        elif not target:
            rejects["no_shared_positive"] += 1
        else:
            compatible.append((qi, scores, common, target))
    if len(compatible) != 1:
        return None, "ambiguous_query" if compatible else next(iter(rejects), "no_matching_reaction_split")
    qi, scores, common, target = compatible[0]
    channels, positions = contributions(common, model[[index[key] for key in common]], shared)
    values = evaluate(rankings(channels, [scores[key] for key in common]), [positions[key] for key in target])
    return {"cage_query_index": qi, "candidates": len(common), "positives": len(target), "scores": values}, None


def aggregate(rows):
    reports = defaultdict(lambda: defaultdict(list))
    for row in rows:
        for method, values in row["scores"].items():
            for key, value in values.items():
                reports[method][key].append(value)
    methods = {method: {key: mean(values) for key, values in metrics.items()} for method, metrics in reports.items()}
    paired = {}
    for method in methods.keys() - {"R7"}:
        changes = [row["scores"][method]["recall_at_10"] - row["scores"]["R7"]["recall_at_10"] for row in rows]
        paired[method] = {"win": sum(v > 0 for v in changes), "tie": sum(v == 0 for v in changes),
                          "loss": sum(v < 0 for v in changes)}
    return {"queries": len(rows), "pairs": sum(row["candidates"] for row in rows),
            "pools_over_100": sum(row["candidates"] > 100 for row in rows),
            "positives": sum(row["positives"] for row in rows), "scores": methods, "paired_recall_at_10_vs_R7": paired}


def run(dataset):
    from run_r7_extensions import shared_rows
    from run_snapshot_baselines import directed

    inputs, shared_path, baseline_rows, index, pools, model = frozen_evidence(dataset)
    sources, cage = cage_evidence(dataset)
    common_rows, structure_rows = [], []
    omitted = Counter()
    for shared, baseline in zip(shared_rows(shared_path), baseline_rows, strict=True):
        query, offset, pool = index[shared["query_index"]]
        keys = pools[pool]
        predictions = model[offset:offset + len(keys)]
        excluded = set(shared["references"])
        explicit = set(shared["candidate_ids"]) if "candidate_ids" in shared else None
        selected = [i for i, key in enumerate(keys) if (key in explicit if explicit is not None else key not in excluded)]
        if len(selected) != len(keys):
            keys, predictions = [keys[i] for i in selected], predictions[selected]
        known = set(shared["positive_ids"])
        if (len(keys) != baseline["candidate_pool"] or len(known) != baseline["known_positive"]
                or (shared["split"], shared["query"]) != (baseline["split"], baseline["query"])):
            raise ValueError(f"{dataset} changed query, pool or ground truth")
        channels, positions = contributions(keys, predictions, shared)
        metrics = evaluate(rankings(channels), [positions[key] for key in known])
        if any(not isclose(metrics["R7"][key], baseline[key], rel_tol=1e-12, abs_tol=1e-14) for key in METRICS):
            raise ValueError(f"{dataset} cannot reproduce R7 for frozen query {shared['query_index']}")
        for name in CHANNELS[:-1]:
            if not set(shared[name]) <= positions.keys():
                raise ValueError(f"{dataset} {name} evidence is outside the shared pool")
        row_id = {"query_index": shared["query_index"], "split": shared["split"]}
        common_rows.append({**row_id, "candidates": len(keys), "positives": len(known), "scores": metrics,
                            "channel_candidates": {name: len(shared[name]) for name in CHANNELS[:-1]},
                            "channel_positives": {name: len(known & shared[name].keys()) for name in CHANNELS[:-1]}})
        key = shared["split"], directed(query["reaction"])
        structure, reason = compare_cage(cage.get(key, ()), keys, predictions, shared, known)
        if structure:
            structure_rows.append({**row_id, **structure})
        else:
            omitted[reason] += 1

    root = OUT / dataset
    root.mkdir(parents=True, exist_ok=True)
    write(root / "queries.json.gz", {"shared": common_rows, "structure": structure_rows})
    report = {"dataset": dataset, "source_hashes": {**inputs, **sources}, "shared": aggregate(common_rows),
              "structure": aggregate(structure_rows), "structure_queries_excluded": dict(omitted)}
    write(root / "summary.json", report)
    print(dataset, report["shared"]["queries"], report["structure"]["queries"], dict(omitted), flush=True)
    return report


def export_summaries():
    reports = {dataset: read(OUT / dataset / "summary.json") for dataset in DATASETS}
    write(OUT / "summary.json", reports)
    rows, paired = [], []
    for dataset, report in reports.items():
        for scope in ("shared", "structure"):
            result = report[scope]
            for method, metrics in result["scores"].items():
                rows.append({"dataset": dataset, "scope": scope, "method": method,
                             **{key: result[key] for key in ("queries", "pairs", "pools_over_100", "positives")}, **metrics})
            for method, counts in sorted(result["paired_recall_at_10_vs_R7"].items()):
                paired.append({"dataset": dataset, "scope": scope, "method": method, **counts})
    for filename, values in (("summary.tsv", rows), ("paired_recall_at_10.tsv", paired)):
        path = OUT / filename
        pending = path.with_suffix(".tsv.tmp")
        with pending.open("w", encoding="utf-8", newline="") as stream:
            table = csv.DictWriter(stream, fieldnames=values[0].keys(), delimiter="\t")
            table.writeheader()
            table.writerows(values)
        pending.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*", default=DATASETS)
    parser.add_argument("--summarize", action="store_true", help="Export the completed per-dataset runs without rescoring")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    if args.summarize:
        export_summaries()
        return
    for dataset in args.datasets:
        if dataset not in DATASETS:
            parser.error(f"Unknown Table 2 dataset: {dataset}")
        run(dataset)
    if set(args.datasets) == set(DATASETS):
        export_summaries()


if __name__ == "__main__":
    main()
