"""Replay weighted retrieval and validate evidence-based routing on blocked Table 2 queries."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import chain

import numpy as np
from rdkit import RDLogger

from ablate_retrieval_channels import OUT as ABLATIONS, cage_evidence, contributions, frozen_evidence, rankings
from analyze_table2 import RUNS, digest
from run_r7_extensions import shared_rows
from run_snapshot_baselines import directed
from sync_cpu_results import DATASETS
from table2_files import read, write


OUTPUT = RUNS / "retrieval_routing"
METRICS = ("recall_at_10", "reciprocal_rank", "recall_at_100")
FEATURES = ("candidate_pool", "sequence_coverage", "family_coverage", "reaction_coverage",
            "annotation_coverage", "ezhit_top1_median_margin", "sequence_ezhit_top10_agreement")
STUDIES = {"D02": "EnzymeCAGE", "D03": "EnzymeCAGE", "A05": "Lewis", "A06": "Lewis", "B02": "Lewis",
           "A09": "Yang", "A10": "Yang", "A14": "human_CYP", "A15": "human_CYP"}
OPTIONS = ("R7", "R2", "R3", "R4", "omit_R0_R1", "R2_R4", "sharp_R7", "sequence_weighted",
           "model_weighted", "corroborated")
STRUCTURE_OPTIONS = (*OPTIONS, "R5", "R4_R5", "R7_R5", "light_R5")
RECALL100_TOLERANCE = 0.01
SWITCH_MARGIN = 0.005
STUMP_MARGIN = 0.01


def sharpen(values):
    # Convert the original 1/(60+rank) contributions to 1/(10+rank), keeping missing hits at 0.
    result = np.zeros_like(values)
    present = values > 0
    result[present] = 1 / (10 + np.rint(1 / values[present] - 60))
    return result


def strategies(channels, positions, evidence, cage=None):
    existing = rankings(channels, cage)
    options = STRUCTURE_OPTIONS if cage is not None else OPTIONS
    out = {key: existing[key] for key in options if key in existing}
    r0, r1, r2, r3, r4 = (sharpen(channels[key]) for key in ("R0", "R1", "R2", "R3", "R4"))
    homology = np.maximum(r2, r3)
    exact = np.zeros(len(r4), dtype=bool)
    for key, value in evidence["R0"].items():
        if key in positions and value == 2.0:
            exact[positions[key]] = True
    supported = (homology > 0) | (r4 >= 1 / 20)
    out.update(sharp_R7=r0 + r1 + homology + r4,
               sequence_weighted=0.5 * r0 + 0.75 * r1 + np.maximum(2 * r2, r3) + r4,
               model_weighted=0.25 * r0 + 0.25 * r1 + 0.5 * homology + 3 * r4,
               corroborated=np.where(exact, r0, 0.25 * np.where(supported, r0, 0))
               + np.where(supported, 0.75 * r1, 0) + homology + r4)
    if cage is not None:
        out["light_R5"] = existing["R7"] + 0.25 * existing["R5"]
    return {key: out[key] for key in options}


def metrics(values, positives):
    positive_values = values[positives]
    detected = positive_values > 0
    best = positive_values.max()
    mrr = 1 / np.count_nonzero(values >= best) if best > 0 else 0.0
    cutoffs = {k: len(values) - k - 1 for k in (10, 100) if len(values) > k}
    thresholds = np.partition(values, list(cutoffs.values())) if cutoffs else values
    recall = [np.count_nonzero(detected & (positive_values > thresholds[cutoffs[k]])) / len(positives)
              if k in cutoffs else np.count_nonzero(detected) / len(positives) for k in (10, 100)]
    return np.array([recall[0], mrr, recall[1]], dtype=float)


def signals(channels, predictions):
    pool = len(predictions)
    coverage = [np.count_nonzero(channels[name]) / pool for name in ("R2", "R3", "R1", "R0")]
    sequence_top = channels["R2"] >= 1 / 70
    model_top = channels["R4"] >= 1 / 70
    agreement = np.count_nonzero(sequence_top & model_top) / max(np.count_nonzero(sequence_top | model_top), 1)
    return [pool, *coverage, float(predictions.max() - np.median(predictions)), agreement]


def preserve_top100(options, positives, baseline_metrics):
    baseline = options["R7"]
    if len(baseline) > 100:
        boundary = len(baseline) - 101
        inside = baseline > np.partition(baseline, boundary)[boundary]
    else:
        inside = baseline > 0
    retained = np.flatnonzero(inside)
    positive_inside = np.flatnonzero(np.isin(retained, positives))
    if not np.isclose(len(positive_inside) / len(positives), baseline_metrics[2]):
        raise ValueError("R7 top-100 membership does not reproduce the recorded recall")
    if not len(positive_inside):
        return dict.fromkeys(options, baseline_metrics)
    sort_keys = np.empty(len(retained), dtype=[("alternative", "f8"), ("baseline", "f8")])
    sort_keys["baseline"] = baseline[retained]
    result = {}
    for name, values in options.items():
        sort_keys["alternative"] = values[retained]
        positions = len(retained) - np.searchsorted(np.sort(sort_keys), sort_keys[positive_inside], side="left")
        result[name] = [np.count_nonzero(positions <= 10) / len(positives),
                        1 / int(positions.min()), baseline_metrics[2]]
    return result


def score_query(keys, predictions, evidence, positive, reference, cage=None):
    channels, positions = contributions(keys, predictions, evidence)
    positive_ids = [positions[key] for key in positive]
    options = strategies(channels, positions, evidence, cage)
    values = {key: metrics(scores, positive_ids).tolist() for key, scores in options.items()}
    if not np.allclose(values["R7"], [reference[name] for name in METRICS], rtol=1e-12, atol=1e-14):
        raise ValueError(f"Baseline differs from prior R7 on frozen query {evidence['query_index']}")
    protected = preserve_top100(options, positive_ids, values["R7"])
    if not np.allclose(protected["R7"], values["R7"], rtol=1e-12, atol=1e-14):
        raise ValueError(f"Protected re-ranking changed the R7 reference for query {evidence['query_index']}")
    return {"features": signals(channels, predictions), "strategies": values, "protected_strategies": protected}


def frozen_queries(prepared, dataset):
    _, shared_file, baseline, index, pools, scores = prepared
    for evidence, before in zip(shared_rows(shared_file), baseline, strict=True):
        qi = evidence["query_index"]
        query, offset, pool_id = index[qi]
        keys = pools[pool_id]
        predictions = scores[offset:offset + len(keys)]
        explicit = set(evidence["candidate_ids"]) if "candidate_ids" in evidence else None
        excluded = set(evidence["references"])
        take = [i for i, key in enumerate(keys) if (key in explicit if explicit is not None else key not in excluded)]
        if len(take) < len(keys):
            keys, predictions = [keys[i] for i in take], predictions[take]
        known = set(evidence["positive_ids"])
        if (len(keys) != before["candidate_pool"] or len(known) != before["known_positive"]
                or (evidence["split"], evidence["query"]) != (before["split"], before["query"])):
            raise ValueError(f"Baseline scope changed for {dataset} query {qi}")
        reaction = directed(query["reaction"])
        if reaction is None:
            raise ValueError(f"Missing canonical reaction for {dataset} query {qi}")
        key = sha256("<>".join(sorted(reaction.split(">>"))).encode()).hexdigest()
        identity = {"dataset": dataset, "query_index": qi, "split": evidence["split"], "reaction_group": key}
        yield identity, evidence, before, keys, predictions, known


def prepare(dataset):
    prepared = frozen_evidence(dataset)
    cage_inputs, cage = cage_evidence(dataset)
    cage_by_index = {i: (values, gold) for rows in cage.values() for i, values, gold in rows}
    structure_file = ABLATIONS / dataset / "queries.json.gz"
    structure = {row["query_index"]: row for row in read(structure_file)["structure"]}
    shared_output, structure_output = [], []
    for identity, evidence, before, keys, predictions, known in frozen_queries(prepared, dataset):
        shared_output.append({**identity, **score_query(keys, predictions, evidence, known, before)})
        qi = identity["query_index"]
        if qi in structure:
            original = structure[qi]
            cage_scores, cage_gold = cage_by_index[original["cage_query_index"]]
            positions = {key: i for i, key in enumerate(keys)}
            common = sorted(cage_scores.keys() & positions.keys())
            positive = known.intersection(common)
            if (len(common) != original["candidates"] or len(positive) != original["positives"]
                    or positive != cage_gold.intersection(common)):
                raise ValueError(f"CAGE scope or ground truth changed for {dataset} query {qi}")
            structure_output.append({**identity, **score_query(common, predictions[[positions[k] for k in common]],
                                      evidence, positive, original["scores"]["R7"], [cage_scores[k] for k in common])})
    destination = OUTPUT / dataset
    destination.mkdir(parents=True, exist_ok=True)
    write(destination / "queries.json.gz", {"shared": shared_output, "structure": structure_output,
          "inputs": {**prepared[0], **cage_inputs, "structure_ablation_queries": digest(structure_file)}})
    print(dataset, len(shared_output), len(structure_output), flush=True)


def top_prefix(values, keys, k=10):
    if k <= 0:
        return []
    cutoff = np.partition(values, len(values) - k - 1)[len(values) - k - 1] if len(values) > k else 0.0
    return sorted(np.flatnonzero(values > cutoff), key=lambda index: (-values[index], keys[index]))


def shortlist(dataset):
    prepared = frozen_evidence(dataset)
    components = ("R7", "R2", "R4", "R3", "R0", "R1")
    output = []
    for identity, evidence, before, keys, predictions, known in frozen_queries(prepared, dataset):
        channels, positions = contributions(keys, predictions, evidence)
        values = rankings(channels)
        positive = {positions[key] for key in known}
        prefixes = {name: top_prefix(values[name], keys) for name in components}
        found = {name: len(positive.intersection(indices)) / len(positive) for name, indices in prefixes.items()}
        if not np.isclose(found["R7"], before["recall_at_10"], rtol=1e-12, atol=1e-14):
            raise ValueError(f"Prefix recall differs from recorded R7 for {identity}")
        pool = set(chain.from_iterable(prefixes.values()))
        equal_budget = top_prefix(values["R7"], keys, len(pool))
        interleaved = dict.fromkeys(index for depth in range(10) for name in components
                                   for index in prefixes[name][depth:depth + 1])
        first10 = list(interleaved)[:10]
        output.append({**identity, "counts": {"R7": len(prefixes["R7"]), "interleaved": len(first10), "union": len(pool),
                                                "R7_equal_budget": len(equal_budget)},
                       "recall": {**found, "best_component": max(found.values()),
                                  "interleaved": len(positive.intersection(first10)) / len(positive),
                                  "R7_equal_budget": len(positive.intersection(equal_budget)) / len(positive),
                                  "union": len(positive.intersection(pool)) / len(positive)}})
    for row in output:
        assert row["counts"]["interleaved"] <= 10 and row["counts"]["union"] <= 60
        assert row["recall"]["union"] >= row["recall"]["best_component"]
    root = OUTPUT / dataset
    root.mkdir(parents=True, exist_ok=True)
    summary = {"queries": len(output), "mean_candidates": {key: np.mean([row["counts"][key] for row in output]).item()
                                                           for key in output[0]["counts"]},
               "max_union_candidates": max(row["counts"]["union"] for row in output),
               "recall": {key: np.mean([row["recall"][key] for row in output]).item() for key in output[0]["recall"]}}
    write(root / "shortlist.json.gz", {"queries": output, "summary": summary, "inputs": prepared[0]})
    print(dataset, len(output), summary["mean_candidates"]["union"], flush=True)
    return summary


def best_option(values, weights):
    means = np.average(values, axis=0, weights=weights)
    quality = means[:, :2].mean(axis=1)
    quality[means[:, 2] < means[0, 2] - RECALL100_TOLERANCE] = -np.inf
    best = int(quality.argmax())
    return (best, quality[best]) if quality[best] >= quality[0] + SWITCH_MARGIN else (0, quality[0])


def fit_router(features, values, groups, datasets):
    size = Counter(datasets)
    weights = np.array([1 / size[dataset] for dataset in datasets])
    default, reference = best_option(values, weights)
    best_gain, rule = STUMP_MARGIN, None
    for i, name in enumerate(FEATURES):
        column = features[:, i]
        thresholds = sorted(set(np.quantile(column, [0.1, 0.25, 0.5, 0.75, 0.9]).tolist())
                            | ({100.0} if name == "candidate_pool" else set()))
        for threshold in thresholds:
            side = column <= threshold
            complement = ~side
            if len(set(groups[side])) < 3 or len(set(groups[complement])) < 3:
                continue
            lo, lo_value = best_option(values[side], weights[side])
            hi, hi_value = best_option(values[complement], weights[complement])
            gain = np.average([lo_value, hi_value], weights=[weights[side].sum(), weights[complement].sum()]) - reference
            if lo != hi and gain > best_gain:
                rule = i, float(threshold), lo, hi
                best_gain = gain
    return default, rule


def blocked(rows, options):
    features = np.array([row["features"] for row in rows])
    values = np.array([[row["strategies"][option] for option in options] for row in rows])
    datasets = np.array([row["dataset"] for row in rows])
    groups = np.array([STUDIES.get(dataset, dataset) for dataset in datasets])
    reactions = np.array([row["reaction_group"] for row in rows])
    selected = {"global": np.zeros(len(rows), dtype=int), "routed": np.zeros(len(rows), dtype=int)}
    study_folds, local_folds = [], []
    for study in sorted(set(groups)):
        test = groups == study
        train = ~test & ~np.isin(reactions, np.unique(reactions[test]))
        if not train.any():
            raise ValueError(f"No independent training rows for {study}")
        default, rule = fit_router(features[train], values[train], groups[train], datasets[train])
        selected["global"][test] = default
        if rule:
            column, threshold, low, high = rule
            selected["routed"][test] = np.where(features[test, column] <= threshold, low, high)
            rule = {"feature": FEATURES[column], "threshold": threshold, "lower": options[low], "upper": options[high]}
        else:
            selected["routed"][test] = default
        study_folds.append({"study": study, "test_datasets": sorted(set(datasets[test])), "training_rows": int(train.sum()),
                            "test_rows": int(test.sum()), "global": options[default], "router": rule})
    selected["calibrated"] = selected["routed"].copy()
    selected["pilot_only"] = np.zeros(len(rows), dtype=int)
    folds = np.array([int(reaction[:16], 16) % 5 for reaction in reactions])
    for dataset in sorted(set(datasets)):
        same = datasets == dataset
        if len(set(reactions[same])) < 20:
            continue
        for fold in range(5):
            test = same & (folds == fold)
            train = same & ~test
            if not test.any() or len(set(reactions[train])) < 12:
                continue
            assert not set(reactions[test]).intersection(reactions[train])
            best, _ = best_option(values[train], np.ones(train.sum()))
            selected["calibrated"][test] = best
            selected["pilot_only"][test] = best
            local_folds.append({"dataset": dataset, "fold": fold, "train": int(train.sum()), "test": int(test.sum()),
                                "strategy": options[best]})
    reports = {}
    for dataset in sorted(set(datasets)):
        mask = datasets == dataset
        subset = values[mask]
        fixed = subset.mean(axis=0)
        winner = [options[i] for i in np.argmax(fixed, axis=0)]
        report = {"queries": int(mask.sum()), "fixed_best_in_hindsight": dict(zip(METRICS, winner)),
                  "fixed_best_values": dict(zip(METRICS, fixed.max(axis=0).tolist())),
                  "mean_query_oracle": dict(zip(METRICS, subset.max(axis=1).mean(axis=0).tolist())),
                  "fixed": {key: dict(zip(METRICS, metrics_)) for key, metrics_ in zip(options, fixed.tolist())},
                  "policies": {}}
        for policy, assignments in selected.items():
            result = subset[np.arange(len(subset)), assignments[mask]]
            deltas = result - subset[:, 0]
            report["policies"][policy] = {"scores": dict(zip(METRICS, result.mean(axis=0).tolist())),
                                          "strategy_counts": dict(Counter(options[i] for i in assignments[mask])),
                                          "query_outcomes_vs_R7": {metric: {"up": int((delta > 1e-12).sum()),
                                                                               "same": int((np.abs(delta) <= 1e-12).sum()),
                                                                               "down": int((delta < -1e-12).sum())}
                                                                  for metric, delta in zip(METRICS, deltas.T)}}
        reports[dataset] = report
    for key, assignments in selected.items():
        for row, choice in zip(rows, assignments):
            row.setdefault("held_out_selection", {})[key] = options[choice]
    return {"datasets": reports, "external_study_folds": study_folds, "in_domain_reaction_folds": local_folds}


def summarize():
    records = [read(OUTPUT / dataset / "queries.json.gz") for dataset in DATASETS]
    results = {}
    for scope, options in (("shared", OPTIONS), ("structure", STRUCTURE_OPTIONS)):
        raw = list(chain.from_iterable(record[scope] for record in records))
        for protected in (False, True):
            name = f"{scope}_protected" if protected else scope
            keys = ("dataset", "query_index", "split", "reaction_group", "features")
            field = "protected_strategies" if protected else "strategies"
            rows = [{**{key: row[key] for key in keys}, "strategies": row[field]} for row in raw]
            results[name] = blocked(rows, options)
            write(OUTPUT / f"{name}_held_out_queries.json.gz", rows)
    write(OUTPUT / "summary.json", results)
    with (OUTPUT / "dataset_metrics.tsv").open("w", newline="", encoding="utf-8") as stream:
        table = csv.writer(stream, delimiter="\t")
        table.writerow(("scope", "dataset", "queries", "strategy", *METRICS))
        for scope, report in results.items():
            for dataset, row in report["datasets"].items():
                metrics_by_name = {**row["fixed"], **{k: v["scores"] for k, v in row["policies"].items()}}
                for strategy, scores in metrics_by_name.items():
                    table.writerow((scope, dataset, row["queries"], strategy, *(scores[m] for m in METRICS)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="*", default=DATASETS)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--summarize", action="store_true", help="Fit and validate routes from completed per-query scores")
    mode.add_argument("--shortlist", action="store_true", help="Replay interleaved top 10 and the union of channel top 10 lists")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    if args.summarize:
        summarize()
        return
    summary = {}
    for dataset in args.datasets:
        if dataset not in DATASETS:
            parser.error(f"Unknown Table 2 dataset: {dataset}")
        if args.shortlist:
            summary[dataset] = shortlist(dataset)
        else:
            prepare(dataset)
    if args.shortlist and set(args.datasets) == set(DATASETS):
        write(OUTPUT / "shortlist_summary.json", summary)
    elif set(args.datasets) == set(DATASETS):
        summarize()


if __name__ == "__main__":
    main()
