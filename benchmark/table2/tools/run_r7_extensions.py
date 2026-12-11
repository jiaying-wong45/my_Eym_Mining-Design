"""Prepare and score fusion on the shared assay or D03 candidate subsets."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
from zipfile import ZipFile

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

from enzyme_miner.sources import digest as file_digest
from rank_channels import rank_candidates
from run_assay_reaction_extensions import DATASETS as REACTION_PANELS, HALOGENATION_PANELS, halos_reference, load_panel, tryptophan_chlorination
from run_assay_snapshot import assays
from run_b04_variants import load_b04
from run_catnip_panel import literature_scope
from run_cpu_extensions import b03_data, d03, held_out
from run_cyp_product_panels import a15_homology, load_cyp_products
from run_mmseqs_panels import CONFIG, ROOT, load_panels, rank_metrics, search
from run_mmseqs_public import esibank, orphan, reactzyme, seed_table
from run_mmseqs_public import digest as sequence_digest
from run_named_cpu_cases import SOURCES, hmm_profiles
from run_pfam_panels import CHECKSUM, PFAM, decode, digital, included, seed_profiles
from run_snapshot_baselines import DATA, directed, history, reactzyme_crosswalk, records, scores_for
from table2_files import read, write


ORIGINAL_ASSAYS = ("A00", "A01", "A02", "A03")
PUBLIC = {"D01": reactzyme, "D02": orphan, "D04": esibank}
DATASETS = (*PUBLIC, "D03", *ORIGINAL_ASSAYS, *REACTION_PANELS, "A14", "A15", "B01", "B03", "B04")
STAGE = ROOT / "runs/gpu_preparation"
RESULTS = ROOT / "runs/gpu_formal"
INPUT_FILES = ("proteins.json.gz", "queries.json.gz", "pools.json.gz", "feature_receipt.json")
UNCHARGER = rdMolStandardize.Uncharger()


def neutral_components(raw):
    mol = Chem.MolFromSmiles(raw)
    if mol is None:
        return set()
    return {Chem.MolToSmiles(UNCHARGER.uncharge(part), isomericSmiles=True)
            for part in Chem.GetMolFrags(mol, asMols=True)}


def original_assay_scope(dataset):
    if dataset == "A00":
        saved = ROOT / "runs/cpu_formal/R2/A00"
        with (saved / "candidates.fasta").open(encoding="ascii") as handle:
            candidates = {line[1:].strip() for line in handle if line.startswith(">")}
        records = (saved / "references.fasta").read_text(encoding="ascii").split(">")
        refs = {}
        for record in records:
            if record.strip():
                key, *sequence = record.splitlines()
                refs[key] = "".join(sequence), "independent_reference"
        for name, raw, labels in assays(dataset):
            if name == "cellobiose_hydrolysis" and (reaction := directed(raw)):
                gold = {key for key, label in labels.items() if label == "detected"}
                yield reaction, candidates, gold, refs
        return
    panels = load_panels()[dataset]
    keys = {target: neutral_components(target) for target in panels}
    mannose = None
    if dataset == "A02":
        with ZipFile(DATA / "测试集.zip") as archive:
            source = archive.read("A02_Phosphatase/raw/smiles.dat").decode().splitlines()
        raw, = [line.split("\t")[1] for line in source if line.split("\t")[0] == "D-mannose-6-phosphate"]
        mannose = Chem.MolToSmiles(Chem.MolFromSmiles(raw))
    for name, raw, _ in assays(dataset):
        if not (reaction := directed(raw)):
            continue
        components = neutral_components(reaction.split(">>")[0])
        matches = [target for target, parts in keys.items() if parts and parts <= components]
        if not matches and dataset == "A02" and name == "d_mannose_6_phosphate_hydrolysis" and mannose in panels:
            # The original assay names both formats D-mannose-6-phosphate. Sequence labels are checked below.
            matches = [mannose]
        if len(matches) != 1:
            continue
        panel = panels[matches[0]]
        candidates = set(panel["evaluation"])
        positive = {key for key, value in panel["evaluation"].items() if value[1] == "detected"}
        yield reaction, candidates, positive, panel["reference"]


def allowed_scope(dataset):
    if dataset in ORIGINAL_ASSAYS:
        yield from original_assay_scope(dataset)
        return
    if dataset in (*HALOGENATION_PANELS, "A09"):
        proteins, reactions, _ = load_panel(dataset)
        by_substrate = defaultdict(list)
        for reaction, (pool, known, substrates) in reactions.items():
            substrate, = substrates
            by_substrate[substrate].append((reaction, pool, known))
        for scope in by_substrate.values():
            for reaction, pool, known in scope:
                related = set().union(*(positive for other, _, positive in scope if other != reaction)) - known
                if related:
                    yield reaction, pool, known, {key: (proteins[key], "verified_alternative_reaction") for key in related}
        return
    if dataset == "A06":
        reaction, _, reference = tryptophan_chlorination()
        _, reactions, _ = load_panel(dataset)
        pool, known, _ = reactions[reaction]
        key = sequence_digest(reference)
        if key not in pool:
            yield reaction, pool, known, {key: (reference, "independent_reference")}
        return
    if dataset == "A12":
        proteins, reactions = literature_scope()
        for reaction, (_, known, anchor, sequence) in reactions.items():
            yield reaction, set(proteins), {known}, {anchor: (sequence, "independent_reference")}
        return
    if dataset == "A11":
        reference = halos_reference()["E9P162"]
        key = sequence_digest(reference)
        _, reactions, _ = load_panel(dataset)
        for reaction, (pool, known, _) in reactions.items():
            if key not in pool:
                yield reaction, pool, known, {key: (reference, "independent_reference")}
        return
    if dataset in REACTION_PANELS:
        _, reactions, _ = load_panel(dataset)
        panels = load_panels()[dataset]
        for reaction, (_, _, substrates) in reactions.items():
            for substrate in substrates:
                if substrate not in panels:
                    continue
                panel = panels[substrate]
                positive = {key for key, value in panel["evaluation"].items() if value[1] == "detected"}
                yield reaction, set(panel["evaluation"]), positive, panel["reference"]
        return
    if dataset == "A14":
        proteins, evidence, _ = load_cyp_products(dataset)
        for reaction, (pool, positive) in evidence.items():
            if len(positive) < 2 or not pool - positive:
                continue
            reference = min(positive)
            yield reaction, pool, positive, {reference: (proteins[reference], "independent_reference")}
        return
    if dataset == "A15":
        _, _, references, queries, _ = a15_homology()
        for _, reaction, seeds, pool, positive in queries:
            yield reaction, pool, positive, {key: references[key] for key in seeds}
        return
    if dataset == "D03":
        task = d03()
    elif dataset == "B04":
        task, _ = load_b04()
    else:
        task = held_out(dataset, *b03_data(), "verified WT activity")
    _, _, refs, observations, _ = task
    for _, reaction, anchors, pool, positive in observations:
        if normalized := directed(reaction):
            yield normalized, pool, positive, {key: refs[key] for key in anchors}


def freeze_inputs(dataset):
    root = STAGE / "R4" / dataset
    proteins, queries, pools, features = (read(root / name) for name in INPUT_FILES)
    protein_index = {key: i for i, (key, _) in enumerate(proteins)}
    by_reaction = defaultdict(list)
    for reaction, pool, gold, refs in allowed_scope(dataset):
        by_reaction[reaction].append((pool, gold, refs))
    accepted = []
    refs = {}
    for i, row in enumerate(queries):
        reaction = row["reaction"]
        if reaction not in features["row"] or reaction not in by_reaction:
            continue
        pool = {proteins[p][0] for p in pools[row["pool"]]}
        gold = {proteins[p][0] for p in row["positive"]}
        options = []
        for subpool, targets, references in by_reaction[reaction]:
            shared = (pool & subpool) - references.keys()
            known = gold & shared
            if known and known == targets & shared:
                options.append((shared, known, references))
        if not options:
            continue
        selected, known, anchors = max(options, key=lambda value: (len(value[1]), len(value[0]), sorted(value[2])))
        refs.update(anchors)
        accepted.append({"query_index": i, "query": row["query"], "split": row["split"], "reaction": reaction,
                         "candidate_ids": sorted(selected), "positive_ids": sorted(known), "references": sorted(anchors)})
    candidates = {key: (proteins[protein_index[key]][1], "candidate") for row in accepted for key in row["candidate_ids"]}
    return {"dataset": dataset, "input_sha256": {name: file_digest(root / name) for name in INPUT_FILES}}, candidates, refs, accepted


def freeze_public_inputs(dataset):
    root = STAGE / "R4" / dataset
    proteins, queries, pools, features = (read(root / name) for name in INPUT_FILES)
    by_split, sequences = seed_table(dataset)
    if dataset == "D04":
        with ZipFile(DATA / "D04_ESIBank_BRENDA_benchmark_tables.zip") as archive:
            reactions = [directed(row["reactions"]) for row in records(archive, "esi_brenda_reaction.csv")]
    crosswalk = reactzyme_crosswalk() if dataset == "D01" else None
    index = defaultdict(list)
    for split, _, group in PUBLIC[dataset](by_split):
        frozen_split = split
        if dataset == "D04":
            name, fold = split.split("/")
            frozen_split = f"esisplit_{name}_testing_datas_{fold}.csv"
        for target, (pool, positive) in group.items():
            if dataset == "D01":
                reaction = crosswalk.get(tuple(sorted(target.split("."))))
            elif dataset == "D04":
                reaction = reactions[int(target)]
            else:
                reaction = directed(target)
            if reaction:
                index[frozen_split, reaction].append((split, pool, positive, by_split[split][target]))
    keys = [key for key, _ in proteins]
    keyed_pools = [{keys[i] for i in pool} for pool in pools]
    accepted, chosen_pools, refs = [], set(), {}
    pairs = 0
    for i, row in enumerate(queries):
        if row["reaction"] not in features["row"]:
            continue
        pool = keyed_pools[row["pool"]]
        known = {keys[k] for k in row["positive"]}
        options = [(split, seeds) for split, candidates, gold, seeds in index[row["split"], row["reaction"]]
                   if pool == candidates and known - seeds and known - seeds == (gold & pool) - seeds]
        if len(options) != 1:
            continue
        split, seeds = options[0]
        refs.update({key: sequences[key] for key in seeds})
        chosen_pools.add(row["pool"])
        pairs += len(pool) - len(pool & seeds)
        accepted.append({"query_index": i, "query": row["query"], "split": row["split"], "pool": row["pool"],
                         "sequence_split": split, "positive_ids": sorted(known - seeds), "references": sorted(seeds)})
    selected = {i for pool in chosen_pools for i in pools[pool]}
    candidates = {proteins[i][0]: (proteins[i][1], "candidate") for i in selected}
    receipt = {"dataset": dataset, "input_sha256": {name: file_digest(root / name) for name in INPUT_FILES},
               "scored_pairs": pairs}
    print(dataset, len(accepted), "shared queries", pairs, "candidate pairs", flush=True)
    return receipt, candidates, refs, accepted


def sequence_hits(dataset, split=None):
    data = defaultdict(dict)
    path = ROOT / "runs/cpu_formal/R2" / dataset
    if split:
        path /= split.replace("/", "_")
    with (path / "hits.tsv").open(encoding="utf-8") as handle:
        for head, hit, value in csv.reader(handle, delimiter="\t"):
            data[head][hit] = max(float(value), data[head].get(hit, 0.0))
    return data


def collect_scores(keys, lookup, pool):
    scores = {}
    for key in keys:
        for candidate, value in lookup.get(key, {}).items():
            if candidate in pool:
                scores[candidate] = max(value, scores.get(candidate, 0.0))
    return scores


def prepare(datasets):
    if file_digest(PFAM) != CHECKSUM:
        raise ValueError("Pfam release checksum changed")
    if "B01" in datasets:
        prepare_continuous()
    inputs = [(freeze_public_inputs if dataset in PUBLIC else freeze_inputs)(dataset)
              for dataset in datasets if dataset != "B01"]
    if not inputs:
        return
    references = {key: value for _, _, refs, _ in inputs for key, value in refs.items()}
    if not references:
        raise ValueError("No shared assay queries with independently measured positives")
    families, profiles, _ = seed_profiles(references, 24 if any(key in PUBLIC for key in datasets) else 8)
    annotation = history() if set(datasets) - PUBLIC.keys() else None
    for receipt, candidates, refs, rows in inputs:
        dataset = receipt["dataset"]
        if not rows:
            print(f"{dataset} has no exact shared test scope", flush=True)
            continue
        seeds_to_hmms = {key: families.get(key, set()) for key in refs}
        selected = set().union(*seeds_to_hmms.values())
        targets, _ = digital(candidates)
        hmms = [profile for profile in profiles if decode(profile.accession) in selected]
        domain_hits = {decode(profile.accession): hits for profile, hits in included(hmms, targets, 8)} if hmms else {}
        if dataset in PUBLIC:
            write_public_scores(dataset, receipt, rows, seeds_to_hmms, domain_hits)
            continue
        output = STAGE / "R7" / dataset
        if dataset in (*HALOGENATION_PANELS, "A06", "A09", "A11", "A12"):
            settings = read(CONFIG)["sequence_thresholds"]
            seq_hits = search(output / "shared_mmseqs", refs, candidates, 4, settings)
            receipt["reference_source"] = {
                "A06": "historical same-product reference outside the evaluated sequences",
                "A09": "experimentally established alternative sugar donor on the same acceptor",
                "A11": "published SttH same-connectivity product, outside the evaluated sequences",
                "A12": "historical same-product reference outside the evaluated sequences",
            }.get(dataset, "experimentally established alternative bromination site on the same substrate")
        else:
            seq_hits = sequence_hits(dataset)
        accepted = []
        for row in rows:
            pool = set(row["candidate_ids"])
            first = scores_for("R0", row["reaction"], pool, annotation)
            second = scores_for("R1", row["reaction"], pool, annotation)
            if second is None:
                continue
            third = collect_scores(row["references"], seq_hits, pool)
            fourth = collect_scores(set().union(*(seeds_to_hmms[key] for key in row["references"])), domain_hits, pool)
            accepted.append({**row, "R0": first, "R1": second, "R2": third, "R3": fourth})
        if accepted:
            output.mkdir(parents=True, exist_ok=True)
            frozen = output / "shared_scope.json.gz"
            write(frozen, accepted)
            receipt.update(queries=len(accepted), scored_pairs=sum(len(row["candidate_ids"]) for row in accepted),
                           sha256=file_digest(frozen), method="four equal-weight groups R0, R1, R2/R3, R4")
            write(output / "shared_scope_receipt.json", receipt)
            print(json.dumps(receipt), flush=True)


def prepare_continuous():
    dataset = "B01"
    root = STAGE / "R4" / dataset
    proteins, queries, pools, features = (read(root / name) for name in INPUT_FILES)
    hits = sequence_hits(dataset)
    reference_fasta = ROOT / "runs/cpu_formal/R2/B01/references.fasta"
    refs = {line[1:] for line in reference_fasta.read_text(encoding="ascii").splitlines() if line.startswith(">")}
    active_indices = {i for pool in pools for i in pool if proteins[i][0] not in refs}
    candidates = {proteins[i][0]: (proteins[i][1], "candidate") for i in active_indices}
    reference = read(SOURCES / "K6PE87.json")
    families = {row["id"] for row in reference["uniProtKBCrossReferences"] if row["database"] == "Pfam"}
    targets, _ = digital(candidates)
    domain_hits = {decode(profile.accession): values for profile, values in
                   included(hmm_profiles(families | {"PF00657"}), targets, 6)}
    annotation = history()
    rows = []
    for i, row in enumerate(queries):
        if row["reaction"] not in features["row"]:
            continue
        pool = {proteins[j][0] for j in pools[row["pool"]] if j in active_indices}
        reaction = row["reaction"]
        reaction_scores = scores_for("R1", reaction, pool, annotation)
        if reaction_scores is None:
            continue
        activity = {proteins[int(j)][0]: value for j, value in row["activity"].items() if int(j) in active_indices}
        if activity.keys() != pool:
            raise ValueError("B01 activity records do not match the shared measurable candidate pool")
        rows.append({"query_index": i, "query": row["query"], "candidate_ids": sorted(pool), "activity": activity,
                     "R0": scores_for("R0", reaction, pool, annotation), "R1": reaction_scores,
                     "R2": collect_scores(refs, hits, pool), "R3": collect_scores(domain_hits, domain_hits, pool)})
    if len(rows) != len(queries):
        raise ValueError("B01 continuous activity reactions were not all prepared")
    output = STAGE / "R7" / dataset
    output.mkdir(parents=True, exist_ok=True)
    frozen = output / "shared_scope.json.gz"
    write(frozen, rows)
    receipt = {"dataset": dataset, "input_sha256": {name: file_digest(root / name) for name in INPUT_FILES},
               "queries": len(rows), "scored_pairs": sum(len(row["activity"]) for row in rows),
               "sha256": file_digest(frozen), "method": "four equal-weight groups; PpEST continuous MaxV"}
    write(output / "shared_scope_receipt.json", receipt)
    print(json.dumps(receipt), flush=True)


def write_public_scores(dataset, receipt, rows, families, domain_hits):
    output = STAGE / "R7" / dataset
    previous = read(output / "r0_r1_receipt.json")
    annotation_scores = output / "r0_r1_scores.jsonl.gz"
    if (file_digest(annotation_scores) != previous["score_sha256"] or
            any(receipt["input_sha256"][key] != value for key, value in previous["frozen_input_sha256"].items())):
        raise ValueError(f"{dataset} annotation scores use different frozen inputs")
    proteins, pools = (read(STAGE / "R4" / dataset / f"{name}.json.gz") for name in ("proteins", "pools"))
    keys = [key for key, _ in proteins]
    keyed_pools = [{keys[i] for i in pool} for pool in pools]
    query_rows = {row["query_index"]: row for row in rows}
    hits_by_split = {split: sequence_hits(dataset, split) for split in {row["sequence_split"] for row in rows}}
    frozen = output / "shared_scope.jsonl.gz"
    pending = frozen.with_name(frozen.name + ".tmp")
    accepted = 0
    pairs = 0
    with gzip.open(annotation_scores, "rt", encoding="utf-8") as source, gzip.open(
            pending, "wt", encoding="utf-8", compresslevel=3) as dest:
        for line in source:
            evidence = json.loads(line)
            row = query_rows.get(evidence["query_index"])
            if row is None or evidence["R1"] is None:
                continue
            row = row.copy()
            pool, refs = keyed_pools[row["pool"]], set(row["references"])
            for method in ("R0", "R1"):
                row[method] = {keys[int(i)]: value for i, value in evidence[method].items() if keys[int(i)] not in refs}
            row["R2"] = collect_scores(refs, hits_by_split[row["sequence_split"]], pool)
            row["R3"] = collect_scores(set().union(*(families[key] for key in refs)), domain_hits, pool)
            for method in ("R2", "R3"):
                for ref in refs:
                    row[method].pop(ref, None)
            dest.write(json.dumps(row, separators=(",", ":")) + "\n")
            accepted += 1
            pairs += len(pool) - len(pool & refs)
    if not accepted:
        raise ValueError(f"{dataset} has no shared directed queries with complete channel evidence")
    pending.replace(frozen)
    receipt.update(queries=accepted, scored_pairs=pairs, file=frozen.name, sha256=file_digest(frozen),
                   method="four equal-weight groups R0, R1, R2/R3, R4")
    write(output / "shared_scope_receipt.json", receipt)
    print(json.dumps(receipt), flush=True)


def shared_rows(path):
    if path.name.endswith(".jsonl.gz"):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                yield json.loads(line)
    else:
        yield from read(path)


def score(dataset):
    pending, finished = STAGE / "R7" / dataset, RESULTS / "R4" / dataset
    subset = False
    if dataset == "D03" and not (finished / "summary.json").is_file():
        finished = ROOT / "runs/cpu_supplemental/R4_fusion_subsets" / dataset
        subset = True
    if not (pending / "shared_scope_receipt.json").is_file() or not (finished / "summary.json").is_file():
        return False
    root = STAGE / "R4" / dataset
    receipt = read(pending / "shared_scope_receipt.json")
    contract = read(finished / "input_contract.json")
    frozen = pending / receipt.get("file", "shared_scope.json.gz")
    if file_digest(frozen) != receipt["sha256"]:
        raise ValueError(f"{dataset} fusion scores changed")
    if any(file_digest(root / name) != value for name, value in receipt["input_sha256"].items()):
        raise ValueError(f"{dataset} original EzHit inputs differ from frozen fusion inputs")
    if subset:
        root = STAGE / "R4/fusion_subsets" / dataset
        scope = read(root / "scope_contract.json")
        if (scope != {"shared_scope_sha256": receipt["sha256"], "original_inputs_sha256": receipt["input_sha256"]}
                or any(file_digest(root / name) != contract[name] for name in INPUT_FILES)):
            raise ValueError(f"{dataset} subset EzHit run differs from the frozen fusion scope")
    elif any(contract.get(name) != value for name, value in receipt["input_sha256"].items()):
        raise ValueError(f"{dataset} fusion inputs differ from the completed EzHit run")
    output = RESULTS / "R7" / dataset
    pair_scores = finished / "pair_scores.npy"
    fusion_inputs = {
        "shared_scope": receipt["sha256"],
        "ezhit_contract": file_digest(finished / "input_contract.json"),
        "ezhit_scores": file_digest(pair_scores),
        "rank_channels": file_digest(ROOT / "tools/rank_channels.py"),
        "runner": file_digest(Path(__file__)),
    }
    summary, per_query = output / "summary.json", output / "per_query.json"
    if summary.is_file() and per_query.is_file():
        previous = read(summary)
        if previous.get("fusion_inputs") == fusion_inputs and previous.get("per_query_sha256") == file_digest(per_query):
            print(f"{dataset} R7: reusing verified fusion scores", flush=True)
            return True
    proteins, queries, pools, features = (read(root / name) for name in INPUT_FILES)
    scores = np.load(pair_scores, mmap_mode="r", allow_pickle=False)
    indexed, offset = {}, 0
    for i, row in enumerate(queries):
        if row["reaction"] in features["row"]:
            pool = pools[row["pool"]]
            indexed[row["query_index"] if subset else i] = offset, pool
            offset += len(pool)
    if offset != len(scores):
        raise ValueError(f"{dataset} EzHit score array does not match the frozen pools")
    result = []
    for row in shared_rows(frozen):
        start, pool = indexed[row["query_index"]]
        allowed = (set(row["candidate_ids"]) if "candidate_ids" in row else
                   {proteins[key][0] for key in pool} - set(row["references"]))
        model = {proteins[key][0]: float(scores[start + position]) for position, key in enumerate(pool) if proteins[key][0] in allowed}
        if model.keys() != allowed:
            raise ValueError(f"{dataset} missing EzHit scores for the shared pool")
        channels = {method: row[method] for method in ("R0", "R1", "R2", "R3")}
        ranked = rank_candidates({**channels, "R4": model})
        if dataset == "B01":
            top = [row["activity"][entry["sequence_sha256"]] for entry in ranked[:10]]
            result.append({"substrate": row["query"], "measured": len(allowed), "retrieved_measured": len(ranked),
                           "top10_measured": len(top), "median_top10_mean_maxv": median(top)})
        else:
            values = {entry["sequence_sha256"]: entry["score"] for entry in ranked}
            result.append({"query": row["query"], "split": row["split"],
                           **rank_metrics(values, set(row["positive_ids"]), len(allowed))})
    output.mkdir(parents=True, exist_ok=True)
    metrics = ["reciprocal_rank", *(f"recall_at_{k}" for k in (10, 50, 100, 500))]
    report = ({"metrics": result, "scored_pairs": sum(row["measured"] for row in result)} if dataset == "B01" else
              {"scored_pairs": sum(row["candidate_pool"] for row in result),
               **{name: mean(row[name] for row in result) for name in metrics}})
    write(per_query, result)
    write(summary, {"method": "R7 four-group fusion", "dataset": dataset, "queries": len(result),
                    "protocol": "matched query, candidate and positive identities across channel evidence",
                    "ezhit_device": contract["device"], "ezhit_scope": "shared subset" if subset else "formal inputs",
                    "fusion_inputs": fusion_inputs, "per_query_sha256": file_digest(per_query), **report})
    print(dataset, len(result), "R7 queries scored", flush=True)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "score"))
    parser.add_argument("datasets", nargs="*")
    args = parser.parse_args()
    if set(args.datasets) - set(DATASETS):
        parser.error("Unknown shared-pool dataset")
    RDLogger.DisableLog("rdApp.*")
    if args.action == "prepare":
        prepare(args.datasets or DATASETS)
    else:
        from fcntl import LOCK_EX, flock

        results_root = RESULTS / "R7"
        results_root.mkdir(parents=True, exist_ok=True)
        for dataset in args.datasets or DATASETS:
            with (results_root / f".{dataset}.lock").open("a", encoding="utf-8") as lock:
                flock(lock, LOCK_EX)
                score(dataset)


if __name__ == "__main__":
    main()
