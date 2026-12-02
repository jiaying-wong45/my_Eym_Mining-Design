"""Measure cohort selection effects before any compatibility model is fitted."""

import json
import random
import re
from collections import Counter, defaultdict

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from ..models import ALPHABET
from ..sources import RAW, ROOT, digest
from .audit import LICENSE, require
from .dataset import EC, identifier, sequence_id
from .inputs import read_json, rows
from .prepare import POOL_SIZE_PER_STRATUM
from .training_data import DATA, write_csv

STRATA = ("same_ec_class", "other_or_unassigned_ec_class")


def describe(values):
    values = np.asarray(list(values), dtype=float)
    if not len(values):
        return None
    return {name: float(number) for name, number in zip(
        ("min", "p10", "median", "p90", "max", "mean"),
        (*np.quantile(values, (0, .10, .50, .90, 1)), values.mean()), strict=True)}


def frozen_metadata(sequence_ids, universe):
    source = read_json(DATA / "source_manifest.json")["inputs"]
    seen_sources = {}
    protein_ec, organism = defaultdict(set), defaultdict(set)
    reviewed = set()
    for name, provenance in source["uniprot_local"].items():
        path = RAW / name
        require(digest(path) == provenance["sha256"], f"Frozen UniProt snapshot changed: {name}")
        seen_sources[path.relative_to(ROOT).as_posix()] = provenance["sha256"]
        document = read_json(path)
        for entry in document.get("results", [document]):
            sequence = entry.get("sequence", {}).get("value")
            if not sequence:
                continue
            sid = sequence_id(sequence)
            if sid not in sequence_ids and sid not in universe:
                continue
            taxon = entry.get("organism", {})
            if taxon.get("taxonId"):
                organism[sid].add(str(taxon["taxonId"]))
            if "Swiss-Prot" in entry.get("entryType", ""):
                reviewed.add(sid)
            for comment in entry.get("comments", ()):
                if comment.get("commentType") == "CATALYTIC ACTIVITY":
                    protein_ec[sid].update(EC.findall(comment.get("reaction", {}).get("ecNumber", "")))
    require(universe <= reviewed and all(protein_ec[sid] for sid in universe),
            "Frozen UNIPROT universe metadata is incomplete")
    # Frozen family cross-references come from the hashed protein table. Only
    # exact-sequence JSON records with an explicit taxon ID supply species counts.
    return protein_ec, organism, seen_sources


def sampling_audit(train, reactions, universe_info, protein_ec, out):
    universe = set(universe_info["sequence_ids"])
    by_class = defaultdict(set)
    for sid in universe:
        for ec in protein_ec[sid]:
            by_class[ec[0]].add(sid)
    pool_info = {}
    before, after = Counter(), Counter()
    for pool in rows(DATA / "candidate_pools.csv"):
        rid, pid = pool["reaction_id"], pool["pool_id"]
        if rid not in reactions or pool["license_state"] != LICENSE:
            continue
        classes = {ec[0] for ec in json.loads(reactions[rid]["ec"])}
        same = set().union(*(by_class[c] for c in classes))
        rng = random.Random(int(rid, 16))
        selection = []
        for group, stratum in zip((same, universe - same), STRATA, strict=True):
            count = min(len(group), POOL_SIZE_PER_STRATUM)
            selection.extend([[sid, stratum] for sid in rng.sample(sorted(group), count)])
            pool_info[pid, stratum] = (len(group), count)
            before[stratum] += count
        require(selection == json.loads(pool["selection"])
                and pid == identifier(universe_info["universe_id"], rid, selection), "Could not replay frozen pool")
    for row in rows(DATA / "U.csv"):
        if row["reaction_id"] in reactions:
            after[row["stratum"]] += 1
    train_unknown = {m["pair_id"] for m in train.members if m["label"] == "U"}
    samples = []
    for row in rows(DATA / "U.csv"):
        if row["pair_id"] not in train_unknown:
            continue
        n, k = pool_info[row["pool_id"], row["stratum"]]
        samples.append({k: row[k] for k in ("pair_id", "reaction_id", "pool_id", "stratum")} | {
            "eligible_before_evidence": n, "drawn_before_evidence": k, "inclusion_probability_before_evidence": k / n,
            "inverse_draw_probability": n / k})
    require(len(samples) == len(train_unknown), "Missing sampling lineage")
    write_csv(out / "train_u_sampling.csv", tuple(samples[0]), samples)
    weights = np.array([r["inverse_draw_probability"] for r in samples])
    strata = Counter(r["stratum"] for r in samples)
    weighted = {s: float(weights[[r["stratum"] == s for r in samples]].sum() / weights.sum()) for s in STRATA}
    return {"verified_rosters": len(pool_info) // len(STRATA), "universe_size": len(universe),
            "before_evidence_filter_across_train_reactions": dict(before),
            "after_evidence_filter_all_folds_metadata_only": dict(after),
            "train_u_counts": dict(strata), "train_u_ipw_strata_share": weighted,
            "probability": describe(1 / weights), "inverse_weight_effective_sample_size": float(weights.sum() ** 2 / (weights @ weights)),
            "training_weighted": False,
            "reason": "Reweighting addresses the initial EC draw only. Evidence exclusions and cohort assembly also affect selection."}


def diagnose(train, out, seed):
    universe = read_json(DATA / "candidate_universe.json")
    sequence_ids = train.ids["sequence_id"]
    protein_ec, organism, hashes = frozen_metadata(sequence_ids, set(universe["sequence_ids"]))
    proteins = {r["sequence_id"]: r for r in rows(DATA / "proteins.csv") if r["sequence_id"] in sequence_ids}
    reactions = {r["reaction_id"]: r for r in rows(DATA / "reactions.csv") if r["reaction_id"] in train.ids["reaction_id"]}
    require(all(re.fullmatch("[ACDEFGHIKLMNPQRSTVWYXBZUOJ]+", p["sequence"]) for p in proteins.values()),
            "Unexpected sequence character")
    profiles, source_rows = {}, {}
    for label in ("P", "U"):
        records = [r for r in train.members if r["label"] == label]
        unique = {r["sequence_id"]: r["sequence_group40"] for r in records}
        indexes = np.array([sequence_ids[sid] for sid in unique])
        aa = train.sequence[indexes, 1:21].astype(float)
        taxa = [next(iter(organism[sid])) for sid in unique if len(organism[sid]) == 1]
        groups = {key: Counter(family for sid in unique for family in json.loads(proteins[sid][key]))
                  for key in ("pfam_ids", "interpro_ids")}
        profiles[label] = {
            "unique_sequences": len(unique), "pairs": len(records),
            "sequence_length": describe(len(proteins[sid]["sequence"]) for sid in unique),
            "pair_weighted_sequence_length": describe(len(proteins[r["sequence_id"]]["sequence"]) for r in records),
            "amino_acid_composition_mean": dict(zip(ALPHABET, aa.mean(0).tolist(), strict=True)),
            "family_counts": groups,
            "family_mapped": {key: sum(bool(json.loads(proteins[sid][key])) for sid in unique) for key in groups},
            "reaction_ec_class_counts_by_pair": Counter(
                ec_class for row in records for ec_class in (
                    {ec[0] for ec in json.loads(reactions[row["reaction_id"]]["ec"])} or {"unmapped"})),
            "candidate_protein_ec_class_counts_by_sequence": Counter(
                ec_class for sid in unique for ec_class in ({ec[0] for ec in protein_ec[sid]} or {"unmapped"})),
            "exact_sequence_taxon_id_counts": Counter(taxa), "taxon_resolved_count": len(taxa),
            "taxon_ambiguous_count": sum(len(organism[sid]) > 1 for sid in unique)}
        source_rows[label] = unique
    scope_rows = [(sid, group, label == "P") for label, cohort in source_rows.items() for sid, group in cohort.items()]
    features = train.sequence[[sequence_ids[sid] for sid, _, _ in scope_rows]]
    labels = np.array([label for _, _, label in scope_rows])
    groups = np.array([group for _, group, _ in scope_rows])
    cv = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    cv_scores = []
    for fit, verify in cv.split(features, labels, groups):
        require(not (set(groups[fit]) & set(groups[verify])), "Diagnostic group overlap")
        model = make_pipeline(StandardScaler(), LogisticRegression(class_weight="balanced", max_iter=1000, random_state=seed))
        model.fit(features[fit], labels[fit])
        cv_scores.append({"n_sequences_labelled_by_source": len(verify),
                          "source_auroc": float(roc_auc_score(labels[verify], model.decision_function(features[verify]))),
                          "source_balanced_accuracy": float(balanced_accuracy_score(labels[verify], model.predict(features[verify])))})
    return {"split": "train", "profiles": profiles, "diagnostic_source_snapshot_hashes": hashes,
            "shared_P_U_sequences": len(source_rows["P"].keys() & source_rows["U"].keys()),
            "source_separability": {"folds": cv_scores, "mean_source_auroc": float(np.mean([x["source_auroc"] for x in cv_scores])),
                                    "features": "69 sequence features only", "meaning": "Dataset origin P versus U; no catalytic label for U."},
            "sampling": sampling_audit(train, reactions, universe, protein_ec, out)}
