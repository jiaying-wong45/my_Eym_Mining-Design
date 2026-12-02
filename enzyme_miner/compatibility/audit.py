"""Audit the licensed P/U inputs and materialize proposal-only evaluation splits."""

import argparse
import json
import random
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from ..sources import ROOT, digest
from .dataset import identifier, sequence_id
from .feature_probe import check_features
from .inputs import read_json, rows
from .prepare import write_records

FOLDS = ("train", "validation", "test")
RATIOS = dict(zip(FOLDS, (0.70, 0.15, 0.15)))
SEED = 20261201
LICENSE = "cleared_with_attribution"


def require(valid, message):
    if not valid:
        raise ValueError(message)


def stats(values):
    values = list(values)
    return {"min": min(values), "median": median(values), "max": max(values)} if values else None


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False), encoding="utf-8")


def keyed(records, field):
    index = {row[field]: row for row in records}
    require(len(index) == len(records), f"Duplicate {field}")
    return index


def load_inputs(root):
    manifests = read_json(root / "sha256.json") | read_json(root / "cluster_sha256.json")
    names = ("P.csv", "P_measurements.csv", "U.csv", "proteins.csv", "reactions.csv", "candidate_pools.csv",
             "candidate_universe.json", "protein_clusters40.csv", "A.csv", "N.csv")
    data = {}
    for name in names:
        path = (root / name).resolve()
        require(path.parent == root and digest(path) == manifests[name], f"Invalid licensed input: {name}")
        data[name] = read_json(path) if name.endswith(".json") else list(rows(path))
    return data, {name: manifests[name] for name in names}


def connected_components(keys):
    parent = {key: key for key in keys}

    def representative(key):
        while parent[key] != key:
            parent[key] = parent[parent[key]]
            key = parent[key]
        return key

    owner = {}
    for key, constraints in sorted(keys.items()):
        for constraint in sorted(constraints):
            left, right = sorted((representative(key), representative(owner.setdefault(constraint, key))))
            parent[right] = left
    return {key: representative(key) for key in keys}


@lru_cache(maxsize=None)
def folded_structure(smiles):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError("Reaction grouping requires valid standardized molecules")
    # Group conservatively for partitioning. Keep the original charged stereoisomer for features.
    molecule = rdMolStandardize.ChargeParent(molecule)
    molecule = rdMolStandardize.TautomerParent(molecule)
    return Chem.MolToSmiles(molecule, isomericSmiles=False)


def chemistry_constraints(reactions):
    keys, classes = {}, {}
    for rid, row in reactions.items():
        sides = tuple(tuple(sorted(folded_structure(s) for s in row[field].split(".") if s != "[H+]"))
                      for field in ("canonical_reactants", "canonical_products"))
        masters = json.loads(row["rhea_same_layout"]) + json.loads(row["rhea_reverse_layout"])
        keys[rid] = {"structure:" + identifier(*sorted(sides)), *(f"rhea:{master}" for master in masters)}
        classes[rid] = {"ec:" + ".".join(ec.split(".")[:2]) for ec in json.loads(row["ec"])}
    return connected_components(keys), classes


def assign_groups(groups, positive_counts, protocol):
    total = sum(positive_counts.values())
    assigned, counts = {}, Counter()
    for group in sorted(set(groups), key=lambda g: (-positive_counts[g], identifier(SEED, protocol, g))):
        if positive_counts[group]:
            fold = max(FOLDS, key=lambda f: RATIOS[f] * total - counts[f])
        else:
            draw = random.Random(identifier(SEED, protocol, group)).random()
            fold = "train" if draw < 0.70 else "validation" if draw < 0.85 else "test"
        assigned[group] = fold
        counts[fold] += positive_counts[group]
    return assigned


def make_split(protocol, pairs, clusters, families, aliases, types):
    if protocol == "sequence_cluster":
        groups = clusters
    elif protocol == "family":
        groups = connected_components({sid: {clusters[sid], *family} for sid, family in families.items() if family})
    else:
        groups = connected_components({rid: {aliases[rid], *tokens} for rid, tokens in types.items() if tokens})
    field = "reaction_id" if protocol == "reaction_type" else "sequence_id"
    counts = Counter(groups[pair[field]] for pair in pairs if pair["label"] == "P" and pair[field] in groups)
    group_folds = assign_groups(groups.values(), counts, protocol)
    protein_folds = {}
    if protocol == "reaction_type":
        # Reserve clusters with test positives first, then validation. Purge conflicting assignments.
        for fold in reversed(FOLDS):
            for pair in pairs:
                if pair["label"] == "P" and group_folds.get(groups.get(pair[field])) == fold:
                    protein_folds.setdefault(clusters[pair["sequence_id"]], fold)
        remaining = set(clusters.values()) - protein_folds.keys()
        protein_folds.update(assign_groups(remaining, Counter(), protocol))
    for pair in pairs:
        preferred = group_folds.get(groups.get(pair[field]))
        cluster = clusters[pair["sequence_id"]]
        reason = ""
        if preferred is None:
            reason = "family_unmapped" if protocol == "family" else "reaction_type_unmapped"
        elif protocol == "reaction_type" and preferred != protein_folds[cluster]:
            reason = "sequence_cluster_conflicts_with_reaction_fold"
        yield {"pair_id": pair["pair_id"], "label": pair["label"], "sequence_id": pair["sequence_id"],
               "reaction_id": pair["reaction_id"], "fold": "excluded" if reason else preferred,
               "exclusion_reason": reason, "sequence_group40": cluster, "axis_group": groups.get(pair[field], "")}


def leakage_checks(split, families, aliases, types, measurements, protocol):
    group_sets = {fold: defaultdict(set) for fold in FOLDS}
    for row in split:
        if row["fold"] == "excluded":
            continue
        keys = group_sets[row["fold"]]
        for name in ("pair_id", "sequence_id", "sequence_group40", "axis_group", "reaction_id"):
            keys[name].add(row[name])
        keys["reaction_alias"].add(aliases[row["reaction_id"]])
        keys["experimental_record"].update(measurements[row["pair_id"]])
        keys["family_accession"].update(families[row["sequence_id"]])
        keys["reaction_type"].update(types[row["reaction_id"]])
    fields = ["pair_id", "sequence_id", "sequence_group40", "axis_group", "experimental_record"]
    if protocol == "family":
        fields.append("family_accession")
    if protocol == "reaction_type":
        fields.extend(["reaction_id", "reaction_alias", "reaction_type"])
    counts = {}
    for i, first in enumerate(FOLDS):
        for second in FOLDS[i + 1:]:
            counts[f"{first}/{second}"] = {field: len(group_sets[first][field] & group_sets[second][field]) for field in fields}
    require(not any(n for comparison in counts.values() for n in comparison.values()), f"Split leakage in {protocol}: {counts}")
    return counts


def evaluate_pool(split, rosters, universe):
    by_reaction = defaultdict(list)
    for row in split:
        if row["fold"] == "test":
            by_reaction[row["reaction_id"]].append(row)
    candidates, extensions, summary = [], [], []
    for rid, pool in sorted(by_reaction.items()):
        p_count = sum(row["label"] == "P" for row in pool)
        if not p_count:
            continue
        roster = rosters[rid]
        summary.append({"reaction_id": rid, "positive_count": p_count, "unknown_count": len(pool) - p_count,
                        "size": len(pool)})
        require(len(pool) == len({row["sequence_id"] for row in pool}), "Duplicate sequence in a retrieval pool")
        for row in pool:
            sid = row["sequence_id"]
            record = {**row, "in_original_universe": sid in universe, "in_original_roster": sid in roster,
                      "candidate_source": "reinserted_test_positive" if row["label"] == "P" else "frozen_unknown_test_fold"}
            if row["label"] == "U":
                require(sid in roster, "Unknown candidate is outside its frozen roster")
            elif sid not in universe:
                extensions.append(record)
            candidates.append(record)
    require(sum(row["label"] == "P" for row in candidates) == sum(row["fold"] == "test" and row["label"] == "P" for row in split),
            "A held-out positive was not restored to a retrieval pool")
    return candidates, extensions, summary


def run(root, out):
    data, checksums = load_inputs(root)
    positives, unknown = data["P.csv"], data["U.csv"]
    pair_index = keyed(positives + unknown, "pair_id")
    pairs = list(pair_index.values())
    proteins = keyed(data["proteins.csv"], "sequence_id")
    reactions = keyed(data["reactions.csv"], "reaction_id")
    sequences = {pair["sequence_id"] for pair in pairs}
    rxn_ids = {pair["reaction_id"] for pair in pairs}
    cluster_rows = keyed(data["protein_clusters40.csv"], "sequence_id")
    require(cluster_rows.keys() == proteins.keys(), "A cluster record lacks an approved sequence or vice versa")
    require(all(proteins[sid]["sequence_license_source_id"] == "uniprot" and sequence_id(proteins[sid]["sequence"]) == sid
                for sid in cluster_rows), "A cluster input does not have an eligible exact sequence")
    require(all(row["label"] == "P" and row["license_state"] == LICENSE for row in positives), "Ineligible P")
    require(all(row["label"] == "U" and row["license_state"] == LICENSE and row["train_permission"].startswith("allowed_as_unlabeled")
                for row in unknown), "Ineligible U")
    require(all(reactions[rid]["license_state"] == LICENSE for rid in rxn_ids), "Ineligible reaction")
    require(not data["N.csv"] and all(row["label"] == "A" for row in data["A.csv"]), "Unexpected annotation or negative label")
    measurements = defaultdict(set)
    for row in data["P_measurements.csv"]:
        pair = pair_index[row["pair_id"]]
        require(pair["label"] == "P" and row["license_state"] == LICENSE and row["train_permission"] == "allowed_with_attribution"
                and all(pair[field] == row[field] for field in ("sequence_id", "reaction_id")), "Ineligible experimental record")
        measurements[row["pair_id"]].add(row["exact_duplicate_of"] or row["record_id"])
        if row["paper_or_original_assay"]:
            measurements[row["pair_id"]].add("assay:" + row["paper_or_original_assay"])
    require(all(measurements[row["pair_id"]] for row in positives), "An experimental positive is missing its source row")
    universe = set(data["candidate_universe.json"]["sequence_ids"])
    rosters = {row["reaction_id"]: dict(json.loads(row["selection"])) for row in data["candidate_pools.csv"]}
    require(all(row["sequence_id"] in rosters[row["reaction_id"]] for row in unknown), "An unknown pair lacks frozen pool membership")

    # Quarantine files are read here solely to compare IDs. Split and feature inputs are drawn from the allowlist above.
    held_p = list(rows(root / "quarantine" / "P.csv"))
    held_proteins = {row["sequence_id"] for row in rows(root / "quarantine" / "proteins.csv")}
    held_reactions = {row["reaction_id"] for row in rows(root / "quarantine" / "reactions.csv")}
    held_pair_overlap = sum(row["pair_id"] in pair_index for row in held_p)
    held_pair_overlap += sum(row["pair_id"] in pair_index for row in rows(root / "quarantine" / "U.csv"))
    held_measurements = {row["record_id"] for row in rows(root / "quarantine" / "P_measurements.csv")}
    held_record_overlap = sum(row["record_id"] in held_measurements for row in data["P_measurements.csv"])
    require(not (sequences & held_proteins or rxn_ids & held_reactions or held_pair_overlap or held_record_overlap),
            "An isolated-only key or row appeared in the training inputs")
    all_positive_sequences = {row["sequence_id"] for row in positives + held_p}
    held_sequences = {row["sequence_id"] for row in held_p}
    clusters = {sid: cluster_rows[sid]["split_group40_id"] for sid in sequences}
    families = {sid: set(json.loads(proteins[sid]["pfam_ids"]) + json.loads(proteins[sid]["interpro_ids"])) for sid in sequences}
    aliases, types = chemistry_constraints(reactions)
    p_count = Counter(row["reaction_id"] for row in positives)
    u_count = Counter(row["reaction_id"] for row in unknown)
    p_sequences = {row["sequence_id"] for row in positives}
    u_sequences = {row["sequence_id"] for row in unknown}
    mapped_proteins = sum(row["family_mapping_status"] == "exact_sequence" for row in proteins.values())
    coverage = [{"reaction_id": rid, "P_count": p_count[rid], "U_count": u_count[rid],
                 "original_pool_size": len(rosters[rid]), "reaction_alias_group": aliases[rid], "ec_subclasses": types[rid]}
                for rid in sorted(rxn_ids)]
    write_records(out / "reaction_coverage.csv", tuple(coverage[0]), coverage)
    dump(out / "feature_input_scope.json", {"verified_input_hashes": checksums,
         "feature_source_hashes": {name: checksums[name] for name in ("proteins.csv", "reactions.csv")},
         "training_membership_sources": ["P.csv", "U.csv"], "sequence_ids": sorted(sequences),
         "reaction_ids": sorted(rxn_ids), "training_pair_labels": ["P", "U"], "raw_features_materialized": False})

    report = {"file_scope": {"P.csv": len(positives), "U.csv": len(unknown), "quarantine/P.csv": len(held_p),
              "all_P_pairs": len({row["pair_id"] for row in positives + held_p}), "all_P_sequences": len(all_positive_sequences),
              "P_sequences": len(p_sequences), "U_sequences": len(u_sequences), "P_and_U_shared_sequences": len(p_sequences & u_sequences),
              "feature_scope_sequences": len(sequences), "proteins.csv": len(proteins), "top_level_mapped_proteins": mapped_proteins,
              "protein_clusters40.csv": len(cluster_rows), "authorized_split_groups": len({row["split_group40_id"] for row in cluster_rows.values()}),
              "active_split_groups": len(set(clusters.values())), "raw_author_cluster_ids_used_only_for_grouping": True},
              "license_audit": {"quarantine_only_protein_overlap": len(sequences & held_proteins),
                  "quarantine_reaction_overlap": len(rxn_ids & held_reactions), "quarantine_pair_overlap": held_pair_overlap,
                  "quarantine_measurement_overlap": held_record_overlap,
                  "authorized_sequence_ids_also_present_in_held_P_records": len(sequences & held_sequences),
                  "primary_assay_id_missing": sum(not row["paper_or_original_assay"] for row in data["P_measurements.csv"])},
              "coverage": {"P_reactions": len(p_count), "U_reactions": len(u_count), "shared": len(p_count.keys() & u_count.keys()),
                  "P_only": len(p_count.keys() - u_count.keys()), "U_only": len(u_count.keys() - p_count.keys()),
                  "P_distribution_including_zero": dict(sorted(Counter(row["P_count"] for row in coverage).items())),
                  "U_distribution_including_zero": dict(sorted(Counter(row["U_count"] for row in coverage).items())),
                  "frozen_pool_size": stats(row["original_pool_size"] for row in coverage),
                  "unknown_pool_size": stats(row["U_count"] for row in coverage),
                  "P_outside_universe_pairs": sum(row["sequence_id"] not in universe for row in positives),
                  "P_outside_universe_sequences": len(p_sequences - universe)}}
    report["splits"] = {}
    for protocol in ("sequence_cluster", "family", "reaction_type"):
        destination = out / protocol
        destination.mkdir()
        split = list(make_split(protocol, pairs, clusters, families, aliases, types))
        require(len(split) == len(pairs), "A P/U row is unaccounted for")
        checked = leakage_checks(split, families, aliases, types, measurements, protocol)
        candidates, extensions, per_reaction = evaluate_pool(split, rosters, universe)
        counts = {fold: dict(Counter(row["label"] for row in split if row["fold"] == fold)) for fold in (*FOLDS, "excluded")}
        fold_ids = {fold: {name: sorted({row[name] for row in split if row["fold"] == fold})
                         for name in ("sequence_id", "reaction_id", "sequence_group40")} for fold in FOLDS}
        write_records(destination / "members.csv", tuple(split[0]), split)
        write_records(destination / "test_candidates.csv", tuple(candidates[0]), candidates)
        write_records(destination / "positive_extensions.csv", tuple(candidates[0]), extensions)
        write_records(destination / "test_pool_sizes.csv", tuple(per_reaction[0]), per_reaction)
        dump(destination / "feature_keys_by_fold.json", fold_ids)
        report["splits"][protocol] = {"counts": counts, "leakage": checked, "test_reactions": len(per_reaction),
             "scope_counts": {fold: {name: len(values) for name, values in keys.items()} for fold, keys in fold_ids.items()},
             "test_pool_size": stats(row["size"] for row in per_reaction),
             "test_pools_without_U": sum(not row["unknown_count"] for row in per_reaction),
             "test_pools_size_at_least_10": sum(row["size"] >= 10 for row in per_reaction),
             "external_test_positives": len(extensions), "external_test_positive_sequences": len({row["sequence_id"] for row in extensions}),
             "excluded_reasons": dict(Counter(row["exclusion_reason"] for row in split if row["exclusion_reason"]))}
    dump(out / "audit.json", report)
    dump(out / "model_b_feature_checks.json", check_features())
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT / "results" / "compatibility_stage2")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "compatibility_stage3_review")
    args = parser.parse_args()
    destination = args.out.resolve()
    if destination.exists():
        parser.error(f"Choose a fresh output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent, prefix=".compat-audit-") as temp:
        staging = Path(temp) / "review"
        staging.mkdir()
        report = run(args.source.resolve(), staging)
        staging.rename(destination)
    print(json.dumps({name: split["counts"] for name, split in report["splits"].items()}, indent=2))


if __name__ == "__main__":
    main()
