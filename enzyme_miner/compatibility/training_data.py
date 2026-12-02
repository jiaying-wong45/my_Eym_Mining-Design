"""Verify the frozen cohort and expose only fold-authorized feature inputs."""

import csv
import itertools
import json
from collections import Counter, defaultdict

import numpy as np

from ..models import feature_matrix
from ..sources import ROOT, digest
from .audit import FOLDS, LICENSE, keyed, require
from .dataset import identifier, sequence_id
from .feature_probe import FP_SIZE, reaction_blocks
from .inputs import read_json, rows

RESULTS = ROOT / "results"
DATA = RESULTS / "compatibility_stage2"
REVIEW = RESULTS / "compatibility_stage3_review"
PROTOCOLS = ("sequence_cluster", "family", "reaction_type")
KEY_FIELDS = ("pair_id", "label", "sequence_id", "reaction_id")
SCOPE_FIELDS = ("sequence_id", "reaction_id", "sequence_group40")
MANIFESTS = {
    DATA / "sha256.json": "9cbd07e913c5b13dd8785b268c2cd9bb8938db4ea57af8f1abc94cfa6f7c777e",
    DATA / "cluster_sha256.json": "a2d5296cdb9fb6a61ba13195275fc4dee9d6272c9bbcfdce28d251434549c388",
    REVIEW / "sha256.json": "c057ded671e858a883351b915e57dca74031997e530159d9111605d32ffdf7c1",
}
REACTION_DIM = FP_SIZE * 4 + 5


def write_csv(path, fields, records):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(records)


def verify_frozen():
    hashes = {}
    for manifest, expected in MANIFESTS.items():
        actual = digest(manifest)
        require(actual == expected, f"Frozen manifest changed: {manifest}")
        hashes[manifest.relative_to(ROOT).as_posix()] = actual
        for name, checksum in read_json(manifest).items():
            path = (manifest.parent / name).resolve()
            require(path.is_relative_to(manifest.parent) and digest(path) == checksum, f"Frozen input changed: {path}")
            hashes[path.relative_to(ROOT).as_posix()] = checksum
    scope = read_json(REVIEW / "feature_input_scope.json")
    for name, checksum in scope["verified_input_hashes"].items():
        require(hashes[(DATA / name).relative_to(ROOT).as_posix()] == checksum, f"Conflicting scope hash: {name}")
    require({name: scope["verified_input_hashes"][name] for name in ("proteins.csv", "reactions.csv")}
            == scope["feature_source_hashes"], "Conflicting feature source hashes")
    return hashes


def protected_files():
    files = [ROOT / name for name in ("app.py", "combination_view.py", "page_scrollbars.py",
                                      "enzyme_miner/models.py")]
    for name in ("kcat", "tm", "solubility"):
        files.extend(sorted(path for path in (RESULTS / "models" / name).rglob("*") if path.is_file()))
    require(all(RESULTS / "models" / name / "model.joblib" in files for name in ("kcat", "tm", "solubility")),
            "A protected model is missing")
    return {path.relative_to(ROOT).as_posix(): digest(path) for path in files}


def audit_cohort():
    positives, unknown = [list(rows(DATA / name)) for name in ("P.csv", "U.csv")]
    pair_index = keyed(positives + unknown, "pair_id")
    for label, records in (("P", positives), ("U", unknown)):
        require(all(row["label"] == label and row["license_state"] == LICENSE
                    and row["pair_id"] == identifier(row["sequence_id"], row["reaction_id"]) for row in records),
                f"Invalid frozen {label} pairing")
    require(all(row["train_permission"] == "allowed_as_unlabeled_with_attribution" for row in unknown),
            "U includes an unauthorized pair")
    scope = read_json(REVIEW / "feature_input_scope.json")
    for name in ("sequence", "reaction"):
        require({r[f"{name}_id"] for r in pair_index.values()} == set(scope[f"{name}_ids"]), f"Unexpected {name} scope")
    cluster_map = {r["sequence_id"]: r["split_group40_id"] for r in rows(DATA / "protein_clusters40.csv")}
    assay_ids = defaultdict(set)
    assay_unknown = 0
    for row in rows(DATA / "P_measurements.csv"):
        require(row["pair_id"] in pair_index and pair_index[row["pair_id"]]["label"] == "P"
                and row["license_state"] == LICENSE and row["train_permission"].startswith("allowed")
                and all(row[k] == pair_index[row["pair_id"]][k] for k in ("reaction_id", "sequence_id")),
                "Unlicensed or inconsistent measurement")
        assay_ids[row["pair_id"]].add(row["record_id"])
        if row["exact_duplicate_of"]:
            assay_ids[row["pair_id"]].add(row["exact_duplicate_of"])
        if row["paper_or_original_assay"]:
            assay_ids[row["pair_id"]].add("assay:" + row["paper_or_original_assay"])
        else:
            assay_unknown += 1
    require(set(assay_ids) == {r["pair_id"] for r in positives}, "P pair lacks an authorized measurement")
    family = {r["sequence_id"]: set(json.loads(r["pfam_ids"]) + json.loads(r["interpro_ids"]))
              for r in rows(DATA / "proteins.csv") if r["sequence_id"] in cluster_map}
    aliases = {r["reaction_id"]: (r["reaction_alias_group"], json.loads(r["ec_subclasses"]))
               for r in rows(REVIEW / "reaction_coverage.csv")}
    universe = set(read_json(DATA / "candidate_universe.json")["sequence_ids"])
    pools = {r["pool_id"]: (r["reaction_id"], dict(json.loads(r["selection"])))
             for r in rows(DATA / "candidate_pools.csv") if r["license_state"] == LICENSE}
    rosters = {rid: roster for rid, roster in pools.values()}
    for row in unknown:
        rid, roster = pools[row["pool_id"]]
        require(rid == row["reaction_id"] and roster.get(row["sequence_id"]) == row["stratum"],
                "U lies outside the frozen roster")
    checks = {}
    for protocol in PROTOCOLS:
        directory = REVIEW / protocol
        members = keyed(list(rows(directory / "members.csv")), "pair_id")
        require(members.keys() == pair_index.keys(), f"Incomplete membership in {protocol}")
        folds = defaultdict(list)
        for pair_id, row in members.items():
            require(all(row[k] == pair_index[pair_id][k] for k in KEY_FIELDS)
                    and row["sequence_group40"] == cluster_map[row["sequence_id"]]
                    and row["fold"] in (*FOLDS, "excluded"), f"Unexpected membership in {protocol}")
            folds[row["fold"]].append(row)
        fold_keys = read_json(directory / "feature_keys_by_fold.json")
        groups = {fold: defaultdict(set) for fold in FOLDS}
        for fold in FOLDS:
            require(set(fold_keys[fold]) == set(SCOPE_FIELDS), f"Bad feature keys in {protocol}/{fold}")
            for field in SCOPE_FIELDS:
                require(sorted({r[field] for r in folds[fold]}) == fold_keys[fold][field],
                        f"Feature scope mismatch in {protocol}/{fold}/{field}")
            for row in folds[fold]:
                sid, rid, pid = (row[k] for k in ("sequence_id", "reaction_id", "pair_id"))
                for name in ("pair_id", "sequence_id", "sequence_group40", "axis_group"):
                    groups[fold][name].add(row[name])
                groups[fold]["experimental_record"].update(assay_ids.get(pid, ()))
                if protocol == "family":
                    require(family[sid], "A family holdout member lacks a family")
                    groups[fold]["family"].update(family[sid])
                if protocol == "reaction_type":
                    alias, types = aliases[rid]
                    require(alias and types, "A reaction holdout member lacks a reaction group")
                    groups[fold]["reaction_type"].update(types)
                    groups[fold]["reaction_alias"].add(alias)
                    groups[fold]["reaction_id"].add(rid)
        overlap = {f"{a}/{b}": {k: len(groups[a][k] & groups[b][k]) for k in groups[a]}
                   for a, b in itertools.combinations(FOLDS, 2)}
        require(not any(n for fields in overlap.values() for n in fields.values()), f"Data leakage in {protocol}: {overlap}")
        candidates = keyed(list(rows(directory / "test_candidates.csv")), "pair_id")
        extensions = keyed(list(rows(directory / "positive_extensions.csv")), "pair_id")
        test_reactions = {r["reaction_id"] for r in folds["test"] if r["label"] == "P"}
        require(candidates.keys() == {r["pair_id"] for r in folds["test"] if r["reaction_id"] in test_reactions},
                f"Test roster mismatch in {protocol}")
        require(extensions.keys() == {pid for pid, r in candidates.items()
                                      if r["label"] == "P" and r["sequence_id"] not in universe},
                f"Test extension mismatch in {protocol}")
        counts = defaultdict(Counter)
        for pid, row in candidates.items():
            base = members[pid]
            require(all(row[key] == base[key] for key in base), f"Altered test member in {protocol}")
            require(row["in_original_universe"] == str(row["sequence_id"] in universe), "Incorrect universe flag")
            require(row["in_original_roster"] == str(row["sequence_id"] in rosters[row["reaction_id"]]),
                    "Incorrect roster flag")
            require(row["candidate_source"] ==
                    ("frozen_unknown_test_fold" if row["label"] == "U" else "reinserted_test_positive"),
                    "Incorrect candidate source")
            if pid in extensions:
                require(row == extensions[pid], "Altered extension row")
            counts[row["reaction_id"]][row["label"]] += 1
        expected_sizes = {r["reaction_id"]: (int(r["positive_count"]), int(r["unknown_count"]), int(r["size"]))
                          for r in rows(directory / "test_pool_sizes.csv")}
        require(expected_sizes == {rid: (c["P"], c["U"], sum(c.values())) for rid, c in counts.items()},
                f"Incorrect pool sizes in {protocol}")
        checks[protocol] = {"counts": {fold: dict(Counter(r["label"] for r in folds[fold]))
                                       for fold in (*FOLDS, "excluded")},
                            "overlaps": overlap, "verified_test_candidates": len(candidates),
                            "test_reactions": len(test_reactions), "verified_positive_extensions": len(extensions)}
    return checks, assay_unknown


class FoldFeatures:
    def __init__(self, protocol, fold):
        require(protocol in PROTOCOLS and fold in FOLDS, "Invalid feature scope")
        directory = REVIEW / protocol
        keys = read_json(directory / "feature_keys_by_fold.json")[fold]
        self.members = [r for r in rows(directory / "members.csv") if r["fold"] == fold]
        self.ids = {field: {value: idx for idx, value in enumerate(keys[field])}
                    for field in ("sequence_id", "reaction_id")}
        self.pairs = np.array([[self.ids[k][r[k]] for k in self.ids] for r in self.members], dtype=np.int32)
        self.positive = np.array([r["label"] == "P" for r in self.members])
        self.sequence = self.load_sequences()
        self.reaction = self.load_reactions()

    def load_sequences(self):
        keys = self.ids["sequence_id"]
        inputs = [None] * len(keys)
        for row in rows(DATA / "proteins.csv"):
            sid = row["sequence_id"]
            if sid in keys:
                require(row["sequence_license_source_id"] == "uniprot" and sequence_id(row["sequence"]) == sid,
                        "Unexpected protein identity or source")
                inputs[keys[sid]] = {"sequence": row["sequence"]}
        require(all(x is not None for x in inputs), "Missing fold sequence")
        values = feature_matrix(inputs, "compatibility")
        require(values.shape == (len(keys), 69) and np.isfinite(values).all(), "Invalid 69-dimensional sequence block")
        return values

    def load_reactions(self):
        keys = self.ids["reaction_id"]
        values = np.empty((len(keys), REACTION_DIM), dtype=np.int8)
        seen = set()
        for row in rows(DATA / "reactions.csv"):
            rid = row["reaction_id"]
            if rid not in keys:
                continue
            require(row["license_state"] == LICENSE and rid not in seen, "Unexpected reaction identity or license")
            seen.add(rid)
            blocks = reaction_blocks(row["canonical_reactants"], row["canonical_products"])
            stereo = np.array(blocks["stereo"]).ravel()
            require(max(stereo) <= 127, "Stereocenter count exceeds storage width")
            values[keys[rid]] = np.concatenate([blocks[name] for name in ("drfp", "reactants", "products", "signed_change")]
                                               + [np.array([blocks["direction"]]), stereo])
        require(seen == keys.keys(), "Missing fold reaction")
        return values
