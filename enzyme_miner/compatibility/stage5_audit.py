"""Inspect experimental support on the approved compatibility train/validation scope."""

import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import combinations
from pathlib import Path
import json
import sys

import networkx as nx
from rdkit import Chem

from ..sources import RAW, ROOT, digest
from .audit import dump, require
from .dataset import sequence_id
from .inputs import provenance, read_json, rows
from .stage4_execution import prevent_test_access, readonly_checks
from .training_data import DATA, RESULTS, REVIEW, write_csv
from .train_pilot import PROTOCOL

FOLDS = ("train", "validation")
CLEARED = "cleared_with_attribution"


def index_selected(path, column, keys):
    result = {r[column]: r for r in rows(path) if r[column] in keys}
    require(result.keys() == keys, f"Incomplete authorized metadata: {path.name}")
    return result


def load_approved():
    path = DATA / "P_measurements.csv"
    require(digest(path) == read_json(DATA / "sha256.json")["P_measurements.csv"], "Measurement table changed")
    members = {r["pair_id"]: r for r in rows(REVIEW / PROTOCOL / "members.csv") if r["fold"] in FOLDS}
    for label in ("P", "U"):
        subset = {pair for pair, record in members.items() if record["label"] == label}
        source = index_selected(DATA / f"{label}.csv", "pair_id", subset)
        for pair, item in source.items():
            require(item["license_state"] == CLEARED and all(item[k] == members[pair][k]
                    for k in ("sequence_id", "reaction_id", "label")), "Unauthorized edge")
    pids = {pair for pair, r in members.items() if r["label"] == "P"}
    measurements = defaultdict(list)
    for row in rows(path):
        pid = row["pair_id"]
        if pid not in pids:
            continue
        require(row["license_state"] == CLEARED and float(row["record_kcat_s_inv"]) > 0
                and row["sequence_id"] == members[pid]["sequence_id"] and row["reaction_id"] == members[pid]["reaction_id"],
                "Unexpected positive measurement")
        measurements[pid].append(row)
    require(set(measurements) == pids, "A P pair is missing a measurement")
    proteins = index_selected(DATA / "proteins.csv", "sequence_id", {r["sequence_id"] for r in members.values()})
    require(all(sequence_id(r["sequence"]) == sid and r["sequence_license_source_id"] == "uniprot"
                for sid, r in proteins.items()), "Invalid sequence metadata")
    reactions = index_selected(DATA / "reactions.csv", "reaction_id", {r["reaction_id"] for r in members.values()})
    require(all(r["license_state"] == CLEARED for r in reactions.values()), "Uncleared compound metadata")
    return members, measurements, proteins, reactions


def compile_measurements(out, measurements, members, proteins, reactions):
    path = DATA / "licenses.csv"
    source = read_json(DATA / "sha256.json")["licenses.csv"]
    require(digest(path) == source, "License manifest has changed")
    licenses = {r["source_id"]: r for r in rows(path)}
    output = []
    condition = {}
    counts = Counter()
    for pid, values in measurements.items():
        matched = defaultdict(list)
        for value in values:
            sid, rid = value["sequence_id"], value["reaction_id"]
            rxn = reactions[rid]
            temp, ph = value["temperature_C"], value["pH"]
            primary = value["paper_or_original_assay"]
            counts["measurements"] += 1
            counts["known_temperature"] += bool(temp)
            counts["known_pH"] += bool(ph)
            counts["both_conditions"] += bool(temp and ph)
            counts["primary_assay_reference"] += bool(primary)
            counts["duplicate_source_rows"] += bool(value["exact_duplicate_of"])
            if temp and ph:
                matched[float(temp), float(ph)].append(float(value["record_kcat_s_inv"]))
            output.append({"record_id": value["record_id"], "fold": members[pid]["fold"], "pair_id": pid,
                           "sequence_id": sid, "protein_sequence": proteins[sid]["sequence"],
                           "accession": value["source_uniprot"], "reaction_id": rid,
                           "reactants_smiles": rxn["canonical_reactants"], "products_smiles": rxn["canonical_products"],
                           "measured_kcat_s_inv": value["record_kcat_s_inv"], "Km": "", "specific_activity": "",
                           "temperature_C": temp, "pH": ph, "condition_group": value["condition_group_id"],
                           "temperature_pH_origin": "CatPred columns; comment extraction vs optimum or group imputation unresolved",
                           "source_dataset": value["source_dataset"], "source_row": value["source_row"],
                           "original_paper_or_assay": primary, "detection_limit": "", "negative_evidence": "",
                           "license": licenses[value["license_source_id"]]["license_status"],
                           "license_url": licenses[value["license_source_id"]]["official_url"],
                           "strict_comparison_status": "unverified_missing_primary_assay_and_condition_detail"})
        condition[pid] = dict(matched)
    write_csv(out / "approved_measurement_inventory.csv", tuple(output[0]), output)
    n_hash = read_json(DATA / "sha256.json")["N.csv"]
    require(digest(DATA / "N.csv") == n_hash, "Negative source has changed")
    counts["verified_negative_rows"] = sum(1 for _ in rows(DATA / "N.csv"))
    counts["pair_ids_with_multiple_rows"] = sum(len(items) > 1 for items in measurements.values())
    counts["pair_ids_with_multiple_reported_condition_groups"] = sum(len(c) > 1 for c in condition.values())
    counts["reported_numeric_condition_groups"] = sum(map(len, condition.values()))
    counts["condition_groups_with_multiple_measurements"] = sum(
        len(values) > 1 for group in condition.values() for values in group.values())
    require(counts["primary_assay_reference"] == 0, "Richer assay provenance requires the original-assay comparison rules")
    return condition, counts, {"licenses.csv": source, "N.csv": n_hash,
                               "P_measurements.csv": digest(DATA / "P_measurements.csv")}


def audit_upstream(out):
    origin = read_json(DATA / "source_manifest.json")
    scripts = ROOT / "data" / "compatibility_stage2" / "sources"
    official = {}
    for script in ("process_brenda.py", "merge.py"):
        data = (scripts / f"catpred_author_{script}.txt").read_bytes()
        got = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        require(got == origin["catpred_author_git_blobs"][script], "Upstream script provenance changed")
        official[script] = got
    inventory = {int(row["source_row"]): row for row in rows(out / "approved_measurement_inventory.csv")}
    path = RAW / "kcat.csv"
    checksum = provenance(path)["sha256"]
    crosschecked, group_maximum_differs = 0, 0
    for row_no, row in enumerate(rows(path), 2):
        if row_no not in inventory:
            continue
        found = inventory[row_no]
        require(found["protein_sequence"] == row["sequence"] and
                float(found["measured_kcat_s_inv"]) == float(row["value"]), "Selected original row changed")
        crosschecked += 1
        group_maximum_differs += abs(float(row["log10kcat_max"]) - float(row["log10_value"])) > 1e-7
        if crosschecked == len(inventory):
            break
    require(crosschecked == len(inventory), "Missing raw row references")
    dump(out / "upstream_measurement_provenance.json",
         {"source_sha256": checksum, "scoped_rows_verified": crosschecked, "official_git_blobs": official,
          "source_revision": origin["catpred_revision"], "substituted_group_maximum": False,
          "group_maximum_differs_from_selected_row": group_maximum_differs,
          "temperature_and_ph": "BRENDA preprocessing falls back to optimum values or organism/EC medians; individual lineage absent",
          "within_pair_repeats": "CatPred merge groups by reactant SMILES and sequence and keeps the first row",
          "primary_assay_serial_numbers_available": False})


def partitions(graph, name, out):
    components = sorted(nx.connected_components(graph), key=lambda c: (-len(c), min(c)))
    assignment, stats = [], []
    for i, group in enumerate(components, 1):
        sub = graph.subgraph(group)
        types = Counter(graph.nodes[node]["node_type"] for node in group)
        labels = Counter(edge["label"] for _, _, edge in sub.edges(data=True))
        stats.append({"component": i, "nodes": len(group), "protein": types["protein"], "reaction": types["reaction"],
                      "P": labels["P"], "U": labels["U"], "edges": sub.number_of_edges()})
        assignment.extend({"component": i, "node": key} for key in sorted(group))
    write_csv(out / f"components_{name}.csv", tuple(stats[0]), stats)
    write_csv(out / f"node_components_{name}.csv", ("component", "node"), assignment)
    return {"component_count": len(components), "largest": stats[0],
            "size_histogram": dict(sorted(Counter(len(c) for c in components).items()))}


def generate_graph(out, members, proteins, reactions, measurements):
    graph = nx.Graph(graph_type="licensed_sequence_cluster_train_validation")
    for sid, row in proteins.items():
        graph.add_node("P:" + sid, node_type="protein", bipartite=0, sequence_id=sid,
                       accessions=row["verified_uniprot_ids"], pfam=row["pfam_ids"])
    for rid, row in reactions.items():
        graph.add_node("R:" + rid, node_type="reaction", bipartite=1, reaction_id=rid,
                       equation=row["canonical_reaction"], ec=row["ec"])
    for pid, row in members.items():
        sid, rid = row["sequence_id"], row["reaction_id"]
        graph.add_edge("P:" + sid, "R:" + rid, pair_id=pid, label=row["label"], fold=row["fold"],
                       measurement_count=len(measurements.get(pid, ())))
    require(graph.number_of_edges() == len(members) and nx.is_bipartite(graph), "Invalid bipartite graph")
    positive_edges = [(a, b) for a, b, data in graph.edges(data=True) if data["label"] == "P"]
    positive = graph.edge_subgraph(positive_edges)
    nx.write_graphml(graph, out / "enzyme_reaction.graphml.gz", named_key_ids=True)
    degrees = [{"node": key, "type": data["node_type"], "degree_P": positive.degree[key] if key in positive else 0,
                "degree_U": graph.degree[key] - (positive.degree[key] if key in positive else 0),
                "degree_total": graph.degree[key]} for key, data in sorted(graph.nodes(data=True))]
    write_csv(out / "node_degrees.csv", tuple(degrees[0]), degrees)
    degree_hists = {label: {degree: dict(sorted(Counter(r[degree] for r in degrees if r["type"] == label).items()))
                            for degree in ("degree_P", "degree_U", "degree_total")} for label in ("protein", "reaction")}
    return {"nodes": dict(Counter(x["type"] for x in degrees)),
            "P_only_nodes_with_degree": dict(Counter(data["node_type"] for _, data in positive.nodes(data=True))),
            "edges": dict(Counter(r["label"] for r in members.values())), "degree_histograms": degree_hists,
            "P_subgraph": partitions(positive, "p", out), "P_U_graph": partitions(graph, "pu", out)}


def substrate_side(row):
    return row["canonical_reactants"]


def focus_substrate(row):
    # A single consumed molecular species is unambiguous at the equation level.
    # Multi-reactant equations remain unresolved at the level of assay substrate.
    consumed = Counter(row["canonical_reactants"].split(".")) - Counter(row["canonical_products"].split("."))
    if len(consumed) != 1:
        return None
    molecule = next(iter(consumed))
    structure = Chem.MolFromSmiles(molecule)
    return molecule if structure is not None and structure.GetNumHeavyAtoms() > 2 else None


def cross_relations(members, measurements, proteins, reactions, conditions, scope):
    chosen = [r for r in members.values() if scope == "pooled" or r["fold"] == scope]
    pos = [r for r in chosen if r["label"] == "P"]
    by_protein, by_reaction, unl = defaultdict(list), defaultdict(list), defaultdict(set)
    for row in pos:
        by_protein[row["sequence_id"]].append(row)
        by_reaction[row["reaction_id"]].append(row)
    for row in chosen:
        if row["label"] == "U":
            unl[row["sequence_id"]].add(row["reaction_id"])
    family = {sid: set(json.loads(proteins[sid]["pfam_ids"])) for sid in by_protein}
    ec = {rid: {".".join(code.split(".")[:2]) for code in json.loads(reactions[rid]["ec"])} for rid in by_reaction}
    unique_substrate = {rid: focus_substrate(reactions[rid]) for rid in by_reaction}
    stat = Counter()
    protein_table, reaction_table, triage = [], [], []
    rxn_pairs, numeric_a_reactions, annotated_b_proteins, numeric_b_proteins = Counter(), set(), set(), set()
    for sid, entries in sorted(by_protein.items()):
        compare = Counter()
        distinct_r = {r["reaction_id"] for r in entries}
        unique = {unique_substrate[rid] for rid in distinct_r} - {None}
        for a, b in combinations(entries, 2):
            rid_a, rid_b = a["reaction_id"], b["reaction_id"]
            ra, rb = reactions[rid_a], reactions[rid_b]
            pairs = tuple(sorted((rid_a, rid_b)))
            rxn_pairs[pairs] += 1
            different_side = substrate_side(ra) != substrate_side(rb)
            true_multi = bool(unique_substrate[rid_a] and unique_substrate[rid_b]
                              and unique_substrate[rid_a] != unique_substrate[rid_b])
            match = conditions[a["pair_id"]].keys() & conditions[b["pair_id"]].keys()
            compare["cross_ec_comparisons"] += bool(ec[rid_a] and ec[rid_b] and ec[rid_a].isdisjoint(ec[rid_b]))
            compare["different_reactant_sets"] += different_side
            compare["unambiguous_different_single_consumed_substrates"] += true_multi
            compare["same_reported_temperature_and_ph"] += bool(match)
            compare["different_reactant_sets_same_temperature_ph"] += different_side and bool(match)
            compare["different_single_substrates_same_temperature_ph"] += true_multi and bool(match)
            if different_side and match:
                numeric_a_reactions.update((rid_a, rid_b))
                for temp, ph in sorted(match):
                    triage.append({"task": "A_same_protein_different_reactants", "scope": scope,
                                   "fixed_id": sid, "pair_a": a["pair_id"], "pair_b": b["pair_id"],
                                   "a_fold": a["fold"], "b_fold": b["fold"], "temperature_C": temp, "pH": ph,
                                   "status": "numeric_conditions_only_recover_primary_assay"})
        if len(entries) > 1:
            stat["multi_reaction_proteins"] += 1
        if compare["cross_ec_comparisons"]:
            stat["multi_disjoint_ec_subclass_proteins"] += 1
        if compare["different_reactant_sets"]:
            stat["multi_reactant_set_proteins"] += 1
        if compare["unambiguous_different_single_consumed_substrates"]:
            stat["multi_single_consumed_substrate_proteins"] += 1
            stat["kcat_rows_on_these_distinct_single_consumed_substrates"] += sum(
                len(measurements[r["pair_id"]]) for r in entries if unique_substrate[r["reaction_id"]] is not None)
        if compare["different_reactant_sets_same_temperature_ph"]:
            stat["task_A_numeric_screen_proteins"] += 1
        if compare["different_single_substrates_same_temperature_ph"]:
            stat["task_A_numeric_screen_proteins_single_consumed"] += 1
        stat.update({f"A_{k}": v for k, v in compare.items()})
        protein_table.append({"scope": scope, "sequence_id": sid, "distinct_reactions": len(entries),
                              "accessions": proteins[sid]["verified_uniprot_ids"], "pfam": proteins[sid]["pfam_ids"],
                              "distinct_reactant_sets": len({substrate_side(reactions[rid]) for rid in distinct_r}),
                              "distinct_single_consumed_substrates": len(unique), "EC_subclasses": "|".join(sorted(set().union(
                                  *(ec[rid] for rid in distinct_r)))),
                              "disjoint_EC_comparisons": compare["cross_ec_comparisons"],
                              "same_temperature_ph_different_reactant_comparisons": compare[
                                  "different_reactant_sets_same_temperature_ph"]})
    stat["task_A_candidate_reactions"] = len({rid for rid_pair in rxn_pairs for rid in rid_pair})
    stat["P_only_complete_two_by_two_rectangles"] = sum(n * (n - 1) // 2 for n in rxn_pairs.values())
    stat["distinct_reaction_pairs_sharing_at_least_two_P_proteins"] = sum(n > 1 for n in rxn_pairs.values())
    for rid, entries in sorted(by_reaction.items()):
        categories, tags = Counter(), set().union(*(family[r["sequence_id"]] for r in entries))
        for a, b in combinations(entries, 2):
            f_a, f_b = family[a["sequence_id"]], family[b["sequence_id"]]
            if not f_a or not f_b or not f_a.isdisjoint(f_b):
                continue
            categories["disjoint_tag_pairs"] += 1
            annotated_b_proteins.update((a["sequence_id"], b["sequence_id"]))
            categories["single_tag_each_disjoint_pairs"] += len(f_a) == len(f_b) == 1
            match = conditions[a["pair_id"]].keys() & conditions[b["pair_id"]].keys()
            categories["same_reported_temperature_and_ph"] += bool(match)
            if match:
                numeric_b_proteins.update((a["sequence_id"], b["sequence_id"]))
            for temp, ph in sorted(match):
                triage.append({"task": "B_same_reaction_disjoint_Pfam", "scope": scope,
                               "fixed_id": rid, "pair_a": a["pair_id"], "pair_b": b["pair_id"],
                               "a_fold": a["fold"], "b_fold": b["fold"], "temperature_C": temp, "pH": ph,
                               "status": "numeric_conditions_only_recover_primary_assay_and_catalytic_domain"})
        stat["multi_protein_reactions"] += len(entries) > 1
        stat["B_distinct_positive_protein_pair_opportunities"] += len(entries) * (len(entries) - 1) // 2
        stat["reactions_with_multiple_pfam_tags_including_multi_domain"] += len(tags) > 1
        stat["reactions_with_disjoint_pfam_protein_pair"] += bool(categories["disjoint_tag_pairs"])
        stat["reactions_with_disjoint_single_pfam_pair"] += bool(categories["single_tag_each_disjoint_pairs"])
        stat["task_B_numeric_screen_reactions"] += bool(categories["same_reported_temperature_and_ph"])
        stat.update({f"B_{k}": v for k, v in categories.items()})
        reaction_table.append({"scope": scope, "reaction_id": rid, "distinct_positive_proteins": len(entries),
                               "canonical_reaction": reactions[rid]["canonical_reaction"], "pfam_union": "|".join(sorted(tags)),
                               "disjoint_pfam_pairs": categories["disjoint_tag_pairs"],
                               "distinct_single_pfam_pairs": categories["single_tag_each_disjoint_pairs"],
                               "same_temperature_ph_disjoint_pfam_pairs": categories["same_reported_temperature_and_ph"]})
    stat["task_A_positive_reaction_pair_opportunities"] = sum(rxn_pairs.values())
    stat["task_A_numeric_screen_reactions"] = len(numeric_a_reactions)
    stat["task_B_disjoint_pfam_proteins"] = len(annotated_b_proteins)
    stat["task_B_numeric_screen_proteins"] = len(numeric_b_proteins)
    stat["positive_proteins"] = len(by_protein)
    stat["positive_reactions"] = len(by_reaction)
    stat["strict_original_assay_confirmed_task_A_pair_count"] = 0
    stat["strict_original_assay_confirmed_task_B_pair_count"] = 0
    positives_by_protein = {s: {r["reaction_id"] for r in records} for s, records in by_protein.items()}
    reciprocal = 0
    for a, b in combinations(sorted(set(unl) & set(positives_by_protein)), 2):
        reciprocal += len(positives_by_protein[a] & unl[b]) * len(positives_by_protein[b] & unl[a])
    stat["two_by_two_reciprocal_P_U_rectangles_unknown_cells_not_negative"] = reciprocal
    return dict(stat), protein_table, reaction_table, triage


def run(out):
    sys.addaudithook(prevent_test_access)
    before = readonly_checks()
    members, measurements, proteins, reactions = load_approved()
    out.mkdir(parents=True, exist_ok=False)
    conditions, quality, extras = compile_measurements(out, measurements, members, proteins, reactions)
    audit_upstream(out)
    graph = generate_graph(out, members, proteins, reactions, measurements)
    scopes, protein_table, reaction_table, recovery = {}, [], [], []
    for scope in ("pooled", *FOLDS):
        scopes[scope], p, r, queue = cross_relations(members, measurements, proteins, reactions, conditions, scope)
        protein_table.extend(p)
        reaction_table.extend(r)
        recovery.extend(queue)
    write_csv(out / "protein_multiple_reactions.csv", tuple(protein_table[0]), protein_table)
    write_csv(out / "reaction_multiple_proteins.csv", tuple(reaction_table[0]), reaction_table)
    write_csv(out / "condition_recovery_queue.csv", tuple(recovery[0]), recovery)
    require(before == readonly_checks(), "Protected inputs or models changed")
    output = {"scope": before, "additional_input_sha256": extras, "measurement_quality": dict(quality),
              "graph": graph, "cross_evidence": scopes}
    dump(out / "audit.json", output)
    print(json.dumps({key: output[key] for key in ("measurement_quality", "cross_evidence")}, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS / "compatibility_stage5_audit")
    out = parser.parse_args().out.resolve()
    require(out.is_relative_to(RESULTS) and not out.exists(), "Use a new output directory in results")
    run(out)
