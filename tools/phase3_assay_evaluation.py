"""Evaluate archived hits against exact, condition-matched assay observations."""

import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path
from statistics import mean

from scipy.stats import kendalltau, spearmanr

from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import locate_archive
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import (SOURCE, CHANNELS, case_scores, checkpoint_metrics, ordered_groups, read_case,
                                   scores_by_channel, take, write_csv)


BUDGETS = (5, 10, 20, 50, 100)
REP = ROOT / "results/ismb2027_screening"
PAST = ROOT / "results/phase3_final/regression"
PAPERS = {"30680": "25225266", "58149": "29182315"}
ESTERASE_FIV_REFERENCE = "Q8KQK1"
ESTERASE_FIV_SOURCES = [
    "https://www.brenda-enzymes.org/enzyme.php?OrganismID=5092&UniProtAcc=Q8KQK1&ecno=3.1.1.113",
    "https://pubmed.ncbi.nlm.nih.gov/26787467/",
]


def load(path):
    return json.loads(path.read_bytes())


def eligible(rows):
    by_protein = defaultdict(list)
    for record in rows:
        if record["sequence_sha256"]:
            by_protein[record["sequence_sha256"]].append(record)
    result = {}
    for key, records in by_protein.items():
        statuses = {row["status"] for row in records if row["status"] != "unmeasured"}
        if len(statuses) == 1 and statuses <= {"detected", "not_detected"}:
            result[key] = next(r for r in records if r["status"] in statuses)
    return result


def metric(hits, labels, positives):
    yes = hits & positives if positives is not None else set()
    no = {key for key in hits if key in labels and labels[key]["status"] == "not_detected"}
    n, total = len(yes)+len(no), len(hits)
    return {"candidates": total, "detected": len(yes), "not_detected": len(no), "unlabelled": total-n,
            "label_coverage": n/total if total else None, "assayed_positive_fraction": len(yes)/n if n else None,
            "eligible_positives": len(positives) if positives is not None else 0,
            "recall": len(yes)/len(positives) if positives else None}


def fixed_set_ablation(tables, meta, sets, protocols, labels, positives):
    available = {channel: sets[key] for channel, key in protocols.items() if key in sets}
    unavailable = set(CHANNELS) - available.keys()
    context = {**meta, "observed_channels": "+".join(available),
               "unavailable_channels": "+".join(channel for channel in CHANNELS if channel in unavailable),
               "candidate_protocols": json.dumps({channel: protocols[channel] for channel in available}, sort_keys=True)}
    for left, right in combinations(CHANNELS, 2):
        row = {**context, "pair": f"{left}+{right}", "status": "not_estimable_candidate_export_unavailable"}
        if left in available and right in available:
            a, b = available[left], available[right]
            row.update(status="estimable", **metric(a | b, labels, positives),
                       shared_candidates=len(a & b), jaccard=len(a & b) / len(a | b) if a or b else None,
                       detected_shared=len(a & b & positives), detected_left_only=len((a - b) & positives),
                       detected_right_only=len((b - a) & positives))
        tables["fixed_panel_pairwise"].append(row)
    observed_union = set().union(*available.values())
    positive_families = {labels[key].get("family") for key in observed_union & positives} - {None, ""}
    tables["fixed_panel_leave_one_out"].append({**context, "removed_channel": "",
        "status": "estimable" if not unavailable else "observed_channels_only",
        **metric(observed_union, labels, positives), "lost_candidates": 0, "lost_detected": 0,
        "lost_positive_families": ""})
    for channel in CHANNELS:
        row = {**context, "removed_channel": channel, "status": "not_estimable_candidate_export_unavailable"}
        if channel in available:
            retained = set().union(*(hits for code, hits in available.items() if code != channel))
            retained_families = {labels[key].get("family") for key in retained & positives} - {None, ""}
            row.update(status="estimable" if not unavailable else "observed_channels_only",
                       **metric(retained, labels, positives),
                       lost_candidates=len(observed_union - retained), lost_detected=len((observed_union - retained) & positives),
                       lost_positive_families=";".join(sorted(positive_families - retained_families)))
        tables["fixed_panel_leave_one_out"].append(row)


def evaluate_ranks(tables, meta, name, scores, labels, positives):
    groups = ordered_groups(scores)
    for k in (*BUDGETS, 500) if meta["mode"] == "open" else BUDGETS:
        hits, tied = take(groups, k)
        result = metric(hits, labels, positives)
        evidence = {**meta, "method": name, "k": k, **result, "omitted_boundary_ties": tied}
        tables["recall_at_k"].append(evidence)
        full = result["candidates"] == k and result["unlabelled"] == 0
        tables["precision_at_k"].append({**evidence, "precision_at_k": result["assayed_positive_fraction"] if full else None,
                                         "precision_status": "estimable" if full else "not_estimable"})
    first = 1
    rr = None
    # An unlabelled item through the first hit prevents an experimental RR claim.
    for group in groups:
        if any(key not in labels for key in group):
            break
        if group & (positives or set()):
            if len(group) == 1:
                rr = 1/first
            break
        first += len(group)
    else:
        if groups and positives:
            rr = 0.0
    tables["mrr_results"].append({**meta, "method": name, "reciprocal_rank": rr,
                                 "status": "estimable" if rr is not None else "not_estimable"})
    pairs = [(value, labels[key]["measurement"]) for key, value in scores.items() if key in labels and
             isinstance(labels[key]["measurement"], (float,int))]
    if len(pairs) >= 3 and all(len(set(col)) > 1 for col in zip(*pairs)):
        x,y = zip(*pairs)
        tables["quantitative_activity_correlation"].append({**meta, "method": name, "paired_readouts": len(pairs),
            "units": ";".join(sorted({str(r.get("units")) for r in labels.values() if r.get("units")})),
            "spearman": float(spearmanr(x,y).statistic), "kendall": float(kendalltau(x,y).statistic)})
    else:
        tables["quantitative_activity_correlation"].append({**meta, "method": name, "paired_readouts": len(pairs), "status": "not_estimable"})


def annotation_provenance(tables, meta, candidates):
    pmid = PAPERS.get(meta["rhea"])
    for code in ("R0", "R1"):
        for key, candidate in candidates[code].items():
            pubs, direct_target = set(), False
            if code == "R0":
                direct_target = bool(candidate.get("exact_reaction_annotation"))
                pubs.update(map(str,candidate.get("pubmed") or []))
                for item in candidate.get("retrieval_evidence", []):
                    if item.get("matched_annotations", {}).get("exact_reaction"):
                        pubs.update(map(str,item.get("pubmed") or []))
            else:
                for item in candidate["evidence"]:
                    for annotation in item.get("catalytic_annotations", []):
                        pubs.update(map(str,annotation["experimental_pubmed_for_source_reaction"]))
            status = "same_test_paper" if pmid and pmid in pubs else "other_explicit_citation" if pubs else "citation_unknown"
            tables["annotation_exposure_audit"].append({**meta, "channel": code, "accession": candidate["accession"],
                "sequence_sha256": key, "target_exact_annotation": direct_target,
                "pmids": ";".join(sorted(pubs)), "test_pmid": pmid, "status": status})


def strict_similarity(tables, meta, candidates, labels, positives):
    pmid = PAPERS.get(meta["rhea"])
    if not pmid:
        return
    from enzyme_miner.mining_similarity import normalized_reaction

    chemistry = {normalized_reaction(entry["reaction_smiles"])[0]
                 for entry in labels.values() if entry.get("reaction_smiles")}
    if len(chemistry) != 1:
        raise ValueError(f"Ambiguous strict DRFP test reaction for {meta['rhea']}")
    target = next(iter(chemistry)).split(">>")
    retained = set()
    for key, record in candidates.items():
        for evidence in record["evidence"]:
            pubs = {pm for annotation in evidence.get("catalytic_annotations", [])
                    for pm in annotation["experimental_pubmed_for_source_reaction"]}
            source = normalized_reaction(evidence["reaction_smiles"])[0].split(">>")
            source_ids = {str(rhea) for annotation in evidence.get("catalytic_annotations", [])
                          for rhea in annotation.get("rhea_ids", [])}
            if source in (target, target[::-1]) or meta["rhea"] in source_ids or pmid in pubs or not pubs:
                continue
            retained.add(key)
    tables["r1_strict_sensitivity"].append({**meta, "original_candidates": len(candidates),
        "excluded_without_independent_source_evidence": len(candidates) - len(retained),
        **metric(retained, labels, positives)})


def candidate_homology_audit(root, tables, meta, union, labels):
    if not labels:
        return
    from enzyme_miner.mining_homology import search_sequences

    unmatched = {key: {"sequence": row["sequence"]} for key,row in union.items() if key not in labels}
    if not unmatched:
        return
    work = root / "candidate_homology" / meta["rhea"]
    refs = {key: {"sequence": row["sequence"]} for key,row in labels.items()}
    observed, receipt = search_sequences(unmatched, {"proteins": refs},
        ROOT / "data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe", work,
        identity=.9, coverage=.8, evalue=1e-5, threads=1)
    for key, alignments in observed.items():
        for item in alignments:
            tables["assay_homologs_audit"].append({**meta, "assay_sequence_sha256": key, "candidate_sequence_sha256": item["seed"],
                "identity": item["identity"], "candidate_coverage": item["query_coverage"], "assay_coverage": item["target_coverage"],
                "status": "sequence_homolog_for_review_only"})
    write_json(work / "audit.json", receipt)
    tables["assay_homology_summary"].append({**meta, "searched_candidates": len(unmatched), "assay_references": len(refs),
                                            "alignments": receipt["alignments"], "alignment_sha256": receipt["output_sha256"]})


def mode_open(tables, root, observations):
    manifest = load(SOURCE / "frozen_results.json")
    library, _ = library_context(CURRENT_LIBRARY)
    archives = {}
    for identifier in manifest["cases"]:
        species, scope, candidates, statuses, union = read_case(identifier, manifest, library["proteins"], root)
        labels = eligible(row for row in observations if str(row.get("rhea")) == identifier and
                          row.get("reaction_smiles") and row["dataset_id"] in {"A00", "A01"})
        actual = {key for key, record in labels.items() if record["status"] == "detected"}
        seeds = {seed["sequence_sha256"] for seed in statuses["R2"]["seeds"].values()}
        positives = (actual & scope) - seeds if labels else None
        frozen_truth = {key: r for key,r in labels.items() if key in scope and key not in seeds}
        meta = {"mode": "open", "rhea": identifier, "scope": species, "assay_matched": bool(labels),
                "positives_outside_frozen_library": len(actual - library["proteins"].keys()) if labels else None,
                "positives_outside_species_view": len((actual & library["proteins"].keys()) - scope) if labels else None}
        for key, item in labels.items():
            tables["assay_search_space_audit"].append({**meta, "sequence_sha256": key, "enzyme_id": item["enzyme_id"],
                "status": item["status"], "availability": "not_in_search_space" if key not in scope else
                "reference_seed" if key in seeds else "eligible", "family": item.get("family")})
        sets = {code: set(records) for code, records in candidates.items()}
        annotation_provenance(tables, meta, candidates)
        if labels:
            strict_similarity(tables, meta, candidates["R1"], labels, positives)
        candidate_homology_audit(root, tables, meta, union, labels)
        for method, hits in [*sets.items(), ("Full", set(union))]:
            tables["experimental_hit_rate"].append({**meta, "method": method, **metric(hits, frozen_truth, positives)})
        for key, item in union.items():
            record = frozen_truth.get(key)
            tables["assay_matched_candidates"].append({**meta, "sequence_sha256": key, "accession": item["accession"],
                "channels": ";".join(item["channels"]), "outcome": record["status"] if record else "unlabelled",
                "source_experiment": record["experiment_id"] if record else None, "family": record.get("family") if record else None})
        for code, hits in sets.items():
            rest = set().union(*(ids for name,ids in sets.items() if code != name))
            unique = hits - rest
            tables["unique_candidate_results"].append({**meta, "channel": code, **metric(unique, frozen_truth, positives)})
            positive_only = unique & (positives or set())
            tables["unique_positive_hits"].append({**meta, "channel": code, "count": len(positive_only) if positives else None,
                "positive_accessions": ";".join(sorted(frozen_truth[key]["enzyme_id"] for key in positive_only)),
                "status": "evaluated" if positives else "not_estimable"})
        for left, right in combinations(sets, 2):
            a,b = sets[left],sets[right]
            tables["pairwise_assay_evidence"].append({**meta, "pair": f"{left}+{right}", **metric(a|b, frozen_truth, positives),
                "detected_shared": len(a&b&(positives or set())) if positives else None,
                "detected_left_only": len((a-b)&(positives or set())) if positives else None,
                "detected_right_only": len((b-a)&(positives or set())) if positives else None})
        for remove in (None, *sets):
            remaining = set().union(*(ids for method,ids in sets.items() if method != remove))
            tables["leave_one_out_assay_evidence"].append({**meta, "ablation": f"w/o {remove}" if remove else "Full",
                **metric(remaining, frozen_truth, positives), "lost_detected": len((positives or set()) & (set(union)-remaining)) if positives else None})
        full_scores = case_scores(identifier, statuses["R3"], library["proteins"], archives)
        values = scores_by_channel(candidates, full_scores, scope)
        for code, ranking in values.items():
            evaluate_ranks(tables, meta, code, ranking, frozen_truth, positives)
        for checkpoint in sorted(next(iter(full_scores.values()))["members"]):
            label = "R3_" + Path(checkpoint).stem.split("seed")[-1]
            evaluate_ranks(tables, meta, label, {key: full_scores[key]["members"][checkpoint]["probability"] for key in scope}, frozen_truth, positives)
        for family in sorted({row["family"] for key, row in frozen_truth.items() if key in (positives or set())}):
            members = {key for key, row in frozen_truth.items() if row.get("family") == family}
            for code, hits in sets.items():
                tables["family_generalization"].append({**meta, "protocol": "observed_family_coverage", "family": family,
                                                        "method": code, **metric(hits&members, frozen_truth, positives & members)})
        if identifier == "30680" and positives:
            known_families = {"Q08638": "GH1", "Q12715": "GH3"}
            if statuses["R2"]["seeds"].keys() != known_families.keys():
                raise ValueError("Unexpected references for frozen cellobiose family ablation")
            for family in set(known_families.values()):
                keep = {accession for accession, value in known_families.items() if family != value}
                filtered = {key for key, record in candidates["R2"].items() if any(
                    set(e.get("seed_accessions", [e.get("seed")])) & keep for e in record["evidence"])}
                target_positives = {key for key in positives if frozen_truth[key]["family"] == family}
                target_labels = {key: row for key,row in frozen_truth.items() if row.get("family") == family}
                tables["family_generalization"].append({**meta, "protocol": "archived_R2_reference_family_removal", "family": family,
                    "method": "R2", "remaining_references": ";".join(sorted(keep)), "all_retained_candidates": len(filtered),
                    **metric(filtered & target_labels.keys(), target_labels, target_positives)})


def fixed_homology(root, identifier, raw, *, exclude_references=(), name=None):
    from enzyme_miner.mining_homology import homology_retrieval, read_seeds

    source = ROOT / "data/phase3_multispecies"
    target = load(SOURCE / f"cases/{identifier}/homology_status.json")
    entries = [{"accession": r["accession"], "publication": r["publication"],
                "reference_reaction": r["reference_reaction"]} for r in target["seeds"].values()]
    seeds, profiles = read_seeds(entries, source)
    proteins = {r["sequence_sha256"]: {"sequence": r["sequence"], "length": len(r["sequence"]),
                "accession": r["enzyme_id"], "sequence_id": r["sequence_sha256"]} for r in raw if r["sequence_sha256"]}
    blocked = {accession for accession, r in seeds.items() if r["sequence_sha256"] in proteins}
    if not set(exclude_references) <= seeds.keys():
        raise ValueError("The holdout reference is absent from the frozen R2 inputs")
    seeds = {key: row for key,row in seeds.items() if key not in blocked and key not in exclude_references}
    profiles = {key: [id_ for id_ in ids if id_ in seeds] for key,ids in profiles.items() if any(id_ in seeds for id_ in ids)}
    if not seeds or not profiles:
        raise ValueError(f"No independent reference remains for fixed panel {identifier}")
    output = root / "fixed_r2" / (name or identifier)
    output.mkdir(parents=True, exist_ok=True)
    thresholds = load(ROOT / "experiments/phase3_multispecies_hydrolysis.json")["sequence_thresholds"]
    result_path, receipt_path = output / "result.json", output / "receipt.json"
    signature = {"panel_keys": sorted(proteins), "reference_hashes": {a:r["sequence_sha256"] for a,r in seeds.items()},
                 "thresholds": thresholds, "pfam_profiles": {name: digest(source / f"{name}.hmm") for name in profiles}}
    if result_path.is_file() and receipt_path.is_file():
        saved = load(receipt_path)
        if saved["signature"] == signature and saved["result_sha256"] == digest(result_path):
            return load(result_path)
    result = homology_retrieval(seeds, profiles, {"complete": True, "proteins": proteins},
        ROOT / "data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe", source, output,
        hmmer_deps=ROOT / "data/tools/sequence_audit_sources/deps", **thresholds)
    write_json(result_path, {**result, "excluded_panel_seeds": sorted(blocked), "excluded_reference_ids": list(exclude_references),
               "method_scope": "target-specific reference Pfam models and exact panel roster"})
    write_json(receipt_path, {"signature": signature, "result_sha256": digest(result_path)})
    return result


def exposure_sensitivity(tables, meta, rows, scores, labels, exposure, archive_homologs):
    evidence = {r["sequence_sha256"]: exposure[r["experiment_id"]] for r in rows if r.get("sequence_sha256") and r["experiment_id"] in exposure}
    exact_reaction_seen = any(int(row[field] or 0) > 0 for row in evidence.values()
                              for field in ("prior_canonical_reaction_rows", "literal_reaction_rows"))
    removals = {key for key,row in evidence.items() if int(row["exact_sequence_rows"] or 0) > 0 or
                row["max_prior_mmseqs_identity_percent"] or key in archive_homologs}
    if meta.get("dataset_id") == "A00" or exact_reaction_seen:
        allowed = set()
        status = "development" if meta["dataset_id"] == "A00" else "exact_reaction_exposure"
    else:
        allowed = set(evidence) & scores.keys() - removals
        status = "filtered_retrospective_residual_exposure_unknown"
    kept, tied = take(ordered_groups({k: scores[k] for k in allowed}), 5)
    positives = {key for key,row in labels.items() if key in allowed and row["status"] == "detected"}
    tables["exposure_filtered_sensitivity"].append({**meta, "method": "R3", "original_roster": len(scores),
        "removed_exact_or_prior_homolog": len(removals), "retained_roster": len(allowed), "status": status,
        "top_k": 5, "omitted_boundary_ties": tied, **metric(kept,labels,positives)})


def fixed_family_coverage(tables, meta, sets, labels, positives, protocol):
    families = defaultdict(set)
    for key, row in labels.items():
        if row.get("family"):
            families[row["family"]].add(key)
    for family, members in sorted(families.items()):
        for method, hits in sets.items():
            tables["family_generalization"].append({**meta, "protocol": protocol,
                "family": family, "method": method, **metric(hits & members, labels, positives & members)})


def fixed_similarity_results(tables, meta, labels, positives, roster, raw, receipt):
    panel = receipt["panels"][meta["dataset_id"]]
    assay = panel["assays"][meta["assay_id"]]
    key = hashlib.sha256("\n".join(sorted(roster)).encode("ascii")).hexdigest()
    if (key != panel["roster_sha256"] or len(roster) != panel["panel_size"]
            or {row["reaction_smiles"] for row in raw} != {assay["assay_reaction_smiles"]}):
        raise ValueError("Fixed DRFP receipt uses a different roster or assay")
    if not (assay["full_curated_panel_hits"].keys() <= roster
            and assay["strict_panel_hits"].keys() <= assay["full_curated_panel_hits"].keys()):
        raise ValueError("Invalid fixed DRFP candidate sets")
    tables["fixed_panel_availability"].append({**meta, "method": "R1", "status": assay["status"],
        "detail": (f"{panel['panel_in_scope']}/{panel['panel_size']} panel sequences in frozen {panel['scope']} view; "
                   f"{assay['structural_matches']} structural neighbours, {assay['curated_matches']} with approved association searches.")})
    if assay["status"] not in {"complete_in_curated_scope", "no_structural_matches"}:
        return {}
    output = {}
    for method, field in (("R1_curated", "full_curated_panel_hits"), ("R1_strict", "strict_panel_hits")):
        ranks = {key: max(r["drfp_tanimoto"] for r in evidence) for key,evidence in assay[field].items()}
        evaluate_ranks(tables, meta, method, ranks, labels, positives)
        output[method] = set(ranks)
    return output


def esterase_ncbi_results(tables, meta, labels, positives, roster, raw, proof):
    assay = proof["assays"][meta["assay_id"]]
    mapped = set(proof["exact_mapped_sequences"])
    if (len(roster) != proof["roster_count"] or not mapped <= roster
            or {row["reaction_smiles"] for row in raw} != {assay["reaction_smiles"]}):
        raise ValueError("Esterase NCBI replay differs from the fixed dataset")
    supported = {key: label for key,label in labels.items() if key in mapped}
    possible = positives & mapped
    meta = {**meta, "scope": "fixed_panel_ncbi_linked_subset"}
    for code, field, applicable in (("R0_NCBI_linked", "r0_ncbi_candidates", assay["r0_status"] == "exact_rhea_and_ec"),
                                     ("R1_NCBI_linked", "r1_ncbi_candidates", bool(assay["r1_association_reactions"]))):
        hits = set(assay[field])
        if not hits <= mapped:
            raise ValueError("NCBI annotation hits lack exact versioned linkage")
        tables["fixed_a01_ncbi_associations"].append({**meta, "method": code, "fixed_panel_size": len(roster),
            "panel_with_exact_ncbi_record": len(mapped), "panel_positives_outside_linked_subset": len(positives - mapped),
            "status": "linked_subset_only" if applicable else "no_exact_target_or_association",
            "source_citation_status": assay["strict_evidence_status"],
            **(metric(hits, supported, possible) if applicable else {})})
        if applicable and code.startswith("R1"):
            evaluate_ranks(tables, meta, code,
                {key: max(item["drfp_tanimoto"] for item in evidence) for key,evidence in assay[field].items()},
                supported, possible)


def esterase_fiv_holdout(tables, root, meta, raw, labels, positives, full_parts):
    retained = fixed_homology(root, "58149", raw, exclude_references=(ESTERASE_FIV_REFERENCE,), name="58149_FIV")
    if not retained["complete"]:
        tables["fixed_panel_availability"].append({**meta, "method": "R2_FIV_holdout", "status": "incomplete",
            "detail": json.dumps(retained["errors"])})
        return
    if set(retained["seeds"]) != {"Q0MRG5"} or set(retained["tools"]["hmmer"]["profiles"]) != {"PF00561"}:
        raise ValueError("Unexpected reference or profile in the Esterase Family IV holdout")
    kept = scores_by_channel({"R1": {}, "R2": {r["sequence_id"]: r for r in retained["candidates"]}}, {}, set())
    target = {key for key,row in labels.items() if row["family"] == "FIV"}
    for method, baseline, after in (
            ("R2a", set(full_parts["R2a"]), set(kept["R2a"])),
            ("R2b", set(full_parts["R2b"]), set(kept["R2b"])),
            ("R2", set(full_parts["R2a"]) | set(full_parts["R2b"]), set(kept["R2a"]) | set(kept["R2b"]))):
        tables["family_generalization"].append({**meta, "protocol": "reference_family_IV_holdout",
            "family": "FIV", "method": method, "remaining_references": "Q0MRG5",
            "reference_family_sources": ";".join(ESTERASE_FIV_SOURCES),
            "pfam_training_audit": "not_independently_verified" if method in {"R2b", "R2"} else None,
            "before_detected": len(positives & baseline & target), "all_retained_candidates": len(after),
            **metric(after & target, labels, positives & target)})


def gao_r2_parts(directory, run, roster, excluded=()):
    result_path = directory / run["result_path"]
    if digest(result_path) != run["run"]["result_sha256"]:
        raise ValueError("Gao supplemental R2 result differs from the run receipt")
    result = load(result_path)
    if result["library_size"] != len(roster) or not result["complete"]:
        raise ValueError("Gao supplemental R2 run is incomplete or uses another fixed roster")
    if (set(result["seeds"]) & set(excluded)
            or any(seed["sequence_sha256"] in roster for seed in result["seeds"].values())):
        raise ValueError("Gao holdout or panel sequence appeared among reference seeds")
    for details in result["tools"]["hmmer"]["profiles"].values():
        if set(details["seeds"]) & set(excluded):
            raise ValueError("Gao holdout reference contributed a retained Pfam profile")
    candidates = {r["sequence_id"]: r for r in result["candidates"]}
    if not candidates.keys() <= roster:
        raise ValueError("Out-of-panel Gao candidate")
    return scores_by_channel({"R1": {}, "R2": candidates}, {}, set()), result["seeds"]


def gao_reference_results(tables, path, result, meta, roster, raw, labels, positives):
    availability = tables["fixed_panel_availability"]
    run = result["assays"][meta["assay_id"]]
    if set(result["panel_sha256s"]) != roster or {r["reaction_smiles"] for r in raw} != {run["assay_reaction_smiles"]}:
        raise ValueError("Supplemental Gao results use different assay chemistry or proteins")
    availability.append({**meta, "method": "R0", "status": run["r0_status"],
        "detail": (f"{len(run['exact_rhea_records'])} direction-specific exact matches in "
                   f"{result['catalogue_directional_records']} full-structure records. No extra annotation query evaluated.")})
    availability.append({**meta, "method": "R2", "status": run["status"],
        "detail": "Actual MMseqs2 and Pfam runs from study-independent wild-type substrate references."})
    parts, baseline_seeds = gao_r2_parts(path.parent, run, roster)
    methods = {"R2a": set(parts["R2a"]), "R2b": set(parts["R2b"])}
    methods["R2"] = methods["R2a"] | methods["R2b"]
    for code in ("R2a", "R2b"):
        evaluate_ranks(tables, meta, code, parts[code], labels, positives)
    for family, held in run["family_holdouts"].items():
        target = {key for key,row in labels.items() if row.get("family") == family}
        if held.get("reused_baseline"):
            remaining, seeds = parts, baseline_seeds
        else:
            remaining, seeds = gao_r2_parts(path.parent, held, roster, held["excluded_references"])
        if any(s["family"] == family for s in seeds.values()):
            raise ValueError("Seed family still overlaps the Gao held-out family")
        found = {"R2a": set(remaining["R2a"]), "R2b": set(remaining["R2b"])}
        found["R2"] = found["R2a"] | found["R2b"]
        for method, after in found.items():
            tables["family_generalization"].append({**meta, "protocol": "gao_substrate_reference_family_holdout",
                "family": family, "method": method, "remaining_references": ";".join(sorted(seeds)),
                "reran_without_held_family": not bool(held.get("reused_baseline")),
                "pfam_training_audit": "not_independently_verified" if method in {"R2b", "R2"} else None,
                "before_detected": len(positives & methods[method] & target), "all_retained_candidates": len(after),
                **metric(after & target, labels, positives & target)})
    return parts, methods["R2"]


def mode_fixed(tables, observations, root, exposure, archive_homologs):
    r1_path = root / "fixed_r1_receipt.json"
    r1 = load(r1_path) if r1_path.is_file() else None
    gao_path = root / "fixed_a00_references/receipt.json"
    gao = load(gao_path) if gao_path.is_file() else None
    if r1 is not None or gao is not None:
        archive_sha = digest(root / "testset_audit/测试集.zip")
        if any(record["test_archive_sha256"] != archive_sha for record in (r1, gao) if record is not None):
            raise ValueError("Fixed replay uses a different test archive")
    ncbi_path = root / "fixed_a01_ncbi/receipt.json"
    ncbi = load(ncbi_path) if ncbi_path.is_file() else None
    if ncbi is not None and (not r1 or ncbi["fixed_r1_receipt_sha256"] != digest(r1_path)
            or ncbi["mapping_sha256"] != digest(ncbi_path.with_name("mapping.csv"))):
        raise ValueError("Esterase NCBI evidence differs from the fixed panel version")
    for dataset, source in (("A00", "gao2014_ezhit"), ("A01", "esterase2018_ezhit")):
        archived = load(REP / f"{source}.json")
        records = defaultdict(list)
        for row in observations:
            if row["dataset_id"] == dataset and row.get("historical_subset") and row.get("historical_query"):
                records[row["historical_query"]].append(row)
        for assay, raw in records.items():
            labels = eligible(raw)
            positives = {key for key, row in labels.items() if row["status"] == "detected"}
            mapping = {r["enzyme_id"]: r["sequence_sha256"] for r in raw if r["sequence_sha256"]}
            ranked = archived["by_query"][assay]["specificity"]["ranked"]
            scores = {mapping[r["accession"]]: r["specificity"] for r in ranked}
            if scores.keys() != set(mapping.values()) or set(mapping) != set(archived["accessions"]):
                raise ValueError(f"Fixed roster and archived rank list differ for {assay}")
            identifier = next((str(item["rhea"]) for item in raw if item.get("rhea")), None)
            meta = {"mode": "fixed", "dataset_id": dataset, "assay_id": assay, "rhea": identifier,
                    "scope": "historical_full_recorded_panel", "exposure": "development" if dataset == "A00" else "retrospective",
                    "source_sha256": digest(REP / f"{source}.json")}
            evaluate_ranks(tables, meta, "R3", scores, labels, positives)
            exposure_sensitivity(tables, meta, raw, scores, labels, exposure, archive_homologs)
            tables["experimental_hit_rate"].append({**meta, "method": "R3_full_ranked_roster", **metric(set(scores), labels, positives)})
            sets = {"R3_threshold_0.5": {key for key,value in scores.items() if value >= .5}}
            if identifier in {"30680", "58149"}:
                scan = PAST / f"annotation/{identifier}/candidates.json"
                raw_candidates = load(scan)
                sets["R0_archived_scope_intersection"] = scores.keys() & {r["sequence_id"] for r in raw_candidates}
                try:
                    homology = fixed_homology(root, identifier, raw)
                except (OSError, ValueError, KeyError, ImportError) as error:
                    homology = {"complete": False, "errors": {"resources": str(error)}}
                if homology["complete"]:
                    found = {r["sequence_id"]: r for r in homology["candidates"]}
                    parts = scores_by_channel({"R1": {}, "R2": found}, {}, set())
                    sets["R2"] = set(found)
                    for code in ("R2a", "R2b"):
                        evaluate_ranks(tables, meta, code, parts[code], labels, positives)
                    if identifier == "58149":
                        esterase_fiv_holdout(tables, root, meta, raw, labels, positives, parts)
                else:
                    tables["fixed_panel_availability"].append({**meta, "method": "R2", "status": "incomplete", "detail": json.dumps(homology["errors"])})
            elif dataset == "A00" and gao is not None and assay in gao["assays"]:
                parts, sets["R2"] = gao_reference_results(tables, gao_path, gao, meta, scores.keys(), raw, labels, positives)
            else:
                tables["fixed_panel_availability"].append({**meta, "method": "R0/R2", "status": "no_frozen_reaction_reference_and_annotation_receipt"})
            if r1 is not None:
                sets.update(fixed_similarity_results(tables, meta, labels, positives, scores.keys(), raw, r1))
            elif identifier == "30680" and set(mapping.values()) <= fixed_cellobiose_scope():
                case = SOURCE / "cases/30680"
                hits = {record["sequence_id"] for record in json.loads(gzip.decompress((case / "reaction_similarity_candidates.json.gz").read_bytes()))}
                sets["R1_complete_containing_scope_intersection"] = hits & scores.keys()
            else:
                tables["fixed_panel_availability"].append({**meta, "method": "R1", "status": "no_complete_fixed_panel_protein_association_export"})
            if dataset == "A01" and ncbi is not None:
                esterase_ncbi_results(tables, meta, labels, positives, scores.keys(), raw, ncbi)
            for method, hits in sets.items():
                tables["experimental_hit_rate"].append({**meta, "method": method, **metric(hits, labels, positives)})
            protocols = {"R1": "R1_curated", "R2": "R2", "R3": "R3_threshold_0.5"}
            if dataset == "A00":
                protocols = {"R0": "R0_archived_scope_intersection", **protocols}
            fixed_set_ablation(tables, meta, sets, protocols, labels, positives)
            family_methods = {**sets, "R3_top_10": take(ordered_groups(scores), 10)[0]}
            if "R2" in sets:
                family_methods.update({code: set(parts[code]) for code in ("R2a", "R2b")})
            fixed_family_coverage(tables, meta, family_methods, labels, positives, "observed_panel_family_coverage")


def fixed_cellobiose_scope():
    from tools.phase3_ablation import scoped_keys

    library, _ = library_context(CURRENT_LIBRARY)
    return scoped_keys(library["proteins"], "Cellulomonas fimi")


def a02_retrieval_evidence(tables, meta, labels, positives, replay, ncbi, scope, reaction):
    availability = tables["fixed_panel_availability"]
    if replay is None:
        for code in ("R0", "R1", "R2"):
            availability.append({**meta, "method": code, "status": "no_complete_fixed_panel_export"})
        return {}
    receipt_path, receipt = replay
    result = receipt["assays"][meta["assay_id"]]
    roster_sha = hashlib.sha256("\n".join(sorted(scope)).encode("ascii")).hexdigest()
    if (receipt["roster_count"] != len(scope) or receipt["roster_sha256"] != roster_sha
            or result["reaction_smiles"] != reaction or result["rhea"] != meta["rhea"]):
        raise ValueError("A02 retrieval replay uses a different fixed roster or reaction")
    meta = {**meta, "retrieval_evidence_sha256": digest(receipt_path)}
    drfp = result["drfp"]
    availability.append({**meta, "method": "R1", "status": "structure_searched_no_fixed_roster_protein_export",
        "detail": (f"{drfp['strict_structural_matches']} structural matches; "
                   f"{len(drfp['strict_curated_matches'])} have a curated association query.")})
    sets = {}
    annotations = result["annotation_hits"]
    if ncbi is not None:
        ncbi_assay = ncbi["assays"][meta["assay_id"]]
        if ncbi_assay["rhea"] != result["rhea"] or not ncbi_assay["candidates"].keys() <= scope:
            raise ValueError("A02 NCBI receipt contains a different assay or candidates outside the frozen roster")
        availability.append({**meta, "method": "R0", "status": ncbi_assay["status"],
            "detail": (f"UniProtKB exact mappings {receipt['exact_uniprot_mappings']}/{len(scope)}; "
                       f"NCBI Protein exact mappings {ncbi['panel_with_exact_annotation_records']}/{len(scope)} from verified accession links.")})
        if result["rhea"]:
            sets["R0_Rhea_UniProt_NCBI_linked"] = set(annotations) | ncbi_assay["candidates"].keys()
        for key, items in ncbi_assay["candidates"].items():
            for item in items:
                tables["annotation_exposure_audit"].append({**meta, "channel": "R0", "accession": item["accession_version"],
                    "sequence_sha256": key, "target_exact_annotation": bool(item["matching_rhea"]),
                    "pmids": ";".join(item["record_pmids"]), "test_pmid": "25848029",
                    "status": "citation_unknown", "source_database": "NCBI Protein"})
    else:
        availability.append({**meta, "method": "R0", "status": result["annotation_status"],
            "detail": f"Rhea/UniProt component only. {receipt['exact_uniprot_mappings']} exact mappings; NCBI not replayed."})
    if result["rhea"]:
        if not annotations.keys() <= scope:
            raise ValueError("A02 annotation export contains proteins outside the frozen roster")
        sets["R0_UniProt_EC_Rhea"] = set(annotations)
        clean = set()
        for key, entries in annotations.items():
            for item in entries:
                for evidence in item["reaction_evidence"]:
                    pubs = set(evidence["pubmed"])
                    status = ("same_test_or_related_study" if pubs & set(receipt["related_publications_excluded"])
                              else "other_explicit_citation" if pubs else "citation_unknown")
                    tables["annotation_exposure_audit"].append({**meta, "channel": "R0", "accession": item["accession"],
                        "sequence_sha256": key, "target_exact_annotation": True, "pmids": ";".join(sorted(pubs)),
                        "test_pmid": "25848029", "status": status})
                    if status == "other_explicit_citation" and evidence["direction_evidence"] == "explicit":
                        clean.add(key)
        sets["R0_directional_other_citation_subset"] = clean
    homology = result["homology"]
    if homology:
        if (homology["library_size"] != len(scope)
                or any(seed["sequence_sha256"] in scope for seed in homology["seeds"].values())):
            raise ValueError("A02 R2 roster or reference seed validation failed")
        hits = {r["sequence_id"]: r for r in homology["candidates"]}
        if not hits.keys() <= scope:
            raise ValueError("A02 homology export contains proteins outside the frozen roster")
        ranks = scores_by_channel({"R1": {}, "R2": hits}, {}, set())
        for code, engine in (("R2a", "mmseqs"), ("R2b", "hmmer")):
            if engine in homology["tools"]:
                evaluate_ranks(tables, meta, code, ranks[code], labels, positives)
                sets[code] = set(ranks[code])
        if homology["complete"]:
            sets["R2"] = set(hits)
    availability.append({**meta, "method": "R2", "status": homology["status"] if homology else result["seed_status"],
                         "detail": json.dumps(homology["errors"]) if homology else None})
    return sets


def mode_a02(tables, observations, exposure, archive_homologs, root):
    source = locate_archive("phase3-assay-a02-sugar-panel")
    if source is None:
        return
    scores, queries, proof = read_full_scores(source)
    records = defaultdict(list)
    for row in observations:
        if row["dataset_id"] == "A02" and row.get("historical_subset") and row.get("historical_query"):
            records[row["historical_query"]].append(row)
    if queries.keys() != records.keys():
        raise ValueError("A02 scoring queries and audited raw assays differ")
    receipt_path = root / "fixed_a02/receipt.json"
    replay = (receipt_path, load(receipt_path)) if receipt_path.is_file() else None
    ncbi_path = root / "fixed_a02/ncbi_annotation_receipt.json"
    ncbi = load(ncbi_path) if ncbi_path.is_file() else None
    if ncbi is not None and (not replay or ncbi["parent_sha256"] != digest(receipt_path)
            or ncbi["mapping_sha256"] != digest(ncbi_path.with_name("ncbi_mapping.csv"))
            or ncbi["roster_sha256"] != replay[1]["roster_sha256"]):
        raise ValueError("A02 NCBI replay does not match the audited panel")
    checkpoints = defaultdict(list)
    for assay, rows in records.items():
        if {r["sequence_sha256"] for r in rows} != scores.keys() or {r["reaction_smiles"] for r in rows} != {queries[assay]}:
            raise ValueError(f"A02 frozen roster or reaction differs from scores for {assay}")
        rhea_ids = {row["rhea"] for row in rows}
        if len(rhea_ids) != 1:
            raise ValueError(f"A02 Rhea annotation is inconsistent within {assay}")
        labels = eligible(rows)
        positives = {key for key, row in labels.items() if row["status"] == "detected"}
        meta = {"mode": "fixed", "dataset_id": "A02", "assay_id": assay, "rhea": rhea_ids.pop(),
                "scope": "historical_sugar_phosphate_subset",
                "exposure": "retrospective", "source_sha256": proof["database_sha256"]}
        fusion = {key: value["scores"][assay]["ensemble"] for key,value in scores.items()}
        evaluate_ranks(tables, meta, "R3", fusion, labels, positives)
        exposure_sensitivity(tables, meta, rows, fusion, labels, exposure, archive_homologs)
        sets = a02_retrieval_evidence(tables, meta, labels, positives, replay, ncbi, scores.keys(), queries[assay])
        sets["R3_threshold_0.5"] = {key for key,value in fusion.items() if value >= .5}
        for method, hits in sets.items():
            tables["experimental_hit_rate"].append({**meta, "method": method, **metric(hits, labels, positives)})
        fixed_family_coverage(tables, meta, sets, labels, positives, "observed_sfld_subgroup_coverage")
        r0 = "R0_Rhea_UniProt_NCBI_linked" if ncbi is not None else "R0_UniProt_EC_Rhea"
        fixed_set_ablation(tables, meta, sets, {"R0": r0, "R2": "R2", "R3": "R3_threshold_0.5"}, labels, positives)
        compared = {code: hits for code, hits in sets.items() if code in {r0, "R2", "R3_threshold_0.5"}}
        pairs = list(combinations(compared, 2))
        if {"R2a", "R2b"} <= sets.keys():
            pairs.append(("R2a", "R2b"))
        for left, right in pairs:
            a, b = sets[left], sets[right]
            tables["fixed_a02_pairwise"].append({**meta, "left": left, "right": right, **metric(a | b, labels, positives),
                 "intersection": len(a & b), "left_only_detected": len((a - b) & positives),
                 "right_only_detected": len((b - a) & positives)})
        for checkpoint in proof["checkpoints"]:
            label = "R3_" + Path(checkpoint).stem.split("seed")[-1]
            evaluate_ranks(tables, meta, label, {key: entry["scores"][assay]["members"][checkpoint]["probability"]
                                                for key,entry in scores.items()}, labels, positives)
        checkpoint_metrics(checkpoints, meta, {key: item["scores"][assay] for key, item in scores.items()},
                           scores.keys(), {key: {"accession": labels[key]["enzyme_id"], "family": labels[key]["family"]}
                                           for key in positives})
    for name, rows in checkpoints.items():
        tables[f"fixed_a02_{name}"].extend(rows)


def run(root):
    audit = root / "testset_audit"
    if not (audit / "training_receipt.json").is_file():
        raise FileNotFoundError("Complete the experimental exposure audit before reporting benchmark outcomes")
    observations = [json.loads(line) for line in (audit / "observations.jsonl").open(encoding="utf-8")
                    if line.startswith(('{"dataset_id": "A00"', '{"dataset_id": "A01"', '{"dataset_id": "A02"'))]
    with (audit / "leakage_audit.csv").open(encoding="utf-8-sig", newline="") as stream:
        exposure = {row["experiment_id"]: row for row in csv.DictReader(stream) if row["dataset_id"] in {"A00","A01","A02"}}
    homology = audit / "training_homology.csv"
    homologs = set()
    homology_sha = None
    if homology.is_file():
        proof = load(audit / "training_homology_receipt.json")
        homology_sha = digest(homology)
        if proof["records_sha256"] != homology_sha or proof["observations_sha256"] != digest(audit / "observations.jsonl"):
            raise ValueError("Extended archive homology does not match the frozen observations")
        with homology.open(encoding="utf-8-sig", newline="") as stream:
            homologs = {row["assay_sequence_sha256"] for row in csv.DictReader(stream) if row["status"] == "observed"}
    tables = defaultdict(list)
    mode_open(tables, root, observations)
    mode_fixed(tables, observations, root, exposure, homologs)
    mode_a02(tables, observations, exposure, homologs, root)
    for name, rows in tables.items():
        write_csv(root / f"{name}.csv", rows)
    grouped = defaultdict(list)
    for row in tables["recall_at_k"]:
        if row["recall"] is not None:
            grouped[row["mode"],row.get("dataset_id", "A00"),row["method"],row["k"]].append(row["recall"])
    write_csv(root / "recall_macro.csv", [{"mode": mode, "dataset_id": ds, "method": method, "k": k,
               "macro_recall": mean(values), "eligible_tasks": len(values)} for (mode,ds,method,k),values in grouped.items()])
    write_json(root / "assay_evaluation_receipt.json", {"observations_sha256": digest(audit / "observations.jsonl"),
               "leakage_sha256": digest(audit / "leakage_audit.csv"), "training_homology_sha256": homology_sha,
               "tables": {key: len(rows) for key,rows in tables.items()}})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/phase3_ablation_final")
    run(parser.parse_args().output)
