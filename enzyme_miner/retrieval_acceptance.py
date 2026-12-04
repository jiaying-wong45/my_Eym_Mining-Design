"""Run and audit the existing retrieval paths for two historical reaction queries."""

import argparse
import json
from collections import Counter
from functools import partial
from pathlib import Path
from unittest.mock import patch

from .screening_retrieval import WORK
from .sources import RAW, digest, write_json


CASES = {"cellobiose": ("RHEA:30680", "gao2014", "cellobiose_hydrolysis"),
         "ethyl_acetate": ("RHEA:58149", "esterase2018", "ethyl_acetate_hydrolysis")}
EC_RUNS = {
    "cellobiose": ("Cellulomonas fimi", "cellobiose_mapped_strain_agent_acceptance.local.json"),
    "ethyl_acetate": ("", "ethyl_acetate_mapped_agent_acceptance.local.json"),
}


def read(path):
    return json.loads(path.read_bytes())


def run_agent(work, *, refresh=False):
    from .agent import execute
    from .ncbi_candidates import sync_ncbi
    from .pipeline import ec_retrieval_plan, resolve
    from .sources import candidate_catalogue_job, fetch

    for case, (reaction, _, _) in CASES.items():
        if refresh:
            key, (step,), _ = resolve(reaction)
            step["ec_retrieval"] = ec_retrieval_plan(step, sync=True)
            if job := candidate_catalogue_job(key, step):
                fetch(*job, refresh=True)
            sync_ncbi(key, step, refresh_search=True)
        # Keep the real online retrieval and production prediction paths. This audit does not use
        # structure providers or a model-written summary.
        with patch("enzyme_miner.agent.StructureSearch", return_value=None), \
                patch("enzyme_miner.agent.summarize", return_value=None):
            result = execute(reaction, limit=5, sync=True, exploratory_models=True,
                             weights={"kcat": 1, "tm": 1, "solubility": 1},
                             skip_literature=True, sync_literature=False)
        result["acceptance_fresh_search"] = refresh
        path = work / f"{case}_agent_acceptance.local.json"
        write_json(path, result)
        print(f"{reaction} frozen through agent.execute -> {path}", flush=True)


def run_ec_integration(work, *, refresh=False):
    from .agent import execute, fetch, sync_ncbi

    for case, (species, filename) in EC_RUNS.items():
        path = work / filename
        with patch("enzyme_miner.agent.StructureSearch", return_value=None), \
                patch("enzyme_miner.agent.summarize", return_value=None), \
                patch("enzyme_miner.agent.fetch", wraps=partial(fetch, refresh=refresh)), \
                patch("enzyme_miner.agent.sync_ncbi", wraps=partial(sync_ncbi, refresh_search=refresh)):
            result = execute(CASES[case][0], species=species, limit=5, sync=True,
                             skip_literature=True, sync_literature=False)
        result["acceptance_fresh_search"] = refresh
        write_json(path, result)
        print(f"{CASES[case][0]} frozen through agent.execute -> {path}", flush=True)


def run_cellobiose(work):
    from concurrent.futures import ThreadPoolExecutor
    from .screening_retrieval import ROUTES, fetch_channel

    routes = ROUTES["cellobiose"]
    with ThreadPoolExecutor(max_workers=len(routes)) as workers:
        results = {name: result for (name, _), result in zip(
            routes, workers.map(lambda route: fetch_channel(route[1], refresh=True), routes), strict=True)}
    write_json(work / "cellobiose_engineering_fresh.local.json", results)


def uniref_check():
    from .pipeline import verified_snapshot
    from .seeds import uniref_members, uniref_seed_job
    from .sources import fetch

    # An unrelated API engineering fixture. It is never passed into either retrieval experiment.
    path, job = uniref_seed_job("Q8KQK1")
    receipt = fetch(*job)
    snapshot = verified_snapshot(path)
    if not receipt["complete"] or not snapshot:
        raise ValueError("Unable to verify the UniRef cluster search")
    stages = []
    for cluster in snapshot["results"]:
        result = uniref_members(cluster, online=True)
        stages.append({"cluster": cluster["id"], "preview_members": len(cluster.get("members", ())),
                       "expected_members": cluster["memberCount"], "downloaded_members": len(result["records"]),
                       "complete": result["complete"], "error": result["error"]})
    if not stages:
        raise ValueError("UniRef fixture cluster is no longer available")
    return stages


def positives_for(case):
    from .screening import read_panel

    _, panel_name, query_id = CASES[case]
    panel, proteins = read_panel(panel_name)
    query = next(item for item in panel["queries"] if item["id"] == query_id)
    return {accession: proteins[accession] for accession, status in query["observations"].items() if status == "detected"}


def agent_summary(path, case):
    from .pipeline import verified_snapshot

    result = read(path)
    step, = result["steps"]
    candidates = result["candidate_pool"][step["id"]]
    by_sequence = {candidate["sequence"]: candidate for candidate in candidates}
    if len(by_sequence) != len(candidates):
        raise ValueError("The unseeded main pool contains duplicate sequences")
    coverage = step["query_rows"]
    counts = {key: value for key, value in coverage.items() if key != "excluded_records"}
    counts["excluded_by_source"] = dict(Counter(item["source_file"] for item in coverage["excluded_records"]))
    evidence_path = RAW / coverage["ncbi_evidence_file"]
    evidence = verified_snapshot(evidence_path)
    if evidence is None or evidence["channels"] != coverage["ncbi_independent_channels"]:
        raise ValueError("The saved NCBI evidence does not match the main execution")
    if dict(Counter(item["status"] for item in evidence["mappings"])) != coverage["ncbi_mapping_statuses"]:
        raise ValueError("The saved NCBI mapping tallies do not match the main execution")
    source_counts = Counter("NCBI" if row["source"].startswith("https://www.ncbi.nlm.nih.gov/protein/")
                            else "UniProt" for row in candidates)
    if coverage["ncbi_unique_sequences_added"] != source_counts["NCBI"]:
        raise ValueError("Candidate counts disagree between retrieval and production ranking")
    matches = {accession: by_sequence[protein["sequence"]]["accession"] if protein["sequence"] in by_sequence else None
               for accession, protein in positives_for(case).items()}
    return {
        "entry_point": "enzyme_miner.agent.execute", "online_retrieval": True, "seed_accessions": [],
        "fresh_provider_search": result.get("acceptance_fresh_search", False),
        "structure_and_summary_services_disabled": True, "raw_run_sha256": digest(path),
        "reaction": CASES[case][0], "species_filter": result["species_filter"],
        "rhea": step["rhea"], "ec_from_resolver": step["ec"], "ec_retrieval": step.get("ec_retrieval"),
        "coverage": counts, "candidate_count": len(candidates), "candidate_sequence_sources": dict(source_counts),
        "excluded_accessions": coverage["excluded_records"],
        "ncbi_evidence_sha256": digest(evidence_path),
        "ncbi_mapping_exceptions": [item for item in evidence["mappings"] if item["status"] != "same_sequence"],
        "displayed_top_k": len(step["candidates"]), "known_positive_candidates": matches,
        "positive_hits": sum(bool(candidate) for candidate in matches.values()),
        "known_positives": len(matches),
        "complete_property_scores": (step.get("performance_prediction") or {}).get("complete_scores"),
        "ncbi_predicted_candidates": sum(
            set(("kcat", "tm", "solubility")) <= row["performance"].keys()
            and row["source"].startswith("https://www.ncbi.nlm.nih.gov/protein/") for row in candidates),
        "trace": [event for event in result["tool_trace"] if event["tool"] in
                  {"resolve_reaction", "resolve_retrieval_ec", "fetch_uniprot", "fetch_ncbi",
                   "retrieve_and_rank", "predict_performance"}],
    }


def audit_ec_integration(work):
    from .benchmarks import fingerprint

    cellobiose, ester = (
        agent_summary(work / filename, case) for case, (_, filename) in EC_RUNS.items()
    )
    for run in (cellobiose, ester):
        if not (run["coverage"]["retrieval_complete"] and run["coverage"]["ncbi_search_complete"]):
            raise ValueError(f"Provider retrieval is incomplete for {run['reaction']}")
    original = read(work / "retrieval_engineering_acceptance.json")["main_agent_runs"]
    prior_ester = original["ethyl_acetate"]["coverage"]
    current_ester = ester["coverage"]
    unchanged = (
        prior_ester["query_url"] == current_ester["query_url"]
        and {key: val["query"] for key, val in prior_ester["ncbi_independent_channels"].items()}
        == {key: val["query"] for key, val in current_ester["ncbi_independent_channels"].items()}
    )
    control_path = work / "cellobiose_rhea_only_strain_agent_acceptance.local.json"
    summary = {
        "protocol": "Only reaction identifiers and the declared species filter were supplied to retrieval. "
                    "Assay observations were compared by exact sequence after the candidates were frozen. "
                    "Structure, literature lookup and exploratory property prediction were disabled.",
        "cellobiose_rhea_only_species_control": agent_summary(control_path, "cellobiose") if control_path.exists() else None,
        "cellobiose_with_mapped_ec_species": cellobiose,
        "ethyl_acetate_after": ester,
        "ethyl_acetate_queries_unchanged": unchanged,
    }
    count_path = work / "cellobiose_global_ncbi_ec_count.local.json"
    if count_path.exists():
        summary["cellobiose_global_ncbi_ec_count_probe"] = read(count_path)
    global_path = work / "cellobiose_mapped_global_agent_acceptance.local.json"
    if global_path.exists():
        evidence = read(global_path)
        hashes = evidence.pop("candidate_sequence_hashes")
        evidence["coverage"].pop("excluded_records")
        matches = {accession: hashes.get(fingerprint(protein["sequence"]))
                   for accession, protein in positives_for("cellobiose").items()}
        summary["cellobiose_global_agent"] = {
            **evidence, "raw_run_sha256": digest(global_path), "candidate_count": len(hashes),
            "known_positive_candidates": matches, "known_positives": len(matches),
            "positive_hits": sum(accession is not None for accession in matches.values()),
        }
    return summary


def cellobiose_summary(path, before):
    from .benchmarks import fingerprint
    from .screening_retrieval import exclusion_reason, merge_stage

    snapshot = read(path)
    if set(snapshot) != {"reaction", "ec"}:
        raise ValueError("Expected the historical cellobiose Rhea and EC channels")
    releases = {part["release"] for part in snapshot.values()}
    if len(releases) != 1:
        raise ValueError("The fresh snapshot spans different UniProt releases")
    pool, entries, channels = {}, set(), {}
    for name, block in snapshot.items():
        records = block["records"]
        entries.update(row["Entry"] for row in records)
        accepted = merge_stage(pool, records, name, historical_quality_policy=True)
        exclusions = [{"accession": row["Entry"], "reason": reason} for row in records
                      if (reason := exclusion_reason(row, historical_quality_policy=True))]
        channels[name] = {"query": block["query"], "database_matches": block["total"], "downloaded": len(records),
                          "pages": len(block["pages"]), "complete": block["complete"],
                          "accepted_records": accepted, "excluded_records": exclusions, "error": block["error"]}
    matches = {accession: pool.get(fingerprint(p["sequence"]), {})
               for accession, p in positives_for("cellobiose").items()}
    complete = all(channel["complete"] for channel in channels.values())
    return {"release": next(iter(releases)), "fresh_api_run": True, "snapshot_sha256": digest(path),
            "complete": complete, "recall_is_lower_bound": not complete,
            "before": {key: before[key] for key in ("unique_downloaded_accessions", "unique_sequences",
                                                   "known_positives", "recovered_positives")},
            "downloaded_accessions": len(entries), "deduplicated_candidates": len(pool), "channels": channels,
            "known_positive_candidates": {accession: {"accessions": list(hit.get("records", {})),
                                                       "channels": hit.get("channels", [])}
                                          for accession, hit in matches.items()},
            "recovered_positives": sum(bool(hit) for hit in matches.values()),
            "known_positives": len(matches)}


def audit(work, fresh_cellobiose):
    main = {case: agent_summary(work / f"{case}_agent_acceptance.local.json", case) for case in CASES}
    previous = read(work / "uniprot_retrieval_comparison.json")
    previous_ncbi = read(work / "ncbi_retrieval_validation.json")
    cellobiose = cellobiose_summary(fresh_cellobiose, previous["cases"]["cellobiose"]["before"])
    diagnostic = previous_ncbi["post_freeze_ncbi_index_checks"]
    indexed = set(diagnostic["ncbi_index"]["records"])
    matched_routes = {accession for name, result in diagnostic.items() if name != "ncbi_index"
                      for accession in result.get("records", ())}
    ethyl_checks = []
    for check in previous_ncbi["known_positive_checks"]:
        accession = check["assay_accession"]
        mapped = [record["accession"] for record in check["identifier_evidence"]["ncbi"]
                  if record.get("same_sequence")]
        found = main["ethyl_acetate"]["known_positive_candidates"][accession]
        cds = check["cds_disagreement"]
        if found:
            reason = "exact_assay_sequence_in_main_pool"
        elif cds and cds.get("retrieved_assay_disagreeing_variant"):
            reason = "ncbi_version_retrieved_but_two_residues_differ_from_assay"
        elif mapped and all(identifier in indexed and identifier not in matched_routes for identifier in mapped):
            reason = "exact_sequence_indexed_by_ncbi_but_outside_all_tested_query_results"
        else:
            reason = "available_checks_do_not_resolve_missing_candidate"
        ethyl_checks.append({"assay_accession": accession, "main_pool_accession": found, "reason": reason,
                             "exact_ncbi_accessions_checked": mapped, "cds_disagreement": cds})
    return {"protocol": "No benchmark accessions, sequences, or family labels were passed to retrieval.",
            "uniref_provider_check": uniref_check(),
            "main_agent_runs": main, "cellobiose_rhea_ec_benchmark": cellobiose,
            "ethyl_acetate_previous": {key: previous_ncbi[key] for key in
                                       ("candidate_count", "known_positives", "recovered_positives", "ncbi_unique_sequences_added")},
            "ethyl_acetate_positive_checks": ethyl_checks,
            "archived_post_freeze_ncbi_audit_sha256": digest(work / "ncbi_retrieval_validation.json")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("run-agent", "run-cellobiose", "audit", "run-ec-integration", "audit-ec-integration"))
    parser.add_argument("--work", default=WORK, type=Path)
    parser.add_argument("--cellobiose-snapshot", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--refresh", action="store_true", help="Refresh the provider searches before running the agent")
    args = parser.parse_args()
    if args.phase == "run-agent":
        run_agent(args.work, refresh=args.refresh)
    elif args.phase == "run-cellobiose":
        run_cellobiose(args.work)
    elif args.phase == "run-ec-integration":
        run_ec_integration(args.work, refresh=args.refresh)
    elif args.phase == "audit-ec-integration":
        report = args.work / "retrieval_engineering_acceptance.json"
        result = read(report)
        section = result.get("rhea_ec_main_flow_integration", {})
        result["rhea_ec_main_flow_integration"] = {**section, **audit_ec_integration(args.work)}
        write_json(args.out or report, result)
    else:
        path = args.cellobiose_snapshot or args.work / "cellobiose_engineering_fresh.local.json"
        output = args.out or args.work / "retrieval_engineering_acceptance.json"
        write_json(output, audit(args.work, path))
        print(f"Engineering acceptance evidence -> {output}")


if __name__ == "__main__":
    main()
