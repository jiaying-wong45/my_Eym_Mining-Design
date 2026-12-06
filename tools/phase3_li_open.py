"""Run the A03 open retrieval benchmark on the current frozen production library."""

import argparse
from collections import defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
import shutil
from time import perf_counter

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.ezhit_remote import configured_profile, run_cci
from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import locate_archive
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256, RHEA_ID, annotation_index, in_library, library_context
from enzyme_miner.mining_homology import homology_retrieval
from enzyme_miner.mining_pfam_cache import load_scan
from enzyme_miner.multichannel import AGENT_CONFIG, DRFP_INDEX, annotation_retrieval, full_similarity, store_channel
from enzyme_miner.ncbi_candidates import entrez_search_url, fasta_records, ncbi_request, search_routes
from enzyme_miner.screening_retrieval import fetch_channel
from enzyme_miner.sources import RAW, ROOT, digest, write_json
from enzyme_miner.uniprot_paging import page_cache_path, validate_next
from tools.phase3_a02_retrieval import sha
from tools.phase3_ablation import checkpoint_metrics, scores_by_channel, write_csv
from tools.phase3_assay_evaluation import evaluate_ranks, fixed_set_ablation, metric
from tools.phase3_gao_references import MMSEQS
from tools.phase3_li_compare import csv_rows, inputs
from tools.phase3_li_panel import WORK as FIXED_WORK, REPORT as FIXED_REPORT, verified_reactions


WORK = ROOT / "data/agent_multichannel/expansion/phase3-a03-open-frozen-v2"
REPORT = FIXED_REPORT / "open_frozen_v2"


def prepare():
    library, context = library_context(CURRENT_LIBRARY)
    roster, fixed_sha, queries, fixed = inputs()
    if not context["complete"] or context["sha256"] != CURRENT_SHA256 or fixed["open_library_sha256"] != CURRENT_SHA256:
        raise ValueError("A03 open run requires the identical frozen production library")
    known = locate_archive(FIXED_WORK.name, FIXED_WORK / "cci_result")
    if known is None:
        raise FileNotFoundError("The completed A03 fixed score package is unavailable")
    scores, score_queries, model = read_full_scores(known)
    if (model["source_library_sha256"] != fixed_sha or scores.keys() != roster["proteins"].keys()
            or score_queries != {name: item["reaction_smiles"] for name,item in queries.items()}):
        raise ValueError("A03 cached fixed scores do not match the selected reactions")
    cached = WORK / "verified_fixed_scores"
    cached.mkdir(parents=True, exist_ok=True)
    for file in ("status.json", "resume_validation.json", "scores.sqlite3"):
        copy = cached / file
        if not copy.is_file():
            shutil.copyfile(known / file, copy)
        if digest(copy) != digest(known / file):
            raise ValueError("A03 reused input differs from its verified source archive")
    q = WORK / "reactions.json"
    frozen_queries = sorted(queries.values(), key=lambda row: row["id"])
    if q.is_file():
        if read_json(q) != frozen_queries:
            raise ValueError("An existing A03 CCI job must keep the same reactions")
    else:
        write_json(q, frozen_queries)
    REPORT.mkdir(parents=True, exist_ok=True)
    write_json(REPORT / "input_receipt.json", {"database": context, "query_sha256": digest(q),
        "fixed_score_database_sha256": model["database_sha256"], "fixed_panel_assay_source": fixed["paper"],
        "expected_reuse_sequences": sorted(scores.keys() & library["proteins"].keys()),
        "labelling_protocol": "historical labels joined only after independent retrieval by exact sequence and reaction"})
    return q, cached


def score():
    q, cached = prepare()
    profile = configured_profile()
    if profile is None:
        raise ValueError("No configured CCI profile")
    code, _, _ = run_cci(profile, WORK, CURRENT_LIBRARY, q, WORK / "inference.log",
                         lambda *_, **info: print(info["url"], flush=True) if "url" in info else None, reuse_full=cached)
    return code


def frozen_annotations(target, annotations):
    rhea, ec = annotations
    directions = {target["rhea"], target["bidirectional"], target["master"]}
    linked = defaultdict(dict)
    for evidence, values, indexed in (("rhea_annotation", directions, rhea), ("full_ec_annotation", target["ec"], ec)):
        for value in values:
            for key, record in indexed.get(value, ()):
                annotated = {int(item) for item in RHEA_ID.findall(record.get("rhea") or "")}
                if target["opposite"] in annotated and not annotated.intersection(directions):
                    continue
                identifier = record.get("record_id", record["accession"])
                item = linked[key].setdefault(identifier, {"source_record": record, "matched_rhea": [], "matched_ec": []})
                field = "matched_rhea" if evidence == "rhea_annotation" else "matched_ec"
                item[field].append(value)
    return {key: list(entries.values()) for key,entries in linked.items()}


def live_providers():
    """Replay the predeclared three Rhea/EC plans against the real providers."""
    from enzyme_miner.pipeline import resolve

    library, context = library_context(CURRENT_LIBRARY)
    _, _, queries, fixed = inputs()
    work = WORK / "provider_annotation"
    for name in queries:
        target = fixed["assays"][name]
        identifier = str(target["rhea"])
        plan = resolve(f"RHEA:{identifier}")
        step = plan[1][0]
        if (step["rhea"] != [target["master"]] or step["ec"] != target["ec"]
                or step.get("lookup") or step.get("seed_homolog_accessions")):
            raise ValueError("Unverified Rhea/EC provider plan for A03")
        store_channel(work, "annotation", identifier, lambda: in_library(
            annotation_retrieval(f"RHEA:{identifier}", "", online=True, resolved=plan), library, context), database=context)


def probe_ncbi():
    """Record provider-reported totals without treating them as downloaded candidates."""
    from enzyme_miner.pipeline import ec_retrieval_plan, resolve

    _, _, queries, fixed = inputs()
    searches = []
    for name in queries:
        reaction = fixed["assays"][name]["rhea"]
        _, (step,), _ = resolve(f"RHEA:{reaction}")
        step = {**step, "ec_retrieval": ec_retrieval_plan(step)}
        for route, expression in search_routes(step).items():
            url = entrez_search_url(expression, history=False)
            row = {"assay_id": name, "rhea": reaction, "route": route, "expression": expression, "url": url}
            try:
                result = json.loads(ncbi_request(url, "application/json"))["esearchresult"]
                row.update(provider_reported_count=int(result["count"]), query_translation=result.get("querytranslation"),
                           provider_warnings=result.get("warninglist"), provider_errors=result.get("errorlist"))
            except (OSError, KeyError, ValueError) as exc:
                row.update(error=str(exc))
            searches.append(row)
    write_json(REPORT / "ncbi_provider_counts.json", {"status": "counts_only_no_sequence_download", "searches": searches})


def native_reference(name, fixed_roster):
    fixed = FIXED_REPORT / name
    prior = read_json(fixed / "receipt.json")
    if prior["result_sha256"] != digest(fixed / "result.json"):
        raise ValueError("The fixed A03 reference receipt is inconsistent")
    original = read_json(fixed / "result.json")
    source = FIXED_REPORT / "sources"
    refs, profiles = {}, {}
    for accession, row in original["seeds"].items():
        if accession.endswith(".1"):
            path = source / f"{accession}.fasta"
            seq = fasta_records(path.read_bytes())[accession]["sequence"]
        else:
            path = source / f"{accession}.json"
            seq = read_json(path)["sequence"]["value"]
        meta = read_json(path.with_name(path.name + ".meta.json"))
        if (digest(path) != meta["sha256"] or sha(seq) != row["sequence_sha256"]
                or row["sequence_sha256"] in fixed_roster):
            raise ValueError("Independent reference sequence cannot be verified")
        refs[accession] = {**row, "sequence": seq}
    for accession, profile in original["tools"]["hmmer"]["profiles"].items():
        profiles[accession] = profile["seeds"]
    return refs, profiles, source, prior["result_sha256"]


def put_candidates(path, rows):
    materialized = json.dumps(rows, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    path.write_bytes(gzip.compress(materialized, mtime=0))
    return {"file": path.name, "sha256": digest(path), "candidates": len(rows)}


def run_homology(refs, profiles, library, sources, output, scan, thresholds):
    database_folder = ROOT / "results/phase3_final/expanded_homology/mmseqs_databases"
    result = homology_retrieval(refs, profiles, library, MMSEQS, sources, output, indexed=True,
                               scan_loader=lambda: scan, database_folder=database_folder, **thresholds)
    log = output / "mmseqs.log"
    if "mmseqs" not in result["errors"] or not log.is_file() or "Failed to mmap" not in log.read_text(encoding="utf-8"):
        return result
    indexed_log = output / "indexed_memory_error.log"
    shutil.copyfile(log, indexed_log)
    complete = homology_retrieval(refs, profiles, library, MMSEQS, sources, output, indexed=False,
                                  scan_loader=lambda: scan, database_folder=database_folder, **thresholds)
    complete["indexed_retry"] = {"initial_error": result["errors"]["mmseqs"], "initial_log_sha256": digest(indexed_log),
                                  "retry": "native MMseqs2 ungapped prefilter on the same complete frozen sequence database"}
    return complete


def retrieve():
    roster, _, queries, prior = inputs()
    prepare()
    library, context = library_context(CURRENT_LIBRARY)
    lookup = annotation_index(CURRENT_LIBRARY, context["sha256"])
    from enzyme_miner.drfp_catalogue import DEFAULT
    if digest(DEFAULT) != prior["catalogue_sha256"]:
        raise ValueError("Open DRFP index differs from the verified A03 chemistry build")
    catalogue, config = verified_reactions(), read_json(AGENT_CONFIG)
    legacy = read_json(DRFP_INDEX)
    scan = load_scan(library, context["sha256"])
    results = {}
    for name in queries:
        target = catalogue[prior["assays"][name]["rhea"]]
        output = REPORT / name
        output.mkdir(parents=True, exist_ok=True)
        start = perf_counter()
        r0 = frozen_annotations(target, lookup)
        r0_runtime = perf_counter() - start
        live_path = WORK / "live_annotation" / "annotation" / str(target["rhea"]) / "status.json"
        live = read_json(live_path) if live_path.is_file() else {"status": "not_run", "complete": False}
        write_json(output / "standard_live_annotation_status.json", live)
        start = perf_counter()
        r1 = full_similarity({"index_query": f"RHEA:{target['rhea']}"}, str(target["rhea"]),
                             config["minimum_drfp_tanimoto"], library, context, legacy)
        r1_runtime = perf_counter() - start
        excluded_self = {target["rhea"], target["opposite"], target["master"], target["bidirectional"]}
        r1_rows = {}
        for row in r1["candidates"]:
            evidence = [item for item in row["evidence"] if item["source_rhea"] not in excluded_self]
            if evidence:
                r1_rows[row["sequence_id"]] = evidence
        refs, profiles, sources, original = native_reference(name, roster["proteins"])
        start = perf_counter()
        r2 = run_homology(refs, profiles, library, sources, output, scan, config["sequence_thresholds"])
        r2_runtime = perf_counter() - start
        r2_rows = {row["sequence_id"]: {k: v for k,v in row.items() if k not in {"sequence", "records"}}
                   for row in r2.pop("candidates")}
        write_json(output / "drfp_receipt.json", {k: v for k,v in r1.items() if k not in {"candidates", "matched_reactions"}})
        write_json(output / "homology_receipt.json", r2)
        results[name] = {
            "rhea": target["rhea"], "R0_live": live["status"],
            "R0_frozen": {**put_candidates(output / "r0_frozen.json.gz", r0), "seconds": r0_runtime,
                          "complete": True, "scope": "Rhea and full EC on the archived sources in the frozen library"},
            "R1": {**put_candidates(output / "r1.json.gz", r1_rows), "seconds": r1_runtime,
                   "complete": r1["complete"], "association_scope": r1["association_scope"],
                   "structural_matches": len(r1["matched_reactions"]), "directed_records": r1["index_reactions"],
                   "candidate_count_before_removing_target": len(r1["candidates"]),
                   "excluded_same_reaction_directions": sorted(excluded_self)},
            "R2": {**put_candidates(output / "r2.json.gz", r2_rows), "seconds": r2_runtime,
                   "complete": r2["complete"], "status": r2["status"], "seed_fixed_receipt_sha256": original,
                   "native_receipt_sha256": digest(output / "homology_receipt.json")},
        }
    write_json(REPORT / "retrieval_receipt.json", {"database": context, "assays": results,
        "fixed_test_sequences_excluded_from_r2_seeds": len(roster["proteins"])})


def read_candidates(folder, receipt, scope):
    name = folder / receipt["file"]
    if digest(name) != receipt["sha256"]:
        raise ValueError("Open candidate artifact differs from its channel receipt")
    data = json.loads(gzip.decompress(name.read_bytes()))
    if not data.keys() <= scope or len(data) != receipt["candidates"]:
        raise ValueError("Open candidate output violates the frozen search space")
    return data


def archive_live_provider(folder, rhea, scope, database):
    source = WORK / "provider_annotation" / "annotation" / str(rhea)
    receipt_path = source / "status.json"
    archived_receipt = folder / "direct_live_annotation_status.json"
    if not receipt_path.is_file():
        if archived_receipt.is_file():
            receipt = read_json(archived_receipt)
            if receipt["database"] != database or receipt["query"] != str(rhea):
                raise ValueError("Archived live annotation replay has inconsistent database or reaction")
            if "projected_artifact" in receipt:
                return receipt, read_candidates(folder, receipt["projected_artifact"], scope)
            if receipt["status"] == "failed":
                return receipt, {}
        return {"status": "no_terminal_receipt", "complete": False}, {}
    receipt = read_json(receipt_path)
    path = source / "candidates.json"
    if receipt["database"] != database or receipt["query"] != str(rhea) or digest(path) != receipt["candidate_sha256"]:
        raise ValueError("Live annotation replay has inconsistent database or candidate receipt")
    data = {row["sequence_id"]: {"accession": row["accession"], "retrieval_evidence": row["retrieval_evidence"]}
            for row in read_json(path)}
    if not data.keys() <= scope or len(data) != receipt["candidate_count"]:
        raise ValueError("Live annotation replay is outside the frozen search scope")
    artifact = put_candidates(folder / "r0_live_providers.json.gz", data)
    saved = {**receipt, "projected_artifact": artifact}
    write_json(archived_receipt, saved)
    return saved, data


def archive_live_uniprot(folder, rhea, scope):
    catalogue = RAW / f"rhea_{rhea}_reaction_catalogue.json"
    metadata = catalogue.with_name(catalogue.name + ".meta.json")
    for name in ("live_uniprot_scope_receipt.json", "compact_uniprot_receipt.json"):
        saved = folder / name
        if saved.is_file():
            fixed = read_json(saved)
            if fixed["complete"]:
                return fixed, read_candidates(folder, fixed["projected_artifact"], scope)
    if not metadata.is_file():
        return {"status": "no_terminal_uniprot_receipt", "complete": False}, {}
    receipt = read_json(metadata)
    if not receipt["complete"]:
        return {"status": "uniprot_incomplete", "complete": False}, {}
    if digest(catalogue) != receipt["sha256"]:
        raise ValueError("UniProt catalogue does not match the verified provider receipt")
    first, = receipt["query_urls"]
    url = first
    releases, seen, pages = set(), set(), []
    data = defaultdict(list)
    while url:
        path = page_cache_path(RAW / "uniprot_pages", url)
        page = json.loads(gzip.decompress(path.read_bytes()))
        if page["url"] != url or page["total"] != receipt["total_hits"]:
            raise ValueError("UniProt page differs from the verified catalogue")
        releases.add(page["release"])
        pages.append({"url": url, "sha256": digest(path), "records": len(page["records"])})
        for row in page["records"]:
            accession = row["primaryAccession"]
            if accession in seen:
                raise ValueError("Repeated accession in the verified live UniProt pages")
            seen.add(accession)
            field = row.get("sequence", {}).get("value") or ""
            key = sha(field)
            if key in scope:
                data[key].append({"accession": accession, "entry_type": row["entryType"],
                    "organism": row.get("organism", {}).get("scientificName"),
                    "catalytic_activity": [report for report in row.get("comments", ())
                                           if report["commentType"] == "CATALYTIC ACTIVITY"]})
        url = validate_next(first, url, page["next"]) if page["next"] else None
        if len(pages) > receipt["page_count"]:
            raise ValueError("Unexpected terminal state in the UniProt cursor chain")
    if releases != {receipt["release"]} or len(seen) != receipt["downloaded"] or len(pages) != receipt["page_count"]:
        raise ValueError("Live UniProt projection did not consume every verified result")
    scope_receipt = {"complete": True, "status": "verified_complete_uniprot_pages", "provider_metadata": receipt,
                     "pages": pages, "projected_artifact": put_candidates(folder / "r0_live_uniprot.json.gz", data)}
    write_json(folder / "live_uniprot_scope_receipt.json", scope_receipt)
    return scope_receipt, data


def live_uniprot():
    """Use the complete cursor API with only the fields needed for the open study."""
    library, _ = library_context(CURRENT_LIBRARY)
    _, _, queries, fixed = inputs()
    scope = library["proteins"].keys()
    for name in queries:
        target = fixed["assays"][name]
        folder = REPORT / name
        folder.mkdir(parents=True, exist_ok=True)
        completed, _ = archive_live_uniprot(folder, target["rhea"], scope)
        if completed["complete"]:
            print(name, "reused", completed["projected_artifact"]["candidates"], flush=True)
            continue
        expression = " OR ".join([*(f"ec:{ec}" for ec in target["ec"]), f"rhea:{target['master']}"])
        results = fetch_channel(expression, cache=WORK / "uniprot_compact_pages")
        rows = results.pop("records")
        data = defaultdict(list)
        for row in rows:
            key = sha(row["Sequence"])
            if key in scope:
                data[key].append({field: value for field,value in row.items() if field != "Sequence"})
        status = {**results, "status": "verified_complete_uniprot_pages" if results["complete"] else "uniprot_incomplete",
                  "downloaded_records": len(rows), "projected_artifact": put_candidates(folder / "r0_live_uniprot.json.gz", data)}
        write_json(folder / "compact_uniprot_receipt.json", status)
        print(name, status["status"], len(rows), len(data), flush=True)


def evaluate():
    library, context = library_context(CURRENT_LIBRARY)
    scope = library["proteins"].keys()
    frozen = read_json(REPORT / "input_receipt.json")
    retrieved = read_json(REPORT / "retrieval_receipt.json")
    _, _, queries, fixed = inputs()
    archive = locate_archive(WORK.name, WORK / "cci_result")
    if archive is None:
        raise FileNotFoundError("The complete A03 open CCI score archive has not arrived")
    scores, model_queries, proof = read_full_scores(archive)
    reused = read_json(archive / "cross_library_reuse.json")
    if (frozen["database"] != context or retrieved["database"] != context
            or proof["source_library_sha256"] != context["sha256"] or scores.keys() != scope
            or model_queries != {name: row["reaction_smiles"] for name,row in queries.items()}
            or reused["target_library_sha256"] != context["sha256"]
            or reused["source"]["database_sha256"] != frozen["fixed_score_database_sha256"]):
        raise ValueError("Open annotation, model and experiment inputs differ")
    prior_archive = locate_archive(FIXED_WORK.name, WORK / "verified_fixed_scores")
    if prior_archive is None:
        raise FileNotFoundError("The verified fixed A03 score archive is unavailable")
    prior, prior_queries, prior_proof = read_full_scores(prior_archive)
    if prior_proof["database_sha256"] != frozen["fixed_score_database_sha256"] or prior_queries != model_queries:
        raise ValueError("The fixed A03 score archive does not match the reused inputs")
    keys = {key for key,value in scores.items() if value.get("reused_full_score_database_sha256")}
    if sorted(keys) != frozen["expected_reuse_sequences"] or len(keys) != reused["matching_complete_sequences"]:
        raise ValueError("The full run did not reuse the identical fixed sequences")
    if any(scores[key]["scores"] != prior[key]["scores"] for key in keys):
        raise ValueError("Reused raw checkpoint outputs differ from the fixed A03 experiment")
    observations = FIXED_REPORT / "source_assays.csv"
    if digest(observations) != fixed["observation_sha256"]:
        raise ValueError("A03 source assay labels changed after freezing")
    by_assay = defaultdict(dict)
    for row in csv_rows(observations):
        record = {**row, "measurement": float(row["original_activity"])}
        by_assay[row["assay_id"]][row["sequence_sha256"]] = record
    exposure_path = FIXED_REPORT / "sequence_reaction_exposure.csv"
    exposure_receipt = read_json(FIXED_REPORT / "evaluation_receipt.json")
    if digest(exposure_path) != exposure_receipt["files"][exposure_path.name]:
        raise ValueError("A03 exposure annotations differ from the fixed experiment audit")
    per_pair = {(row["assay_id"], row["sequence_sha256"]): row for row in csv_rows(exposure_path)}
    tables = defaultdict(list)
    threshold = read_json(AGENT_CONFIG)["minimum_ezhit_probability"]
    for name, entry in retrieved["assays"].items():
        all_labels = by_assay[name]
        labels = {key: row for key,row in all_labels.items() if key in scope}
        positives = {key for key,row in labels.items() if row["status"] == "detected"}
        all_positives = {key for key,row in all_labels.items() if row["status"] == "detected"}
        meta = {"mode": "open", "dataset_id": "A03", "assay_id": name, "rhea": entry["rhea"],
                "scope": context["version"], "review": "historical retrospective fixed-material experiment"}
        tables["assay_search_space_audit"].append({**meta, "frozen_proteins": len(scope),
            "experiment_sequences": len(all_labels), "experiment_sequences_in_library": len(labels),
            "experiment_positives": len(all_positives), "positive_in_library": len(positives),
            "positive_outside_library": len(all_positives - scope), "positive_coverage": len(positives)/len(all_positives)})
        for key in sorted(all_positives - scope):
            row = all_labels[key]
            tables["out_of_scope_positives"].append({**meta, "sequence_sha256": key, "accession": row["accession"],
                                                    "status": "not_in_search_space"})
        folder = REPORT / name
        candidates = {}
        for code in ("R0_frozen", "R1", "R2"):
            details = entry[code]
            data = read_candidates(folder, details, scope)
            if details["complete"]:
                candidates[code] = data
            tables["channel_completion"].append({**meta, "method": code, "complete": details["complete"],
                "candidate_count": len(data), "wall_seconds": details["seconds"],
                "candidate_sha256": details["sha256"]})
        tables["channel_completion"].append({**meta, "method": "R0_live_default", "complete": False,
                                              "status": entry["R0_live"]})
        live, live_data = archive_live_provider(folder, entry["rhea"], scope, context)
        tables["channel_completion"].append({**meta, "method": "R0_live_provider_replay", "complete": live["complete"],
            "status": live["status"], "candidate_count": len(live_data) if "projected_artifact" in live else None,
            "wall_seconds": live.get("elapsed_seconds"),
            "candidate_sha256": live.get("projected_artifact", {}).get("sha256")})
        uniprot, uniprot_data = archive_live_uniprot(folder, entry["rhea"], scope)
        tables["channel_completion"].append({**meta, "method": "R0_live_uniprot", "complete": uniprot["complete"],
            "status": uniprot["status"], "candidate_count": len(uniprot_data) if uniprot["complete"] else None,
            "candidate_sha256": uniprot.get("projected_artifact", {}).get("sha256")})
        r3 = {key: row["scores"][name] for key,row in scores.items()}
        values = {key: result["ensemble"] for key,result in r3.items()}
        sets = {method: set(group) for method,group in candidates.items()}
        frozen_r0 = sets["R0_frozen"]
        if live["complete"]:
            sets.pop("R0_frozen")
            sets["R0_live_provider_replay"] = set(live_data)
        elif uniprot["complete"]:
            sets.pop("R0_frozen")
            sets["R0_live_uniprot"] = set(uniprot_data)
        sets["R3"] = {key for key,value in values.items() if value >= threshold}
        tables["channel_completion"].append({**meta, "method": "R3", "complete": True,
            "candidate_count": len(sets["R3"]), "scored_proteins": len(scores), "verified_reused_sequences": len(keys),
            "source_shared_multi_query_run": proof["database_sha256"]})
        for code, hits in sets.items():
            others = set().union(*(other for label,other in sets.items() if label != code))
            exclusive = hits-others
            tables["experimental_hit_rate"].append({**meta, "method": code, **metric(hits, labels, positives),
                "unique_candidates": len(exclusive), "unique_detected": len(exclusive & positives)})
        r0_method = next(code for code in sets if code.startswith("R0"))
        if r0_method != "R0_frozen":
            tables["experimental_hit_rate"].append({**meta, "method": "R0_frozen", **metric(frozen_r0, labels, positives)})
        if live["complete"] and uniprot["complete"]:
            tables["experimental_hit_rate"].append({**meta, "method": "R0_live_uniprot",
                                                   **metric(set(uniprot_data), labels, positives)})
        fixed_set_ablation(tables, meta, sets, {"R0": r0_method, "R1": "R1", "R2": "R2", "R3": "R3"}, labels, positives)
        overlaps = defaultdict(set)
        for key in set().union(*sets.values()):
            pattern = tuple(method for method, hits in sets.items() if key in hits)
            overlaps[pattern].add(key)
        for size in range(1, len(sets) + 1):
            for pattern in combinations(sets, size):
                tables["upset_data"].append({**meta, "channels": "+".join(pattern), "degree": size,
                                             **metric(overlaps[pattern], labels, positives)})
        for left, left_hits in sets.items():
            for right, right_hits in sets.items():
                common, combined = left_hits & right_hits, left_hits | right_hits
                tables["overlap_matrix"].append({**meta, "left": left, "right": right,
                    "intersection": len(common), "jaccard": len(common)/len(combined) if combined else None,
                    "observed_positive_intersection": len(common & positives)})
        ranks = scores_by_channel({"R1": {}, "R2": candidates.get("R2", {})}, r3, scope)
        ranks["R1"] = {key: max(row["drfp_tanimoto"] for row in evidence) for key,evidence in candidates.get("R1", {}).items()}
        ranks["R3"] = values
        for checkpoint in proof["checkpoints"]:
            ranks[f"R3_{Path(checkpoint).stem.rsplit('seed', 1)[1]}"] = {
                key: row["members"][checkpoint]["probability"] for key,row in r3.items()}
        for method,rank in ranks.items():
            evaluate_ranks(tables, meta, method, rank, labels, positives)
        checkpoint_metrics(tables, meta, r3, scope, {
            key: {"accession": labels[key]["accession"],
                  "family": "class IV" if "BCAT" in labels[key]["study_id"] or labels[key]["study_id"] == "BACT4" else "class I/II"}
            for key in sorted(positives)})
        for key, label in labels.items():
            exposed = per_pair[name, key]
            tables["in_scope_lab_assays"].append({**meta, "sequence_sha256": key, "accession": label["accession"],
                "status": label["status"], "methods": ";".join(code for code, hits in sets.items() if key in hits),
                "ezhit_exact_training_pair_rows": exposed["exact_forward_pair_rows"],
                "ezhit_training_sequence_homology": exposed["sequence_homology_status"],
                "r3_score": values[key], "r3_rank_low": 1 + sum(score > values[key] for score in values.values()),
                "r3_rank_high": sum(score >= values[key] for score in values.values())})
    batches = read_json(archive / "batches.json")
    outfiles = {}
    for name,rows in tables.items():
        path = REPORT / (name.removeprefix("fixed_panel_") + ".csv")
        write_csv(path, rows)
        outfiles[path.name] = digest(path)
    write_json(REPORT / "evaluation_receipt.json", {"database": context, "model_contract": proof,
        "completed_open_queries": len(queries), "retrieval_receipt_sha256": digest(REPORT / "retrieval_receipt.json"),
        "historical_labels_sha256": digest(observations), "checkpoint_count": len(proof["checkpoints"]),
        "sequence_scores": len(scores), "reused_fixed_sequences": len(keys),
        "R0_scope": "complete direct provider retrieval where available, verified UniProt-only result, or archived frozen annotation",
        "native_shared_model_run": {"batches": len(batches), "batch_seconds": sum(row.get("seconds") or 0 for row in batches),
                                    "batch_log_sha256": digest(archive / "batches.json")},
        "files": outfiles})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "score", "retrieve", "live-providers", "live-uniprot", "probe-ncbi", "evaluate"))
    args = parser.parse_args()
    if args.stage == "score":
        raise SystemExit(score())
    elif args.stage == "retrieve":
        retrieve()
    elif args.stage == "live-providers":
        live_providers()
    elif args.stage == "live-uniprot":
        live_uniprot()
    elif args.stage == "probe-ncbi":
        probe_ncbi()
    elif args.stage == "evaluate":
        evaluate()
    else:
        prepare()
