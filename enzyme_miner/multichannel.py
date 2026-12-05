"""Run or audit independent candidate retrieval channels through the managed agent."""

import argparse
from copy import copy
import gzip
from datetime import datetime, timezone
import json
from pathlib import Path
from time import perf_counter

from .benchmarks import fingerprint
from .compatibility.inputs import CHEBI_SDF, provenance, pull, read_json, restore_chebi
from .mining_library import freeze_uniprot_library, manifest_receipt
from .sources import RAW, ROOT, digest, write_json


CHANNELS = ("annotation", "reaction_similarity", "homology", "ezhit")


def annotation_retrieval(reaction, species, *, refresh=False):
    from .ncbi_candidates import sync_ncbi
    from .pipeline import ec_retrieval_plan, load_directions, resolve, retrieve, snapshot_key
    from .sources import candidate_catalogue_job, fetch

    key, (step,), _ = resolve(reaction)
    cache_key = snapshot_key(key, species)
    catalogue_cached = (RAW / f"{cache_key}_{step['id']}_catalogue.json").is_file()
    step["ec_retrieval"] = ec_retrieval_plan(step, sync=refresh or not catalogue_cached)
    used = {ec for ec in step["ec_retrieval"]["used_ec"] if all(field.isdigit() for field in ec.split("."))}
    directions = load_directions()
    provider_runs = {}
    rows, coverage = retrieve(key, step, directions, species) if catalogue_cached and not refresh else ([], {})
    fetch_uniprot = not coverage.get("retrieval_complete")
    fetch_ncbi = not coverage.get("ncbi_search_complete")
    if fetch_uniprot:
        if job := candidate_catalogue_job(cache_key, step, species=species):
            provider_runs["uniprot"] = fetch(*job, refresh=refresh)
    if fetch_uniprot or fetch_ncbi:
        sync_ncbi(cache_key, step, species, refresh_search=refresh)
        rows, coverage = retrieve(key, step, directions, species)
    for row in rows:
        row["sequence_id"] = fingerprint(row["sequence"])
        for evidence in row["retrieval_evidence"]:
            types = []
            if evidence.get("matched_annotations", {}).get("exact_reaction"):
                types.append("exact_reaction_annotation")
            if used.intersection(evidence.get("ec", ())):
                types.append("full_ec_annotation")
            for route in evidence.get("channels", ()):
                types.append({"ec": "protein_index_ec_match", "reaction": "reaction_text_query_match",
                              "name": "protein_name_query_match", "related_function": "related_function_query_match"
                              }.get(route, "protein_index_query_match"))
            if evidence.get("ncbi_mappings"):
                types.append("sequence_cross_reference")
            evidence["match_types"] = types or ["related_annotation_query_match"]
    complete = coverage["retrieval_complete"] and coverage["ncbi_search_complete"] is True
    return {"complete": complete, "status": "complete" if complete else "incomplete",
            "step": step, "species": species, "provider_runs": provider_runs, "coverage": coverage,
            "candidates": rows, "independent_seed_count": 0}


def store_channel(work, channel, query, run):
    started, elapsed = datetime.now(timezone.utc).isoformat(), perf_counter()
    try:
        result = run()
    except (ImportError, OSError, ValueError, KeyError) as error:
        result = {"status": "failed", "complete": False, "error": str(error), "candidates": []}
    output = work / channel / query
    output.mkdir(parents=True, exist_ok=True)
    hits = result.pop("candidates")
    write_json(output / "candidates.json", hits)
    write_json(output / "status.json", {
        "channel": channel, "started_at_utc": started, "elapsed_seconds": perf_counter() - elapsed,
        "candidate_count": len(hits), "candidate_sha256": digest(output / "candidates.json"), "query": query, **result})
    print(channel, query, result["status"], len(hits), flush=True)


def audit(work, cases, library_path=None):
    """Load positives only after recording the digest of every completed retrieval output."""
    frozen = {}
    for query in cases:
        frozen[query] = {}
        for channel in CHANNELS:
            folder = work / channel / query
            candidate_path, status_path = folder / "candidates.json", folder / "status.json"
            if not candidate_path.is_file() or not status_path.is_file():
                continue
            status = read_json(status_path)
            snapshot = digest(candidate_path)
            if status.get("candidate_sha256", snapshot) != snapshot:
                raise ValueError(f"{channel} {query} candidates disagree with the frozen digest")
            frozen[query][channel] = (status, snapshot, read_json(candidate_path))
    from .retrieval_acceptance import positives_for

    from .ezhit_full_worker import read_library

    library = read_library(library_path)[0] if library_path is not None else None
    report = {}
    for query, items in frozen.items():
        positives = positives_for(cases[query]["audit_case"])
        channels = {}
        positive_sets = {}
        for channel, (status, sha, proteins) in items.items():
            by_hash = {row["sequence_id"]: row["accession"] for row in proteins}
            resolved = {accession: by_hash.get(fingerprint(row["sequence"])) for accession, row in positives.items()}
            positive_sets[channel] = {accession for accession, hit in resolved.items() if hit}
            channels[channel] = {"candidate_sha256": sha, "status": status["status"],
                                 "complete": status["complete"], "candidate_count": len(proteins),
                                 "known_positives": len(positives), "known_positive_hits": len(positive_sets[channel]),
                                 "recall_lower_bound": len(positive_sets[channel]) / len(positives),
                                 "positive_accession_matches": resolved}
            if channel == "homology":
                seeds = {row.get("sequence_sha256") for row in status.get("seeds", {}).values()}
                channels[channel]["seed_positive_exact_sequence_overlap"] = sorted(
                    accession for accession, row in positives.items() if fingerprint(row["sequence"]) in seeds)
        if "annotation" in positive_sets:
            seen = positive_sets["annotation"]
            annotation_complete = channels["annotation"]["complete"]
            baseline_candidates = {row["sequence_id"] for row in items["annotation"][2]}
            for channel, row in channels.items():
                if channel != "annotation":
                    difference = {protein["sequence_id"] for protein in items[channel][2]} - baseline_candidates
                    row["candidate_sequences_absent_from_annotation_output"] = len(difference)
                    row["positives_absent_from_annotation_output"] = sorted(positive_sets[channel] - seen)
                    row["annotation_baseline_complete"] = annotation_complete
        report[query] = {"channels": {channel: channels.get(channel, {"status": "not_run"}) for channel in CHANNELS}}
        if library is not None:
            report[query]["shared_homology_ezhit_library"] = {
                "manifest_sha256": digest(library_path), "complete": library["complete"],
                "assay_positives_present": sorted(accession for accession, row in positives.items()
                                                  if fingerprint(row["sequence"]) in library["proteins"]),
                "assay_positives": len(positives)}
            presence = set(report[query]["shared_homology_ezhit_library"]["assay_positives_present"])
            for channel, item in channels.items():
                item["known_positives_in_frozen_library"] = len(presence)
                item["positives_recalled_within_frozen_library"] = sorted(positive_sets[channel] & presence)
    write_json(work / "recall_audit.json", report)


def prepare(source, chebi, cases):
    """Acquire the documented public reaction and seed resources for a fresh checkout."""
    from .mining_homology import read_seeds
    from .sources import fetch, rhea_search_job, rhea_table_job

    def download(path, url):
        if not path.exists():
            raw, headers = pull(url)
            if path.suffix == ".hmm" and raw.startswith(b"\x1f\x8b"):
                raw = gzip.decompress(raw)
            path.write_bytes(raw)
            write_json(path.with_suffix(path.suffix + ".meta.json"),
                       {"url": url, "sha256": digest(path),
                        "release": headers.get("interpro-version") or headers.get("x-uniprot-release")
                        or headers.get("Last-Modified")})
        return provenance(path)

    source.mkdir(parents=True, exist_ok=True)
    chebi.parent.mkdir(parents=True, exist_ok=True)
    for job in (rhea_search_job("rhea-reactions.tsv"), rhea_table_job("rhea-directions.tsv")):
        if not (RAW / job[0]).is_file():
            fetch(*job)
        provenance(RAW / job[0])
    restore_chebi(chebi.parent, online=True)
    provenance(chebi)
    download(source / "rhea2uniprot_sprot.tsv",
             "https://ftp.expasy.org/databases/rhea/tsv/rhea2uniprot_sprot.tsv")
    for target in cases.values():
        for entry in target["seeds"]:
            accession = entry["accession"]
            download(source / f"{accession}.json", f"https://rest.uniprot.org/uniprotkb/{accession}.json")
        _, profiles = read_seeds(target["seeds"], source)
        for name in profiles:
            api = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{name}/"
            download(source / f"{name}.json", api)
            download(source / f"{name}.hmm", api + "?annotation=hmm")


def run_channel(args, config):
    work, source, cases = args.output.resolve(), args.sources.resolve(), config["targets"]
    cases = {key: value for key, value in cases.items() if not args.target or key in args.target}
    if not cases or (args.target and set(cases) != set(args.target)):
        raise ValueError("Target must be declared in the input manifest")
    work.mkdir(parents=True, exist_ok=True)
    if args.channel == "all":
        dispatch(args, config, cases, work)
        return
    if args.channel == "audit":
        audit(work, cases, args.library)
        return
    if args.channel == "prepare":
        prepare(source, args.chebi, cases)
        return
    if args.channel == "library":
        if config.get("enriched_proteome"):
            from .mining_multispecies import freeze_multispecies

            library = freeze_multispecies(config, source, refresh=args.refresh)
        else:
            library = freeze_uniprot_library(config["protein_library_query"], source / "proteome_pages",
                                             refresh=args.refresh)
        source.mkdir(parents=True, exist_ok=True)
        write_json(source / "protein_library.json", library)
        write_json(work / "library_receipt.json", manifest_receipt(source / "protein_library.json", library))
        return
    if args.channel == "annotation":
        for key, target in cases.items():
            store_channel(work, args.channel, key,
                          lambda: annotation_retrieval(f"RHEA:{key}", target["annotation_species"], refresh=args.refresh))
        return
    if args.channel == "ezhit" and args.ezhit_mode == "verified-full":
        from .ezhit_full_worker import read_library
        from .mining_ezhit_cache import reuse_full_scores

        lib_path = args.library or ROOT / "experiments" / "ezhit_full_protein_library.json.gz"
        library, library_hash = read_library(lib_path)
        receipt = manifest_receipt(lib_path, library)
        write_json(work / "ezhit_library_receipt.json", {**receipt, "library_content_sha256": library_hash})
        inputs = args.ezhit_inputs or ROOT / "experiments" / "ezhit_full_hydrolysis_inputs.json"
        input_queries = {row["id"]: row for row in read_json(inputs)}
        cache = {}
        for key in cases:
            store_channel(work, "ezhit", key, lambda: reuse_full_scores(
                library, input_queries[key], work / "ezhit" / key, args.ezhit_results, cache,
                config["minimum_ezhit_probability"]))
        return
    if args.channel == "reaction_similarity" and not args.legacy_drfp:
        from .drfp_index import query_index
        from .mining_similarity import reaction_retrieval

        index_path = args.drfp_index or ROOT / "results" / "phase3_integration" / "drfp" / "reaction_index.json"
        index = read_json(index_path)
        index_sha = digest(index_path)
        for key, target in cases.items():
            def search():
                matched = query_index(index, f"RHEA:{key}", config["minimum_drfp_tanimoto"])
                inputs = {"master": matched["query_rhea_master"], "reaction_smiles": matched["query_smiles"]}
                adapted = {**index, "complete": True, "excluded": [], "versions": index["tools"]}
                result = reaction_retrieval(inputs, adapted, config["minimum_drfp_tanimoto"], source / "reaction_pages",
                                            protein_scope=target["similarity_protein_scope"], refresh=args.refresh)
                return {**result, "index_sha256": index_sha, "index_reactions": len(index["reactions"]),
                        "source_coverage": index["coverage"], "sources": index["source_files"]}

            store_channel(work, "reaction_similarity", key, search)
        return
    if args.channel in {"reaction_similarity", "ezhit"}:
        from .mining_similarity import build_reaction_index, reaction_retrieval

        index_path = source / "reaction_index.json"
        index = read_json(index_path) if index_path.exists() and not args.rebuild_index else {}
        if index.get("schema") != 1:
            index = build_reaction_index(config["reaction_index"], RAW / "rhea-reactions.tsv",
                                         RAW / "rhea-directions.tsv", args.chebi,
                                         source / "rhea2uniprot_sprot.tsv" if
                                         (source / "rhea2uniprot_sprot.tsv").is_file() else None)
            write_json(index_path, index)
        if index["scope"] != config["reaction_index"]:
            raise ValueError("Rebuild the local DRFP index for the configured reaction scope")
        indexed = {str(row["rhea"]): row for row in index["reactions"]}
        if args.channel == "reaction_similarity":
            for key, target in cases.items():
                query = indexed.get(key, {"rhea": key})
                store_channel(work, args.channel, key, lambda: reaction_retrieval(
                    query, index, config["minimum_drfp_tanimoto"], source / "reaction_pages",
                    protein_scope=target["similarity_protein_scope"], refresh=args.refresh))
            return
        if missing := cases.keys() - indexed.keys():
            raise ValueError(f"Missing full Rhea structures for EzHit: {', '.join(sorted(missing))}")
    from .ezhit_full_worker import read_library

    lib_path = args.library or source / "protein_library.json"
    library, library_hash = read_library(lib_path)
    write_json(work / f"{args.channel}_library_receipt.json",
               {**manifest_receipt(lib_path, library), "library_content_sha256": library_hash})
    if args.channel == "homology":
        from .mining_homology import homology_retrieval, read_seeds

        for key, target in cases.items():
            def search():
                seeds, profiles = read_seeds(target["seeds"], source)
                return homology_retrieval(seeds, profiles, library, args.mmseqs, source, work / args.channel / key,
                                          hmmer_deps=args.hmmer_deps, **config["sequence_thresholds"])

            store_channel(work, args.channel, key, search)
    else:
        from .mining_ezhit import model_retrieval

        queries = [{"id": key, "reaction_smiles": indexed[key]["reaction_smiles"]} for key in cases]
        model_retrieval(library, queries, work / "ezhit", args.ezhit, args.ezhit_python,
                        minimum=config["minimum_ezhit_probability"], batch_size=args.batch_size, device=args.device)


def dispatch(args, config, cases, output):
    """Keep independent channel artifacts even when a later channel cannot complete."""
    started = datetime.now(timezone.utc).isoformat()
    summaries = {}
    for channel in CHANNELS:
        child = copy(args)
        child.channel = channel
        before = perf_counter()
        error = None
        try:
            run_channel(child, config)
        except (ImportError, OSError, ValueError, KeyError) as exception:
            error = str(exception)
        targets = {}
        for key in cases:
            folder = output / channel / key
            status_path = folder / "status.json"
            if not status_path.is_file() or error is not None:
                targets[key] = {"complete": False, "status": "failed", "error": error or "missing channel result"}
                continue
            receipt = read_json(status_path)
            candidates = folder / "candidates.json"
            targets[key] = {"status": receipt["status"], "complete": receipt["complete"],
                            "candidate_count": receipt["candidate_count"],
                            "candidate_file": str(candidates.relative_to(output).as_posix()),
                            "candidate_sha256": digest(candidates), "error": receipt.get("error"),
                            "status_file": str(status_path.relative_to(output).as_posix())}
        summaries[channel] = {"seconds": perf_counter() - before, "targets": targets}
        write_json(output / "run_manifest.json", {
            "started_at_utc": started, "complete": len(summaries) == len(CHANNELS) and all(
                detail["complete"] for result in summaries.values() for detail in result["targets"].values()),
            "channels": summaries})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("channel", choices=("prepare", "library", *CHANNELS, "all", "audit"))
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--target", action="append", help="Directional Rhea number, as declared in the manifest.")
    parser.add_argument("--sources", type=Path, default=ROOT / "data" / "phase3")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--library", type=Path)
    parser.add_argument("--chebi", type=Path, default=ROOT / "data" / "compatibility_stage2" / "sources" / CHEBI_SDF)
    parser.add_argument("--mmseqs", type=Path, default=ROOT / "data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe")
    hmmer_deps = ROOT / "data/tools/sequence_audit_sources/deps"
    parser.add_argument("--hmmer-deps", type=Path, default=hmmer_deps if hmmer_deps.is_dir() else None)
    parser.add_argument("--ezhit", type=Path, default=ROOT / "data/tools/ezhit")
    parser.add_argument("--ezhit-mode", choices=("verified-full", "author"), default="verified-full")
    parser.add_argument("--ezhit-results", type=Path, default=ROOT / "results" / "ezhit_full_library")
    parser.add_argument("--ezhit-inputs", type=Path)
    parser.add_argument("--ezhit-python", type=Path, default=ROOT / "data/tools/compatibility_env/Scripts/python.exe")
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--rebuild-index", action="store_true")
    parser.add_argument("--legacy-drfp", action="store_true", help="Use the original six-reaction pilot index.")
    parser.add_argument("--drfp-index", type=Path, help="Query a specific verified expanded DRFP index.")
    args = parser.parse_args()
    if args.target:
        args.target = [key.strip().upper().removeprefix("RHEA:") for key in args.target]
    try:
        run_channel(args, read_json(args.config))
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
