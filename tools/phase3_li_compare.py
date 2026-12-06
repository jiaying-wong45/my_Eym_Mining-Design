"""Run and evaluate the frozen Li 2020 aminotransferase retrieval controls."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re
from time import perf_counter
from urllib.parse import urlencode

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.drfp_catalogue import read_catalogue, search_catalogue
from enzyme_miner.ezhit_full_worker import read_library
from enzyme_miner.ezhit_training import DEFAULT_ARCHIVE
from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import locate_archive
from enzyme_miner.multichannel import AGENT_CONFIG
from enzyme_miner.ncbi_candidates import EUTILS, fasta_records, matching_version, xref_links
from enzyme_miner.sources import digest, write_json
from tools.phase3_a02_ncbi import archived_links, ncbi_batches
from tools.phase3_a02_retrieval import annotations, catalytic_evidence, pfam_inputs, sha, verified_download
from tools.phase3_ablation import checkpoint_metrics, ordered_groups, scores_by_channel, take, write_csv
from tools.phase3_assay_evaluation import evaluate_ranks, fixed_family_coverage, fixed_set_ablation, metric
from tools.phase3_gao_references import execute_search, reference_inputs
from tools.phase3_li_panel import BENCHMARK, CATALOGUE, REPORT, WORK
from tools.phase3_ppest_compare import training_chemistry_counts


REFERENCES = {
    "l_alanine_transamination": {
        "accession": "F4I7I0", "family": "class I/II",
        "publication": "https://pubmed.ncbi.nlm.nih.gov/23408955/",
        "native_assay": "AtAlaAT1 At1g17290, kinetic analysis with Ala and 2-oxoglutarate, Table 1",
    },
    "l_aspartate_transamination": {
        "accession": "P46645", "family": "class I/II",
        "publication": "https://pubmed.ncbi.nlm.nih.gov/9535706/",
        "native_assay": "Arabidopsis asp2, purified recombinant enzyme with Asp and 2-oxoglutarate",
    },
    "l_valine_transamination": {
        "accession": "AAF34406.1", "family": "class IV", "genbank_nucleotide": "AF164204",
        "publication": "https://pubmed.ncbi.nlm.nih.gov/10653720/",
        "native_assay": "Purified BcaT from food starter strain NCDO 763, valine with 2-oxoglutarate",
    },
}


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def inputs():
    proof = read_json(REPORT / "input_receipt.json")
    folder = REPORT / "frozen_inputs" if (REPORT / "frozen_inputs").is_dir() else WORK
    lib, q = folder / "protein_library.json.gz", folder / "reactions.json"
    if digest(lib) != proof["candidate_library_sha256"] or digest(q) != proof["query_sha256"]:
        raise ValueError("A03 roster or reactions differ from the verified inputs")
    roster, roster_sha = read_library(lib)
    return roster, roster_sha, {row["id"]: row for row in read_json(q)}, proof


def annotations_by_sequence(roster, source, online):
    entries, pages = annotations({row["accession"] for row in roster.values()}, source, online)
    exact_uniprot, links, uniparc = {}, {}, []
    for key, row in roster.items():
        aliases = entries[row["accession"]]
        exact = [entry for entry in aliases if sha(entry.get("sequence", {}).get("value", "")) == key]
        exact_uniprot[key] = exact
        links[key] = {linked for entry in exact for _,linked,_ in xref_links(entry) if linked}
        if not links[key]:
            archived, recovered, statuses = archived_links(key, aliases, source, online)
            links[key].update(archived)
            uniparc.extend({**page, "sequence_sha256": key, "check": statuses} for page in recovered)
    records, batches = ncbi_batches(set().union(*links.values()), source, online)
    exact_ncbi = {key: {version: records[version] for linked in accessions
                       if (version := matching_version(linked, records)) and records[version]["sequence_sha256"] == key}
                  for key, accessions in links.items()}
    summary = {"uniprot_sources": pages, "ncbi_batches": batches, "uniparc_sources": uniparc,
               "uniprot_exact": sum(bool(entries) for entries in exact_uniprot.values()),
               "ncbi_exact": sum(bool(vals) for vals in exact_ncbi.values()),
               "at_least_one_exact_annotation_record": sum(bool(exact_ncbi[k] or exact_uniprot[k]) for k in roster)}
    return exact_uniprot, exact_ncbi, summary


def before_test_citations(entry):
    citations = set()
    for item in entry.get("references", []):
        cite = item["citation"]
        year = re.search(r"\b(?:19|20)\d{2}\b", cite.get("publicationDate", ""))
        if year and int(year[0]) < 2020:
            citations.update(row["id"] for row in cite.get("citationCrossReferences", []) if row["database"] == "PubMed")
    return citations


def reaction_annotations(exact_uniprot, exact_ncbi, entry, paired):
    directions = {"RHEA_ID_MASTER": str(entry["master"]), "RHEA_ID_LR": str(entry["rhea"]),
                  "RHEA_ID_BI": str(paired["bidirectional"])}
    allowed = {"RHEA:" + value for value in directions.values()}
    output = {}
    for key, records in exact_uniprot.items():
        source_records = []
        for protein in records:
            old = before_test_citations(protein)
            for evidence in catalytic_evidence(protein, entry, directions):
                source_records.append({**evidence, "source": "UniProtKB", "record": protein["primaryAccession"],
                                       "pre_2020_experimental_pubmed": sorted(set(evidence["direct_pubmed"]) & old)})
        for version, protein in exact_ncbi[key].items():
            rhea = sorted(allowed & {value.upper() for value in protein["reaction_xrefs"]})
            ec = sorted(set(protein["complete_ec"]) & set(entry["ec"]))
            if rhea or ec:
                source_records.append({"source": "NCBI Protein", "record": version, "rhea": rhea, "ec": ec,
                    "record_pmids": protein["record_pmids"], "citation_status": "record_level_unresolved"})
        if source_records:
            output[key] = source_records
    return output


def reference_replay(name, roster, source, thresholds, online):
    meta = {**REFERENCES[name], "reference_reaction": name}
    if meta["accession"].endswith(".1"):
        accession = meta["accession"]
        url = EUTILS + "efetch.fcgi?" + urlencode({"db": "protein", "id": accession, "rettype": "fasta", "retmode": "text"})
        path = source / f"{accession}.fasta"
        provider = verified_download(path, url, online)
        sequence = fasta_records(path.read_bytes())[accession]["sequence"]
        seeds = {accession: {**meta, "provider": provider, "sequence": sequence, "sequence_sha256": sha(sequence)}}
        profiles = {"PF01063": [accession]}
    else:
        seeds, profiles = reference_inputs([meta], source, online)
    if any(record["sequence_sha256"] in roster["proteins"] for record in seeds.values()):
        raise ValueError("A03 reference sequence leaks the fixed study roster")
    for pfam in profiles:
        pfam_inputs(source, pfam, online)
    work = REPORT / name
    result, proof = execute_search(seeds, profiles, roster, source, work, thresholds)
    if not result["complete"] or set(result["tools"]) != {"mmseqs", "hmmer"}:
        raise ValueError(f"Incomplete R2 run for {name}")
    return proof


def retrieve(online):
    roster, roster_sha, queries, proof = inputs()
    if digest(CATALOGUE) != proof["catalogue_sha256"]:
        raise ValueError("A03 DRFP source differs from the frozen query build")
    catalogue = read_catalogue(CATALOGUE)
    by_rhea = {row["rhea"]: row for row in catalogue["reactions"]}
    config = read_json(AGENT_CONFIG)
    source = REPORT / "sources"
    started = perf_counter()
    kb, ncbi, mapping = annotations_by_sequence(roster["proteins"], source, online)
    mapping["wall_seconds"] = perf_counter() - started
    annotations_by_assay = {name: reaction_annotations(kb, ncbi, entry, by_rhea[entry["rhea"]])
                            for name,entry in proof["assays"].items()}
    assay_ids = {entry["rhea"]: name for name, entry in proof["assays"].items()}
    assays = {}
    for name in queries:
        target = proof["assays"][name]
        started = perf_counter()
        results = search_catalogue(catalogue, str(target["rhea"]), config["minimum_drfp_tanimoto"])
        scores, sources = {}, []
        for hit in results["matched_reactions"]:
            source_assay = assay_ids.get(hit["rhea"])
            if not source_assay or source_assay == name:
                continue
            sources.append({"rhea": hit["rhea"], "direction": hit["direction"], "drfp_tanimoto": hit["drfp_tanimoto"]})
            for sequence, matched in annotations_by_assay[source_assay].items():
                clean = [row for row in matched if row.get("pre_2020_experimental_pubmed")]
                if clean:
                    scores.setdefault(sequence, []).append({"source_rhea": hit["rhea"], "direction": hit["direction"],
                                                           "drfp_tanimoto": hit["drfp_tanimoto"], "association": clean})
        assays[name] = {"R0_exact_annotation_candidates": annotations_by_assay[name],
                        "R1_structural_matches": len(results["matched_reactions"]),
                        "R1_searched_directional_records": results["searched_directional_records"],
                        "R1_selected_source_associations": sources, "R1_curated_strict_candidates": scores,
                        "R1_wall_seconds": perf_counter() - started,
                        "R2": reference_replay(name, roster, source, config["sequence_thresholds"], online)}
    write_json(REPORT / "retrieval_receipt.json", {"catalogue_sha256": proof["catalogue_sha256"], "roster_sha256": roster_sha,
        "R0_scope": "exact sequence from UniProt or linked NCBI Protein, Rhea and NCBI full EC evidence",
        "R0_mapping": mapping, "R1_threshold": config["minimum_drfp_tanimoto"], "assays": assays,
        "R1_projection_scope": "off-target associations on the selected three standard transaminations, exact public sequence and pre-2020 experiment citation",
        "R2_family_holdout": "cannot rerun target-specific search after excluding its only source family"})


def training(archive):
    roster, checksum, queries, _ = inputs()
    write_json(REPORT / "reaction_exposure_receipt.json", {"roster_sha256": checksum,
               **training_chemistry_counts(archive, roster, queries, record_pair_overlaps=True)})


def evaluate():
    roster, checksum, queries, source = inputs()
    paths = {name: REPORT / filename for name,filename in (
        ("retrieval", "retrieval_receipt.json"), ("training", "reaction_exposure_receipt.json"), ("observations", "source_assays.csv"))}
    retrieval, training_scope = read_json(paths["retrieval"]), read_json(paths["training"])
    archive = locate_archive(WORK.name, WORK / "cci_result")
    if archive is None:
        raise FileNotFoundError("Complete and verify the A03 CCI score archive")
    scores, model_queries, contract = read_full_scores(archive)
    if (not (checksum == retrieval["roster_sha256"] == training_scope["roster_sha256"] == contract["source_library_sha256"])
            or scores.keys() != roster["proteins"].keys() or model_queries != {name:q["reaction_smiles"] for name,q in queries.items()}
            or digest(paths["observations"]) != source["observation_sha256"]):
        raise ValueError("A03 label, channel or model evidence uses different input")
    homology_path = BENCHMARK / "testset_audit/training_homology.csv"
    homology_proof = read_json(homology_path.with_name("training_homology_receipt.json"))
    if digest(homology_path) != homology_proof["records_sha256"] or homology_proof["archive_sha256"] != training_scope["archive_sha256"]:
        raise ValueError("A03 homology audit differs from the verified training archive")
    verified = {row["assay_sequence_sha256"]: row for row in csv_rows(homology_path) if "A03" in row["dataset_ids"].split(";")}
    if verified.keys() != scores.keys():
        raise ValueError("A03 homology audit does not contain the identical frozen roster")
    excluded = {key for key,row in verified.items() if row["status"] == "observed"}
    archived_pairs = defaultdict(int)
    for pair in training_scope["exact_pair_records"]:
        archived_pairs[pair["assay_id"], pair["sequence_sha256"], pair["direction"]] += pair["rows"]
    observations = defaultdict(dict)
    for row in csv_rows(paths["observations"]):
        annotations = {"enzyme_id": row["accession"], "status": row["status"], "measurement": float(row["original_activity"]),
                       "family": "class IV" if "BCAT" in row["study_id"] or row["study_id"] == "BACT4" else "class I/II"}
        observations[row["assay_id"]][row["sequence_sha256"]] = annotations
    tables, checkpoint_tables = defaultdict(list), defaultdict(list)
    for name, result in retrieval["assays"].items():
        meta = {"mode": "fixed", "dataset_id": "A03", "assay_id": name, "rhea": source["assays"][name]["rhea"],
                "scope": "historical_purified_AT_panel", "exposure": "retrospective"}
        labels = observations[name]
        if labels.keys() != scores.keys():
            raise ValueError("Activity records do not match the frozen roster")
        positives = {key for key,row in labels.items() if row["status"] == "detected"}
        same_reaction_rows = sum(row["forward_exact"] for row in training_scope["counts"] if row["assay_id"] == name)
        for key in sorted(labels):
            profile = verified[key]
            tables["sequence_reaction_exposure"].append({
                "assay_id": name, "sequence_sha256": key, "exact_sequence_exposure": profile["exact_sequence"],
                "sequence_homology_status": profile["status"], "archive_forward_reaction_rows": same_reaction_rows,
                "exact_forward_pair_rows": archived_pairs[name, key, "forward"],
                "exact_reverse_pair_rows": archived_pairs[name, key, "reverse"],
                "strict_independent_evaluation": "not_evaluable_same_reaction_observed" if same_reaction_rows else "exposure_unknown",
            })
        native_predictions = {key: row["scores"][name] for key,row in scores.items()}
        raw = REPORT / name / "result.json"
        if digest(raw) != result["R2"]["result_sha256"]:
            raise ValueError("A03 R2 evidence differs from its native run")
        r2 = {row["sequence_id"]: row for row in read_json(raw)["candidates"]}
        r0 = set(result["R0_exact_annotation_candidates"])
        r1 = result["R1_curated_strict_candidates"]
        ranks = scores_by_channel({"R1": {}, "R2": r2}, {}, set())
        ranks["R1"] = {key: max(row["drfp_tanimoto"] for row in rows) for key,rows in r1.items()}
        ranks["R3"] = {key: row["ensemble"] for key,row in native_predictions.items()}
        for checkpoint in contract["checkpoints"]:
            ranks[f"R3_{Path(checkpoint).stem.rsplit('seed', 1)[1]}"] = {
                key: row["members"][checkpoint]["probability"] for key,row in native_predictions.items()}
        rank_threshold = read_json(AGENT_CONFIG)["minimum_ezhit_probability"]
        suites = {"R0": r0, "R1_curated_strict": set(r1), "R2": set(r2),
                  "R3_threshold": {key for key,value in ranks["R3"].items() if value >= rank_threshold}}
        for method,hits in {**suites, "R0_documented_before_test": {key for key, rows in result["R0_exact_annotation_candidates"].items()
                     if any(row.get("pre_2020_experimental_pubmed") for row in rows)}}.items():
            tables["experimental_hit_rate"].append({**meta, "method": method, **metric(hits, labels, positives)})
        fixed_set_ablation(tables, meta, suites, {"R0": "R0", "R1": "R1_curated_strict",
                          "R2": "R2", "R3": "R3_threshold"}, labels, positives)
        fixed_family_coverage(tables, meta, {**suites, "R3_top5": take(ordered_groups(ranks["R3"]), 5)[0]},
                              labels, positives, "observed_Li_2020_class_coverage")
        for m, rank in ranks.items():
            evaluate_ranks(tables, meta, m, rank, labels, positives)
        threshold_samples = {k: labels[k] for k in labels.keys()-excluded}
        evaluate_ranks(tables, {**meta, "scope": "archive_homology_filtered_reaction_exposure_retained"}, "R3",
                       {k: ranks["R3"][k] for k in threshold_samples}, threshold_samples, positives-excluded)
        checkpoint_metrics(checkpoint_tables, meta, native_predictions, scores.keys(),
                           {k: {"accession": labels[k]["enzyme_id"], "family": labels[k]["family"]} for k in positives})
    tables.update(checkpoint_tables)
    for name, rows in tables.items():
        write_csv(REPORT / f"{name}.csv", rows)
    write_json(REPORT / "evaluation_receipt.json", {"model_contract": contract, "roster_sha256": checksum,
        "native_assays": len(queries), "full_length_final_scored": len(scores), "archive_homology_removed": len(excluded),
        "exact_archive_sequence_hits": sum(row["exact_sequence"] == "True" for row in verified.values()),
        "reaction_exposure": training_scope["counts"], "files": {f"{name}.csv": digest(REPORT/f"{name}.csv") for name in tables},
        "strict_external_reaction_evaluation": "not_evaluable_all_three_target_reactions_observed_in_training",
        "input_sha256": {name: digest(path) for name,path in paths.items()},
        "full_range_open_run": "not_run", "independence": "retrospective, published training and assay sources audited"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("retrieve", "exposure", "evaluate"))
    parser.add_argument("--online", action="store_true")
    parser.add_argument("--training-archive", type=Path, default=DEFAULT_ARCHIVE)
    args = parser.parse_args()
    if args.stage == "retrieve":
        retrieve(args.online)
    elif args.stage == "exposure":
        training(args.training_archive)
    else:
        evaluate()
