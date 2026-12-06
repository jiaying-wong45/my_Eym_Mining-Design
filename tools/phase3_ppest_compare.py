"""Verify B01 annotation availability, reference retrieval and quantitative ranking."""

import argparse
from codecs import iterdecode
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import json
from pathlib import Path
from statistics import median
import tarfile
from urllib.parse import urlencode

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from scipy.stats import kendalltau, spearmanr

from enzyme_miner.compatibility.inputs import read_json
from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue, search_catalogue
from enzyme_miner.ezhit_full_worker import read_library
from enzyme_miner.ezhit_training import DEFAULT_ARCHIVE, verify_archive
from enzyme_miner.mining_ezhit_cache import read_full_scores
from enzyme_miner.mining_ezhit_expansion import locate_archive
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, library_context
from enzyme_miner.multichannel import AGENT_CONFIG, DRFP_INDEX
from enzyme_miner.ncbi_candidates import EUTILS, fasta_records
from enzyme_miner.sources import digest, write_json
from tools.phase3_a02_retrieval import BENCHMARK, pfam_inputs, sha, verified_download
from tools.phase3_ablation import checkpoint_metrics, ordered_groups, scores_by_channel, take, write_csv
from tools.phase3_assay_exposure import MEMBERS
from tools.phase3_gao_references import exact_reaction_audit, execute_search, reference_inputs
from tools.phase3_ppest_panel import REPORT, WORK


ESTB28 = {"accession": "K6PE87", "family": "lipolytic enzyme family IV",
          "publication": "https://pubmed.ncbi.nlm.nih.gov/19734337/",
          "sequence_publication": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6857119/",
          "assay_evidence": "Purified EstB28, native pNP ester substrate panel, Table 1"}
EST29 = {"accession": "ASS99547.1", "family": "SGNH/GDSL",
         "publication": "https://www.jmb.or.kr/journal/view.html?doi=10.4014/jmb.2012.12036",
         "sequence_source": "https://www.ncbi.nlm.nih.gov/protein/ASS99547.1",
         "assay_evidence": "Native Est29: GT3921_11225; recombinant full-length protein, Figure 3"}


def inputs():
    receipt = read_json(REPORT / "input_receipt.json")
    library_path, query_path = WORK / "protein_library.json.gz", WORK / "reactions.json"
    if digest(library_path) != receipt["candidate_library_sha256"] or digest(query_path) != receipt["query_sha256"]:
        raise ValueError("B01 inference inputs differ from the independently prepared roster")
    library, digest_uncompressed = read_library(library_path)
    queries = {r["id"]: r for r in read_json(query_path)}
    return library, digest_uncompressed, queries


def references(online):
    roster, roster_sha, queries = inputs()
    catalogue = read_catalogue(DEFAULT)
    curated = {r["rhea"] for r in read_json(DRFP_INDEX)["reactions"]}
    config = read_json(AGENT_CONFIG)
    mapped = exact_reaction_audit(queries, catalogue)
    frozen, frozen_proof = library_context(CURRENT_LIBRARY)
    overlap = roster["proteins"].keys() & frozen["proteins"].keys()
    coverage = {}
    source = REPORT / "reference_sources"
    source.mkdir(parents=True, exist_ok=True)
    fasta = source / f"{EST29['accession']}.fasta"
    url = EUTILS + "efetch.fcgi?" + urlencode({"db": "protein", "id": EST29["accession"], "rettype": "fasta", "retmode": "text"})
    provider = verified_download(fasta, url, online)
    sequence = fasta_records(fasta.read_bytes())[EST29["accession"]]["sequence"]
    if len(sequence) != 265 or sha(sequence) in roster["proteins"]:
        raise ValueError("The tested Est29 version differs or is already in the fixed roster")
    pfam_inputs(source, "PF00657", online)
    for name, query in queries.items():
        structural = search_catalogue(catalogue, query["reaction_smiles"], config["minimum_drfp_tanimoto"])
        seeds, profiles = reference_inputs([{**ESTB28, "reference_reaction": name}], source, online)
        if seeds[ESTB28["accession"]]["sequence_sha256"] in roster["proteins"]:
            raise ValueError("EstB28 is already in the fixed roster")
        seeds[EST29["accession"]] = {**EST29, "reference_reaction": name, "sequence": sequence,
                                    "sequence_sha256": sha(sequence), "provider": provider}
        profiles["PF00657"].append(EST29["accession"])
        for pfam in profiles:
            if not (source / f"{pfam}.hmm").is_file():
                pfam_inputs(source, pfam, online)
        work = REPORT / name
        r2, receipt = execute_search(seeds, profiles, roster, source, work, config["sequence_thresholds"])
        coverage[name] = {"exact_rhea_records": mapped[name],
            "structural_neighbours": len(structural["matched_reactions"]),
            "curated_neighbours": [r["rhea"] for r in structural["matched_reactions"] if r["rhea"] in curated],
            "r2_state": r2["status"], "r2_run_receipt": receipt}
    write_json(REPORT / "channel_receipt.json", {"panel_library_sha256": roster_sha,
        "open_library_sha256": frozen_proof["sha256"], "fixed_candidates_in_frozen_open_library": len(overlap),
        "catalogue_sha256": digest(DEFAULT), "drfp_threshold": config["minimum_drfp_tanimoto"], "assays": coverage})


def training_overlap(archive):
    roster, library_sha, queries = inputs()
    proof = training_chemistry_counts(archive, roster, queries)
    write_json(REPORT / "reaction_exposure_receipt.json", {**proof, "library_sha256": library_sha})


def training_chemistry_counts(archive, roster, queries, *, record_pair_overlaps=False):
    verify_archive(archive)
    published = read_json(BENCHMARK / "testset_audit/training_receipt.json")
    if digest(archive) != published["archive_sha256"]:
        raise ValueError("Reaction audit needs the previously verified author training archive")
    uncharger = rdMolStandardize.Uncharger()

    @lru_cache(maxsize=65536)
    def molecule(raw):
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(raw)
        if mol is None or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
            return None
        return Chem.MolToSmiles(uncharger.uncharge(mol), isomericSmiles=True)

    @lru_cache(maxsize=65536)
    def reaction(raw):
        parts = raw.split(">")
        if len(parts) != 3:
            return None
        pairs = [[molecule(component) for component in side.split(".") if component != "[H+]"]
                 for side in (parts[0], parts[2])]
        if not all(pair and all(pair) for pair in pairs):
            return None
        return tuple(tuple(sorted(pair)) for pair in pairs)

    forward = {reaction(q["reaction_smiles"]): assay for assay,q in queries.items()}
    if None in forward or len(forward) != len(queries):
        raise ValueError("Audit queries must have distinct, complete directed structures")
    reverse = {key[::-1]: assay for key,assay in forward.items()}
    sequences = {p["sequence"]: key for key,p in roster["proteins"].items()}
    count, data = {}, []
    per_pair = Counter()
    with tarfile.open(archive, "r|gz") as af:
        for member in af:
            if member.name not in MEMBERS:
                continue
            hits = {name: Counter() for name in queries}
            pending = 0
            with af.extractfile(member) as expanded:
                reader = csv.DictReader(iterdecode(expanded, "utf-8-sig"))
                sequence_col = next(k for k in ("protein_sequence", "SEQUENCE", "sequence", "SEQ") if k in reader.fieldnames)
                reaction_col = next(k for k in ("CANO_RXN_SMILES", "reaction_smiles") if k in reader.fieldnames)
                for row in reader:
                    pending += 1
                    key = reaction(row[reaction_col])
                    query = forward.get(key)
                    if query is not None:
                        target = hits[query]
                        target["forward_exact"] += 1
                        sequence_id = sequences.get(row[sequence_col].strip().upper())
                        target["exact_pair"] += sequence_id is not None
                        if record_pair_overlaps and sequence_id is not None:
                            per_pair[member.name, query, sequence_id, "forward"] += 1
                    elif key in reverse:
                        query = reverse[key]
                        hits[query]["reverse_exact"] += 1
                        if record_pair_overlaps and (sequence_id := sequences.get(row[sequence_col].strip().upper())) is not None:
                            per_pair[member.name, query, sequence_id, "reverse"] += 1
            count[member.name] = pending
            data.extend({"member": member.name, "assay_id": name,
                **{key: hit[key] for key in ("forward_exact", "reverse_exact", "exact_pair")}} for name,hit in hits.items())
            if count.keys() == MEMBERS:
                break
    if count != published["rows_per_member"]:
        raise ValueError("Model chemistry audit read different training rows")
    result = {"archive_sha256": published["archive_sha256"], "rows_per_member": count,
        "comparison": "charge-normalized full structure, free proton ignored, direction and stereochemistry retained",
        "counts": data}
    if record_pair_overlaps:
        result["exact_pair_records"] = [
            {"member": member, "assay_id": assay, "sequence_sha256": key, "direction": direction, "rows": n}
            for (member,assay,key,direction), n in sorted(per_pair.items())
        ]
    return result


def evaluate():
    library, library_sha, queries = inputs()
    prep = read_json(REPORT / "input_receipt.json")
    obs_path = REPORT / "quantitative_observations.csv"
    if digest(obs_path) != prep["observation_sha256"]:
        raise ValueError("The measured B01 values no longer match their source receipt")
    bundle = locate_archive(WORK.name, WORK / "cci_result")
    if bundle is None:
        raise FileNotFoundError("Complete and verify the CCI score archive before quantitative comparison")
    scores, model_queries, model = read_full_scores(bundle)
    if (scores.keys() != library["proteins"].keys() or model["source_library_sha256"] != library_sha
            or any(model_queries.get(key) != q["reaction_smiles"] for key,q in queries.items())):
        raise ValueError("The CCI score bundle does not cover the frozen B01 inputs")
    source = read_json(REPORT / "channel_receipt.json")
    exposure = read_json(REPORT / "reaction_exposure_receipt.json")
    if source["panel_library_sha256"] != library_sha or exposure["library_sha256"] != library_sha:
        raise ValueError("Reference or exposure measurements use a different dataset")
    excluded = set()
    homology_path = BENCHMARK / "testset_audit/training_homology.csv"
    homology_proof = read_json(homology_path.with_name("training_homology_receipt.json"))
    if digest(homology_path) != homology_proof["records_sha256"] or homology_proof["archive_sha256"] != exposure["archive_sha256"]:
        raise ValueError("B01 sequence-exposure data has an unexpected revision")
    audit_keys = set()
    with homology_path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if "B01" in row["dataset_ids"].split(";"):
                key = row["assay_sequence_sha256"]
                audit_keys.add(key)
                if row["status"] == "observed":
                    excluded.add(key)
    if audit_keys != scores.keys():
        raise ValueError("The B01 homology audit does not cover the identical frozen roster")
    activity = defaultdict(dict)
    with obs_path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["author_mean_maxv"]:
                activity[row["query_id"]][row["sequence_sha256"]] = (float(row["author_mean_maxv"]), row["experimental_round"])
    correlations, topk = [], []
    checkpoint_tables = defaultdict(list)
    for query in queries:
        run_path = REPORT / query / "result.json"
        if digest(run_path) != source["assays"][query]["r2_run_receipt"]["result_sha256"]:
            raise ValueError("The B01 R2 result differs from the verified receipt")
        run = read_json(run_path)
        if not run["complete"] or run["library_size"] != len(scores):
            raise ValueError("The B01 homolog search did not cover the frozen roster")
        ranks = scores_by_channel({"R1": {}, "R2": {row["sequence_id"]:row for row in run["candidates"]}}, {}, set())
        ranks.pop("R1")
        ranks["R3"] = {key: entry["scores"][query]["ensemble"] for key,entry in scores.items()}
        for checkpoint in model["checkpoints"]:
            ranks[f"R3_{Path(checkpoint).stem}"] = {key: entry["scores"][query]["members"][checkpoint]["probability"]
                                                   for key,entry in scores.items()}
        shared = set(ranks["R2a"]) & set(ranks["R2b"])
        scopes = {"all": set(scores), "archive_homology_filtered": set(scores) - excluded,
                  "joint_native_score_coverage": shared, "joint_coverage_homology_filtered": shared - excluded}
        native_predictions = {key: entry["scores"][query] for key, entry in scores.items()}
        for scope in ("all", "archive_homology_filtered"):
            checkpoint_metrics(checkpoint_tables, {"dataset_id": "B01", "assay_id": query, "scope": scope},
                               native_predictions, scopes[scope], {})
        for method, values in ranks.items():
            for scope, keep in scopes.items():
                for cohort in ("all", "1", "2"):
                    measured = {key: value for key,(value,round_) in activity[query].items()
                                if key in keep and (cohort == "all" or cohort == round_)}
                    pairs = [(score, measured[key]) for key,score in values.items() if key in measured]
                    both_vary = len(pairs) >= 3 and all(len(set(col)) > 1 for col in zip(*pairs))
                    row = {"assay_id": query, "method": method, "scope": scope, "author_round": cohort,
                           "measured_eligible": len(measured), "paired_records": len(pairs),
                           "spearman": float(spearmanr(*zip(*pairs)).statistic) if both_vary else None,
                           "kendall": float(kendalltau(*zip(*pairs)).statistic) if both_vary else None,
                           "status": "estimable" if both_vary else "not_estimable"}
                    correlations.append(row)
                if scope.startswith("joint_"):
                    continue
                groups = ordered_groups({key: score for key,score in values.items() if key in keep})
                measured = activity[query]
                for k in (5, 10, 20, 50, 100, 500):
                    picked, ties = take(groups, k)
                    present = picked & measured.keys()
                    topk.append({"assay_id": query, "method": method, "scope": scope, "top_k": k,
                        "candidates": len(picked), "measured_candidates": len(present), "unmeasured_candidates": len(picked-present),
                        "measurement_coverage": len(present)/len(picked) if picked else None, "boundary_ties_omitted": ties,
                        "median_author_mean_maxv": median(measured[key][0] for key in present) if present else None})
    write_csv(REPORT / "quantitative_correlations.csv", correlations)
    write_csv(REPORT / "quantitative_topk.csv", topk)
    checkpoint_path = REPORT / "checkpoint_rank_agreement.csv"
    checkpoint_rows = checkpoint_tables["ezhit_checkpoint_ablation"]
    write_csv(checkpoint_path, checkpoint_rows)
    write_json(REPORT / "evaluation_receipt.json", {"model_contract": model, "panel_library_sha256": library_sha,
        "candidate_count": len(scores), "archive_homology_removed": len(excluded),
        "archive_reaction_exposure": exposure["counts"], "correlation_rows": len(correlations), "topk_rows": len(topk),
        "checkpoint_output_count": len(model["checkpoints"]), "binary_label_metrics": "not_estimable_author_threshold_absent",
        "interpretation": "continuous MaxV ranking; a single family cohort; homology-filtered estimates may retain reaction exposure",
        "correlation_sha256": digest(REPORT / "quantitative_correlations.csv"), "topk_sha256": digest(REPORT / "quantitative_topk.csv"),
        "checkpoint_agreement_rows": len(checkpoint_rows), "checkpoint_agreement_sha256": digest(checkpoint_path)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("references", "exposure", "evaluate"))
    parser.add_argument("--online", action="store_true")
    parser.add_argument("--training-archive", type=Path, default=DEFAULT_ARCHIVE)
    args = parser.parse_args()
    if args.stage == "references":
        references(args.online)
    elif args.stage == "exposure":
        training_overlap(args.training_archive)
    else:
        evaluate()
