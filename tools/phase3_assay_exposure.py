"""Link experimental records to the verified EzHit train/validation archive and retrieval receipts."""

import argparse
from codecs import iterdecode
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import tarfile

from enzyme_miner.ezhit_training import DEFAULT_ARCHIVE, RECORD, verify_archive
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import SOURCE, write_csv


PANELS = {"A00": "gao2014", "A01": "esterase2018", "A02": "huang2015"}
MEMBERS = {"internal-training-test-set/train.csv", "internal-training-test-set/valid.csv"}
SCOPE_REPORT = ROOT / "results/ismb2027_screening/submission_ezhit_scope_audit.json"


def scan(archive, sequences, reactions, substrates):
    verify_archive(archive)
    seq_hits, reaction_hits, substrate_hits, pair_hits, counts = Counter(), Counter(), Counter(), Counter(), {}
    with tarfile.open(archive, "r|gz") as archive_stream:
        for member in archive_stream:
            if member.name not in MEMBERS:
                continue
            num = 0
            with archive_stream.extractfile(member) as stream:
                data = csv.DictReader(iterdecode(stream, "utf-8-sig"))
                seq_col = next(key for key in ("protein_sequence", "SEQUENCE", "sequence", "SEQ") if key in data.fieldnames)
                rxn_col = next(key for key in ("CANO_RXN_SMILES", "reaction_smiles") if key in data.fieldnames)
                for item in data:
                    num += 1
                    identity = sequences.get(item[seq_col].strip().upper())
                    reaction = item[rxn_col]
                    if identity:
                        seq_hits[identity] += 1
                    if reaction in reactions:
                        reaction_hits[reaction] += 1
                        if identity:
                            pair_hits[identity,reaction] += 1
                    if substrates:
                        for smiles in reaction.split(">", 1)[0].split("."):
                            if smiles in substrates:
                                substrate_hits[smiles] += 1
            counts[member.name] = num
            print(f"Verified training source {member.name}: {num:,} rows", flush=True)
            if counts.keys() == MEMBERS:
                break
    if counts.keys() != MEMBERS:
        raise ValueError("The expected train and validation members were not audited")
    return seq_hits, reaction_hits, substrate_hits, pair_hits, counts


def run(root, archive):
    audit = root / "testset_audit"
    historical = json.loads(SCOPE_REPORT.read_bytes())
    by_scope = historical["ezhit_scope_extension"]
    archive_sha = digest(archive)
    if archive_sha != historical["ezhit_upstream"]["verified_archive"]["sha256"]:
        raise ValueError("EzHit source does not match the prior chemical/sequence audit")
    archival_hits = defaultdict(list)
    for row in by_scope["best_hits"]:
        for name, _, accession in row["assay_candidates"]:
            archival_hits[name, accession].append(row)
    sources = {entry["file"]: entry for entry in historical["ezhit_upstream"]["files"]}
    observations = [json.loads(line) for line in (audit / "observations.jsonl").open(encoding="utf-8")]
    sequences = {r["sequence"]: r["sequence_sha256"] for r in observations if r["sequence_sha256"]}
    reactions = {r["reaction_smiles"] for r in observations if r.get("reaction_smiles")}
    substrates = {r["substrate_smiles"] for r in observations if r.get("substrate_smiles")}
    seq, rxn, substrate, pair, counts = scan(archive, sequences, reactions, substrates)
    if any(sources[name]["rows"] != n for name, n in counts.items()):
        raise ValueError("Archive row counts disagree with the source audit")
    seeds = {}
    for reaction in ("30680", "58149", "14202", "10441"):
        status = json.loads((SOURCE / f"cases/{reaction}/homology_status.json").read_bytes())
        seeds[reaction] = {row["sequence_sha256"] for row in status["seeds"].values()}
    data, groups = [], defaultdict(Counter)
    for record in observations:
        name = PANELS.get(record["dataset_id"])
        key = record["sequence_sha256"]
        reaction = record.get("reaction_smiles")
        supported = record.get("historical_subset") and record.get("historical_query") and name
        lookup = f"{name}/{record.get('historical_query')}"
        canonical_overlap = sum(source["reaction_overlap"].get(lookup, 0) for source in sources.values()) if supported else None
        pair_alias = f"{name}:{record['enzyme_id']} | {lookup}"
        canonical_pair = sum(source["pair_overlap"].get(pair_alias, 0) for source in sources.values()) if supported else None
        old_homologs = archival_hits[name, record["enzyme_id"]] if supported else []
        hit = max(old_homologs, key=lambda row: row["identity_percent"], default={})
        added = (record["status"] in {"detected", "not_detected"})
        comparable = bool(added and key and reaction)
        view = seeds.get(str(record.get("rhea")))
        exposure = bool(seq[key] or canonical_overlap or rxn[reaction] or canonical_pair or hit)
        if not comparable:
            group = "not_evaluable"
        elif record["dataset_id"] == "A00":
            group = "development"
        elif supported or exposure:
            group = "retrospective"
        else:
            group = "exposure_unknown"
        groups[record["dataset_id"]][group] += 1
        data.append({"dataset_id": record["dataset_id"], "experiment_id": record["experiment_id"],
            "assay_id": record["assay_id"], "enzyme_id": record["enzyme_id"], "sequence_sha256": key,
            "outcome": record["status"], "split": group, "exact_sequence_rows": seq[key] if key else None,
            "literal_reaction_rows": rxn[reaction] if reaction else None,
            "literal_substrate_component_rows": substrate[record["substrate_smiles"]] if record["substrate_smiles"] else None,
            "literal_pair_rows": pair[key,reaction] if key and reaction else None,
            "prior_canonical_reaction_rows": canonical_overlap, "prior_canonical_pair_rows": canonical_pair,
            "exact_retrieval_seed": key in view if view is not None and key else None,
            "max_prior_mmseqs_identity_percent": hit.get("identity_percent"), "homolog_query_coverage": hit.get("query_coverage"),
            "homolog_training_coverage": hit.get("train_coverage"), "training_exposure": "observed" if exposure else "unknown",
            "paper_annotation_exposure": "requires_link_specific_provenance"})
    write_csv(audit / "leakage_audit.csv", data)
    with (audit / "dataset_manifest.csv").open(encoding="utf-8-sig", newline="") as stream:
        dataset_ids = [row["dataset_id"] for row in csv.DictReader(stream)]
    write_csv(audit / "eligible_benchmark_matrix.csv", [{"dataset_id": ds, **groups[ds],
        "open_retrieval_existing_runs": "A00:RHEA:30680" if ds == "A00" else "A01:RHEA:58149" if ds == "A01" else "no_matched_frozen_run",
        "fixed_panel_status": "R3 historical retrospective subset" if ds in {"A00","A01"} else
            "R3 actual sugar-phosphate subset scored" if ds == "A02" else "no_verified_four_channel_runs",
        "shared_source_role": "raw comparison for A05/A06; no independent count" if ds == "B02" else None}
        for ds in dataset_ids])
    write_json(audit / "training_receipt.json", {"archive_sha256": archive_sha, "release": RECORD, "rows_per_member": counts,
               "audited_sequence_keys": len(sequences), "unique_exact_sequence_hits": len(seq), "raw_structure_matching": "literal-only beyond the prior linked canonical audit",
               "prior_canonical_audit_sha256": digest(SCOPE_REPORT), "strict_independence_claims": 0})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/phase3_ablation_final")
    parser.add_argument("--training-archive", type=Path, default=DEFAULT_ARCHIVE)
    args = parser.parse_args()
    run(args.output, args.training_archive)
