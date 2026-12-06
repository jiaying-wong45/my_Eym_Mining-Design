"""Audit EzHit archive homology for all exact test-set sequence mappings."""

import argparse
from codecs import iterdecode
from collections import defaultdict
import csv
import json
from pathlib import Path
import tarfile
from time import perf_counter

from enzyme_miner.ezhit_training import DEFAULT_ARCHIVE, verify_archive
from enzyme_miner.screening_audit import search_training_neighbors
from enzyme_miner.sources import ROOT, digest, write_json
from tools.phase3_ablation import write_csv
from tools.phase3_assay_exposure import MEMBERS


AUDIT = ROOT / "results/phase3_ablation_final/testset_audit"
MMSEQS = ROOT / "data/tools/compatibility_mmseqs2_20/mmseqs/bin/mmseqs.exe"


def training_sequences(archive, path, receipt):
    from enzyme_miner.benchmarks import fingerprint

    membership = defaultdict(set)
    counts = {}
    with tarfile.open(archive, "r|gz") as source, path.open("w", encoding="ascii", newline="\n") as fasta:
        for member in source:
            if member.name not in MEMBERS:
                continue
            with source.extractfile(member) as handle:
                records = csv.DictReader(iterdecode(handle, "utf-8-sig"))
                field = next(name for name in ("protein_sequence", "SEQUENCE", "sequence", "SEQ")
                             if name in records.fieldnames)
                count = 0
                for record in records:
                    sequence = record[field].strip().upper()
                    if not sequence.isascii() or not sequence.isalpha():
                        raise ValueError(f"Unexpected training sequence in {member.name}")
                    key = fingerprint(sequence)
                    if key not in membership:
                        fasta.write(f">{key}\n{sequence}\n")
                    membership[key].add(member.name)
                    count += 1
            counts[member.name] = count
            print(f"Verified {count:,} rows in {member.name}", flush=True)
            if counts.keys() == MEMBERS:
                break
    if counts != receipt["rows_per_member"]:
        raise ValueError("Train/validation row totals are inconsistent with the prior receipt")
    return membership


def run(audit, archive, executable, work):
    started = perf_counter()
    proof = json.loads((audit / "training_receipt.json").read_bytes())
    verify_archive(archive)
    archive_sha = digest(archive)
    if archive_sha != proof["archive_sha256"]:
        raise ValueError("The input archive differs from the exact-overlap audit")
    occurrences = defaultdict(set)
    sequences = {}
    observations = audit / "observations.jsonl"
    with observations.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if key := row["sequence_sha256"]:
                sequences[key] = row["sequence"]
                occurrences[key].add(row["dataset_id"])
    if len(sequences) != proof["audited_sequence_keys"]:
        raise ValueError("The observed sequence roster differs from the exact-overlap audit")
    work = work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    train, test = work / "training.fasta", work / "assays.fasta"
    membership = training_sequences(archive, train, proof)
    with test.open("w", encoding="ascii", newline="\n") as out:
        for key, sequence in sorted(sequences.items()):
            out.write(f">{key}\n{sequence}\n")
    exact = membership.keys() & sequences.keys()
    if len(exact) != proof["unique_exact_sequence_hits"]:
        raise ValueError("Exact sequence overlap disagrees with the prior verified receipt")
    receipt_path = audit / "training_homology_receipt.json"
    alignment = work / "archive_homology.tsv"
    provenance = {"archive_sha256": archive_sha, "observations_sha256": digest(observations),
                  "test_fasta_sha256": digest(test), "train_fasta_sha256": digest(train),
                  "mmseqs_binary_sha256": digest(executable)}
    previous = json.loads(receipt_path.read_bytes()) if receipt_path.is_file() and alignment.is_file() else {}
    reused = (bool(previous) and all(previous.get(key) == value for key, value in provenance.items())
              and digest(alignment) == previous["alignment_sha256"])
    if reused:
        search = previous
        print("Reusing the verified archive alignment.", flush=True)
    else:
        print(f"Comparing {len(sequences):,} test-set sequences with {len(membership):,} archive sequences", flush=True)
        search = search_training_neighbors(executable.resolve(), work, "archive_homology", test, train, exact, occurrences)
    # Several sequences belong to the same datasets. Join on the query hash from the actual alignment file.
    aligned = defaultdict(list)
    with alignment.open(encoding="utf-8", newline="") as stream:
        for query, target, identity, qcov, tcov in csv.reader(stream, delimiter="\t"):
            aligned[query].append((float(identity), float(qcov), float(tcov), target))
    if not reused and len(aligned) != search["assay_sequences_with_hit"]:
        raise ValueError("Search summary disagrees with the recovered query hashes")
    rows = []
    for key, datasets in sorted(occurrences.items()):
        hit = max(aligned.get(key, []), default=None)
        exact_match = key in exact
        if exact_match and (hit is None or hit[0] != 100):
            raise ValueError("Known identical sequence did not survive alignment")
        rows.append({"assay_sequence_sha256": key, "dataset_ids": ";".join(sorted(datasets)), "exact_sequence": exact_match,
            "identity_percent": hit[0] if hit else None, "assay_coverage": hit[1] if hit else None,
            "archive_coverage": hit[2] if hit else None, "archive_sequence_sha256": hit[3] if hit else None,
            "exact_source_members": ";".join(sorted(membership[key])) if exact_match else None,
            "best_hit_source_members": ";".join(sorted(membership[hit[3]])) if hit else None,
            "status": "observed" if hit else "no_alignment_at_audit_thresholds"})
    result = audit / "training_homology.csv"
    write_csv(result, rows)
    table = []
    for dataset in sorted(set().union(*occurrences.values())):
        subset = [r for r in rows if dataset in r["dataset_ids"].split(";")]
        table.append({"dataset_id": dataset, "audited_sequences": len(subset),
            "exact_sequences": sum(r["exact_sequence"] for r in subset),
            "aligned_at_40_percent": sum((r["identity_percent"] or 0) >= 40 for r in subset),
            "aligned_at_90_percent": sum((r["identity_percent"] or 0) >= 90 for r in subset)})
    write_csv(audit / "training_homology_by_dataset.csv", table)
    write_json(receipt_path, {
        **provenance, "archive_unique_sequences": len(membership),
        "assay_sequences": len(sequences), "exact_overlap": len(exact),
        "assay_sequences_with_hit": len(aligned), "search_arguments": search["search_arguments"],
        "records_sha256": digest(result), "alignment_sha256": digest(alignment),
        "wall_seconds": previous["wall_seconds"] if reused else perf_counter() - started})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, default=AUDIT)
    parser.add_argument("--training-archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--mmseqs", type=Path, default=MMSEQS)
    parser.add_argument("--work", type=Path, default=ROOT / "data/phase3/training_homology_audit")
    args = parser.parse_args()
    run(args.audit, args.training_archive, args.mmseqs, args.work)
