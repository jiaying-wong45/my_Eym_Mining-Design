"""Audit training neighbors and representation differences for the published esterase replay."""

import argparse
import csv
import json
import re
import subprocess
import tarfile
from codecs import iterdecode
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from .benchmarks import fingerprint
from .compatibility.chemistry import quiet_parsers
from .ezhit_training import DEFAULT_ARCHIVE
from .screening import read_panel
from .screening_audit import reaction_key, search_training_neighbors
from .screening_panels import PANELS
from .sources import digest, write_json


PANEL = "esterase2018"
MEMBERS = ("internal-training-test-set/train.csv", "internal-training-test-set/valid.csv")
AMINO_ACIDS = re.compile(r"[A-Z]+")


def neutralizer():
    uncharger = rdMolStandardize.Uncharger()

    @lru_cache(maxsize=160_000)
    def neutral_molecule(smiles):
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(uncharger.uncharge(mol), isomericSmiles=True)

    def neutral_key(key):
        return tuple(sorted(tuple(sorted(neutral_molecule(part) for part in side)) for side in key))

    return neutral_key


def missing_reason(raw):
    parts = raw.strip().split(">")
    if len(parts) != 3:
        return "missing_or_invalid_reaction_field"
    if not parts[0].strip() or not parts[-1].strip():
        return "empty_reactant_or_product_side"
    if "*" in parts[0] or "*" in parts[-1]:
        return "generic_atom_marker"
    return "other_component_normalization_failure"


def scan_archive(path, target_path, neutral_targets, neutral_key):
    pending = set(MEMBERS)
    seen = set()
    findings = []

    @lru_cache(maxsize=100_000)
    def classify(raw):
        key = reaction_key(raw)
        if key is None:
            return missing_reason(raw), ()
        return "parseable", neutral_targets.get(neutral_key(key), ())

    with target_path.open("w", encoding="ascii", newline="\n") as fasta, tarfile.open(path, mode="r|gz") as source:
        for member in source:
            if member.name not in pending or not member.isfile():
                continue
            coverage = Counter()
            overlap = Counter()
            excluded_sequences = 0
            with source.extractfile(member) as handle:
                reader = csv.DictReader(iterdecode(handle, "utf-8-sig"))
                if not {"sequence", "CANO_RXN_SMILES"} <= set(reader.fieldnames or ()):
                    raise ValueError(f"Unexpected EzHit release columns in {member.name}")
                for row in reader:
                    status, queries = classify(row["CANO_RXN_SMILES"] or "")
                    coverage[status] += 1
                    overlap.update(queries)
                    seq = (row["sequence"] or "").strip().upper()
                    if not AMINO_ACIDS.fullmatch(seq):
                        excluded_sequences += 1
                        continue
                    identity = fingerprint(seq)
                    if identity not in seen:
                        fasta.write(f">{identity}\n{seq}\n")
                        seen.add(identity)
            findings.append({"file": member.name, "rows": sum(coverage.values()), "reaction_coverage": dict(coverage),
                             "charge_normalized_reaction_overlap": dict(overlap), "unusable_sequence_rows": excluded_sequences})
            print(f"{member.name}: {sum(coverage.values()):,} rows, {len(seen):,} unique sequences so far", flush=True)
            pending.remove(member.name)
            if not pending:
                break
    if pending or not seen:
        raise ValueError("Could not recover both verified EzHit archive members")
    return findings, seen


def run(snapshot, archive, mmseqs):
    report = json.loads(snapshot.read_text(encoding="utf-8"))
    upstream = report["ezhit_upstream"]
    if (upstream["status"] != "exact_checks_on_verified_archive_members"
            or report["panels"][PANEL]["sha256"] != digest(PANELS[PANEL])
            or upstream["verified_archive"]["sha256"] != digest(archive)):
        raise ValueError("The input archive or measured roster differs from the verified exact audit")
    panel, proteins = read_panel(PANEL)
    neutral_key = neutralizer()
    targets, sequences, members = defaultdict(list), {}, defaultdict(set)
    for query in panel["queries"]:
        key = reaction_key(query["reaction_smiles"])
        if key is None:
            raise ValueError(f"Cannot normalize measured reaction {query['id']}")
        targets[neutral_key(key)].append(query["id"])
    for accession, row in proteins.items():
        seq = row["sequence"]
        identity = fingerprint(seq)
        sequences[identity] = seq
        members[identity].add((PANEL, row["family"], accession))
    quiet_parsers()
    with TemporaryDirectory(prefix="screening-ezhit-scope-") as tmp:
        folder = Path(tmp)
        query_path, target_path = folder / "queries.fasta", folder / "train_valid.fasta"
        query_path.write_text("".join(f">{key}\n{seq}\n" for key, seq in sorted(sequences.items())), encoding="ascii", newline="\n")
        findings, unique = scan_archive(archive, target_path, targets, neutral_key)
        expected = {f["file"]: (f["rows"], f["rows"] - f["unparseable_reactions"]) for f in upstream["files"]}
        actual = {f["file"]: (f["rows"], f["reaction_coverage"].get("parseable", 0)) for f in findings}
        if actual != expected:
            raise ValueError("Scope scan differs from the verified exact audit counts")
        search = search_training_neighbors(str(mmseqs.resolve()), folder, "ezhit", query_path, target_path,
                                           sequences.keys() & unique, members)
    report["ezhit_scope_extension"] = {
        "panel": PANEL, "exact_audit_sha256": digest(snapshot), "files": findings,
        "reaction_rule": "Neutralize formal charges with the RDKit Uncharger while retaining stereo, side components and multiplicity. "
                         "Fold reversed direction as in the exact audit.",
        "sequence_rule": "Search distinct alphabetic amino-acid strings from both archive members with MMseqs2. "
                         "Retain alignments at 40% identity and 80% coverage of both sequences.",
        "train_validation_unique_sequences": len(unique),
        "mmseqs_version": subprocess.check_output([str(mmseqs.resolve()), "version"], text=True, timeout=30).strip(),
        **search,
    }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact-audit", required=True, type=Path)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--mmseqs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        write_json(args.out, run(args.exact_audit, args.archive, args.mmseqs))
    except (OSError, ValueError, KeyError, tarfile.TarError, subprocess.SubprocessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
