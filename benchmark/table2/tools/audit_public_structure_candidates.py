"""Find exact public sequence identities for previously unscored structure panels."""

from collections import defaultdict
import csv
import gzip
from hashlib import sha256
from io import BytesIO, StringIO, TextIOWrapper
import json
from pathlib import Path
import re
from zipfile import ZipFile

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import protein_letters_3to1


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PREP = ROOT / "runs/gpu_preparation/R4"
DATASETS = ("A00", "A01", "A05", "A07", "A08", "A13", "B01", "B02", "B04")
PDB_INDEX = ROOT / "runs/gpu_preparation/R5/public_structures/pdb_seqres.txt.gz"


def read_json(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def key(sequence):
    return sha256(sequence.encode("ascii")).hexdigest()


def index_csv(archive, member, accession, sequence, delimiter, wanted, identifiers):
    with archive.open(member) as binary, TextIOWrapper(binary, encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter=delimiter):
            seq = row[sequence].strip()
            if seq in wanted:
                ids = identifiers[key(seq)].setdefault(row[accession].strip(), set())
                ids.add(member)


def b04_structures(archive, candidates):
    archive_name = "B04_EnzEngDB/Data.zip"
    matches = defaultdict(list)
    with ZipFile(BytesIO(archive.read(archive_name))) as structures:
        for name in structures.namelist():
            if not name.startswith("Data/structures/") or not name.endswith(".cif"):
                continue
            with structures.open(name) as stream:
                fields = MMCIF2Dict(StringIO(stream.read().decode("utf-8")))
            atoms = defaultdict(dict)
            for group, chain, position, residue in zip(
                fields.get("_atom_site.group_PDB", []), fields.get("_atom_site.label_asym_id", []),
                fields.get("_atom_site.label_seq_id", []), fields.get("_atom_site.label_comp_id", []), strict=True
            ):
                if group == "ATOM" and position.isdecimal() and residue in protein_letters_3to1:
                    atoms[chain][int(position)] = protein_letters_3to1[residue]
            for chain, residues in atoms.items():
                sequence = "".join(residues[position] for position in sorted(residues))
                if sequence in candidates:
                    matches[key(sequence)].append({"archive": archive_name, "member": name, "chain": chain})
    return matches


def pdb_entries(path, wanted):
    matches = defaultdict(list)
    if not path.is_file():
        return matches
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as stream:
        identifier, protein, lines = None, False, []
        for line in stream:
            if line.startswith(">"):
                if protein and (sequence := "".join(lines)) in wanted:
                    matches[key(sequence)].append(identifier)
                identifier = line[1:].split()[0]
                protein, lines = "mol:protein" in line, []
            elif protein:
                lines.append(line.strip())
        if protein and (sequence := "".join(lines)) in wanted:
            matches[key(sequence)].append(identifier)
    return matches


def main():
    proteins = {dataset: read_json(PREP / dataset / "proteins.json.gz") for dataset in DATASETS}
    wanted = {seq for pool in proteins.values() for digest, seq in pool if key(seq) == digest}
    assert len(wanted) == len({digest for pool in proteins.values() for digest, _ in pool})
    identities = defaultdict(dict)
    with ZipFile(DATA / "D02-D03_EnzymeCAGE_dataset.zip") as archive:
        for date, filename in (("2023-07-12", "rhea_rxn2uids.csv"), ("2025-02-05", "all_enzymes.csv")):
            index_csv(archive, f"dataset/RHEA/{date}/{filename}", "UniprotID", "sequence", ",", wanted, identities)
    with ZipFile(ROOT.parents[1] / "ReactZyme.zip") as archive:
        index_csv(archive, "ReactZyme/uniprot_rhea.tsv", "Entry", "Sequence", "\t", wanted, identities)
    with ZipFile(DATA / "测试集.zip") as archive:
        for name in archive.namelist():
            if name.startswith("A00_Gao_2014/uniprot_snapshots/") and name.endswith(".uniprot.json"):
                record = json.loads(archive.read(name))
                for row in record.get("results", [record]):
                    sequence = row.get("sequence", {}).get("value")
                    if sequence in wanted and row.get("primaryAccession"):
                        identities[key(sequence)].setdefault(row["primaryAccession"], set()).add(name)
        structures = b04_structures(archive, {seq for _, seq in proteins["B04"]})
    pdb = pdb_entries(PDB_INDEX, wanted)
    result = {}
    for dataset, pool in proteins.items():
        rows = [{"sequence_sha256": digest, "accessions": {
            accession: sorted(paths) for accession, paths in sorted(identities[digest].items())
            if re.fullmatch(r"[A-Z0-9]{6,10}", accession)}, "local_structures": structures.get(digest, []),
                 "pdb_seqres_exact_matches": pdb.get(digest, [])}
            for digest, _ in pool]
        result[dataset] = rows
        print(dataset, {"candidate_sequences": len(rows),
                        "with_exact_accession": sum(bool(r["accessions"]) for r in rows),
                        "with_exact_local_structure": sum(bool(r["local_structures"]) for r in rows),
                        "with_exact_pdb_seqres": sum(bool(r["pdb_seqres_exact_matches"]) for r in rows)})
    path = ROOT / "manifests/alternative_structure_identities.json"
    path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
