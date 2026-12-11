"""Build EnzymeCAGE pocket graphs from exact public assay structures."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO, StringIO
from pathlib import Path
import subprocess
import sys
from zipfile import ZIP_DEFLATED, ZipFile

from Bio.Align import PairwiseAligner
from Bio.PDB import Chain, MMCIFParser, PDBIO, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import protein_letters_3to1
import requests
import torch

import prepare_cage_benchmark as cage
from table2_files import read, write
from tools.final_resource_cage_pockets import pocket_catalogue


ROOT = cage.ROOT
OUT = cage.WORK / "public_structures"
CODE = ROOT / "models/EnzymeCAGE/code"
IDENTITIES = ROOT / "manifests/alternative_structure_identities.json"
P2RANK = ROOT / "tools/p2rank-2.5.1/p2rank_2.5.1"
JAVA = ROOT / "tools/jre17/jdk-17.0.21.1+2-jre"
PREFIX = f"{cage.RHEA_FILES}/pockets"
SHARD = 9910


def chain_sequence(chain):
    return "".join(protein_letters_3to1.get(res.resname, "X") for res in chain if res.id[0] == " ")


def aligned_positions(reference, sequence):
    """Map an author-aligned sequence to unique, identical ordered reference residues."""
    if reference.count(sequence) == 1:
        start = reference.index(sequence)
        return list(range(start, start + len(sequence)))
    aligner = PairwiseAligner()
    aligner.match_score = 2
    aligner.mismatch_score = -1000000
    aligner.target_gap_score = -1000000
    aligner.query_open_gap_score = -6
    aligner.query_extend_gap_score = -1
    aligner.query_end_gap_score = 0
    alignments = iter(aligner.align(reference, sequence))
    best = next(alignments)
    target_indices, query_indices = best.indices
    positions = target_indices[query_indices >= 0].tolist()
    if (min(positions) < 0 or "".join(reference[i] for i in positions) != sequence
            or next(alignments, None) is not None):
        return None
    return positions


def crop_structure(chain, positions):
    """Preserve source coordinates and index the retained residues by benchmark position."""
    residues = [residue for residue in chain if residue.id[0] == " "]
    mapped = Chain.Chain("A")
    for index, position in enumerate(positions, start=1):
        residue = residues[position].copy()
        residue.id = (" ", index, " ")
        mapped.add(residue)
    handle = StringIO()
    writer = PDBIO()
    writer.set_structure(mapped)
    writer.save(handle)
    return handle.getvalue().encode("ascii")


def afdb_structure(accession, sequence, *, author_aligned=False):
    response = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{accession}", timeout=30)
    response.raise_for_status()
    for row in response.json():
        reference = row.get("uniprotSequence", "")
        if reference == sequence:
            positions = list(range(len(sequence)))
        elif author_aligned and len(reference) >= len(sequence):
            positions = aligned_positions(reference, sequence)
        else:
            positions = None
        if positions is None:
            continue
        url = row["pdbUrl"]
        response = requests.get(url, timeout=60)
        response.raise_for_status()
        model = next(PDBParser(QUIET=True).get_structure(accession, StringIO(response.text)).get_models())
        if [chain_sequence(chain) for chain in model] != [reference]:
            continue
        origin = {"accession": accession, "url": url, "source": "AlphaFold DB"}
        if reference == sequence:
            return response.content, origin
        origin.update(source="AlphaFold DB projected to exact author alignment residues",
                      source_pdb_sha256=sha256(response.content).hexdigest(),
                      reference_sequence_sha256=sha256(reference.encode("ascii")).hexdigest(),
                      reference_positions=[i + 1 for i in positions])
        return crop_structure(next(model.get_chains()), positions), origin
    raise ValueError(f"No complete matching AlphaFold DB model for {accession}")


def author_structure(archive, match, sequence):
    raw = archive.read(match["member"])
    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    chain = parser.get_structure("structure", StringIO(raw.decode("utf-8")))[0][match["chain"]]
    if chain_sequence(chain) != sequence:
        raise ValueError(f"Structure chain differs from the measured construct: {match['member']}")
    handle = StringIO()
    writer = PDBIO()
    writer.set_structure(chain)
    writer.save(handle)
    return handle.getvalue().encode("ascii"), {**match, "source": "EnzEngDB released coordinates",
                                               "source_sha256": sha256(raw).hexdigest()}


def save_structure(dataset, digest, sequence, data, origin, output):
    uid = f"{dataset}_{digest[:16]}"
    structure = output / "structures" / f"{uid}.pdb"
    structure.write_bytes(data)
    return {**origin, "dataset": dataset, "uid": uid, "sequence_sha256": digest,
            "pdb_sha256": sha256(data).hexdigest()}, (uid, sequence)


def collect_structures(output):
    identities = read(IDENTITIES)
    candidates = {dataset: dict(read(cage.ROOT / f"runs/gpu_preparation/R4/{dataset}/proteins.json.gz"))
                  for dataset in ("A00", "B04")}

    def a00(row):
        digest = row["sequence_sha256"]
        sequence = candidates["A00"][digest]
        accession, = row["accessions"]
        data, origin = afdb_structure(accession, sequence)
        return save_structure("A00", digest, sequence, data, origin, output)

    with ThreadPoolExecutor(max_workers=4) as pool:
        entries = list(pool.map(a00, identities["A00"]))
    with ZipFile(ROOT / "data/测试集.zip") as outer:
        with ZipFile(BytesIO(outer.read("B04_EnzEngDB/Data.zip"))) as archive:
            for row in identities["B04"]:
                if not row["local_structures"]:
                    continue
                digest = row["sequence_sha256"]
                sequence = candidates["B04"][digest]
                # Freeze one structure per construct by filename, independent of the query and activity.
                match = min(row["local_structures"], key=lambda item: (item["member"], item["chain"]))
                data, origin = author_structure(archive, match, sequence)
                entries.append(save_structure("B04", digest, sequence, data, origin, output))
    return entries


def pdb_structure(entries, sequence):
    for entry in sorted(entries):
        pdb, chain_id = entry.split("_", 1)
        url = f"https://files.rcsb.org/download/{pdb.upper()}.cif"
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        fields = MMCIF2Dict(StringIO(response.text))
        entities = dict(zip(fields["_struct_asym.id"], fields["_struct_asym.entity_id"], strict=True))
        released = dict(zip(fields["_entity_poly.entity_id"], fields["_entity_poly.pdbx_seq_one_letter_code_can"], strict=True))
        labels = {label for label, auth in zip(fields["_atom_site.label_asym_id"], fields["_atom_site.auth_asym_id"], strict=True)
                  if auth == chain_id and "".join(released.get(entities[label], "").split()) == sequence}
        if len(labels) != 1:
            continue
        label, = labels
        model = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(pdb, StringIO(response.text))[0]
        chain = model[label]
        residues = [res for res in chain if res.id[0] == " "]
        if not residues or any(not 1 <= res.id[1] <= len(sequence) or
                               protein_letters_3to1.get(res.resname) != sequence[res.id[1] - 1] for res in residues):
            continue
        chain.id = "A"
        pending = StringIO()
        writer = PDBIO()
        writer.set_structure(chain)
        writer.save(pending)
        return pending.getvalue().encode("ascii"), {"source": "RCSB PDB", "url": url, "chain": chain_id,
                                                     "resolved_standard_residues": len(residues),
                                                     "source_sha256": sha256(response.content).hexdigest()}
    raise ValueError("No verified coordinates for the exact released PDB chain sequences")


def collect_pdb_structures(output):
    identities = read(IDENTITIES)
    selected = []
    for dataset in ("A01", "A13"):
        proteins = dict(read(ROOT / f"runs/gpu_preparation/R4/{dataset}/proteins.json.gz"))
        selected.extend((dataset, row["sequence_sha256"], proteins[row["sequence_sha256"]], row["pdb_seqres_exact_matches"])
                        for row in identities[dataset] if row["pdb_seqres_exact_matches"])

    def collect(record):
        dataset, digest, sequence, entries = record
        data, origin = pdb_structure(entries, sequence)
        return save_structure(dataset, digest, sequence, data, origin, output)

    with ThreadPoolExecutor(max_workers=4) as pool:
        return list(pool.map(collect, selected))


def collect_assay_accessions(output, roster):
    records = {}
    for dataset, accessions in read(OUT / roster).items():
        proteins = dict(read(ROOT / f"runs/gpu_preparation/R4/{dataset}/proteins.json.gz"))
        for digest, ids in accessions.items():
            records.setdefault(digest, (dataset, proteins[digest], set()))[2].update(ids)

    def collect(record):
        digest, (dataset, sequence, accessions) = record
        for accession in sorted(accessions):
            try:
                data, origin = afdb_structure(accession, sequence)
            except (requests.RequestException, ValueError) as error:
                print(f"Unavailable exact AlphaFold model for {accession}: {error}", flush=True)
            else:
                return save_structure(dataset, digest, sequence, data, origin, output)
        return None

    with ThreadPoolExecutor(max_workers=6) as pool:
        entries = [entry for entry in pool.map(collect, sorted(records.items())) if entry is not None]
    print(f"Verified exact AlphaFold structures: {len(entries)}/{len(records)}", flush=True)
    return entries


def collect_bkace_structures(output):
    stage = ROOT / "runs/gpu_preparation"
    proteins = dict(read(stage / "R4/A08/proteins.json.gz"))
    accessions = read(stage / "R5/A08_structure_inputs/publisher_accessions.json")["proteins"]

    def collect(record):
        digest, clones = record
        for accession in sorted(set(clones.values())):
            try:
                data, origin = afdb_structure(accession, proteins[digest], author_aligned=True)
            except (requests.RequestException, ValueError) as error:
                print(f"A08 structure unavailable for {accession}: {error}", flush=True)
            else:
                origin["publisher_clone_ids"] = sorted(clone for clone, key in clones.items() if key == accession)
                return save_structure("A08", digest, proteins[digest], data, origin, output)
        return None

    with ThreadPoolExecutor(max_workers=6) as pool:
        entries = [entry for entry in pool.map(collect, sorted(accessions.items())) if entry is not None]
    print(f"Verified A08 author-aligned AlphaFold structures: {len(entries)}/{len(proteins)}", flush=True)
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--pdb", action="store_true", help="Use exact Protein Data Bank matches for A01 and A13")
    source.add_argument("--lewis", action="store_true", help="Use published Lewis panel accessions for A05 and B02")
    source.add_argument("--olea", action="store_true", help="Use UniProt cross-references to published A07 accessions")
    source.add_argument("--bkace", action="store_true", help="Use A08 publisher clone accessions and exact aligned residues")
    args = parser.parse_args()
    torch.set_num_threads(2)
    work, shard = OUT, SHARD
    if args.pdb:
        work, shard = OUT / "pdb_exact", 9912
    elif args.lewis:
        work, shard = OUT / "lewis", 9913
    elif args.olea:
        work, shard = OUT / "olea", 9914
    elif args.bkace:
        work, shard = OUT / "bkace", 9915
    (work / "structures").mkdir(parents=True, exist_ok=True)
    if args.pdb:
        entries = collect_pdb_structures(work)
    elif args.lewis:
        entries = collect_assay_accessions(work, "lewis_accessions.json")
    elif args.olea:
        entries = collect_assay_accessions(work, "olea_accessions.json")
    elif args.bkace:
        entries = collect_bkace_structures(work)
    else:
        entries = collect_structures(work)
    if not entries:
        raise ValueError("No experimental candidates have verified exact structures")
    output = work / "p2rank"
    subprocess.run([sys.executable,
                    str(CODE / "scripts/extract_p2rank_pockets.py"),
                    "--structure_dir", str(work / "structures"), "--output_dir", str(output),
                    "--p2rank_home", str(P2RANK), "--java_home", str(JAVA), "--threads", "3"], check=True)
    archive = work / "pockets.zip"
    with ZipFile(archive, "w", compression=ZIP_DEFLATED) as packaged:
        packaged.write(output / "pocket_info.csv", f"{PREFIX}/pocket_info.csv")
        for _, (uid, _) in entries:
            pocket = output / "pocket" / f"{uid}.pdb"
            if pocket.is_file():
                packaged.write(pocket, f"{PREFIX}/pocket/{uid}.pdb")
    cage.SOURCE = archive
    with ZipFile(archive) as packaged:
        cage.ANNOTATIONS.update(pocket_catalogue(packaged))
    folder = cage.WORK / "graphs"
    graphs = cage.graph_shard(folder, shard, [ident for _, ident in entries])
    write(work / "structure_receipt.json", {"pocket_predictor": "P2Rank 2.5.1 alphafold, top-ranked pocket",
          "graph_shard": f"shard_{shard:04}", "structures": [dict(origin, graph=graph)
          for (origin, _), graph in zip(entries, graphs, strict=True)]})
    print(f"Verified {sum('sequence_indices' in row for row in graphs)}/{len(graphs)} public structure graphs", flush=True)


if __name__ == "__main__":
    main()
