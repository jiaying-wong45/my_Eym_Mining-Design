"""Build author-format EnzymeCAGE GVP graphs and audit pocket residue alignment."""

import ast
from collections import Counter, defaultdict
import csv
from hashlib import sha1, sha256
from importlib.metadata import version
from io import TextIOWrapper
import json
import os
from pathlib import Path
import sys
from zipfile import ZipFile

from Bio import PDB
import pandas as pd
import torch

from tools.final_resource_enzymecage import DATASET, OUTPUT, RHEA_FILES, ROOT, SOURCE, digest


DESTINATION = OUTPUT / 'model_inputs/enzymecage_pockets'
SHARD_SIZE = 128
PROTEIN = 'UniprotID'
SEQUENCE = 'sequence'
D03 = 'dataset/internal-test-set/Enzyme-405/Enzyme-405.csv'
FEATURE_SCRIPT = 'feature/main.py'
GRAPH_SCRIPT = 'feature/gvp_torchdrug_feature.py'


def write_json(path, payload):
    part = path.with_suffix('.json.partial')
    part.write_bytes((json.dumps(payload, ensure_ascii=False, separators=(',', ':')) + '\n').encode('utf-8'))
    os.replace(part, path)


def author_methods():
    tree = json.loads((OUTPUT / 'source_checks/D02_D03_EnzymeCAGE_author_tree.json').read_bytes())
    pinned = {item['path']: item for item in tree['tree'] if item['type'] == 'blob'}
    source_dir = ROOT / 'tmp/enzymecage_verified_pocket_source'
    sources = {}
    files = (FEATURE_SCRIPT, GRAPH_SCRIPT, 'enzymecage/gvp/data.py', 'enzymecage/base.py')
    with ZipFile(SOURCE) as zip_file:
        for file in files:
            content = zip_file.read(f'EnzymeCAGE-HEAD/{file}')
            sig = sha1(f'blob {len(content)}\0'.encode('ascii') + content).hexdigest()
            if sig != pinned[file]['sha'] or len(content) != pinned[file]['size']:
                raise ValueError(f'Author pocket code differs from the recorded Git object: {file}')
            target = source_dir / file
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
            sources[file] = sig

    # Use the authors' offset routine without importing an unrelated reaction-feature environment.
    selected = []
    syntax = ast.parse((source_dir / FEATURE_SCRIPT).read_bytes())
    for expression in syntax.body:
        if isinstance(expression, ast.FunctionDef) and expression.name in {
            'parse_pocket_residue_ids', 'infer_sequence_indices_from_sequence'
        }:
            selected.append(expression)
    if len(selected) != 2:
        raise ValueError('Expected two published pocket alignment helpers')
    alignment = {'pd': pd}
    exec(compile(ast.Module(body=selected, type_ignores=[]), FEATURE_SCRIPT, 'exec'), alignment)

    sys.path.insert(0, str(source_dir / 'feature'))
    import gvp_torchdrug_feature as gvp

    return sources, alignment, gvp


def count_records(stream):
    return Counter((row[PROTEIN], row[SEQUENCE]) for row in csv.DictReader(stream))


def input_counts(archive, orphan):
    csv_path = ROOT / orphan['output']
    if digest(csv_path) != orphan['output_sha256']:
        raise ValueError('D02 candidate table differs from the completed retrieval output')
    with csv_path.open(encoding='utf-8', newline='') as stream:
        d02 = count_records(stream)
    with archive.open(D03) as content, TextIOWrapper(content, encoding='utf-8-sig', newline='') as stream:
        d03 = count_records(stream)
    if sum(d02.values()) != orphan['candidate_rows'] or sum(d03.values()) != 15921:
        raise ValueError('D02 or D03 scope no longer matches the frozen candidate and test inputs')
    if any(not uid or not sequence for uid, sequence in d02.keys() | d03.keys()):
        raise ValueError('Frozen candidate or test data contain a missing accession or sequence')
    return {'D02': d02, 'D03': d03}


def pocket_catalogue(archive):
    annotations = defaultdict(set)
    with archive.open(f'{RHEA_FILES}/pockets/pocket_info.csv') as binary:
        for row in csv.DictReader(TextIOWrapper(binary, encoding='utf-8-sig')):
            if row['pocket_residues']:
                annotations[row[PROTEIN]].add(row['pocket_residues'])
    return annotations


def shape_ok(graph, residues):
    xyz, seq, node_s, node_v, edge_index, edge_s, edge_v = graph
    edges = edge_s.shape[0]
    return (xyz.shape == (residues, 3) and seq.shape == (residues,) and node_s.shape == (residues, 6)
            and node_v.shape == (residues, 3, 3) and edge_index.shape == (2, edges)
            and edge_s.shape == (edges, 32) and edge_v.shape == (edges, 1, 3)
            and all(bool(torch.isfinite(tensor).all()) for tensor in graph)
            and (not edges or (edge_index.min().item() >= 0 and edge_index.max().item() < residues)))


def prepare_one(archive, uid, sequence, annotations, alignment, gvp, scratch):
    pdb_member = f'{RHEA_FILES}/pockets/pocket/{uid}.pdb'
    seq_hash = sha256(sequence.encode('ascii')).hexdigest()
    entry = {'uid': uid, 'sequence_sha256': seq_hash, 'aa_length': len(sequence),
             'graph_status': 'missing_pdb', 'alignment_status': 'no_graph'}
    if pdb_member not in archive.NameToInfo:
        return entry, None

    raw = archive.read(pdb_member)
    entry['pdb_sha256'] = sha256(raw).hexdigest()
    scratch.write_bytes(raw)
    try:
        residues, source_alignment = gvp.align_clean_residues_to_sequence(str(scratch), sequence)
        residues = gvp.get_gvp_compatible_residues(residues)
        if not residues:
            raise ValueError('no standard residue has all four backbone atoms')
        graph = gvp.get_protein_feature(residues)
        if not shape_ok(graph, len(residues)):
            raise ValueError('author graph has invalid, out-of-range or nonfinite tensor values')
    except (ValueError, IndexError, RuntimeError, KeyError, PDB.PDBExceptions.PDBException) as exc:
        entry.update(graph_status='graph_failed', detail=str(exc)[:300])
        return entry, None
    entry.update(graph_status='verified', pocket_nodes=len(residues), author_structure_alignment=source_alignment)

    choices = annotations.get(uid, set())
    if len(choices) != 1:
        entry['alignment_status'] = 'missing_pocket_annotation' if not choices else 'ambiguous_pocket_annotation'
        return entry, graph
    residue_numbers = [residue.id[1] for residue in residues]
    try:
        intended = alignment['parse_pocket_residue_ids'](next(iter(choices)))
        if len(set(residue_numbers)) != len(residue_numbers) or any(residue.id[2].strip() for residue in residues):
            raise ValueError('PDB numbering cannot uniquely identify graph residues')
        if intended != residue_numbers:
            raise ValueError('released pocket residue order differs from the GVP graph node order')
        identities = [(residue.id[1], gvp.three_to_one[residue.resname]) for residue in residues]
        indices, match = alignment['infer_sequence_indices_from_sequence'](sequence, identities, intended)
        if match['mismatches'] or match['matches'] != len(residues) or len(indices) != len(residues):
            raise ValueError('author offset does not give an exact residue identity match')
    except (ValueError, IndexError, TypeError) as exc:
        entry.update(alignment_status='not_exact', alignment_detail=str(exc)[:300])
        return entry, graph
    entry.update(alignment_status='exact', sequence_indices=indices, residue_offset=match['offset'])
    return entry, graph


def fetch_shard(path, batch, archive, annotation, alignment, gvp, scratch):
    graph_file = path.with_suffix('.pt')
    if path.is_file() and graph_file.is_file():
        saved = json.loads(path.read_bytes())
        if digest(graph_file) == saved['graph_file_sha256']:
            identities = [(uid, sha256(seq.encode('ascii')).hexdigest()) for uid, seq in batch]
            if [(row['uid'], row['sequence_sha256']) for row in saved['records']] == identities:
                return saved['records']
    data, rows = {}, []
    for uid, sequence in batch:
        row, graph = prepare_one(archive, uid, sequence, annotation, alignment, gvp, scratch)
        rows.append(row)
        if graph is not None:
            data[(uid, row['sequence_sha256'])] = graph
    staging = graph_file.with_suffix('.pt.partial')
    torch.save(data, staging)
    with ZipFile(staging) as compressed:
        if damaged := compressed.testzip():
            raise ValueError(f'GVP shard failed its ZIP member CRC check: {damaged}')
    os.replace(staging, graph_file)
    write_json(path, {'graph_file_sha256': digest(graph_file), 'records': rows})
    return rows


def main():
    torch.set_num_threads(1)
    DESTINATION.mkdir(parents=True, exist_ok=True)
    orphan = json.loads((OUTPUT / 'orphan_335_candidate_run.json').read_bytes())
    dataset_checksum = digest(DATASET)
    if dataset_checksum != orphan['dataset_archive_sha256']:
        raise ValueError('The dataset archive differs from the original D02 retrieval input')
    sources, alignment, gvp = author_methods()
    manifest = {'archive_sha256': dataset_checksum, 'D02_candidate_sha256': orphan['output_sha256'],
                'author_git_objects': sources, 'orchestration_sha256': digest(Path(__file__)), 'shard_size': SHARD_SIZE,
                'versions': {x: version(x) for x in ('torch', 'torch-cluster', 'biopython')}}
    resume = DESTINATION / 'run_inputs.json'
    if resume.is_file() and json.loads(resume.read_bytes()) != manifest:
        raise ValueError('Existing GVP shards differ in inputs, author revision or runtime')
    write_json(resume, manifest)

    all_status = {}
    with ZipFile(DATASET) as archive:
        counts = input_counts(archive, orphan)
        annotation = pocket_catalogue(archive)
        scope = sorted(counts['D02'].keys() | counts['D03'].keys())
        scratch = DESTINATION / 'current_pocket.pdb'
        for offset in range(0, len(scope), SHARD_SIZE):
            block = slice(offset, offset + SHARD_SIZE)
            rows = fetch_shard(DESTINATION / f'shard_{offset:06d}.json', scope[block], archive,
                               annotation, alignment, gvp, scratch)
            all_status.update(zip(scope[block], rows, strict=True))
            if offset // SHARD_SIZE % 10 == 0 or len(all_status) == len(scope):
                print(f'EnzymeCAGE protein graph rows checked: {len(all_status)}/{len(scope)}', flush=True)

    panels = {}
    for dataset, multiplicities in counts.items():
        sequence_counts, pair_counts = Counter(), Counter()
        for key, occurrences in multiplicities.items():
            row = all_status[key]
            category = f'{row["graph_status"]}/{row["alignment_status"]}'
            sequence_counts[category] += 1
            pair_counts[category] += occurrences
        panels[dataset] = {'unique_uid_sequence_records': len(multiplicities), 'pair_rows': sum(multiplicities.values()),
                           'unique_statuses': dict(sequence_counts), 'pair_statuses': dict(pair_counts)}
    audit = {**manifest, 'device': 'cpu', 'unique_uid_sequence_records': len(all_status),
             'GVP_graphs_verified': sum(row['graph_status'] == 'verified' for row in all_status.values()),
             'exact_pocket_sequence_mappings': sum(row['alignment_status'] == 'exact' for row in all_status.values()),
             'shard_directory': DESTINATION.relative_to(ROOT).as_posix(),
             'shard_receipts': {path.name: digest(path) for path in sorted(DESTINATION.glob('shard_*.json'))},
             'benchmarks': panels, 'esm_c_embeddings_computed': False, 'benchmark_inference_executed': False}
    write_json(OUTPUT / 'enzymecage_pocket_feature_run.json', audit)
    print(json.dumps({key: audit[key] for key in ('unique_uid_sequence_records', 'GVP_graphs_verified',
                                                 'exact_pocket_sequence_mappings', 'benchmarks')}, ensure_ascii=False))


if __name__ == '__main__':
    main()
