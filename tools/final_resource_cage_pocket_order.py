"""Reconcile released pocket index order to verified graph nodes without rewriting graph shards."""

from collections import Counter
import argparse
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import torch

from tools.final_resource_enzymecage import DATASET, OUTPUT, RHEA_FILES, digest
from tools.final_resource_cage_pockets import DESTINATION, author_methods, input_counts, pocket_catalogue, write_json


REASON = 'released pocket residue order differs from the GVP graph node order'
REPORT = OUTPUT / 'enzymecage_pocket_order_audit.json'


def recover(row, sequence, graph, archive, annotations, alignment, gvp, alphabet, scratch):
    uid = row['uid']
    patch = {'uid': uid, 'sequence_sha256': row['sequence_sha256']}
    raw = archive.read(f'{RHEA_FILES}/pockets/pocket/{uid}.pdb')
    if sha256(raw).hexdigest() != row['pdb_sha256']:
        raise ValueError(f'Pocket PDB differs from verified graph input: {uid}')
    scratch.write_bytes(raw)
    residues, _ = gvp.align_clean_residues_to_sequence(str(scratch), sequence)
    residues = gvp.get_gvp_compatible_residues(residues)
    numbers = [residue.id[1] for residue in residues]
    stated = alignment['parse_pocket_residue_ids'](next(iter(annotations[uid])))
    if len(numbers) != len(set(numbers)) or len(stated) != len(numbers) or set(stated) != set(numbers):
        return {**patch, 'status': 'nonidentical_or_nonunique_residue_set'}
    gvp_xyz, gvp_seq, *_ = graph
    coords = torch.as_tensor([residue['CA'].coord.tolist() for residue in residues], dtype=gvp_xyz.dtype)
    identities = [(residue.id[1], gvp.three_to_one[residue.resname]) for residue in residues]
    seq_codes = torch.tensor([alphabet[letter] for _, letter in identities], dtype=gvp_seq.dtype)
    if not torch.equal(coords, gvp_xyz) or not torch.equal(seq_codes, gvp_seq):
        raise ValueError(f'PDB residue order cannot reproduce the verified graph nodes: {uid}')
    try:
        indices, source = alignment['infer_sequence_indices_from_sequence'](sequence, identities, numbers)
    except (ValueError, IndexError, TypeError) as exc:
        return {**patch, 'status': 'no_unique_exact_sequence_offset', 'reason': str(exc)[:300]}
    if source['mismatches'] or source['matches'] != len(numbers) or len(indices) != len(numbers):
        return {**patch, 'status': 'residue_identity_mismatch'}
    return {**patch, 'status': 'exact_reordered_to_graph_nodes', 'sequence_indices': indices,
            'published_residue_ids': stated, 'gvp_residue_ids': numbers, 'residue_offset': source['offset']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage-existing-shards', action='store_true')
    args = parser.parse_args()
    torch.set_num_threads(1)
    initial_path = OUTPUT / 'enzymecage_pocket_feature_run.json'
    inputs_path = DESTINATION / 'run_inputs.json'
    inputs = json.loads(inputs_path.read_bytes())
    initial = None if args.stage_existing_shards else json.loads(initial_path.read_bytes())
    if initial and any(initial[key] != value for key, value in inputs.items()):
        raise ValueError('The completed graph ledger and the original graph run manifest differ')
    orphan = json.loads((OUTPUT / 'orphan_335_candidate_run.json').read_bytes())
    if digest(DATASET) != inputs['archive_sha256'] or orphan['output_sha256'] != inputs['D02_candidate_sha256']:
        raise ValueError('Pocket-order reconciliation requires the original structure and candidate inputs')
    sources, alignment, gvp = author_methods()
    if sources != inputs['author_git_objects']:
        raise ValueError('The author structure code differs from the completed graph extraction')
    target = DESTINATION / 'order_reconciliation'
    target.mkdir(exist_ok=True)
    config = {'graph_run_manifest_sha256': digest(inputs_path), 'orchestration_sha256': digest(Path(__file__))}
    run_path = target / 'run_inputs.json'
    if run_path.is_file() and json.loads(run_path.read_bytes()) != config:
        raise ValueError('Existing index corrections refer to a different run configuration')
    write_json(run_path, config)

    scratch = target / 'current_pocket.pdb'
    alphabet = gvp.ProteinGraphDataset([]).letter_to_num
    shards = initial['shard_receipts'] if initial else {
        path.name: digest(path) for path in sorted(DESTINATION.glob('shard_*.json'))}
    all_records, corrections = {}, {}
    with ZipFile(DATASET) as archive:
        panels = input_counts(archive, orphan)
        uid_sequences = {(uid, sha256(seq.encode('ascii')).hexdigest()): seq
                         for scope in panels.values() for uid, seq in scope}
        annotations = pocket_catalogue(archive)
        for index, (filename, expected_sha) in enumerate(shards.items(), 1):
            file = DESTINATION / filename
            if digest(file) != expected_sha:
                raise ValueError(f'Graph provenance receipt changed: {filename}')
            receipt = json.loads(file.read_bytes())
            recorded = {(row['uid'], row['sequence_sha256']): row for row in receipt['records']}
            all_records.update(recorded)
            affected = {key: row for key, row in recorded.items() if row.get('alignment_detail') == REASON}
            if not affected:
                continue
            matrix_file = file.with_suffix('.pt')
            if digest(matrix_file) != receipt['graph_file_sha256']:
                raise ValueError(f'GVP graph shard changed: {filename}')
            output = target / filename
            saved = json.loads(output.read_bytes()) if output.is_file() else {}
            if saved.get('original_shard_sha256') != expected_sha:
                graphs = torch.load(matrix_file, weights_only=True, map_location='cpu', mmap=True)
                recovered = [recover(row, uid_sequences[key], graphs[key], archive, annotations, alignment, gvp, alphabet, scratch)
                             for key, row in affected.items()]
                saved = {'original_shard_sha256': expected_sha, 'records': recovered}
                write_json(output, saved)
            corrections.update({(row['uid'], row['sequence_sha256']): row for row in saved['records']})
            if index % 25 == 0:
                print(f'EnzymeCAGE pocket-order reconciliation: {index}/{len(shards)} shards',
                      flush=True)

    order_status = Counter(row['status'] for row in corrections.values())
    if args.stage_existing_shards:
        print(json.dumps({'snapshot_shards': len(shards), 'pending_full_coverage': True,
                          'order_conflict_statuses': dict(order_status)}))
        return
    if set(all_records) != set(uid_sequences):
        raise ValueError('Stored graph records do not cover the complete frozen input scope')
    updated = {key for key, row in corrections.items() if row['status'] == 'exact_reordered_to_graph_nodes'}
    results = {}
    for dataset, scope in panels.items():
        recs = {(uid, sha256(seq.encode('ascii')).hexdigest()): rows for (uid, seq), rows in scope.items()}
        exact = {key for key in recs if all_records[key]['alignment_status'] == 'exact'}
        repaired = set(recs) & updated
        results[dataset] = {'unique_sequences_in_scope': len(recs), 'pair_rows_in_scope': sum(recs.values()),
                            'exact_before_order_reconciliation': len(exact), 'exact_added_by_order_reconciliation': len(repaired),
                            'exact_aligned_sequences': len(exact | repaired),
                            'pair_rows_with_exact_pocket_mapping': sum(recs[key] for key in exact | repaired)}
    report = {**config, 'initial_run_sha256': digest(initial_path),
              'order_conflict_statuses': dict(order_status), 'benchmarks': results,
              'order_shard_directory': target.relative_to(OUTPUT).as_posix(),
              'order_shard_receipts': {path.name: digest(path) for path in sorted(target.glob('shard_*.json'))},
              'GVP_graphs_rewritten': False, 'esm_c_embeddings_computed': False, 'benchmark_inference_executed': False}
    write_json(REPORT, report)
    print(json.dumps({'order_conflict_statuses': report['order_conflict_statuses'], 'benchmarks': results}))


if __name__ == '__main__':
    main()
