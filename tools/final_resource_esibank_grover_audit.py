"""Validate GROVER feature recovery against the archived author batch context."""

import csv
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO, TextIOWrapper
import json
from pathlib import Path
import sys
from time import perf_counter
from zipfile import ZipFile

import lmdb
import numpy as np
from rdkit import Chem, rdBase
import torch

from tools.final_resource_esibank_demo import (ARCHIVE_MD5, ARCHIVES, GROVER, OUTPUT, ROOT, RUN,
                                               digest, record, verified_preparation, write_json)
from tools.final_resource_esibank_substrate_inputs import (HALOS_PREFIX, HALOS_RECEIPT, SPLIT_RECEIPT,
    compact_lmdb, numeric_payload, read_db, rows_from)


RECEIPT = OUTPUT / 'esibank_grover_context_receipt.json'
OUT = RUN.parent / 'grover_context_audit'
AUTHOR_BATCH_SIZE = 32
ABS_TOL = 5e-5
CONTROL_FIELDS = ('halos_index', 'batch_width', 'natural_width', 'per_atom_max_abs', 'pooled_max_abs',
                  'descriptor_max_abs', 'status')


def author_model():
    verified_preparation()
    source_prefix = 'src/other_softwares/grover_software/'
    src_zip = ARCHIVES / 'src.zip'
    if digest(src_zip, 'md5') != ARCHIVE_MD5['src.zip']:
        raise ValueError('The original GROVER source archive does not match published MD5')
    with ZipFile(src_zip) as archive:
        for name in archive.namelist():
            if name.startswith(source_prefix) and name.endswith('.py') and archive.read(name) != (RUN / name).read_bytes():
                raise ValueError(f'A staged GROVER source file differs from the author release: {name}')
    sys.path.insert(0, str(RUN / source_prefix))
    from grover.data import MolCollator, MoleculeDatapoint
    from grover.data.task_labels import rdkit_functional_group_label_features_generator
    from grover.model.models import GroverFpGeneration

    state = torch.load(RUN / GROVER, map_location='cpu', weights_only=False)
    options = state['args']
    options.cuda, options.bond_drop_rate, options.no_cache = False, 0, True
    options.fingerprint_source = 'both'
    with torch.device('meta'):
        model = GroverFpGeneration(options).eval()
    weights = {}
    for name, tensor in [*model.named_parameters(), *model.named_buffers()]:
        if name in state['state_dict']:
            weights[name] = state['state_dict'][name]
        elif name == 'readout.cached_zero_vector' and not tensor.requires_grad:
            weights[name] = torch.zeros(tensor.shape, dtype=tensor.dtype)
        else:
            raise ValueError(f'Unverified GROVER tensor: {name}')
    model.load_state_dict(weights, strict=True, assign=True)

    def encode(smiles, width):
        with rdBase.BlockLogs():
            points = [MoleculeDatapoint([text], features=rdkit_functional_group_label_features_generator(text)) for text in smiles]
            _, graph, features, _, _ = MolCollator(args=options, shared_dict={})(points)
        graph = list(graph)
        padding = width - graph[2].shape[1]
        if padding < 0:
            raise ValueError('Original batch width would drop real bonds')
        if padding:
            for position in (2, 7):
                graph[position] = torch.nn.functional.pad(graph[position], (0, padding))
        with torch.inference_mode(), redirect_stdout(StringIO()):
            atoms, _, pooled = model(graph, features)
        vectors = []
        for row, (start, num_atoms) in enumerate(graph[5]):
            atom_vec = atoms[start:start + num_atoms].numpy()
            result = {'embedding': np.concatenate([atom_vec, atom_vec], axis=1),
                      'total_embedding': pooled[row].numpy().copy()}
            if result['embedding'].shape != (num_atoms, 2400) or result['total_embedding'].shape != (4885,):
                raise ValueError('Unexpected reconstructed GROVER tensor shapes')
            if not all(np.isfinite(values).all() for values in result.values()):
                raise ValueError('Nonfinite values in the reconstructed GROVER tensors')
            vectors.append(result)
        return vectors

    return encode, len(weights)


def contexts(smiles):
    geometry = {}
    with rdBase.BlockLogs():
        for text in dict.fromkeys(smiles):
            molecule = Chem.MolFromSmiles(text)
            if not molecule or not molecule.GetNumAtoms():
                raise ValueError('The verified author batch contains unparseable SMILES')
            geometry[text] = (max(1, *(atom.GetDegree() for atom in molecule.GetAtoms())),
                              molecule.GetNumAtoms() + 2 * molecule.GetNumBonds())
    widths = [max(geometry[text][0] for text in smiles[start:start + AUTHOR_BATCH_SIZE])
              for start in range(0, len(smiles), AUTHOR_BATCH_SIZE)]
    return [(text, widths[i // AUTHOR_BATCH_SIZE]) for i, text in enumerate(smiles)], geometry


def compare(generated, archived):
    per_atom = float(np.max(np.abs(generated['embedding'] - archived['embedding'])))
    pooled = float(np.max(np.abs(generated['total_embedding'] - archived['total_embedding'])))
    descriptor = float(np.max(np.abs(generated['total_embedding'][-85:] - archived['total_embedding'][-85:])))
    return per_atom, pooled, descriptor


def control_batches(groups, geometry, max_nodes=112):
    by_width = defaultdict(list)
    for key in groups:
        by_width[key[1]].append(key)
    for width, group in sorted(by_width.items()):
        pending, size = [], 0
        for key in group:
            cost = geometry[key[0]][1]
            if pending and size + cost > max_nodes:
                yield width, pending
                pending, size = [], 0
            pending.append(key)
            size += cost
        if pending:
            yield width, pending


def validate_controls(encode, keys, geometry, reference_db, progress_path):
    groups = defaultdict(list)
    for i, key in enumerate(keys):
        groups[key].append(i)
    prior = {}
    if progress_path.is_file():
        with progress_path.open(encoding='utf-8', newline='') as stream:
            for row in csv.DictReader(stream):
                index = int(row['halos_index'])
                if index in prior or int(row['batch_width']) != keys[index][1]:
                    raise ValueError('Unexpected saved GROVER control row')
                prior[index] = row
    completed = len(prior)
    pending = {key: [i for i in ids if i not in prior] for key, ids in groups.items() if not all(i in prior for i in ids)}
    next_report = completed + 64
    with read_db(reference_db) as db, db.begin() as read, progress_path.open('a', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, CONTROL_FIELDS, lineterminator='\n')
        if stream.tell() == 0:
            writer.writeheader()
        for width, group in control_batches(pending, geometry):
            for key, generated in zip(group, encode([text for text, _ in group], width), strict=True):
                for index in pending[key]:
                    stored = read.get(str(index).encode('ascii'))
                    row = {'halos_index': index, 'batch_width': width, 'natural_width': geometry[key[0]][0]}
                    if stored is None:
                        row['status'] = 'archived_feature_missing'
                    else:
                        archived = numeric_payload(stored)
                        if any(generated[name].shape != archived[name].shape for name in generated):
                            row['status'] = 'archived_shape_mismatch'
                        else:
                            atom, pooled, descriptor = compare(generated, archived)
                            row.update(per_atom_max_abs=atom, pooled_max_abs=pooled, descriptor_max_abs=descriptor,
                                       status='within_tolerance' if max(atom, pooled, descriptor) <= ABS_TOL else 'numeric_difference')
                    prior[index] = row
                    writer.writerow(row)
            stream.flush()
            if len(prior) >= next_report:
                print(f'GROVER archive controls checked {len(prior)}/{len(keys)}', flush=True)
                next_report = len(prior) + 64
    if set(prior) != set(range(len(keys))):
        raise ValueError('Some original archive indices did not receive a validation result')
    return prior, completed


def recover_matched_features(controls, halo_keys, esibank_keys, donor_path):
    by_input = defaultdict(list)
    for i, row in controls.items():
        if row['status'] == 'within_tolerance':
            by_input[halo_keys[i]].append(i)
    target = OUT / 'archived_grover_context_matches.lmdb'
    matches = []
    rejected = Counter()
    with read_db(donor_path) as donor, donor.begin() as read, \
            lmdb.open(str(target), subdir=False, map_size=1024**3, lock=False) as dest, dest.begin(write=True) as tx:
        for index, key in enumerate(esibank_keys):
            if key not in by_input:
                continue
            ids = sorted(by_input[key])
            value = read.get(str(ids[0]).encode('ascii'))
            anchor = numeric_payload(value)
            if any(max(compare(anchor, numeric_payload(read.get(str(i).encode('ascii'))))) > ABS_TOL for i in ids[1:]):
                rejected['numerically_disagreeing_context_matched_donors'] += 1
                continue
            tx.put(str(index).encode('ascii'), value)
            matches.append({'esibank_reaction_index': index, 'source_halos_index': ids[0], 'validated_donor_count': len(ids),
                            'neighbor_width': key[1], 'input_sha256': sha256(key[0].encode()).hexdigest(),
                            'stored_payload_sha256': sha256(value).hexdigest()})
    compact_lmdb(target)
    with read_db(target) as archive, archive.begin() as tx:
        if tx.stat()['entries'] != len(matches) or any(sha256(tx.get(str(row['esibank_reaction_index']).encode('ascii'))).hexdigest()
                != row['stored_payload_sha256'] for row in matches):
            raise ValueError('Context-matched GROVER cache failed re-read validation')
    crosswalk = OUT / 'esibank_grover_context_matches.csv'
    with crosswalk.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, ('esibank_reaction_index', 'source_halos_index', 'validated_donor_count',
            'neighbor_width', 'input_sha256', 'stored_payload_sha256'), lineterminator='\n')
        writer.writeheader()
        writer.writerows(matches)
    return record(target), record(crosswalk), len(matches), rejected


def original_test_coverage(archive_path, crosswalk):
    with crosswalk.open(encoding='utf-8', newline='') as stream:
        keys = {int(row['esibank_reaction_index']) for row in csv.DictReader(stream)}
    rows = []
    with ZipFile(archive_path) as archive:
        for member in sorted(archive.namelist()):
            if not (member.startswith('esisplit_') and '_testing_datas_' in member and member.endswith('.csv')):
                continue
            counted = tagged = 0
            with archive.open(member) as source, TextIOWrapper(source, encoding='utf-8-sig', newline='') as stream:
                for row in csv.DictReader(stream):
                    counted += 1
                    tagged += int(row['reaction']) in keys
            rows.append({'original_test_member': member, 'total_rows': counted, 'rows_with_context_matched_grover': tagged})
    if len(rows) != 16:
        raise ValueError('The official ESIBank archive does not contain the expected 16 tests')
    path = OUT / 'grover_input_coverage_by_official_test.csv'
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return record(path)


def main():
    torch.set_num_threads(1)
    start = perf_counter()
    halo = json.loads(HALOS_RECEIPT.read_bytes())
    esibank = json.loads(SPLIT_RECEIPT.read_bytes())
    d04_archive, halo_archive = (ROOT / x['source_archive'] for x in (esibank, halo))
    for source, path in ((esibank, d04_archive), (halo, halo_archive)):
        if digest(path) != source['source_archive_sha256']:
            raise ValueError('Benchmark archive differs from the verified publication')
    store, = (row for row in halo['feature_stores'] if row['loader_field'] == 'grover_path')
    reference_db = ROOT / store['local_path']
    if digest(reference_db) != store['sha256']:
        raise ValueError('The original HaloS GROVER feature archive has changed')
    with ZipFile(halo_archive) as source:
        halo_smiles = [row['substrates'] for row in rows_from(source, HALOS_PREFIX + 'substrates.csv')]
    with ZipFile(d04_archive) as source:
        esibank_smiles = [row['substrates'] for row in rows_from(source, 'esi_brenda_reaction_smiles.csv')]
        if esibank_smiles != [row['substrates'] for row in rows_from(source, 'esi_brenda_reaction.csv')]:
            raise ValueError('The native GROVER input table differs from the official ESIBank index order')
    halo_keys, geometry = contexts(halo_smiles)
    d04_keys, _ = contexts(esibank_smiles)
    runtime = {'weights': digest(RUN / GROVER), 'torch': torch.__version__, 'rdkit': rdBase.rdkitVersion,
               'source_zip_sha256': digest(ARCHIVES / 'src.zip'), 'halo_grover_sha256': store['sha256'],
               'halo_zip_sha256': halo['source_archive_sha256'], 'rtol': 0, 'atol': ABS_TOL, 'author_batch': AUTHOR_BATCH_SIZE}
    key = sha256(json.dumps(runtime, sort_keys=True).encode()).hexdigest()[:20]
    OUT.mkdir(parents=True, exist_ok=True)
    encode, tensors = author_model()
    progress_path = OUT / f'halos_grover_archive_controls-{key}.csv'
    controls, reused = validate_controls(encode, halo_keys, geometry, reference_db, progress_path)
    state = Counter(row['status'] for row in controls.values())
    print(f'GROVER archive comparison: {dict(state)}', flush=True)
    target, crosswalk, recovered, rejected = recover_matched_features(controls, halo_keys, d04_keys, reference_db)
    test_coverage = original_test_coverage(d04_archive, ROOT / crosswalk['path'])
    write_json(RECEIPT, {'runtime': runtime, 'model_tensors': tensors, 'halo_controls': record(progress_path),
        'archive_controls_by_status': state, 'halo_controls_reused': reused, 'author_grover_checkpoint': record(RUN / GROVER),
        'maximum_verified_absolute_error': {field: max((float(r[field]) for r in controls.values()
            if r['status'] == 'within_tolerance'), default=None) for field in ('per_atom_max_abs', 'pooled_max_abs', 'descriptor_max_abs')},
        'esibank_author_inputs': len(d04_keys), 'distinct_d04_smiles_and_batch_width_pairs': len(set(d04_keys)),
        'esibank_feature_rows_recovered': recovered, 'rekeyed_store': target, 'rekeyed_crosswalk': crosswalk,
        'official_test_grover_coverage': test_coverage,
        'absent_feature_rows': len(d04_keys) - recovered, 'matched_candidates_rejected': rejected,
        'author_full_d04_grover_lmdb_downloaded': False, 'formal_benchmark_evaluation_executed': False,
        'seconds': perf_counter() - start})
    print(f'Recovered {recovered}/{len(d04_keys)} archived GROVER inputs after batch-context validation.', flush=True)


if __name__ == '__main__':
    main()
