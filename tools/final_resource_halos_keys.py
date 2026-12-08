"""Audit the archived HaloS feature keys against the original author folds."""

from collections import Counter
import csv
from hashlib import sha256
import io
import json
import re
from zipfile import ZipFile
from zlib import crc32

import lmdb
import numpy as np
import yaml

from tools.final_resource_esibank_demo import ARCHIVES, OUTPUT, ROOT, digest, record, write_json


LEGACY = OUTPUT / 'source_checks/esibank_zenodo_17129896'
LOCAL = OUTPUT / 'model_inputs/A11/halos_original_fold0'
DATA = 'data/small_family/halogenase'
PREFIX = 'enzyme_specificity_public/'
CONFIG = 'saved_model/finetune_halogenase_random_0/run_0/halogenase_random_0.yml'
RECEIPT = OUTPUT / 'halos_original_split_key_audit.json'

ROLES = {'enzyme_lmdb_path': 'enzyme', 'reaction_lmdb_path': 'reaction', 'grover_path': 'reaction',
         'structure_processed_path': 'structure_index', 'sequence_processed_path': 'reaction', 'morgan_path': 'reaction'}
COMPLEX_INPUTS = ('enzyme_lmdb_path', 'reaction_lmdb_path', 'grover_path', 'structure_processed_path', 'morgan_path')


def rows(archive, member):
    with archive.open(member) as raw, io.TextIOWrapper(raw, encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def verified_cache(archive, feature_paths):
    features, records = {}, []
    for field, path in feature_paths.items():
        member = archive.getinfo(PREFIX + path)
        asset = LOCAL / path
        checksum, hashed = 0, sha256()
        with asset.open('rb') as stream:
            for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
                checksum = crc32(block, checksum)
                hashed.update(block)
        if asset.stat().st_size != member.file_size or checksum != member.CRC:
            raise ValueError(f'Cached HaloS feature differs from the author ZIP member: {path}')
        if asset.suffix == '.lmdb':
            with lmdb.open(str(asset), subdir=False, readonly=True, lock=False, readahead=False) as db, db.begin() as txn, txn.cursor() as cursor:
                keys = set(cursor.iternext(values=False))
                record = {'storage': 'lmdb', 'entry_count': txn.stat()['entries']}
                if record['entry_count'] != len(keys) or not all(key.isdigit() for key in keys):
                    raise ValueError(f'Unexpected HaloS LMDB key set for {path}')
        else:
            matrix = np.load(asset, mmap_mode='r', allow_pickle=False)
            if matrix.ndim != 2:
                raise ValueError(f'Expected a two-dimensional feature matrix: {path}')
            keys = {str(index).encode('ascii') for index in range(matrix.shape[0])}
            record = {'storage': 'npy', 'entry_count': len(keys), 'shape': list(matrix.shape), 'dtype': str(matrix.dtype)}
        features[field] = keys
        records.append({**record, 'loader_field': field, 'archive_member': member.filename,
                        'local_path': asset.relative_to(ROOT).as_posix(), 'index_column': ROLES[field], 'bytes': member.file_size,
                        'crc32': f'{member.CRC:08x}', 'sha256': hashed.hexdigest()})
    return features, records


def audit_fold(table, features, catalogue, sizes):
    counts = Counter()
    structures = set()
    for row in table:
        structure = row['structure_index']
        source = row['enzyme'], row['reaction'], row['label']
        if not (0 <= int(source[0]) < sizes[0] and 0 <= int(source[1]) < sizes[1] and source[2] in ('0', '1')):
            raise ValueError('HaloS fold catalogue reference is out of bounds')
        if structure in structures or catalogue.get(structure) != source:
            raise ValueError('HaloS fold row skipped, repeated, or mismatched the original structure index')
        structures.add(structure)
        counts['rows'] += 1
        absent = {field for field, keys in features.items() if row[ROLES[field]].encode('ascii') not in keys}
        for field in absent:
            counts[f'{field}_missing'] += 1
        counts['required_complex_input_covered'] += not absent.intersection(COMPLEX_INPUTS)
    return counts, structures


def main():
    archive_path = LEGACY / 'enzyme_specificity_public.zip'
    release = json.loads((LEGACY / 'status.json').read_bytes())
    tables_path = ARCHIVES.parent / 'D04_ESIBank_BRENDA_benchmark_tables.zip'
    full_receipt = json.loads((ROOT / 'results/p0_public_benchmarks/archive_verification.json').read_bytes())
    if (release['status'] != 'publisher_verified' or digest(archive_path) != release['sha256']
            or digest(tables_path) != full_receipt['D04']['sha256']):
        raise ValueError('A source archive differs from its verified publisher snapshot')
    with ZipFile(archive_path) as archive, ZipFile(tables_path) as full:
        config = yaml.safe_load(archive.read(PREFIX + CONFIG))
        data = config['data']
        if data['full_data'] or data['high_quality_id_path'] not in (None, 'None') or data['features'] != ['morgan', 1024, 'grover_mean', 4885]:
            raise ValueError('The original HaloS complex-only feature requirements changed')
        root = config['root_dir'].rstrip('/') + '/'
        feature_paths = {field: data[field].removeprefix(root) for field in ROLES}
        if any(not path.startswith(DATA + '/') for path in feature_paths.values()):
            raise ValueError('HaloS feature path does not use the original catalogue namespace')
        features, feature_receipts = verified_cache(archive, feature_paths)
        checkpoints = []
        for name in sorted(archive.namelist()):
            if not (name.startswith(PREFIX + 'saved_model/finetune_halogenase_') and name.endswith('.yml')):
                continue
            directory = name.rsplit('/', 1)[0]
            run_config = yaml.safe_load(archive.read(name))
            test_path = run_config['data']['test_data_path']
            fold = re.search(r'/random_split/testing_datas_([0-3])\.csv$', test_path)
            if fold is None:
                raise ValueError(f'HaloS checkpoint configuration lacks a known test partition: {name}')
            default = directory + '/models/best-checkpoint.ckpt'
            member = archive.getinfo(default)
            checkpoints.append({'configuration': name, 'default_checkpoint': default, 'test_fold': int(fold[1]),
                                'default_checkpoint_crc32': f'{member.CRC:08x}', 'default_checkpoint_bytes': member.file_size})
        if not checkpoints:
            raise ValueError('Author archive lacks the original HaloS checkpoints')
        mapping = [('enzymes.csv', 'esi_brenda_enzymes.csv', 'sequences'),
                   ('substrates.csv', 'esi_brenda_reaction.csv', 'substrates')]
        sizes, comparisons = [], []
        for local, remote, field in mapping:
            original = list(rows(archive, PREFIX + DATA + '/' + local))
            sizes.append(len(original))
            shared = sum(a[field] == b[field] for a, b in zip(original, rows(full, remote)))
            comparisons.append({'halo_catalogue': local, 'full_esibank_catalogue': remote,
                                'offsets_checked': len(original), 'exact_identity_at_same_offset': shared})
        original = list(rows(archive, PREFIX + DATA + '/datas.csv'))
        catalogue = {row['structure_index']: (row['enzyme'], row['reaction'], row['label']) for row in original}
        if len(catalogue) != len(original) or '-1' in catalogue:
            raise ValueError('Original HaloS structure index contains duplicates or a missing-structure sentinel')
        results, total = [], Counter()
        for fold in range(4):
            seen = set()
            for split in ('training', 'val', 'testing'):
                table = f'{DATA}/random_split/{split}_datas_{fold}.csv'
                checked, indices = audit_fold(rows(archive, PREFIX + table), features, catalogue, sizes)
                if seen.intersection(indices):
                    raise ValueError(f'HaloS split overlap at fold {fold}')
                seen.update(indices)
                total.update(checked)
                results.append({'fold': fold, 'partition': split, 'member': PREFIX + table,
                    'rows': checked['rows'], 'required_complex_input_covered': checked['required_complex_input_covered'],
                    **{f'{field}_missing': checked[f'{field}_missing'] for field in ROLES}})
            if seen != catalogue.keys():
                raise ValueError(f'HaloS fold {fold} does not account for all source pairs')
    output = OUTPUT / 'halos_original_split_key_coverage.csv'
    with output.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, results[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    receipt = {'source_archive_sha256': release['sha256'], 'source_archive': archive_path.relative_to(ROOT).as_posix(),
               'full_esibank_table_archive_sha256': full_receipt['D04']['sha256'], 'scope': 'archived author HaloS release only',
               'partitions_verified': len(results), 'original_structure_rows': len(catalogue),
               'rows_counting_each_fold': total['rows'], 'required_complex_input_covered': total['required_complex_input_covered'],
               'test_rows_counting_each_fold': sum(row['rows'] for row in results if row['partition'] == 'testing'),
               'unused_ligand_fallback_missing_from_rows': total['sequence_processed_path_missing'],
               'feature_stores': feature_receipts, 'same_offset_full_esibank_comparison': comparisons,
               'legacy_halos_checkpoint_configurations': checkpoints,
               'legacy_halos_available_checkpoint_test_folds': sorted({entry['test_fold'] for entry in checkpoints}),
               'source_structure_variant_compatible_with_current_full_configuration_proven': False,
               'new_model_predictions_executed': False, 'full_esibank_features_certified': False,
               'fold_coverage': record(output)}
    write_json(RECEIPT, receipt)
    print(json.dumps({key: value for key, value in receipt.items() if key != 'feature_stores'}))


if __name__ == '__main__':
    main()
