"""Check official ESIBank table inputs and the original published checkpoints."""

import csv
from collections import Counter
import importlib.util
import io
import json
from pathlib import Path, PurePosixPath
import re
from zipfile import ZipFile

from tools.benchmark_data_completion import ARCHIVES, ROOT, digest, write_csv, write_json
from tools.final_resource_data import OUTPUT


SOURCE = ARCHIVES / 'EZSpecificity'
TABLES = ARCHIVES / 'D04_ESIBank_BRENDA_benchmark_tables.zip'
EZ_INPUTS = OUTPUT / 'model_inputs/D04'


def rows(bundle, filename):
    with bundle.open(filename) as member, io.TextIOWrapper(member, encoding='utf-8-sig', newline='') as text:
        yield from csv.DictReader(text)


def table_check():
    previous = json.loads((ROOT / 'results/p0_public_benchmarks/archive_verification.json').read_bytes())
    if digest(TABLES) != previous['D04']['sha256']:
        raise ValueError('Original ESIBank table archive SHA-256 differs')
    with ZipFile(TABLES) as bundle:
        expected = {file.filename for file in bundle.infolist() if file.filename.endswith('.csv')}
        if len(expected) != 57 or any(PurePosixPath(n).name != n for n in expected):
            raise ValueError('Unexpected ESIBank published table layout')
        if damaged := bundle.testzip():
            raise ValueError(f'ESIBank ZIP member failed CRC: {damaged}')
        enzymes = sum(1 for _ in rows(bundle, 'esi_brenda_enzymes.csv'))
        molecules = sum(1 for _ in rows(bundle, 'esi_brenda_reaction.csv'))
        split_rows = []
        for name in sorted(expected):
            if not re.fullmatch(r'esisplit_(?:all|enzyme|reaction|random)_(?:training|testing|val)_datas_[0-3]\.csv', name):
                continue
            counts = Counter()
            for row in rows(bundle, name):
                enzyme = int(row['enzyme'])
                substrate = int(row['reaction'])
                instance = int(row['structure_index'])
                if not (0 <= enzyme < enzymes and 0 <= substrate < molecules) or row['label'] not in {'0', '1'} or instance < -1:
                    raise ValueError(f'ESIBank source IDs outside catalogues in {name}')
                counts['rows'] += 1
                counts['label_' + row['label']] += 1
                counts['structure_id_present'] += int(instance >= 0)
                counts['author_missing_structure_sentinel'] += int(instance == -1)
            split_rows.append({'source_table': name, 'official_enzyme_catalogue_rows': enzymes,
                'official_substrate_catalogue_rows': molecules, **counts, 'indices_within_author_table_bounds': True,
                'actual_lmdb_keys_verified': False, 'endpoint': 'publisher benchmark pair label'})
        if len(split_rows) != 48:
            raise ValueError('Expected 16 protocols with author train, validation and test files')
        for name in sorted(expected):
            target = EZ_INPUTS / name
            if not target.exists() or target.stat().st_size != bundle.getinfo(name).file_size:
                with target.open('wb') as stream, bundle.open(name) as member:
                    import shutil

                    shutil.copyfileobj(member, stream)
        write_csv(OUTPUT / 'esibank_official_split_index.csv', split_rows)
        return {'sha256': digest(TABLES), 'table_count': len(expected), 'split_file_count': len(split_rows),
                'rows_counting_each_fold': sum(row['rows'] for row in split_rows), 'enzyme_catalogue': enzymes,
                'substrate_catalogue': molecules, 'extraction_directory': EZ_INPUTS.relative_to(ROOT).as_posix()}


def github_loader_check():
    local = ROOT / 'tmp/public_model_bundle_20261204/incoming/ezspec_repo.zip'
    observations = []
    if not local.is_file():
        return observations
    checks = ('enzyme_features.lmdb', 'reaction_features.lmdb', 'grover_fingerprint.lmdb',
              'complex.lmdb', 'ligand.lmdb', 'pocket.lmdb', 'structure_index', 'checkpoint', 'ESM', 'grover')
    with ZipFile(local) as bundle:
        for member in bundle.infolist():
            path = PurePosixPath(member.filename)
            if path.suffix not in {'.py', '.yml', '.yaml', '.md'} or member.file_size > 200000:
                continue
            if any(x in {'grover_software', 'node_modules'} for x in path.parts):
                continue
            for lineno, line in enumerate(bundle.read(member).decode('utf-8', errors='replace').splitlines(), start=1):
                hits = [text for text in checks if text in line]
                if hits and len(line.strip()) <= 210:
                    observations.append({'source_file': '/'.join(path.parts[1:]), 'line': lineno,
                        'role': '|'.join(hits), 'code_excerpt': line.strip(), 'archive_sha256': ''})
    archive_sha = digest(local)
    for row in observations:
        row['archive_sha256'] = archive_sha
    return observations


def weights_check():
    import torch

    metadata = json.loads((SOURCE / 'zenodo-17981381.json').read_bytes())
    published = {row['key']: row for row in metadata['files']}
    resources = []
    for name in ('src.zip', 'data.zip', 'saved_model.zip'):
        path, author = SOURCE / name, published[name]
        if path.stat().st_size != author['size'] or digest(path, 'md5') != author['checksum'].split(':')[1]:
            raise ValueError(f'Official {name} differs from publisher checksums')
        with ZipFile(path) as archive:
            if damaged := archive.testzip():
                raise ValueError(f'{name} failed entry CRC for {damaged}')
            resources.append({'name': name, 'bytes': author['size'], 'author_md5': author['checksum'],
                              'sha256': digest(path), 'member_count': len(archive.infolist())})
            if name == 'data.zip':
                write_csv(OUTPUT / 'esibank_toy_package_members.csv', [{'member': r.filename, 'bytes': r.file_size}
                          for r in archive.infolist()])
    native = []
    with ZipFile(SOURCE / 'saved_model.zip') as archive:
        for path in archive.namelist():
            if not path.endswith('.ckpt'):
                continue
            attempt = {'member': path, 'loader': 'torch.load(weights_only=True, map_location=cpu)',
                       'torch_version': str(torch.__version__), 'native_model_instantiated': False, 'prediction_executed': False}
            try:
                checkpoint = torch.load(io.BytesIO(archive.read(path)), weights_only=True, map_location='cpu')
                state = checkpoint.get('state_dict')
                if not state or not all(isinstance(value, torch.Tensor) for value in state.values()):
                    raise ValueError('Checkpoint does not contain a tensor-only state dictionary')
                attempt.update(load_status='decoded_state_dictionary', tensors=len(state), parameters=sum(x.numel() for x in state.values()))
            except Exception as exc:
                attempt.update(load_status='safe_loader_rejected', error=f'{type(exc).__name__}: {str(exc)[:500]}')
            native.append(attempt)
    return resources, native


def lmdb_check():
    result = []
    reader = importlib.util.find_spec('lmdb') is not None
    for name in ('enzyme_features.lmdb', 'reaction_features.lmdb', 'grover_fingerprint.lmdb', 'complex.lmdb', 'ligand.lmdb', 'pocket.lmdb'):
        file = SPACE / name
        record = {'name': name, 'file_present': file.exists(), 'kind': 'author full ESIBank',
                  'reader_available': reader, 'key_count': '', 'keys_verified': False, 'verified_readable': False}
        if file.exists() and reader:
            import lmdb

            with lmdb.open(str(file), readonly=True, lock=False, readahead=False, subdir=file.is_dir()) as env:
                with env.begin() as txn, txn.cursor() as cursor:
                    count = sum(1 for key in cursor.iternext(values=False) if key.isdigit())
                    record.update(key_count=txn.stat()['entries'], numeric_index_keys=count, verified_readable=True,
                                  keys_verified=count == txn.stat()['entries'])
        result.append(record)
    return result


SPACE = OUTPUT / 'source_checks/drive'


def merge_native_validation(status):
    receipt = OUTPUT / 'esibank_native_model_receipt.json'
    if not receipt.is_file():
        return status
    tested = json.loads(receipt.read_bytes())
    strict = {run['checkpoint']: run for run in tested['checkpoints'] if run['strict_loaded']}
    if strict.keys() != {run['member'] for run in status['original_weights']}:
        raise ValueError('Native EZSpecificity validation covers different checkpoint files')
    for entry in status['original_weights']:
        checked = strict[entry['member']]
        if checked['tensor_count'] != entry['tensors'] or checked['bitwise_value_matched_tensors'] != entry['tensors']:
            raise ValueError(f"Native EZSpecificity parameter check differs from archive: {entry['member']}")
        entry['native_model_instantiated'] = True
        entry['native_strict_tensor_count'] = checked['tensor_count']
    status['isolated_native_model_validation'] = {'device': tested['device'], 'versions': tested['versions'],
        'checkpoints_strictly_loaded': len(strict), 'receipt': receipt.relative_to(ROOT).as_posix()}
    return status


def main():
    EZ_INPUTS.mkdir(parents=True, exist_ok=True)
    tables = table_check()
    resources, weights = weights_check()
    code = github_loader_check()
    write_csv(OUTPUT / 'esibank_loader_evidence.csv', code)
    status = {'original_tables': tables, 'original_archives': resources, 'original_weights': weights,
              'feature_stores': lmdb_check(), 'inference_executed': False,
              'formal_evaluation_executed': False}
    status = merge_native_validation(status)
    write_csv(OUTPUT / 'esibank_checkpoint_check.csv', status['original_weights'])
    write_json(OUTPUT / 'esibank_validation.json', status)
    print(json.dumps({'tables': tables, 'native_weights_decoded': sum(x['load_status'] == 'decoded_state_dictionary' for x in weights),
                      'weights_total': len(weights), 'feature_stores': len(status['feature_stores'])}))


if __name__ == '__main__':
    main()
