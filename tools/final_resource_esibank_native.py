"""Verify strict checkpoint loading into the original EZSpecificity CPU model."""

import argparse
import csv
import hashlib
from importlib.metadata import version
from io import BytesIO
import json
from pathlib import Path, PurePosixPath
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import torch


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'results/final_data_completion'
ARCHIVES = ROOT / 'output/P0-benchmarks/archives/EZSpecificity'
PUBLISHED = {'src.zip': 'c50d9728dfc17ffbbf02a9b81049b41b', 'saved_model.zip': '91c4e72bad0f2676a7eee3eaaa714e43'}
HALOS = OUTPUT / 'source_checks/esibank_zenodo_17129896/halos_verified_members'


def verify_archives():
    for name, expected in PUBLISHED.items():
        with (ARCHIVES / name).open('rb') as stream:
            hashed = hashlib.md5()
            for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
                hashed.update(chunk)
        if hashed.hexdigest() != expected:
            raise ValueError(f'Author archive checksum mismatch: {name}')


def original_model_loader(directory):
    with ZipFile(ARCHIVES / 'src.zip') as bundle:
        for member in bundle.namelist():
            path = PurePosixPath(member)
            if len(path.parts) < 2 or path.parts[0] != 'src' or '..' in path.parts:
                continue
            if path.suffix not in {'.py', '.pyx'} or path.parts[1] not in {'Models', 'Datasets', 'utils.py'}:
                continue
            target = directory.joinpath(*path.parts[1:])
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(bundle.read(member))
    sys.path.insert(0, str(directory))
    from Models.ss import SS
    from utils import load_config

    return SS, load_config


def run():
    verify_archives()
    observations = []
    with TemporaryDirectory(prefix='ezspecificity_author_') as folder:
        directory = Path(folder)
        model_class, load_config = original_model_loader(directory)
        with ZipFile(ARCHIVES / 'saved_model.zip') as bundle:
            config_name, = [name for name in bundle.namelist() if name.endswith('-complex.yml')]
            config = directory / 'model.yml'
            config.write_bytes(bundle.read(config_name))
            for member in sorted(name for name in bundle.namelist() if name.endswith('.ckpt')):
                payload = torch.load(BytesIO(bundle.read(member)), map_location='cpu', weights_only=True)
                model = model_class(load_config(str(config))).eval().cpu()
                checkpoint = payload['state_dict']
                model.load_state_dict(checkpoint, strict=True)
                loaded = model.state_dict()
                equal_tensors = sum(torch.equal(tensor, checkpoint[name]) for name, tensor in loaded.items())
                if equal_tensors != len(checkpoint) or not all(torch.isfinite(tensor).all() for tensor in loaded.values()):
                    raise ValueError(f'Original model tensors differ from checkpoint: {member}')
                observations.append({'checkpoint': member, 'strict_loaded': True, 'tensor_count': len(loaded),
                                     'bitwise_value_matched_tensors': equal_tensors})
    if len(observations) != 5:
        raise ValueError('Unexpected number of checkpoints in the author toy release')
    metadata = {'device': 'cpu', 'native_model_class': 'Models.ss.SS', 'checkpoints': observations,
                'inference_executed': False, 'formal_evaluation_executed': False,
                'python': sys.version.split()[0], 'versions': {name: version(name) for name in
                ('torch', 'torch-scatter', 'torch-cluster', 'torch-geometric', 'pytorch-lightning', 'lmdb', 'rdkit')}}
    report = OUTPUT / 'esibank_native_model_receipt.json'
    report.write_bytes((json.dumps(metadata, indent=2) + '\n').encode('utf-8'))
    print(json.dumps(metadata), flush=True)


def check_halos_lmdb():
    import lmdb

    files = json.loads((HALOS / 'verified_members.json').read_bytes())
    for record in files:
        local = ROOT / record['local_path']
        if hashlib.sha256(local.read_bytes()).hexdigest() != record['sha256']:
            raise ValueError(f"Archived HaloS member differs from range proof: {record['member']}")
    with (HALOS / 'substrates.csv').open(encoding='utf-8-sig', newline='') as stream:
        catalogue = sum(1 for _ in csv.DictReader(stream))
    with lmdb.open(str(HALOS / 'reaction_features.lmdb'), readonly=True, subdir=False, lock=False, readahead=False) as env:
        with env.begin() as txn, txn.cursor() as cursor:
            keys = list(cursor.iternext(values=False))
    numeric_indices = {int(key) for key in keys if key.isdigit()}
    catalogue_indices = set(range(catalogue))
    report = {'scope': 'author HaloS reaction feature archive member', 'published_release': 17129896,
              'lmdb_version': version('lmdb'), 'records': len(keys), 'numeric_indices': len(numeric_indices),
              'substrate_catalogue_rows': catalogue, 'catalogue_index_keys_matched': len(catalogue_indices & numeric_indices),
              'missing_catalogue_indices': sorted(catalogue_indices - numeric_indices),
              'extra_numeric_indices': sorted(numeric_indices - catalogue_indices),
              'values_deserialized': False, 'full_esibank_feature_database': False}
    if report['missing_catalogue_indices'] or len(numeric_indices) != len(keys):
        raise ValueError('HaloS archive LMDB keys do not cover the author catalogue')
    (OUTPUT / 'halos_lmdb_key_receipt.json').write_bytes((json.dumps(report, indent=2) + '\n').encode('utf-8'))
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--halos-lmdb-audit', action='store_true')
    if parser.parse_args().halos_lmdb_audit:
        check_halos_lmdb()
    else:
        run()
