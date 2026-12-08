"""Build the published ReactZyme MAT graph inputs from the released positive splits."""

import ast
from collections import Counter
from contextlib import closing
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import json
import logging
from pathlib import PurePosixPath
import sqlite3
from zipfile import ZipFile

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from sklearn.metrics import pairwise_distances

from tools.benchmark_data_completion import digest, relative, write_csv, write_json
from tools.final_resource_reactzyme_splits import ARCHIVES, RECEIPT as SPLIT_RECEIPT, SPLITS, ROOT, positive_pairs


OUTPUT = SPLIT_RECEIPT.parent
RECEIPT = OUTPUT / 'reactzyme_mat_graph_input_receipt.json'
MAT_ACCESS = OUTPUT / 'source_checks/D01_mat_public_release'
GRAPH_DIRECTORY = OUTPUT / 'model_inputs/D01/mat_graphs'
DIMENSION = 28
GRAPH_FUNCTIONS = {'smiles_to_mol', 'featurize_mol', 'get_atom_features', 'one_hot_vector'}


def author_graph_builder(source):
    path = ROOT / source['local_path']
    if digest(path) != source['sha256']:
        raise ValueError('ReactZyme source archive differs from the verified Git release')
    with ZipFile(path) as archive:
        member, = (name for name in archive.namelist() if name.endswith('/process_mat.py'))
        payload = archive.read(member)
    tree = ast.parse(payload, filename=member)
    selected = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in GRAPH_FUNCTIONS]
    if len(selected) != len(GRAPH_FUNCTIONS):
        raise ValueError('Unexpected graph-building functions in the pinned source')
    graph_namespace = {'Chem': Chem, 'AllChem': AllChem, 'np': np, 'logging': logging,
                       'pairwise_distances': pairwise_distances}
    # Use the exact author functions without loading its model or invoking the training entry point.
    exec(compile(ast.Module(body=selected, type_ignores=[]), member, 'exec'), graph_namespace)
    return graph_namespace['smiles_to_mol'], sha256(payload).hexdigest()


def split_molecular_bags(verified_splits):
    scope = {}
    for split, suffix in SPLITS.items():
        evidence = verified_splits[split]
        path = ARCHIVES / 'ReactZyme' / f'{split}.zip'
        if digest(path) != evidence['archive_sha256']:
            raise ValueError(f'Frozen release has changed for {split}')
        for label, filename, expected in zip(('train_validation', 'test'), evidence['source_members'],
                ('published_train_validation_rows', 'published_test_rows'), strict=True):
            # Original get_samples removes wildcard atoms from the encoder input by substituting carbon.
            if PurePosixPath(filename).name != f'positive_{"train_val" if label == "train_validation" else "test"}_{suffix}.pt':
                raise ValueError(f'Unexpected source member name {filename}')
            with ZipFile(path) as archive:
                records = positive_pairs(archive, filename)
            if len(records) != evidence[expected]:
                raise ValueError(f'Author pair count differs for {split}/{label}')
            scope[split, label] = Counter(smiles.replace('*', 'C') for smiles, _ in records.values())
    return scope


def graph_payload(builder, smiles):
    # Match the model's FloatTensor conversion. The source constructs 2D coordinates.
    with rdBase.BlockLogs():
        nodes, adjacency, distances = [np.asarray(array, dtype=np.float32) for array in builder(smiles)]
    node_count = len(nodes)
    if (node_count < 2 or nodes.shape != (node_count, DIMENSION) or
            adjacency.shape != (node_count, node_count) or distances.shape != adjacency.shape or
            not all(np.isfinite(array).all() for array in (nodes, adjacency, distances))):
        raise ValueError('Graph is outside expected native tensor schema')
    if nodes[0, 0] != 1 or adjacency[0].any() or not np.all(distances[0] == 1e6):
        raise ValueError('The native dummy node convention was lost')
    stream = BytesIO()
    np.savez_compressed(stream, node_features=nodes, adjacency=adjacency, distances=distances)
    return stream.getvalue()


def materialize(database, build_graph, components):
    with closing(sqlite3.connect(database)) as connection:
        connection.execute('''CREATE TABLE IF NOT EXISTS graph (
            smiles TEXT PRIMARY KEY, payload BLOB, sha256 TEXT NOT NULL, reason TEXT NOT NULL)''')
        existing = {row[0] for row in connection.execute('SELECT smiles FROM graph')}
        if existing - components:
            raise ValueError('Graph cache contains molecules outside the frozen input snapshot')
        for index, smiles in enumerate(sorted(components - existing), 1):
            try:
                payload = graph_payload(build_graph, smiles)
            except (ValueError, RuntimeError, AttributeError, IndexError, TypeError) as error:
                record = (smiles, None, '', f'{type(error).__name__}: {error}')
            else:
                record = (smiles, payload, sha256(payload).hexdigest(), '')
            connection.execute('INSERT INTO graph VALUES (?, ?, ?, ?)', record)
            if index % 128 == 0:
                connection.commit()
            if index % 2048 == 0:
                print(f'{len(existing) + index}/{len(components)} components processed.', flush=True)
        connection.commit()
        if connection.execute('PRAGMA quick_check').fetchone() != ('ok',):
            raise ValueError('Graph cache failed SQLite integrity checking')
        failures = {}
        verified = set()
        for smiles, payload, checksum, reason in connection.execute('SELECT * FROM graph ORDER BY smiles'):
            if payload is None and reason:
                failures[smiles] = reason
            elif payload is not None and not reason and sha256(payload).hexdigest() == checksum:
                with ZipFile(BytesIO(payload)) as archive:
                    if archive.testzip() or set(archive.namelist()) != {'node_features.npy', 'adjacency.npy', 'distances.npy'}:
                        raise ValueError(f'Graph tensor archive failed CRC or schema validation for {smiles!r}')
                verified.add(smiles)
            else:
                raise ValueError(f'Graph status or checksum inconsistent for {smiles!r}')
        if verified | set(failures) != components:
            raise ValueError('Missing molecules in the verified graph cache')
    return verified, failures, len(existing)


def upstream_access():
    """Preserve the distinct original and author-port download attempts."""
    attempts = []
    for key, url in {
        'author_port_2m': 'https://drive.google.com/uc?export=download&id=1qUyyqKHJZLIrLDSVcoLHo8X5P5dBzf8w',
        'author_port_2m_direct': 'https://drive.usercontent.google.com/download?id=1qUyyqKHJZLIrLDSVcoLHo8X5P5dBzf8w&export=download',
        'author_port_200k': 'https://drive.google.com/uc?export=download&id=1HXBpPYRvFAKN3CGhKlS6EYkStX1r_6kk',
        'author_driv3_info': 'https://www.googleapis.com/drive/v3/files/11-TZj8tlnD7ykQGliO9bCrySJNBnYD2k?fields=id,name,size,md5Checksum',
    }.items():
        headers = MAT_ACCESS / f'{key}.headers'
        if headers.exists() and not headers.stat().st_size and not (MAT_ACCESS / f'{key}.part').exists():
            attempts.append({'url': url, 'http_status': None, 'received_bytes': 0, 'result': 'no HTTP response captured'})
    return attempts


def main():
    split_receipt = json.loads(SPLIT_RECEIPT.read_bytes())
    builder, source_hash = author_graph_builder(split_receipt['source'])
    bags_by_scope = split_molecular_bags(split_receipt['splits'])
    versions = {name: version(name) for name in ('numpy', 'torch', 'rdkit', 'scikit-learn')}
    inputs = {'source_code_sha256': source_hash, 'versions': versions, 'split_sha256':
        {name: split_receipt['splits'][name]['archive_sha256'] for name in SPLITS}}
    key = sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    GRAPH_DIRECTORY.mkdir(parents=True, exist_ok=True)
    database = GRAPH_DIRECTORY / f'graphs-{key[:20]}.sqlite3'
    components = {fragment for bags in bags_by_scope.values() for bag in bags for fragment in bag.split('.')}
    verified, failures, cached = materialize(database, builder, components)
    failure_ledger = GRAPH_DIRECTORY / 'failed_components.csv'
    write_csv(failure_ledger, ({'component': k, 'reason': v} for k, v in failures.items()), ['component', 'reason'])
    results = []
    bag_index = []
    for (split, scope), bags in bags_by_scope.items():
        successful = {bag for bag in bags if set(bag.split('.')) <= verified}
        results.append({'split': split, 'scope': scope, 'molecular_bags': len(bags), 'positive_pairs': bags.total(),
            'graph_ready_bags': len(successful), 'graph_ready_positive_pairs': sum(bags[key] for key in successful)})
        bag_index.extend({'split': split, 'scope': scope, 'molecular_bag_sha256': sha256(bag.encode()).hexdigest(),
                          'positive_rows': pairs, 'status': 'graph_ready' if bag in successful else 'invalid_component'}
                         for bag, pairs in sorted(bags.items()))
    bag_ledger = GRAPH_DIRECTORY / 'molecular_bag_readiness.csv'
    write_csv(bag_ledger, bag_index)
    write_json(RECEIPT, {'inputs': inputs, 'graph_store': {'path': relative(database), 'sha256': digest(database),
        'bytes': database.stat().st_size}, 'graph_node_feature_dim': DIMENSION, 'split_counts': results,
        'components_requested': len(components), 'component_graphs_verified': len(verified), 'failed_components': len(failures),
        'preexisting_components': cached, 'failed_component_records': {'path': relative(failure_ledger), 'sha256': digest(failure_ledger)},
        'molecular_bag_readiness': {'path': relative(bag_ledger), 'sha256': digest(bag_ledger)},
        'author_model_port_reference': 'https://github.com/gmum/huggingmolecules/blob/main/src/huggingmolecules/models/models_mat.py',
        'additional_mat_weight_routes': upstream_access(), 'exact_upstream_checkpoint_verified': False,
        'formal_benchmark_evaluation_executed': False})
    print(f'{len(verified)}/{len(components)} native molecular graph tensors verified; reused {cached}.', flush=True)


if __name__ == '__main__':
    main()
