"""Verify original ReactZyme sources and prepare the released retrieval labels.

The resulting sparse matrices contain annotated positives. Their unlisted cells
are unlabelled pairs. No embeddings, model scores or negatives are generated.
"""

from hashlib import sha1, sha256
from io import BytesIO
import json
from pathlib import PurePosixPath
from zipfile import ZipFile

from tools.benchmark_data_completion import ARCHIVES, ROOT, digest, relative, write_json


OUT = ROOT / 'results/final_data_completion'
SOURCE = OUT / 'source_checks'
RECEIPT = OUT / 'reactzyme_original_split_receipt.json'
COMMIT = 'c4d1554640a01e5b8ae8e2de716b452ce93b1bc6'
AUTHOR_URL = 'https://github.com/WillHua127/ReactZyme'
REVISION_URL = 'https://zenodo.org/records/11494913'
SPLITS = {'time_split': 'time', 'enzyme_smi_split': 'seq_smi', 'reaction_smi_split': 'mol_smi'}


def artifact(path, **details):
    return {'local_path': relative(path), 'bytes': path.stat().st_size, 'sha256': digest(path), **details}


def verify_code():
    path = SOURCE / f'D01_ReactZyme_source_{COMMIT}.zip'
    tree = json.loads((SOURCE / 'D01_ReactZyme_author_tree.json').read_bytes())
    if tree['truncated'] or tree['sha'] != COMMIT:
        raise ValueError('ReactZyme Git tree is incomplete or from a different revision')
    expected = {row['path']: row for row in tree['tree'] if row['type'] == 'blob'}
    with ZipFile(path) as archive:
        members = {f'ReactZyme-{COMMIT}/{name}' for name in expected}
        if set(i.filename for i in archive.infolist() if not i.is_dir()) != members or archive.testzip():
            raise ValueError('Author source ZIP does not match the published file list and CRCs')
        for name, git in expected.items():
            raw = archive.read(f'ReactZyme-{COMMIT}/{name}')
            git_blob = sha1(f'blob {len(raw)}\0'.encode('ascii') + raw).hexdigest()
            if len(raw) != git['size'] or git_blob != git['sha']:
                raise ValueError(f'Author source Git blob mismatch: {name}')
    return artifact(path, official_link=f'https://codeload.github.com/WillHua127/ReactZyme/zip/{COMMIT}',
                    git_commit=COMMIT, git_blobs_verified=len(expected))


def positive_pairs(archive, member):
    import torch

    records = torch.load(BytesIO(archive.read(member)), map_location='cpu', weights_only=True)
    if not isinstance(records, dict) or any(not isinstance(key, int) or not isinstance(row, tuple) or len(row) != 2
                                           or any(not isinstance(v, str) or not v for v in row)
                                           for key, row in records.items()):
        raise ValueError(f'Unexpected positive pair schema: {member}')
    return records


def method_pairs(records):
    # Match the original data_utils.get_samples encoder input. This operation
    # does not construct directed reaction structures or change the source data.
    return {(molecules.replace('*', 'C'), protein) for molecules, protein in records.values()}


def write_label_matrix(path, pairs):
    import numpy as np

    fingerprints = {(sha256(m.encode()).hexdigest(), sha256(p.encode()).hexdigest()) for m, p in pairs}
    molecules = sorted({m for m, _ in fingerprints})
    proteins = sorted({p for _, p in fingerprints})
    seqloc = {key: index for index, key in enumerate(proteins)}
    molloc = {key: index for index, key in enumerate(molecules)}
    indices = np.asarray(sorted((seqloc[p], molloc[m]) for m, p in fingerprints), dtype='int32')
    np.savez_compressed(path, protein_sha256=proteins, author_molecular_bag_sha256=molecules, positive_coordinates=indices)
    with np.load(path, allow_pickle=False) as saved:
        saved_molecules = saved['author_molecular_bag_sha256']
        saved_proteins = saved['protein_sha256']
        observed = {(saved_molecules[m], saved_proteins[p]) for p, m in saved['positive_coordinates']}
    if observed != fingerprints or len(observed) != len(pairs):
        raise ValueError('Saved positive label matrix lost data or axis identities')
    return artifact(path, unique_proteins=len(proteins), unique_author_molecular_bags=len(molecules), positives=len(observed),
                    unlabelled_cells=len(proteins) * len(molecules) - len(observed))


def verify_splits(folder, current, output):
    splits = {}
    for split, short in SPLITS.items():
        path = folder / f'{split}.zip'
        md5 = current[path.name]['checksum']
        if path.stat().st_size != current[path.name]['size'] or md5 != 'md5:' + digest(path, 'md5'):
            raise ValueError(f'ReactZyme split does not match publisher MD5: {path.name}')
        with ZipFile(path) as archive:
            train_member, test_member = (f'positive_{stage}_{short}.pt' for stage in ('train_val', 'test'))
            if set(archive.namelist()) != {train_member, test_member} or archive.testzip():
                raise ValueError(f'ReactZyme split has missing, extra or corrupt members: {path.name}')
            train, test = positive_pairs(archive, train_member), positive_pairs(archive, test_member)
        native_train, native_test = method_pairs(train), method_pairs(test)
        splits[split] = {'archive_sha256': digest(path), 'publisher_md5': md5, 'source_members': [train_member, test_member],
            'published_train_validation_rows': len(train), 'published_test_rows': len(test),
            'source_row_index_overlap': len(train.keys() & test.keys()),
            'exact_raw_pair_overlap': len(set(train.values()) & set(test.values())),
            'exact_native_pair_overlap': len(native_train & native_test),
            'exact_sequence_overlap': len({p for _, p in native_train} & {p for _, p in native_test}),
            'exact_author_molecular_bag_overlap': len({m for m, _ in native_train} & {m for m, _ in native_test}),
            'test_rows_with_author_wildcard_replacement': sum('*' in m for m, _ in test.values()),
            'positive_matrix': write_label_matrix(output / f'{split}_positive_labels.npz', native_test)}
    return splits


def main():
    folder = ARCHIVES / 'ReactZyme'
    older_path = SOURCE / 'D01_zenodo_original_record.json'
    old, current = [json.loads(path.read_bytes()) for path in (older_path, folder / 'zenodo-13635807.json')]
    if (old['id'], current['id']) != (11494913, 13635807):
        raise ValueError('Unexpected original and updated ReactZyme Zenodo release pair')
    release = {item['key']: item for item in current['files']}
    reused = {}
    for item in old['files']:
        name = item['key']
        path = folder / name
        if (item['size'] != release[name]['size'] or item['checksum'] != release[name]['checksum']
                or path.stat().st_size != item['size'] or item['checksum'] != 'md5:' + digest(path, 'md5')):
            raise ValueError(f'Original ReactZyme release differs from the current local file: {name}')
        reused[name] = item['checksum']
    output = OUT / 'model_inputs/D01'
    output.mkdir(parents=True, exist_ok=True)
    write_json(RECEIPT, {'source': verify_code(), 'original_zenodo_metadata': artifact(older_path, official_link=REVISION_URL),
        'files_with_matching_publisher_md5_in_both_releases': reused,
        'files_only_in_current_release': sorted(release.keys() - reused.keys()),
        'label_scope': 'Known positive test coordinates only. Other cells are unlabelled.',
        'splits': verify_splits(folder, release, output), 'native_benchmark_inference_executed': False})


if __name__ == '__main__':
    main()
