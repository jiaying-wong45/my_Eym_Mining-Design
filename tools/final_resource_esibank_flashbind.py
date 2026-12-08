"""Recover and compare complete FlashBind ESIBank indexes from a verified archive prefix."""

import base64
from collections import Counter
from compression import zstd
import csv
from hashlib import sha1
from io import TextIOWrapper
import json
import re
import tarfile
from zipfile import ZipFile

from tools.benchmark_data_completion import ARCHIVES, ROOT, digest, relative, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE = OUTPUT / 'source_checks/D04_flashbind'
RECEIPT = OUTPUT / 'esibank_flashbind_index_receipt.json'
REVISION = '4c0520b6a10628d2b5d1581b306205693c157f57'
PUBLISHER = 'https://huggingface.co/datasets/clorf6/FlashBind'
POINTER = f'{PUBLISHER}/commit/{REVISION}'
MIRROR = f'https://hf-mirror.com/datasets/clorf6/FlashBind/resolve/{REVISION}/ESIBank.tar.zst'
ARCHIVE_BYTES = 49_979_096_634
ARCHIVE_SHA256 = 'f5f3497ec4ab6eab8d36559106ea020a901ea771e8c83510b746d93ea48f1bec'
PREVIEW_BYTES = 32 * 1024**2
SPLITS = {'train': 'training', 'val': 'val', 'test': 'testing'}
SPLIT_FILES = [f'data_split/{split}_id_{fold}.json' for fold in range(4) for split in SPLITS]
MEMBERS = {'all_id.json', 'labels.json', *SPLIT_FILES}


def verified_prefix():
    prefix = SOURCE / 'mirror_index.zst.part'
    headers = (SOURCE / 'mirror_index.headers').read_text(encoding='ascii')
    ranges = re.findall(r'^Content-Range:\s*bytes\s+(\d+)-(\d+)/(\d+)\s*$', headers, re.M | re.I)
    tags = re.findall(r'^X-Linked-Etag:\s*"([0-9a-f]+)"\s*$', headers, re.M | re.I)
    if (ranges != [('0', str(PREVIEW_BYTES - 1), str(ARCHIVE_BYTES))] or tags != [ARCHIVE_SHA256]
            or prefix.stat().st_size != PREVIEW_BYTES or '206 Partial Content' not in headers):
        raise ValueError('FlashBind prefix HTTP range or published archive identity did not verify')
    return prefix


def extract_index(prefix):
    directory = SOURCE / 'members'
    directory.mkdir(exist_ok=True)
    extracted = {}
    with zstd.open(prefix, 'rb') as stream, tarfile.open(fileobj=stream, mode='r|') as archive:
        for member in archive:
            name = member.name.removeprefix('ESIBank/Brenda/')
            if name not in MEMBERS:
                continue
            if name in extracted or not member.isfile() or not 0 < member.size < 60*1024**2:
                raise ValueError(f'Unexpected FlashBind index member: {member.name}')
            with archive.extractfile(member) as data:
                content = data.read()
            if len(content) != member.size:
                raise ValueError(f'Incomplete FlashBind member: {member.name}')
            json.loads(content)
            path = directory / name.rsplit('/', 1)[-1]
            if path.exists() and path.read_bytes() != content:
                raise ValueError(f'Saved FlashBind member differs from the verified prefix: {name}')
            if not path.exists():
                path.write_bytes(content)
            extracted[name] = {'member': member.name, 'path': relative(path), 'bytes': member.size, 'sha256': digest(path)}
            if extracted.keys() == MEMBERS:
                return extracted
    raise ValueError('The received prefix does not contain all required FlashBind JSON indexes')


def json_member(extracted, name):
    return json.loads((ROOT / extracted[name]['path']).read_bytes())


def verify_official_metadata(extracted):
    ids = json_member(extracted, 'all_id.json')
    labels = json_member(extracted, 'labels.json')
    by_structure = {value['structure_index']: value for value in labels.values()}
    if set(ids) != set(labels) or len(ids) != len(labels) or len(labels) != len(by_structure) or min(by_structure) < 0:
        raise ValueError('FlashBind IDs, label keys or structure IDs are non-unique or fail to match')
    index = ARCHIVES / 'D04_ESIBank_BRENDA_benchmark_tables.zip'
    membership = []
    statistics = Counter()
    with ZipFile(index) as archive, archive.open('esi_brenda_main.csv') as file:
        remaining = set(by_structure)
        for item in csv.DictReader(TextIOWrapper(file, encoding='utf-8-sig')):
            statistics['official_main_rows'] += 1
            structure_id = int(item['structure_index'])
            if structure_id < 0:
                statistics['official_main_missing_structure_rows'] += 1
            if structure_id not in by_structure:
                continue
            if structure_id not in remaining:
                raise ValueError(f'Official structure index repeats: {structure_id}')
            remaining.remove(structure_id)
            alt = by_structure[structure_id]
            if (alt['label'], alt['ecnumber'], alt['fake_ecnumber'], alt['difficulty']) != (
                {'0': 'False', '1': 'True'}[item['label']], item['ecnumber'], item['fake_ecnumber'], int(item['difficulty'])
            ):
                raise ValueError(f'FlashBind labels disagree with official ESIBank structure index {structure_id}')
            statistics['matched_official_label_rows'] += 1
        if remaining:
            raise ValueError('Some FlashBind structures do not match any official ESIBank main-table row')
        for fold in range(4):
            groups = []
            for split, official in SPLITS.items():
                path = f'esisplit_all_{official}_datas_{fold}.csv'
                alternate_ids = json_member(extracted, f'data_split/{split}_id_{fold}.json')
                subset = {labels[key]['structure_index'] for key in alternate_ids}
                if len(subset) != len(alternate_ids) or any(subset & existing for existing in groups):
                    raise ValueError(f'Duplicate or cross-partition FlashBind IDs in fold {fold}')
                groups.append(subset)
                with archive.open(path) as raw:
                    source = [int(row['structure_index']) for row in csv.DictReader(TextIOWrapper(raw, encoding='utf-8-sig'))]
                known = {item for item in source if item >= 0}
                membership.append({'fold': fold, 'partition': split, 'official_source_table': path,
                                   'official_rows': len(source), 'official_structured_rows': len(known),
                                   'alternate_rows': len(subset), 'alternate_in_official_partition': len(known & subset),
                                   'alternate_outside_official_partition': len(subset - known),
                                   'official_structures_not_in_alternate_partition': len(known - subset)})
    return index, statistics, membership


def publisher_document(filename, path, expected_sha):
    local = SOURCE / filename
    raw = json.loads(local.read_bytes())
    text = base64.b64decode(raw['content'])
    git_sha = sha1(f'blob {len(text)}\0'.encode() + text).hexdigest()
    if git_sha != raw['sha'] or git_sha != expected_sha:
        raise ValueError(f'FlashBind Git document differs from the verified object: {filename}')
    return {'path': relative(local), 'url': raw['url'], 'target_path': path, 'bytes': local.stat().st_size,
            'git_blob': git_sha, 'sha256': digest(local)}, text.decode('utf-8')


def run():
    prefix = verified_prefix()
    extracted = extract_index(prefix)
    index, statistics, membership = verify_official_metadata(extracted)
    readme, text = publisher_document('readme_git.json', 'README.md', 'c3db655170ede65c14b9138d87a578ab4cca4e6e')
    guide, procedure = publisher_document('data_process_git.json', 'docs/data_process.md', '7967352ca5944c58ada1bc949ccf6587abd8576b')
    if PUBLISHER not in text or 'ligand_sdf.lmdb' not in procedure or 'FABind+' not in procedure:
        raise ValueError('FlashBind source does not document this archive and its distinct structure format')
    splits = OUTPUT / 'esibank_flashbind_split_crosswalk.csv'
    write_csv(splits, membership)
    return {'dataset_id': 'D04', 'publisher': PUBLISHER, 'archive_pointer': POINTER, 'publisher_revision': REVISION,
            'archive': 'ESIBank.tar.zst', 'publisher_archive_bytes': ARCHIVE_BYTES,
            'publisher_archive_sha256': ARCHIVE_SHA256, 'archive_download_complete': False,
            'range': {'response_status': 206, 'start': 0, 'end_inclusive': PREVIEW_BYTES - 1,
                      'bytes': prefix.stat().st_size, 'sha256': digest(prefix), 'path': relative(prefix), 'endpoint': MIRROR},
            'transfer_attempts': relative(SOURCE / 'transfer_attempts.json'),
            'complete_index_members': list(extracted.values()), 'source_documents': [readme, guide],
            'official_tables': relative(index), 'official_tables_sha256': digest(index), **statistics,
            'split_crosswalk': relative(splits), 'split_crosswalk_sha256': digest(splits),
            'scope': 'Exact matches by structure index, binary label, EC, decoy EC and difficulty. '
                     'The partial archive supplies complete third-party JSON indexes, not the remaining pose stores. '
                     'The release documents different features and pose formats. Original EZSpecificity LMDBs, '
                     'native model coverage and physical catalytic activity are not certified by this reconciliation.'}


if __name__ == '__main__':
    audit = run()
    write_json(RECEIPT, audit)
    print(json.dumps({k: audit[k] for k in ('range', 'official_main_rows', 'official_main_missing_structure_rows',
                                          'matched_official_label_rows', 'split_crosswalk')}, indent=2))
