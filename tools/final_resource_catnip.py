"""Verify versioned CATNIP assets without deserializing the model files."""

import io
import json
from hashlib import sha1, sha256
from pathlib import PurePosixPath
from zipfile import ZipFile

from openpyxl import load_workbook

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, write_json


HUB = 'https://huggingface.co/gomesgroup/catnip'
API = 'https://huggingface.co/api/models/gomesgroup/catnip/tree/'
MIRROR = 'https://hf-mirror.com/gomesgroup/catnip'
CURRENT = 'ff67dde80556dd449dc6e8557f0ba3a7e6b84f35'
BEFORE_REMOVAL = 'ee5b619cf746515b011f49476ea206f12e703ca1'
FIRST_RAW = 'ec1a9298ebf276148d58ff5265d2579ab92841cb'
REMOVED = 'raw_data/SI_SubstrateTable_08292025.xlsx'
FIRST_SUBSTRATE = 'raw_data/SI_SubstrateTable_10012024.xlsx'
CURRENT_RAW = {'raw_data/SI_EnzymeTable_10012024.xlsx', 'raw_data/SI_ReactionTable_10012024.xlsx',
               'raw_data/SI_SubstrateTable_10242024.xlsx'}
# Hashes separately visible in the author's official file pages or commit diff.
AUTHOR_SHA256 = {'raw_data/SI_SubstrateTable_10242024.xlsx': '1c16b269c640582f23674cc9f84bb9ac0aa1d7ddf0591be28eaa6de712e8282f',
                'dataset.pkl': '3b6306a51c3b0ee7701c50b93ef9382dcedc0e44dd6dd2b4681cf8b988205c70',
                'interactions.pkl': '18324122c83b308ccd97fb088297092418d0ca6b769e18198c0e8416664eee83',
                'pca.pkl': '510e6abb86cab4edc90bed8c66d7730022a19ccca358373aa49a1a88fb9794a2',
                FIRST_SUBSTRATE: '6bc471c4c2fcb6f45bc6a8d5526e1f9240387a7ed7db5d9f873dfd958247de05'}


def git_oid(content):
    return sha1(f'blob {len(content)}\0'.encode('ascii') + content).hexdigest()


def workbook_evidence(content):
    with ZipFile(io.BytesIO(content)) as archive:
        if archive.testzip() is not None:
            raise ValueError('CATNIP workbook member failed CRC')
        members = len(archive.infolist())
    book = load_workbook(io.BytesIO(content), read_only=True, data_only=True)
    try:
        return {'workbook_members_crc_verified': members, 'worksheet_names': book.sheetnames,
                'worksheet_dimensions': {sheet.title: [sheet.max_row, sheet.max_column] for sheet in book}}
    finally:
        book.close()


def verify_hub(sources):
    target = sources / 'catnip_hub'
    target.mkdir(parents=True, exist_ok=True)
    snapshots = []
    trees = {}
    for revision, staged in ((CURRENT, 'A12_hf_version_tree.stage'), (BEFORE_REMOVAL, 'A12_hf_old_version_tree.stage')):
        directory = target / f'{revision}.json'
        if not directory.is_file():
            directory.write_bytes((sources / staged).read_bytes())
        listing = json.loads(directory.read_bytes())
        trees[revision] = {item['path']: item for item in listing if item['type'] == 'file'}
        snapshots.append({'revision': revision, 'official_link': API + revision + '?recursive=true',
                          'mirror_link': API.replace('huggingface.co', 'hf-mirror.com') + revision + '?recursive=true',
                          'local_path': directory.relative_to(ROOT).as_posix(), 'sha256': digest(directory),
                          'bytes': directory.stat().st_size, 'listed_files': len(trees[revision])})
    current = trees[CURRENT]
    if set(current) != CURRENT_RAW | {'.gitattributes', 'dataset.pkl', 'interactions.pkl', 'pca.pkl', 'scaler.pkl',
                                      'scoring_formula_50_2.cb'}:
        raise ValueError('CATNIP directory differs from the current official view')
    earlier = trees[BEFORE_REMOVAL]
    if set(earlier) - {REMOVED} != set(current) or any(earlier[name] != value for name, value in current.items()):
        raise ValueError('CATNIP previous directory does not reproduce the documented file deletion')
    revised_sources = [(CURRENT, name, item) for name, item in current.items()]
    revised_sources.extend(((BEFORE_REMOVAL, REMOVED, earlier[REMOVED]),
                            (FIRST_RAW, FIRST_SUBSTRATE, {'size': 3086497, 'lfs': {'oid': AUTHOR_SHA256[FIRST_SUBSTRATE]}})))
    records = []
    with ZipFile(ASSAYS) as assays:
        for revision, name, item in revised_sources:
            basename = PurePosixPath(name).name
            official = f'{HUB}/resolve/{revision}/{name}'
            destination = target / basename
            expected = item.get('lfs', {}).get('oid') or item['oid']
            if name in AUTHOR_SHA256 and AUTHOR_SHA256[name] != expected:
                raise ValueError(f'Published and mirrored checksums differ: {name}')
            if revision == CURRENT and name in CURRENT_RAW:
                member = f'A12_CATNIP_BioCatSet1/raw/{basename}'
                content = assays.read(member)
                path = ASSAYS.relative_to(ROOT).as_posix() + '#' + member
                obtained = 'reused verified ZIP member'
            else:
                part = sources / ('A12_historical_substrate_mirror.part' if name == REMOVED else f'A12_HF_{basename}.part')
                content = (destination if destination.is_file() else part).read_bytes()
                path = destination.relative_to(ROOT).as_posix()
                obtained = 'downloaded from pinned mirror'
            local_sha = sha256(content).hexdigest()
            actual = local_sha if item.get('lfs') else git_oid(content)
            if len(content) != item['size'] or actual != expected:
                raise ValueError(f'CATNIP source size or checksum mismatch: {name}')
            xlsx = workbook_evidence(content) if basename.endswith('.xlsx') else {}
            if obtained.startswith('downloaded') and not destination.is_file():
                part.replace(destination)
            records.append({'resource': name, 'revision': revision, 'official_link': official,
                            'mirror_link': f'{MIRROR}/resolve/{revision}/{name}', 'local_path': path,
                            'bytes': len(content), 'sha256': local_sha, 'publisher_checksum':
                            ('sha256:' if item.get('lfs') else 'git:') + expected,
                            'checksum_crosschecked_on_official_site': name in AUTHOR_SHA256,
                            'download_source': obtained, 'scope': 'current_author_release' if revision == CURRENT else 'historical_only',
                            **xlsx})
    receipt = {'official_current_tree': f'{HUB}/tree/main', 'official_first_raw_commit': f'{HUB}/commit/{FIRST_RAW}',
               'official_deleted_file_commit': f'{HUB}/commit/{CURRENT}', 'snapshots': snapshots, 'records': records,
               'current_release_files_verified': len(current), 'historical_files_verified': len(records) - len(current),
               'original_assets_deserialized_or_executed': False,
               'experimental_sequences_or_assays_changed': False}
    write_json(sources / 'A12_catnip_hub_receipt.json', receipt)
    return receipt


if __name__ == '__main__':
    from tools.final_resource_data import SOURCE_CHECKS

    receipt = verify_hub(SOURCE_CHECKS)
    print(json.dumps({k: receipt[k] for k in ('current_release_files_verified', 'historical_files_verified')}))
