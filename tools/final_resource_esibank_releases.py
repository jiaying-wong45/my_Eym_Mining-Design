"""Record exact versioned Zenodo assets and verified early-release inventories."""

import argparse
import json
from io import SEEK_SET, SEEK_CUR, SEEK_END
from pathlib import PurePosixPath
import re
from struct import unpack
from subprocess import run
from zlib import crc32, decompress
from zipfile import ZipFile

from tools.benchmark_data_completion import ROOT, digest, write_json
from tools.final_resource_data import SOURCE_CHECKS
from tools.final_resource_spectra import fetch_zenodo_archive


EARLIEST = 17129896
SEVEN_ZIP = 17451062
VERSION_INVENTORY = SOURCE_CHECKS / 'D04_Zenodo_all_versions.json'
COLLECTION = SOURCE_CHECKS / f'esibank_zenodo_{EARLIEST}'


class ZipDirectoryRange:
    def __init__(self, path):
        self.data = path.read_bytes()
        self.position = 0
        header = path.with_suffix('.headers').read_text(encoding='latin1')
        match = re.findall(r'(?im)^content-range:\s*bytes (\d+)-(\d+)/(\d+)', header)
        self.start, end, self.total = map(int, match[-1])
        if end != self.total - 1 or len(self.data) != end - self.start + 1:
            raise ValueError('Incomplete ZIP directory range')

    def seek(self, offset, whence=SEEK_SET):
        origin = {SEEK_SET: 0, SEEK_CUR: self.position, SEEK_END: self.total}[whence]
        self.position = origin + offset
        return self.position

    def tell(self):
        return self.position

    def read(self, size=-1):
        offset = self.position - self.start
        if offset < 0:
            raise ValueError('ZIP directory did not contain the requested data')
        chunk = self.data[offset:] if size < 0 else self.data[offset:offset + size]
        self.position += len(chunk)
        return chunk


def count_assets(names):
    lmdb = [name for name in names if name.endswith('.lmdb')]
    complexes = [name for name in names if PurePosixPath(name).name == '2023_brenda.tar.gz']
    return {'member_count': len(names), 'lmdb_members': sorted(lmdb), 'full_esibank_structure_archive_members': complexes,
            'all_lmdb_members_in_halos': bool(lmdb) and all('/small_family/halogenase/' in name for name in lmdb),
            'model_checkpoint_count': sum(name.endswith('.ckpt') for name in names),
            'halos_official_test_csv_count': sum('/small_family/halogenase/random_split/testing_datas_' in name for name in names)}


def audit_small_halos_members(index, entry):
    folder = COLLECTION / 'halos_verified_members'
    folder.mkdir(parents=True, exist_ok=True)
    result = []
    with ZipFile(ZipDirectoryRange(index)) as archive:
        for name in ('substrates.csv', 'reaction_features.lmdb'):
            item, = [i for i in archive.infolist() if i.filename.endswith(f'/small_family/halogenase/{name}')]
            target = folder / name
            if not target.is_file() or target.stat().st_size != item.file_size or crc32(target.read_bytes()) != item.CRC:
                partial = target.with_suffix('.range')
                header = target.with_suffix('.headers')
                start = item.header_offset
                end = start + item.compress_size + 511
                run(['curl.exe', '-fLsS', '--connect-timeout', '12', '--max-time', '50', '--retry', '2',
                     '--range', f'{start}-{end}', '--max-filesize', str(end - start + 1), '-D', str(header), '-o',
                     str(partial), entry['links']['self']], check=True)
                matched = re.findall(r'(?im)^content-range:\s*bytes (\d+)-(\d+)/(\d+)', header.read_text(encoding='latin1'))
                raw = partial.read_bytes()
                if tuple(map(int, matched[-1])) != (start, end, entry['size']) or len(raw) != end - start + 1:
                    raise ValueError(f'Incorrect Zenodo member range for {name}')
                if raw[:4] != b'PK\x03\x04' or item.compress_type != 8:
                    raise ValueError(f'Unsupported ZIP member header for {name}')
                name_size, extra_size = unpack('<2H', raw[26:30])
                local_name = raw[30:30 + name_size].decode('utf-8')
                if local_name != item.filename:
                    raise ValueError(f'ZIP member header name mismatch for {name}')
                offset = 30 + name_size + extra_size
                binary = decompress(raw[offset:offset + item.compress_size], wbits=-15)
                if len(binary) != item.file_size or crc32(binary) != item.CRC:
                    raise ValueError(f'Remote member CRC mismatch for {name}')
                target.write_bytes(binary)
            result.append({'member': item.filename, 'bytes': item.file_size, 'crc32': f'{item.CRC:08x}',
                           'sha256': digest(target), 'local_path': target.relative_to(ROOT).as_posix()})
    write_json(folder / 'verified_members.json', result)


def main(download=False, extract_halos_audit_sample=False, record=EARLIEST):
    versions = json.loads(VERSION_INVENTORY.read_bytes())['hits']['hits']
    releases = {int(item['id']): item for item in versions}
    first_zip, = releases[EARLIEST]['files']
    if download:
        selected, = releases[record]['files']
        fetch_zenodo_archive(selected, SOURCE_CHECKS / f'esibank_zenodo_{record}', record)
    zip_index = SOURCE_CHECKS / 'D04_202509_release_zip_directory.bin'
    view = ZipDirectoryRange(zip_index)
    if view.total != first_zip['size']:
        raise ValueError('Author ZIP release size mismatch')
    if extract_halos_audit_sample:
        audit_small_halos_members(zip_index, first_zip)
    with ZipFile(view) as archive:
        summary = count_assets(archive.namelist())
    seven_listing = SOURCE_CHECKS / 'D04_202510_7z_members.txt'
    seven_directory = SOURCE_CHECKS / f'esibank_zenodo_{SEVEN_ZIP}'
    seven_record = {**count_assets(seven_listing.read_text(encoding='utf-8-sig').splitlines()),
                    'listing_sha256': digest(seven_listing), 'record_id': SEVEN_ZIP,
                    'inventory_scope': 'directory only',
                    'transfer_status_path': (seven_directory / 'status.json').relative_to(ROOT).as_posix()}
    seven_status = seven_directory / 'status.json'
    if seven_status.is_file() and json.loads(seven_status.read_bytes()).get('seven_zip_stream_verified'):
        seven_members = json.loads((seven_directory / 'verified_members.json').read_bytes())
        seven_names = {row['member'] for row in seven_members}
        if seven_names != {name for name in seven_listing.read_text(encoding='utf-8-sig').splitlines() if not name.endswith('/')}:
            raise ValueError('Fully extracted 7-Zip member names differ from the earlier directory check')
        seven_record.update(count_assets(sorted(seven_names)), inventory_scope='verified complete seven zip archive',
                            member_inventory_sha256=digest(seven_directory / 'verified_members.json'),
                            recovered_matches_prior_directory=True)
    sources = []
    for number in (17861036, 17860476):
        entry, = [entry for entry in releases[number]['files'] if entry['key'] == 'src.zip']
        path = SOURCE_CHECKS / f'D04_Zenodo_{number}_src.zip'
        if path.stat().st_size != entry['size'] or digest(path, 'md5') != entry['checksum'].split(':')[1]:
            raise ValueError(f'Author source archive failed verification: {number}')
        with ZipFile(path) as archive:
            if damaged := archive.testzip():
                raise ValueError(f'Author source archive failed member CRC: {damaged}')
            sources.append({'record_id': number, 'resource': path.name, 'local_path': path.relative_to(ROOT).as_posix(),
                            'official_link': entry['links']['self'], 'bytes': path.stat().st_size, 'sha256': digest(path),
                            'publisher_checksum': entry['checksum'], 'member_count': len(archive.infolist())})
    october = SOURCE_CHECKS / 'esibank_zenodo_17459741'
    october_record = {'record_id': 17459741, 'inventory_scope': 'prefix sample only',
                      'transfer_status_path': (october / 'status.json').relative_to(ROOT).as_posix()}
    if (october / 'verified_members.json').is_file():
        names = [row['member'] for row in json.loads((october / 'verified_members.json').read_bytes())]
        october_record.update(count_assets(names), inventory_scope='verified complete tar archive')
        if seven_record.get('recovered_matches_prior_directory'):
            tar_names = set(names)
            seven_record['names_absent_in_tar_release'] = len(seven_names - tar_names)
            seven_record['names_only_in_tar_release'] = len(tar_names - seven_names)
    report = {'publisher_versions': {str(number): [{'name': item['key'], 'bytes': item['size'], 'checksum': item['checksum'],
        'url': item['links']['self']} for item in release['files']] for number, release in releases.items()},
        'first_zip_inventory': {**summary, 'index_sha256': digest(zip_index), 'record_id': EARLIEST},
        'seven_zip_inventory': seven_record,
        'september_zip_transfer_status': (COLLECTION / 'status.json').relative_to(ROOT).as_posix(),
        'october_tar_record': october_record,
        'verified_source_revisions': sources}
    write_json(SOURCE_CHECKS / 'D04_zenodo_release_audit.json', report)
    print(json.dumps({'versions': len(releases), 'zip_members': summary['member_count'],
                      'verified_source_revisions': len(sources)}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--download', action='store_true')
    parser.add_argument('--record', type=int, choices=(EARLIEST, SEVEN_ZIP, 17459741), default=EARLIEST)
    parser.add_argument('--extract-halos-audit-sample', action='store_true')
    args = parser.parse_args()
    main(args.download, args.extract_halos_audit_sample, args.record)
