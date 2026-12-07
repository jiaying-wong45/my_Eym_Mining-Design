"""Resume the author-published OpenADMET raw spectra archive."""

import concurrent.futures
import argparse
import gzip
from hashlib import file_digest
import json
from pathlib import Path
import re
import shutil
import subprocess
from tarfile import open as open_tar
from zipfile import ZipFile

from tools.benchmark_data_completion import digest, write_json
from tools.final_resource_data import SOURCE_CHECKS


BLOCK = 8 * 1024 * 1024


def commit_status(path, status):
    stage = path.with_suffix('.tmp')
    write_json(stage, status)
    stage.replace(path)


def seven_zip_members(reader, target):
    names = subprocess.run([reader, '-tf', str(target)], capture_output=True, check=True).stdout
    details = subprocess.run([reader, '-tvf', str(target)], capture_output=True, check=True).stdout
    members = []
    for raw_name, detail in zip(names.splitlines(), details.splitlines(), strict=True):
        name = raw_name.decode('utf-8-sig')
        if name and not name.endswith('/'):
            members.append({'member': name, 'bytes': int(detail.split(None, 5)[4])})
    if not members or len({item['member'] for item in members}) != len(members):
        raise ValueError('7-Zip read produced an empty or duplicate member listing')
    return members


def verify_complete(target, entry, publish_to=None):
    expected = entry['checksum'].removeprefix('md5:')
    if target.stat().st_size != entry['size'] or digest(target, 'md5') != expected:
        raise ValueError('Archive bytes or MD5 do not match the publisher')
    if entry['key'].endswith('.tar.gz'):
        members = []
        with gzip.open(target, 'rb') as stream:
            with open_tar(fileobj=stream, mode='r|') as archive:
                for info in archive:
                    if info.isfile():
                        with archive.extractfile(info) as content:
                            members.append({'member': info.name, 'bytes': info.size,
                                            'sha256': file_digest(content, 'sha256').hexdigest()})
            while stream.read(BLOCK):
                pass
        checks = {'tar_headers_verified': True, 'gzip_stream_crc_verified': True, 'tar_member_sha256_recorded': True}
    elif entry['key'].endswith('.7z'):
        # libarchive checks the 7-Zip stream and member CRCs when it reads member data.
        reader = shutil.which('bsdtar') or shutil.which('tar')
        if reader is None:
            raise RuntimeError('A libarchive tar executable is needed to verify this 7-Zip archive')
        full = subprocess.run([reader, '-xOf', str(target)], stdout=subprocess.DEVNULL,
                              capture_output=False, stderr=subprocess.PIPE, check=True)
        if full.stderr:
            raise ValueError(f'7-Zip member verification returned diagnostics: {full.stderr.decode(errors="replace")}')
        members = seven_zip_members(reader, target)
        checks = {'seven_zip_stream_verified': True, 'seven_zip_member_sizes_recorded': True}
    else:
        with ZipFile(target) as archive:
            if failed := archive.testzip():
                raise ValueError(f'Archive ZIP member CRC failed: {failed}')
            members = [{'member': info.filename, 'bytes': info.file_size, 'crc32': f'{info.CRC:08x}'}
                       for info in archive.infolist() if not info.is_dir()]
        checks = {'zip_member_crc_verified': True}
    report = {'status': 'publisher_verified', 'expected_bytes': entry['size'], 'sha256': digest(target),
              'publisher_md5': expected, 'member_count': len(members), 'official_url': entry['links']['self'], **checks}
    if publish_to:
        target.replace(publish_to)
        target = publish_to
    write_json(target.parent / 'verified_members.json', members)
    commit_status(target.parent / 'status.json', report)
    print(json.dumps(report), flush=True)


def fetch_zenodo_archive(entry, directory, record_id, verify_only=False):
    size = entry['size']
    url = entry['links']['self']
    key = Path(entry['key']).name
    directory.mkdir(parents=True, exist_ok=True)
    target, status_file = directory / key, directory / 'status.json'
    if verify_only or target.is_file():
        verify_complete(target, entry)
        return

    def transfer(start):
        end = min(start + BLOCK, size)
        part = directory / f'{start:012}.block'
        staging, headers = part.with_suffix('.partial'), part.with_suffix('.headers')
        for trial in range(8):
            offset = start + (part.stat().st_size if part.is_file() else 0)
            if offset == end:
                return part
            if offset > end:
                raise ValueError('Range checkpoint exceeds declared size')
            staging.unlink(missing_ok=True)
            headers.unlink(missing_ok=True)
            alternate = f'https://zenodo.org/records/{record_id}/files/{key}?download=1'
            proc = subprocess.run(['curl.exe', '-fLsS', '--connect-timeout', '12', '--max-time', '140', '--speed-time', '20',
                '--speed-limit', '1000', '--range', f'{offset}-{end-1}', '--max-filesize', str(end-offset),
                '-D', str(headers), '-o', str(staging), url if trial % 2 == 0 else alternate],
                capture_output=True, text=True)
            h = headers.read_text(encoding='latin1') if headers.is_file() else ''
            ranges = re.findall(r'(?im)^content-range:\s*bytes (\d+)-(\d+)/(\d+)', h)
            if ranges and tuple(map(int, ranges[-1])) == (offset, end - 1, size) and staging.is_file():
                if 0 < staging.stat().st_size <= end - offset:
                    with part.open('ab') as output, staging.open('rb') as source:
                        shutil.copyfileobj(source, output)
                    staging.unlink()
            if proc.returncode and trial == 7:
                print(f'Range {start}: {proc.stderr.strip()}', flush=True)
        return part if part.is_file() and part.stat().st_size == end - start else None

    starts = range(0, size, BLOCK)
    commit_status(status_file, {'status': 'resumable_transfer_active', 'expected_bytes': size, 'ranges': len(starts), 'official_url': url})
    print(f'{key}: transferring {len(starts)} checked ranges of up to {BLOCK} bytes', flush=True)
    paths = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as executor:
        transfers = {executor.submit(transfer, start): start for start in starts}
        for done, future in enumerate(concurrent.futures.as_completed(transfers), 1):
            paths[transfers[future]] = future.result()
            if done % 8 == 0 or done == len(starts):
                present = sum(item.stat().st_size for item in directory.glob('*.block'))
                commit_status(status_file, {'status': 'resumable_transfer_active', 'expected_bytes': size,
                    'retained_range_bytes': present, 'complete_ranges': sum(x is not None for x in paths.values()), 'ranges': len(starts)})
                print(f'Retained {present} of {size} bytes across checked responses', flush=True)
    gaps = sum(x is None for x in paths.values())
    if gaps:
        commit_status(status_file, {'status': 'transfer_needs_retry', 'expected_bytes': size,
            'ranges_without_complete_data': gaps, 'retained_range_bytes': sum(item.stat().st_size for item in directory.glob('*.block'))})
        return
    commit_status(status_file, {'status': 'assembling_checked_ranges', 'expected_bytes': size,
                                'retained_range_bytes': size, 'complete_ranges': len(paths), 'ranges': len(paths)})
    assembling = target.with_suffix('.assembling')
    with assembling.open('wb') as output:
        for start in starts:
            with paths[start].open('rb') as source:
                shutil.copyfileobj(source, output)
    commit_status(status_file, {'status': 'verifying_complete_archive', 'expected_bytes': size, 'retained_range_bytes': size})
    verify_complete(assembling, entry, publish_to=target)


def fetch(verify_only=False):
    metadata = json.loads((SOURCE_CHECKS / 'A15_spectra_zenodo.json').read_bytes())
    entry, = metadata['files']
    fetch_zenodo_archive(entry, SOURCE_CHECKS / 'openadmet_raw_spectra', 21463034, verify_only)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-only', action='store_true', help='validate a complete local archive without network requests')
    fetch(parser.parse_args().verify_only)
