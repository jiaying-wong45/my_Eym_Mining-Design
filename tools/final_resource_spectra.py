"""Resume the author-published OpenADMET raw spectra archive."""

import concurrent.futures
import json
from pathlib import Path
import re
import shutil
import subprocess

from tools.benchmark_data_completion import digest, write_json
from tools.final_resource_data import SOURCE_CHECKS


BLOCK = 8 * 1024 * 1024


def fetch():
    metadata = json.loads((SOURCE_CHECKS / 'A15_spectra_zenodo.json').read_bytes())
    entry, = metadata['files']
    size = entry['size']
    url = entry['links']['self']
    key = Path(entry['key']).name
    checksum = entry['checksum'].removeprefix('md5:')
    directory = SOURCE_CHECKS / 'openadmet_raw_spectra'
    directory.mkdir(parents=True, exist_ok=True)
    target, status_file = directory / key, directory / 'status.json'
    if target.is_file() and target.stat().st_size == size and digest(target, 'md5') == checksum:
        write_json(status_file, {'status': 'publisher_verified', 'expected_bytes': size, 'sha256': digest(target)})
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
            alternate = f'https://zenodo.org/records/21463034/files/{key}?download=1'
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
    write_json(status_file, {'status': 'resumable_transfer_active', 'expected_bytes': size, 'ranges': len(starts), 'official_url': url})
    print(f'OpenADMET: transferring {len(starts)} checked ranges of up to {BLOCK} bytes', flush=True)
    paths = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as executor:
        transfers = {executor.submit(transfer, start): start for start in starts}
        for done, future in enumerate(concurrent.futures.as_completed(transfers), 1):
            paths[transfers[future]] = future.result()
            if done % 8 == 0 or done == len(starts):
                present = sum(item.stat().st_size for item in directory.glob('*.block'))
                write_json(status_file, {'status': 'resumable_transfer_active', 'expected_bytes': size,
                    'retained_range_bytes': present, 'complete_ranges': sum(x is not None for x in paths.values()), 'ranges': len(starts)})
                print(f'Retained {present} of {size} bytes across checked responses', flush=True)
    gaps = sum(x is None for x in paths.values())
    if gaps:
        write_json(status_file, {'status': 'transfer_needs_retry', 'expected_bytes': size, 'ranges_without_complete_data': gaps})
        return
    assembling = target.with_suffix('.assembling')
    with assembling.open('wb') as output:
        for start in starts:
            with paths[start].open('rb') as source:
                shutil.copyfileobj(source, output)
    if assembling.stat().st_size != size or digest(assembling, 'md5') != checksum:
        raise ValueError('Assembled spectra archive differs from publisher checksum; checkpoints retained')
    assembling.replace(target)
    write_json(status_file, {'status': 'publisher_verified', 'expected_bytes': size, 'sha256': digest(target)})


if __name__ == '__main__':
    fetch()
