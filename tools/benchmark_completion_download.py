"""Resume and verify the public EZSpecificity Zenodo archives, without extracting them."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import re
import shutil
import subprocess
from urllib.request import urlopen

from tools.benchmark_data_completion import ARCHIVES, digest


RECORD = 'https://zenodo.org/api/records/17981381'
BLOCK = 4 * 1024 * 1024


def download(entry, directory):
    name, size = entry['key'], entry['size']
    target = directory / name
    md5 = entry['checksum'].split(':')[1]
    if target.is_file() and target.stat().st_size == size and digest(target, 'md5') == md5:
        return name, 'verified existing'
    cache = directory / 'ranges' / name
    cache.mkdir(parents=True, exist_ok=True)
    url = entry['links']['self']

    def transfer(start):
        end = min(start + BLOCK, size)
        block = cache / f'{start:012}.block'
        payload, headers = block.with_suffix('.incoming'), block.with_suffix('.headers')
        for attempt in range(6):
            offset = start + (block.stat().st_size if block.is_file() else 0)
            if offset >= end:
                return block if offset == end else None
            url_to_use = url if attempt % 2 else f'https://zenodo.org/records/17981381/files/{name}?download=1'
            payload.unlink(missing_ok=True)
            headers.unlink(missing_ok=True)
            result = subprocess.run(['curl.exe', '-fLsS', '--connect-timeout', '12', '--max-time', '100',
                '--speed-time', '12', '--speed-limit', '1500', '--range', f'{offset}-{end-1}',
                '--max-filesize', str(end-offset), '-D', str(headers), '-o', str(payload), url_to_use],
                capture_output=True, text=True, check=False)
            matches = re.findall(r'(?im)^content-range:\s*bytes (\d+)-(\d+)/(\d+)',
                                 headers.read_text(encoding='latin1')) if headers.is_file() else []
            if matches and tuple(map(int, matches[-1])) == (offset, end - 1, size) and payload.is_file():
                if 0 < payload.stat().st_size <= end - offset:
                    with payload.open('rb') as incoming, block.open('ab') as destination:
                        shutil.copyfileobj(incoming, destination)
                    payload.unlink()
            if result.returncode and attempt == 5:
                print(name, offset, result.stderr.strip(), flush=True)
        return block if block.is_file() and block.stat().st_size == end - start else None

    with ThreadPoolExecutor(max_workers=8) as executor:
        blocks = list(executor.map(transfer, range(0, size, BLOCK)))
    if any(block is None for block in blocks):
        return name, f'incomplete: {blocks.count(None)} ranges pending'
    staging = target.with_suffix('.assembling')
    with staging.open('wb') as output:
        for block in blocks:
            with block.open('rb') as incoming:
                shutil.copyfileobj(incoming, output)
    if staging.stat().st_size != size or digest(staging, 'md5') != md5:
        raise ValueError(f'{name} matches byte count but fails publisher checksum; staged file retained')
    staging.replace(target)
    return name, 'downloaded and MD5 verified'


def main(directory: Path):
    directory.mkdir(parents=True, exist_ok=True)
    metadata = directory / 'zenodo-17981381.json'
    if not metadata.is_file():
        with urlopen(RECORD, timeout=30) as response:
            metadata.write_bytes(response.read())
    record = json.loads(metadata.read_bytes())
    if record['id'] != 17981381:
        raise ValueError('Unexpected EZSpecificity release')
    for entry in record['files']:
        if entry['key'] in {'src.zip', 'data.zip', 'saved_model.zip'}:
            print(*download(entry, directory), flush=True)


if __name__ == '__main__':
    main(ARCHIVES / 'EZSpecificity')
