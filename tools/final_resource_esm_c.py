"""Download and verify the original ESM-C 600M compatibility-format weights."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import file_digest
import json
from pathlib import Path
import re
import shutil
import subprocess
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'output/P0-benchmarks/archives/ESMC-600M'
REPOSITORY = 'biohub/esmc-600m-2024-12'
REVISION = 'e4d83bc7e10fd55c92e598e545f4a76bf04a6e5c'
KEY = 'data/weights/esmc_600m_2024_12_v0.pth'
PUBLISHER_SHA256 = '8ef856e1a237ee3f995442df997a962e70057faadecf38fc0c8561bd3c2f4324'
PUBLISHER_BYTES = 2300275866
BLOCK = 32 * 1024 * 1024
OFFICIAL = f'https://huggingface.co/{REPOSITORY}/resolve/{REVISION}/{KEY}'
MIRROR = OFFICIAL.replace('https://huggingface.co/', 'https://hf-mirror.com/')


def checksum(path):
    with path.open('rb') as handle:
        return file_digest(handle, 'sha256').hexdigest()


def write_status(status, **counts):
    stage = OUTPUT / 'esm_c_download.json.partial'
    payload = {'status': status, 'revision': REVISION, 'official_link': OFFICIAL, 'download_mirror': MIRROR,
               'publisher_bytes': PUBLISHER_BYTES, 'publisher_sha256': PUBLISHER_SHA256, **counts}
    stage.write_bytes((json.dumps(payload, indent=2) + '\n').encode('utf-8'))
    stage.replace(OUTPUT / 'esm_c_download.json')


def fetch(offset):
    end = min(offset + BLOCK, PUBLISHER_BYTES)
    part = OUTPUT / 'ranges' / f'{offset:012}.block'
    temporary, headers = part.with_suffix('.partial'), part.with_suffix('.headers')
    for url in (MIRROR, MIRROR + '?download=1', OFFICIAL, MIRROR, MIRROR + '?download=1', OFFICIAL):
        start = offset + (part.stat().st_size if part.is_file() else 0)
        if start == end:
            return part
        if start > end:
            raise ValueError(f'Stored range is longer than expected: {part.name}')
        temporary.unlink(missing_ok=True)
        headers.unlink(missing_ok=True)
        proc = subprocess.run(['curl.exe', '-fsSL', '--connect-timeout', '9', '--max-time', '110', '--speed-time', '15',
                               '--speed-limit', '1500', '--range', f'{start}-{end - 1}', '--max-filesize', str(end - start),
                               '-D', str(headers), '-o', str(temporary), url], capture_output=True, text=True)
        raw = headers.read_text(encoding='latin1') if headers.is_file() else ''
        match = re.findall(r'(?im)^content-range:\s*bytes\s+(\d+)-(\d+)/(\d+)', raw)
        if (match and tuple(map(int, match[-1])) == (start, end - 1, PUBLISHER_BYTES) and temporary.is_file()
                and 0 < temporary.stat().st_size <= end - start):
            with temporary.open('rb') as source, part.open('ab') as destination:
                shutil.copyfileobj(source, destination)
            temporary.unlink()
    if part.is_file() and part.stat().st_size == end - offset:
        return part
    print(f'ESM-C range {offset} incomplete: {proc.stderr.strip()}', flush=True)
    return None


def main():
    (OUTPUT / 'ranges').mkdir(parents=True, exist_ok=True)
    final = OUTPUT / Path(KEY).name
    if not final.is_file():
        starts = range(0, PUBLISHER_BYTES, BLOCK)
        complete = {}
        with ThreadPoolExecutor(max_workers=6) as pool:
            tasks = {pool.submit(fetch, start): start for start in starts}
            for task in as_completed(tasks):
                complete[tasks[task]] = task.result()
                verified = sum(path.stat().st_size for path in complete.values() if path is not None)
                if len(complete) % 5 == 0 or len(complete) == len(starts):
                    write_status('range_transfer', completed_bytes=verified, checked_ranges=len(complete))
                    print(f'ESM-C verified byte ranges: {verified}/{PUBLISHER_BYTES}', flush=True)
        if not all(complete.values()):
            write_status('transfer_needs_retry', completed_bytes=verified, checked_ranges=len(complete))
            return 1
        staging = final.with_suffix('.assembling')
        with staging.open('wb') as output:
            for start in starts:
                with complete[start].open('rb') as source:
                    shutil.copyfileobj(source, output)
    else:
        staging = final
    if staging.stat().st_size != PUBLISHER_BYTES or checksum(staging) != PUBLISHER_SHA256:
        raise ValueError('ESM-C archive fails the publisher byte count or SHA-256 check')
    with ZipFile(staging) as archive:
        if damaged := archive.testzip():
            raise ValueError(f'ESM-C PyTorch archive member CRC failed: {damaged}')
        files = sum(not member.is_dir() for member in archive.infolist())
    if staging != final:
        staging.replace(final)
    write_status('publisher_verified', local_path=final.relative_to(ROOT).as_posix(), completed_bytes=PUBLISHER_BYTES,
                 crc_verified_member_count=files)
    print(f'ESM-C SHA-256 and {files} member CRCs verified', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
