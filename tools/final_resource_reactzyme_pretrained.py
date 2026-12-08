"""Download and verify the pretrained inputs named by the ReactZyme release."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import partial
from hashlib import file_digest, md5, sha1
import json
from pathlib import Path
import re
import shutil
import subprocess
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
PRETRAINED = ROOT / 'output/P0-benchmarks/archives/ReactZyme/pretrained'
RECEIPT = ROOT / 'results/final_data_completion/source_checks/D01_reactzyme_pretrained_assets.json'
AUTHOR_TREE = RECEIPT.parent / 'D01_ReactZyme_author_tree.json'
ESM2 = 'esm2_t30_150M_UR50D.pt'
ESM2_CONTACT = 'esm2_t30_150M_UR50D-contact-regression.pt'
ESM2_DEFAULT = 'esm2_t33_650M_UR50D.pt'
ESM2_DEFAULT_CONTACT = 'esm2_t33_650M_UR50D-contact-regression.pt'
FAIR = 'https://dl.fbaipublicfiles.com/fair-esm'
HF_MODEL = 'westlake-repl/SaProt_650M_PDB'
HF_REVISION = '6f7468fdd0cdffe7e780bd4f57fa291df6b01867'
HF_MODEL_SHA = 'f37c51299a3ee31ead2823b835300e5d12f60453a2f69d2b977aa2a36b99641a'
HF_NAMES = ('config.json', 'special_tokens_map.json', 'tokenizer_config.json', 'vocab.txt', 'pytorch_model.bin')
UNIMOL_MODEL = 'dptech/Uni-Mol-Models'
UNIMOL_REVISION = '9f19c45c718192888a1c8a1c905f69f0755ea502'
UNIMOL_WEIGHT = 'mol_pre_all_h_220816.pt'
UNIMOL_SHA = '7f5f14bb28bf479a0b8f38ebab4bb9d7ae867383f14c4d694d056500fa3446a7'
S3_REVISION = {ESM2: (592774773, '94352f3f0532130916af68983d51f3ea-71'),
               ESM2_CONTACT: (3431, '539e6b14ee5fdb80db9501df9878649f'),
               ESM2_DEFAULT: (2604537549, '12a18098227c0ff911354647d25d494d-311'),
               ESM2_DEFAULT_CONTACT: (3687, '743354dd846c9460fd2fe50892033543')}


def checksum(path, algorithm='sha256'):
    with path.open('rb') as stream:
        return file_digest(stream, algorithm).hexdigest()


def write_receipt(path, data):
    staging = path.with_suffix('.json.partial')
    staging.write_bytes((json.dumps(data, indent=2) + '\n').encode('utf-8'))
    staging.replace(path)


def esm_assets():
    result = []
    for name, kind in ((ESM2, 'models'), (ESM2_CONTACT, 'regression'),
                       (ESM2_DEFAULT, 'models'), (ESM2_DEFAULT_CONTACT, 'regression')):
        target = PRETRAINED / name
        headers = target.with_name(name + '.headers')
        stage = target.with_name(name + '.part')
        if not headers.is_file():
            continue
        raw = headers.read_text(encoding='latin1')
        totals = re.findall(r'(?im)^content-range:\s*bytes \d+-\d+/(\d+)', raw)
        tags = re.findall(r'(?im)^etag:\s*"([^"\r\n]+)"', raw)
        expected_size, expected_etag = S3_REVISION[name]
        asset = target if target.is_file() else stage
        present = asset.stat().st_size if asset.is_file() else 0
        record = {'name': name, 'dataset_id': 'D01', 'official_link': f'{FAIR}/{kind}/{name}',
                  'expected_bytes': expected_size, 'received_bytes': present, 'publisher_etag': expected_etag,
                  'status': 'transfer_needs_retry'}
        if present == expected_size and tags and tags[-1] == expected_etag and (not totals or int(totals[-1]) == expected_size):
            if '-' in expected_etag:
                with asset.open('rb') as stream:
                    partials = [md5(data).digest() for data in iter(lambda: stream.read(8 * 1024 * 1024), b'')]
                actual_etag = f'{md5(b"".join(partials)).hexdigest()}-{len(partials)}'
            else:
                actual_etag = checksum(asset, 'md5')
            if actual_etag != expected_etag:
                raise ValueError(f'Original ESM2 file failed its publisher ETag: {name}')
            record['zip_members_crc_verified'] = check_zip(asset)
            if asset != target:
                asset.replace(target)
            record.update(status='publisher_verified', local_path=target.relative_to(ROOT).as_posix(),
                          sha256=checksum(target))
        result.append(record)
    return result


def check_zip(path):
    with ZipFile(path) as archive:
        if damaged := archive.testzip():
            raise ValueError(f'Checkpoint ZIP CRC failed: {path.name}/{damaged}')
        return len(archive.infolist())


def author_source_receipts():
    paths = ('pretrained/readme.md', 'process_esm.py', 'process_saprot.py', 'unimol.ipynb')
    entries = {item['path']: item for item in json.loads(AUTHOR_TREE.read_bytes())['tree'] if item['path'] in paths}
    place = PRETRAINED / 'author_sources'
    source_records = []
    for name in paths:
        target = place / Path(name).name
        stage = PRETRAINED / 'reactzyme_unimol_git_object.part' if name == 'unimol.ipynb' else target
        path = target if target.exists() else stage
        if not path.is_file():
            continue
        artifact = path.read_bytes()
        git_id = sha1(f'blob {len(artifact)}\0'.encode('ascii') + artifact).hexdigest()
        expected = entries[name]
        if len(artifact) != expected['size'] or git_id != expected['sha']:
            raise ValueError(f'ReactZyme author source does not match its frozen Git object: {name}')
        if path != target:
            path.replace(target)
        source_records.append({'name': name, 'dataset_id': 'D01', 'official_link': expected['url'],
                               'expected_bytes': len(artifact), 'received_bytes': len(artifact),
                               'local_path': target.relative_to(ROOT).as_posix(), 'status': 'publisher_verified',
                               'publisher_git_blob': git_id, 'sha256': checksum(target)})
    return source_records


def fetch_fair_esm(name, contact):
    """Fetch the ESM2 model in independently restartable ranges."""
    filename = PRETRAINED / contact
    contact_stage = filename.with_name(contact + '.part')
    if not filename.is_file() and (not contact_stage.is_file() or contact_stage.stat().st_size != S3_REVISION[contact][0]):
        subprocess.run(['curl.exe', '-fsSL', '--retry', '2', '--connect-timeout', '10', '--max-time', '30',
                        '--dump-header', str(filename.with_name(contact + '.headers')),
                        '--output', str(contact_stage), f'{FAIR}/regression/{contact}'], check=True)
    size, etag = S3_REVISION[name]
    target = PRETRAINED / name
    if target.is_file() and target.stat().st_size == size:
        return
    folder = PRETRAINED / ('_'.join(name.split('_')[:2]) + '_ranges')
    folder.mkdir(exist_ok=True)
    block_size = 32 * 1024 * 1024
    url = f'{FAIR}/models/{name}'

    def transfer(offset):
        end = min(size, offset + block_size)
        block = folder / f'{offset:012}.block'
        part, hdr = block.with_suffix('.part'), block.with_suffix('.headers')
        for _ in range(6):
            start = offset + (block.stat().st_size if block.is_file() else 0)
            if start == end:
                return block
            if start > end:
                raise ValueError(f'Unexpected local block size: {block.name}')
            part.unlink(missing_ok=True)
            hdr.unlink(missing_ok=True)
            subprocess.run(['curl.exe', '-fsSL', '--connect-timeout', '10', '--max-time', '90',
                            '--speed-time', '15', '--speed-limit', '3000', '--range', f'{start}-{end - 1}',
                            '--max-filesize', str(end - start), '--dump-header', str(hdr), '--output', str(part), url],
                           capture_output=True, check=False)
            headers = hdr.read_text(encoding='latin1') if hdr.is_file() else ''
            if (re.search(rf'(?im)^content-range:\s*bytes {start}-{end - 1}/{size}\s*$', headers)
                    and re.search(rf'(?im)^etag:\s*"{etag}"', headers)
                    and part.is_file() and 0 < part.stat().st_size <= end - start):
                with block.open('ab') as writer, part.open('rb') as reader:
                    shutil.copyfileobj(reader, writer)
                part.unlink()
        return block if block.is_file() and block.stat().st_size == end - offset else None

    offsets = range(0, size, block_size)
    complete = {}
    with ThreadPoolExecutor(max_workers=5) as executor:
        tasks = {executor.submit(transfer, offset): offset for offset in offsets}
        for future in as_completed(tasks):
            complete[tasks[future]] = future.result()
            if len(complete) % 5 == 0 or len(complete) == len(tasks):
                stored = sum(block.stat().st_size for block in complete.values() if block is not None)
                print(f'{name}: {stored}/{size} bytes checked in complete ranges', flush=True)
    if not all(complete.values()):
        raise RuntimeError(f'{name} still has incomplete ranges; rerun to resume')
    staging = target.with_name(target.name + '.assembling')
    with staging.open('wb') as writer:
        for offset in offsets:
            with complete[offset].open('rb') as reader:
                shutil.copyfileobj(reader, writer)
    shutil.copyfile(complete[0].with_suffix('.headers'), target.with_name(target.name + '.headers'))
    staging.replace(target.with_name(target.name + '.part'))


def download_hf_asset(item, repository, revision, folder):
    name = item['rfilename']
    expected = item['size']
    official = f'https://huggingface.co/{repository}/resolve/{revision}/{name}'
    mirror = official.replace('https://huggingface.co/', 'https://hf-mirror.com/')
    place = PRETRAINED / folder
    target = place / name
    part = target.with_name(name + '.part')
    log, headers = target.with_name(name + '.download.json'), target.with_name(name + '.headers')
    attempts = json.loads(log.read_bytes()) if log.is_file() else []
    if not target.is_file():
        if folder == 'SaProt_650M_PDB' and name == 'pytorch_model.bin' and not part.exists():
            initial = PRETRAINED / 'saprot_650m_pdb_first.block'
            raw = (PRETRAINED / 'saprot_650m_pdb_range.headers').read_text(encoding='latin1') if initial.exists() else ''
            if re.search(rf'(?im)^content-range:\s*bytes 0-1048575/{expected}', raw) and initial.stat().st_size == 1048576:
                part.write_bytes(initial.read_bytes())
        for endpoint in (mirror, official, mirror + '?download=true', mirror, official, mirror):
            previous = part.stat().st_size if part.is_file() else 0
            if previous == expected:
                break
            proc = subprocess.run(['curl.exe', '-fsSL', '--continue-at', '-', '--connect-timeout', '10',
                                   '--max-time', '140', '--speed-time', '18', '--speed-limit', '12000',
                                   '--dump-header', str(headers), '--output', str(part), endpoint],
                                  capture_output=True, text=True)
            written = part.stat().st_size if part.is_file() else 0
            attempts.append({'endpoint': endpoint, 'start_bytes': previous, 'stored_bytes': written,
                             'exit_code': proc.returncode, 'error': proc.stderr.strip()})
            write_receipt(log, attempts)
            print(f'{folder}/{name}: {written}/{expected} bytes', flush=True)
    asset = target if target.is_file() else part
    present = asset.stat().st_size if asset.is_file() else 0
    lfs = item.get('lfs', {})
    record = {'name': f'{folder}/{name}', 'dataset_id': 'D01', 'official_link': official,
              'expected_bytes': expected, 'received_bytes': present, 'status': 'transfer_needs_retry', 'attempts': attempts,
              'publisher_sha256': lfs.get('sha256'), 'publisher_git_blob': item.get('blobId')}
    if present != expected:
        return record
    sha = checksum(asset)
    if lfs:
        if sha != lfs['sha256']:
            raise ValueError(f'Checkpoint failed published SHA-256: {folder}/{name}')
        record['zip_members_crc_verified'] = check_zip(asset)
    elif sha1(f'blob {present}\0'.encode() + asset.read_bytes()).hexdigest() != item['blobId']:
        raise ValueError(f'Configuration failed verification against the fixed Git blob: {folder}/{name}')
    if asset != target:
        asset.replace(target)
    record.update(status='publisher_verified', local_path=target.relative_to(ROOT).as_posix(), sha256=sha)
    return record


def hub_assets(index_name, repo, revision, names, weight, sha, folder):
    index = PRETRAINED / index_name
    if not index.is_file():
        for host in ('huggingface.co', 'hf-mirror.com'):
            cmd = ['curl.exe', '-fsSL', '--connect-timeout', '10', '--max-time', '30', '--output', str(index),
                   f'https://{host}/api/models/{repo}/revision/{revision}?blobs=true']
            if subprocess.run(cmd, check=False).returncode == 0:
                break
        else:
            raise RuntimeError(f'Cannot download the pinned publisher metadata for {repo}')
    metadata = json.loads(index.read_bytes())
    if metadata['id'] != repo or metadata['sha'] != revision:
        raise ValueError(f'{repo} source API metadata is not pinned to the checked model revision')
    entries = {item['rfilename']: item for item in metadata['siblings']}
    if entries[weight]['lfs']['sha256'] != sha:
        raise ValueError(f'{repo} metadata SHA-256 differs from the publisher file page')
    (PRETRAINED / folder).mkdir(exist_ok=True)
    download = partial(download_hf_asset, repository=repo, revision=revision, folder=folder)
    with ThreadPoolExecutor(max_workers=3) as executor:
        return list(executor.map(download, (entries[name] for name in names)))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--download-saprot', action='store_true')
    parser.add_argument('--download-esm150', action='store_true')
    parser.add_argument('--download-esm650', action='store_true')
    parser.add_argument('--download-unimol', action='store_true')
    args = parser.parse_args()
    PRETRAINED.mkdir(parents=True, exist_ok=True)
    if args.download_esm150:
        fetch_fair_esm(ESM2, ESM2_CONTACT)
    if args.download_esm650:
        fetch_fair_esm(ESM2_DEFAULT, ESM2_DEFAULT_CONTACT)
    existing = json.loads(RECEIPT.read_bytes()) if RECEIPT.is_file() else {}
    if args.download_saprot:
        saprot = hub_assets('saprot_650m_pdb_model_index.json.part', HF_MODEL, HF_REVISION,
                            HF_NAMES, 'pytorch_model.bin', HF_MODEL_SHA, 'SaProt_650M_PDB')
    else:
        saprot = existing.get('saprot', [])
    if args.download_unimol:
        unimol = hub_assets('unimol_model_index.json.part', UNIMOL_MODEL, UNIMOL_REVISION,
                            ('mol.dict.txt', UNIMOL_WEIGHT), UNIMOL_WEIGHT, UNIMOL_SHA, 'Uni-Mol')
    else:
        unimol = existing.get('unimol', [])
    report = {'reactzyme_pretrained_requirements': 'https://github.com/WillHua127/ReactZyme/blob/main/pretrained/readme.md',
              'saprot_revision': HF_REVISION, 'esm2': esm_assets(), 'saprot': saprot,
              'unimol_revision': UNIMOL_REVISION, 'unimol': unimol,
              'author_sources': author_source_receipts(),
              'formal_benchmark_evaluation_executed': False}
    write_receipt(RECEIPT, report)
    print(json.dumps({k: [(r['name'], r['status'], r['received_bytes']) for r in report[k]]
                      for k in ('esm2', 'saprot', 'unimol')}), flush=True)


if __name__ == '__main__':
    main()
