"""Fetch and verify the versioned PMC archive objects used by the resource audit."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import md5
from pathlib import Path
from subprocess import run
from urllib.parse import quote
from xml.etree import ElementTree
from zipfile import ZipFile

from tools.benchmark_data_completion import ROOT, digest, write_json
from tools.final_resource_data import SOURCE_CHECKS


BUCKET = 'https://pmc-oa-opendata.s3.amazonaws.com/'
COLLECTION = {'A12': 'PMC12488478', 'A13': 'PMC13594329'}
NS = {'s3': 'http://s3.amazonaws.com/doc/2006-03-01/'}
WORKBOOK_NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
XLINK_HREF = '{http://www.w3.org/1999/xlink}href'
MULTIPART_SIZE = 8 * 1024 * 1024


def indexed_objects(index, pmc):
    root = ElementTree.parse(index).getroot()
    if root.findtext('s3:IsTruncated', namespaces=NS) != 'false':
        raise ValueError(f'Incomplete PMC listing for {pmc}')
    objects = []
    for row in root.findall('s3:Contents', NS):
        key = row.findtext('s3:Key', namespaces=NS)
        prefix, filename = key.split('/')
        if not prefix.startswith(pmc + '.') or not filename or Path(filename).name != filename:
            raise ValueError(f'Unexpected PMC key {key}')
        size = int(row.findtext('s3:Size', namespaces=NS))
        etag = row.findtext('s3:ETag', namespaces=NS).strip('"')
        objects.append((key, size, etag))
    if not objects or len(objects) != int(root.findtext('s3:KeyCount', namespaces=NS)):
        raise ValueError(f'PMC listing count mismatch for {pmc}')
    return objects


def verified(path, size, etag):
    if not path.is_file() or path.stat().st_size != size:
        return False
    if '-' not in etag:
        return digest(path, 'md5') == etag
    with path.open('rb') as stream:
        parts = [md5(part).digest() for part in iter(lambda: stream.read(MULTIPART_SIZE), b'')]
    return f'{md5(b"".join(parts)).hexdigest()}-{len(parts)}' == etag


def acquire(dataset, key, size, etag):
    url = BUCKET + quote(key, safe='/')
    path = SOURCE_CHECKS / 'pmc_cloud' / key
    path.parent.mkdir(parents=True, exist_ok=True)
    if '_MOESM1_ESM.' in path.name:
        cached = SOURCE_CHECKS / f'{dataset}_nature_media_supplement.pdf'
        if verified(cached, size, etag):
            path = cached
    if not verified(path, size, etag):
        staging = path.with_suffix(path.suffix + '.part')
        if staging.is_file() and staging.stat().st_size >= size and not verified(staging, size, etag):
            staging.unlink()
        if not verified(staging, size, etag):
            run(['curl.exe', '-fLsS', '--connect-timeout', '12', '--max-time', '150', '--retry', '3',
                 '--continue-at', '-', '--max-filesize', str(size), '-o', str(staging), url], check=True)
        if not verified(staging, size, etag):
            raise ValueError(f'PMC source object failed size or ETag verification: {key}')
        staging.replace(path)
    return {'dataset_id': dataset, 'key': key, 'resource': path.name, 'local_path': path.relative_to(ROOT).as_posix(),
            'official_link': url, 'expected_bytes': size, 'local_bytes': path.stat().st_size, 's3_etag': etag,
            'verification': 'S3 multipart ETag and SHA-256' if '-' in etag else 'S3 ETag MD5 and SHA-256',
            'sha256': digest(path)}


def main():
    receipts = []
    for dataset, pmc in COLLECTION.items():
        index = SOURCE_CHECKS / f'{pmc}.s3-index.xml'
        objects = indexed_objects(index, pmc)
        with ThreadPoolExecutor(max_workers=4) as executor:
            pending = [executor.submit(acquire, dataset, *entry) for entry in objects]
            files = [item.result() for item in pending]
        supplements = [file['key'] for file in files if '_MOESM' in file['key']]
        text_xml, = [file for file in files if file['key'].endswith('.xml')]
        article = ElementTree.parse(ROOT / text_xml['local_path']).getroot()
        reported = {tag.attrib[XLINK_HREF] for tag in article.findall('.//supplementary-material//media')}
        if article.tag != 'article' or reported != {Path(key).name for key in supplements}:
            raise ValueError(f'PMC article supplementary links do not match verified objects for {pmc}')
        workbook_checks = []
        for file in files:
            if not file['key'].endswith('.xlsx'):
                continue
            with ZipFile(ROOT / file['local_path']) as book:
                if failed := book.testzip():
                    raise ValueError(f'PMC workbook member failed ZIP CRC {failed}')
                root = ElementTree.fromstring(book.read('xl/workbook.xml'))
                worksheets = [sheet.attrib['name'] for sheet in root.iter(WORKBOOK_NS + 'sheet')]
                workbook_checks.append({'key': file['key'], 'member_crcs_verified': len(book.infolist()),
                                        'worksheet_names': worksheets})
        receipts.append({'dataset_id': dataset, 'pmcid': pmc, 'files': files, 'supplement_keys': supplements,
                         'text_xml': text_xml['key'], 'jats_supplement_refs_match': True, 'workbook_checks': workbook_checks,
                         'index_path': index.relative_to(ROOT).as_posix(), 'index_sha256': digest(index)})
        print(f'{dataset} {pmc}: verified {len(files)} objects and {len(supplements)} supplementary files', flush=True)
    write_json(SOURCE_CHECKS / 'pmc_cloud_download_receipt.json', receipts)


if __name__ == '__main__':
    main()
