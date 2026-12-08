"""Verify the Fisher/Lewis publisher release and audit frozen label provenance."""

import base64
from collections import Counter, defaultdict
import csv
from hashlib import sha1, sha256
from io import BytesIO, StringIO
import json
from math import fsum, isclose, isfinite
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE_CHECKS = OUTPUT / 'source_checks'
RECEIPT = OUTPUT / 'b02_lewis_primary_source_receipt.json'
COUNTS = OUTPUT / 'b02_lewis_label_provenance_counts.csv'
PAIR_AUDIT = OUTPUT / 'b02_lewis_frozen_label_provenance.csv'
ARTICLE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6891866/'
BIOSTUDIES = 'https://www.ebi.ac.uk/biostudies/'
ACCESSION = 'S-EPMC6891866'
PARSER_HASH = 'd5607e4e732de7ddce395954e41d167d07eb29b8'
PARSER_URL = 'https://api.github.com/repos/samgoldman97/enzyme-datasets/git/blobs/' + PARSER_HASH
RAW_PREFIX = 'B02_Lewis_Halogenase/raw/'
PDF = 'oc9b00835_si_001.pdf'
CDX_FILES = ('oc9b00835_si_002.cdx', 'oc9b00835_si_003.cdx')
CONVERSIONS = 'oc9b00835_si_004.xlsx'
SEQUENCES = 'oc9b00835_si_005.xlsx'
FROZEN = {'A05': ('A05_Halogenase_bromination', 'NaBr'), 'A06': ('A06_Halogenase_chlorination', 'NaCl')}


def source_file(stem, extension, url):
    path = SOURCE_CHECKS / f'{stem}.{extension}'
    pending = path.with_suffix('.part')
    if not pending.is_file():
        pending = path.with_suffix(path.suffix + '.part')
    content = (path if path.is_file() else pending).read_bytes()
    return content, {'local_path': path.relative_to(ROOT).as_posix(), 'official_link': url,
                     'bytes': len(content), 'sha256': sha256(content).hexdigest(), 'pending': pending}


def book_values(content):
    from openpyxl import load_workbook

    with ZipFile(BytesIO(content)) as archive:
        if archive.testzip() is not None:
            raise ValueError('Lewis worksheet archive member CRC failed')
    workbook = load_workbook(BytesIO(content), read_only=True, data_only=True)
    try:
        sheet, = workbook.worksheets
        return list(sheet.values)
    finally:
        workbook.close()


def table(rows, header):
    column_positions = [rows[0].index(field) for field in header]
    return [tuple(row[index] for index in column_positions) for row in rows[1:]]


def verify_primary_assets(archive):
    from pypdf import PdfReader

    article, article_item = source_file('B02_PMC_article', 'html', ARTICLE)
    if b'10.1021/acscentsci.9b00835' not in article or not all(name.encode() in article for name in (PDF, *CDX_FILES, CONVERSIONS, SEQUENCES)):
        raise ValueError('PMC article does not list the expected Lewis supplements')
    article_item['verification'] = 'Primary paper DOI and all supplement names checked'
    catalog, directory_item = source_file('B02_BioStudies_listing', 'json', f'{BIOSTUDIES}api/v1/studies/{ACCESSION}')
    directory = json.loads(catalog)
    expected = {item['path']: item['size'] for item in directory['section']['files']}
    if directory['accno'] != ACCESSION or set(expected) != {PDF, *CDX_FILES, CONVERSIONS, SEQUENCES}:
        raise ValueError('BioStudies Lewis supplement directory differs from the PMC reference')
    directory_item['verification'] = 'BioStudies identifier and five publisher filenames checked'
    parser_pending = SOURCE_CHECKS / 'B02_goldman_parser.blob.json.part'
    parser_path = SOURCE_CHECKS / 'B02_goldman_parser.blob.json'
    parser_api = (parser_path if parser_path.is_file() else parser_pending).read_bytes()
    parser_document = json.loads(parser_api)
    parser = base64.b64decode(parser_document['content'])
    if (parser_document['sha'] != PARSER_HASH or sha1(f'blob {len(parser)}\0'.encode() + parser).hexdigest() != PARSER_HASH
            or b'BINARY_THRESH = 0.08' not in parser or b'data_points_to_add.discard' not in parser):
        raise ValueError('Frozen cutoff and missing-pair logic do not match the pinned curator script')
    files = [article_item, directory_item, {'local_path': parser_path.relative_to(ROOT).as_posix(), 'official_link': PARSER_URL,
        'bytes': len(parser_api), 'sha256': sha256(parser_api).hexdigest(), 'pending': parser_pending,
        'verification': 'Downloaded Git blob, cutoff, and zero-fill operation checked'}]
    contents = {}
    for name, expected_bytes in expected.items():
        stem, extension = name.rsplit('.', 1)
        body, item = source_file('B02_BioStudies_' + stem, extension, f'{BIOSTUDIES}files/{ACCESSION}/{name}')
        if len(body) != expected_bytes:
            raise ValueError(f'Publisher byte count mismatch for {name}')
        local = archive.read(RAW_PREFIX + name)
        item.update(expected_bytes=expected_bytes, frozen_archive_member=RAW_PREFIX + name,
                    frozen_archive_sha256=sha256(local).hexdigest(), frozen_archive_bytes=len(local),
                    frozen_archive_byte_identical=body == local)
        if extension == 'pdf':
            if not body.startswith(b'%PDF-') or not body.rstrip().endswith(b'%%EOF'):
                raise ValueError('Lewis supplement is not a complete PDF')
            pages = PdfReader(BytesIO(body), strict=True).pages
            if len(pages) != 101 or 'Fisher' not in pages[0].extract_text():
                raise ValueError('Unexpected author title or page count in Lewis supplement')
            item['verification'] = 'Publisher length, 101-page PDF and title text verified'
        elif extension == 'xlsx':
            contents[name] = book_values(body)
            if contents[name] != book_values(local):
                raise ValueError(f'Publisher worksheet values differ from the frozen workbook: {name}')
            item['verification'] = 'Publisher length and XLSX CRCs checked; worksheet values match the frozen member'
        else:
            if not body.startswith(b'VjCD0100'):
                raise ValueError(f'Invalid publisher ChemDraw file header: {name}')
            item['verification'] = 'Publisher length and ChemDraw header checked; original bytes retained separately'
        files.append(item)
    return files, contents


def build_author_index(archive, contents):
    index_rows = book_values(archive.read(RAW_PREFIX + 'cdx_to_smiles.xlsx'))
    substrate_rows = table(index_rows, ('SubstrateName', 'Smiles'))
    rows = table(contents[CONVERSIONS], ('fdh_id', 'substrate', 'halide', 'conversion'))
    screened_ids = {fdh_id for fdh_id, _, _, _ in rows}
    screened_sequence_rows = [(fdh_id, sequence) for fdh_id, sequence in table(contents[SEQUENCES], ('fdh_id', 'sequence'))
                              if fdh_id in screened_ids]
    sequences = dict(screened_sequence_rows)
    substrates = dict(substrate_rows)
    if (len(substrates) != len(substrate_rows) or len(sequences) != len(screened_sequence_rows)
            or set(sequences) != screened_ids):
        raise ValueError('A repeated key in the original workbook index makes a source join ambiguous')
    result = defaultdict(list)
    for source_row, (fdh_id, substrate, halide, value) in enumerate(rows, 2):
        if not isinstance(value, (int, float)) or not isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f'Unexpected conversion value in the publisher table at row {source_row}')
        result[(halide, sequences[fdh_id], substrates[substrate])].append((source_row, value))
    return result


def reconcile_frozen_tables(archive, publisher):
    result, counts = [], []
    for dataset, (directory, halide) in FROZEN.items():
        filename = f'{directory}/goldman_processed/halogenase_{halide}'
        column = f'Conversion_{halide}'
        regression = list(csv.DictReader(StringIO(archive.read(filename + '.csv').decode('utf-8-sig'))))
        binary = list(csv.DictReader(StringIO(archive.read(filename + '_binary.csv').decode('utf-8-sig'))))
        unique = set()
        tally = Counter()
        for binary_row, (reg, label) in enumerate(zip(regression, binary, strict=True), 2):
            pair = reg['SEQ'], reg['SUBSTRATES']
            if pair in unique or pair != (label['SEQ'], label['SUBSTRATES']):
                raise ValueError(f'A duplicated or misaligned frozen Lewis row: {dataset}/{binary_row}')
            unique.add(pair)
            published_rows = publisher.get((halide, *pair), [])
            expected = fsum(value for _, value in published_rows) / len(published_rows) if published_rows else 0
            original_label = int(label[column])
            if not isclose(float(reg[column]), expected, rel_tol=0, abs_tol=1e-12) or original_label != int(expected > 0.08):
                raise ValueError(f'Raw and frozen conversion label disagree at {dataset}/{binary_row}')
            category = 'curator_filled_zero_no_published_value'
            if published_rows:
                category = 'published_value_above_cutoff' if original_label else 'published_value_at_or_below_cutoff'
            tally[category] += 1
            tally['published_table_rows_used'] += len(published_rows)
            result.append({'dataset_id': dataset, 'frozen_binary_row': binary_row, 'frozen_binary_label': original_label,
                'frozen_status': 'detected' if original_label else 'ambiguous', 'source_value_state': category,
                'publisher_workbook_rows': '|'.join(str(i) for i, _ in published_rows)})
        unused = sum(key[0] == halide and key[1:] not in unique for key in publisher)
        counts.append({'dataset_id': dataset, 'frozen_pair_grid': len(unique),
            'pairs_with_published_conversion': len(unique) - tally['curator_filled_zero_no_published_value'],
            'pairs_above_frozen_cutoff': tally['published_value_above_cutoff'],
            'published_conversion_at_or_below_cutoff': tally['published_value_at_or_below_cutoff'],
            'zero_filled_pairs': tally['curator_filled_zero_no_published_value'],
            'official_workbook_rows_used': tally['published_table_rows_used'],
            'unique_published_pairs_outside_frozen_grid': unused})
    return result, counts


def verify_normalized_status(rows):
    frozen = {(r['dataset_id'], str(r['frozen_binary_row'])): r['frozen_status'] for r in rows}
    with (OUTPUT / 'assay_label_audit.csv').open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream):
            dataset = row['dataset_id']
            if dataset in FROZEN and frozen.pop((dataset, row['source_record'])) != row['status']:
                raise ValueError('Normalized historical status differs from the verified Lewis disposition')
    if frozen:
        raise ValueError('The normalized audit does not contain every historical Lewis row')


def main():
    with ZipFile(ASSAYS) as archive:
        assets, contents = verify_primary_assets(archive)
        publisher = build_author_index(archive, contents)
        pair_audit, counts = reconcile_frozen_tables(archive, publisher)
    verify_normalized_status(pair_audit)
    for file in assets:
        pending = file.pop('pending')
        path = ROOT / file['local_path']
        if pending.is_file() and not path.is_file():
            pending.replace(path)
    write_csv(PAIR_AUDIT, pair_audit)
    write_csv(COUNTS, counts)
    write_json(RECEIPT, {'shared_source_dataset': 'B02', 'study': ARTICLE, 'verified_source_files': assets,
        'verified_publisher_supplements': 5, 'pdf_pages': 101, 'publisher_table_rows': sum(map(len, publisher.values())),
        'publisher_unique_pairs': len(publisher), 'explicit_publisher_rows_with_zero':
            sum(value == 0 for rows in publisher.values() for _, value in rows), 'reported_conversion_unit': 'fraction',
        'frozen_threshold': 'conversion fraction strictly greater than 0.08', 'channel_counts': counts,
        'independent_b02_observations_added': 0, 'historical_labels_and_ranking_rewritten': False,
        'interpretation': 'Zero-filled rows have no published conversion in this workbook. Whether an individual omitted pair '
                          'was tested cannot be recovered from the released conversion table.',
        'aggregate_audit': {'path': COUNTS.relative_to(ROOT).as_posix(), 'sha256': digest(COUNTS)},
        'local_pair_audit': {'path': PAIR_AUDIT.relative_to(ROOT).as_posix(), 'sha256': digest(PAIR_AUDIT)}})
    print(f'Verified five Lewis attachments and reconciled {len(pair_audit)} frozen matrix rows')


if __name__ == '__main__':
    main()
