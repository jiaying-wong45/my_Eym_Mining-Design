"""Verify the A08 publisher supplements and reconcile the frozen assay labels."""

import base64
from collections import Counter, defaultdict
import csv
from hashlib import md5, sha1, sha256
from html.parser import HTMLParser
from io import BytesIO, StringIO
import json
import re
from zipfile import ZipFile

from tools.benchmark_data_completion import ROOT, digest, write_csv, write_json


OUT = ROOT / 'results/final_data_completion'
SOURCES = OUT / 'source_checks'
ARTICLE = 'https://www.nature.com/articles/nchembio.1387'
ARTICLE_CACHE = SOURCES / 'A08_nature_article.html.part'
PARSER_SHA = '0fae1725fa34b0ed9299cb936426b6c9cc6c34e1'
RECEIPT = OUT / 'a08_bkace_publisher_receipt.json'
PANEL_AUDIT = OUT / 'a08_bkace_panel_reconciliation.csv'
RAW_PREFIX = 'A08_BKACE/raw/'


class SupplementalLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = {}

    def handle_starttag(self, tag, attrs):
        href = dict(attrs).get('href') or ''
        match = re.fullmatch(
            r'https://static-content\.springer\.com/esm/art%3A10\.1038%2Fnchembio\.1387/MediaObjects/'
            r'(41589_2014_BFnchembio1387_MOESM(24[4-9])_ESM\.(?:pdf|xlsx|txt))', href
        )
        if tag == 'a' and match:
            name, number = match.groups()
            self.links[int(number)] = name, href


def workbook_values(body):
    from openpyxl import load_workbook

    with ZipFile(BytesIO(body)) as archive:
        if archive.testzip() is not None:
            raise ValueError('Supplemental XLSX failed ZIP member CRC validation')
    book = load_workbook(BytesIO(body), read_only=True, data_only=True)
    try:
        return {sheet.title: list(sheet.values) for sheet in book}
    finally:
        book.close()


def aligned_proteins(body):
    blocks = body.decode('ascii').split('>')[1:]
    records = {}
    for block in blocks:
        name, _, text = block.strip().partition('\n')
        sequence = ''.join(text.split()).replace('-', '')
        if name in records or not re.fullmatch('[A-Z]+', sequence):
            raise ValueError('Duplicate identifier or invalid protein in the publisher alignment')
        records[name] = sequence
    return records


def validate_supplements():
    from pypdf import PdfReader

    links = SupplementalLinks()
    links.feed(ARTICLE_CACHE.read_text(encoding='utf-8'))
    if set(links.links) != set(range(244, 250)):
        raise ValueError('The article supplement list differs from the six expected publisher files')

    files = []
    contents = {}
    for number, (name, url) in sorted(links.links.items()):
        final = SOURCES / name
        download = final if final.is_file() else final.with_suffix(final.suffix + '.part')
        headers = (SOURCES / f'A08_{number}.headers').read_text(encoding='ascii')
        etags = re.findall(r'^etag:\s*"([0-9a-f]{32})"', headers, re.I | re.M)
        sizes = re.findall(r'^content-length:\s*(\d+)', headers, re.I | re.M)
        body = download.read_bytes()
        if not etags or not sizes or int(sizes[-1]) != len(body) or md5(body).hexdigest() != etags[-1]:
            raise ValueError(f'Publisher byte count or ETag checksum mismatch for {name}')

        if final.suffix == '.xlsx':
            contents[number] = workbook_values(body)
            validation = 'All XLSX archive member CRCs verified; sheets decoded'
        elif final.suffix == '.pdf':
            if not body.startswith(b'%PDF-') or not body.rstrip().endswith(b'%%EOF'):
                raise ValueError('Publisher supplement is missing its PDF header or EOF')
            pages = len(PdfReader(BytesIO(body), strict=True).pages)
            validation = f'{pages} PDF pages parsed'
        elif number == 245:
            contents[number] = body
            validation = f'{len(aligned_proteins(body))} aligned protein records parsed'
        else:
            nexus = body.decode('ascii').strip()
            if not nexus.startswith('#NEXUS') or not nexus.upper().endswith('END;'):
                raise ValueError('Publisher tree is missing its NEXUS header or end marker')
            validation = 'NEXUS header and end marker verified'
        if download != final:
            download.replace(final)
        files.append({'name': name, 'path': final.relative_to(ROOT).as_posix(), 'url': url,
                      'bytes': len(body), 'publisher_md5': etags[-1], 'sha256': sha256(body).hexdigest(),
                      'verification': validation})
    return files, contents


def check_label_sources(publisher):
    parser_path = SOURCES / 'A08_goldman_parser.blob.json'
    pending = parser_path.with_suffix('.json.part')
    parser_object = parser_path if parser_path.is_file() else pending
    blob = json.loads(parser_object.read_bytes())
    body = base64.b64decode(blob['content'])
    if sha1(f'blob {len(body)}\0'.encode('ascii') + body).hexdigest() != PARSER_SHA or blob['sha'] != PARSER_SHA:
        raise ValueError('Goldman parser Git object mismatch')
    if parser_object == pending:
        pending.replace(parser_path)

    with ZipFile(ROOT / 'output/测试集.zip') as archive:
        if archive.read(RAW_PREFIX + 'duf_msa.txt') != publisher[245]:
            raise ValueError('Publisher alignment differs from the archived raw alignment')
        frozen_preprocess = archive.read(RAW_PREFIX + 'preprocess_bastard.xlsx')
        if publisher[248] != workbook_values(frozen_preprocess):
            raise ValueError('Publisher screening worksheet values differ from the frozen copy')
        mapping_sheet = workbook_values(archive.read(RAW_PREFIX + 'duf_smiles.xlsx'))['Sheet1']
        source_records = archive.read(RAW_PREFIX + 'BinaryActivities.DB').decode('ascii').splitlines()
        frozen_labels = archive.read('A08_BKACE/goldman_processed/duf_binary.csv').decode('utf-8-sig')

    _, *data = mapping_sheet
    structures = {row[0]: row[2] for row in data if isinstance(row[0], str)}
    sequences = {name.replace('BKACE', 'KCE'): sequence for name, sequence in aligned_proteins(publisher[245]).items()}
    groups = defaultdict(list)
    for line in source_records:
        identifier, _, substrate, value = line.split('$')
        if value not in {'0', '1'}:
            raise ValueError('Unexpected archived binary assay value')
        if identifier in sequences and substrate in structures:
            groups[sequences[identifier], structures[substrate]].append((identifier, int(value)))

    reread = {}
    for row in csv.DictReader(StringIO(frozen_labels)):
        key = row['SEQ'], row['SUBSTRATES']
        if key in reread:
            raise ValueError('Duplicate sequence/substrate pair in the frozen A08 table')
        reread[key] = int(row['Activity'])
    if reread != {key: max(value for _, value in records) for key, records in groups.items()}:
        raise ValueError('Failed to reproduce the original A08 binary labels from the archived intermediate')

    screen_sheet = publisher[248]['SM3_screening_results']
    screen_rows = {}
    for index, row in enumerate(screen_sheet[1:], 2):
        if row[0] and row[0] in screen_rows:
            raise ValueError('Duplicate protein identifier in the publisher screening table')
        if row[0]:
            screen_rows[row[0]] = index
    clone_sheet = publisher[247]['Feuil1']
    clone_rows = {row[0].replace('_', ''): (index, row) for index, row in enumerate(clone_sheet[1:], 2) if row[0]}
    panel = {}
    mixed_pairs = 0
    for key, records in groups.items():
        mixed = len({value for _, value in records}) > 1
        mixed_pairs += mixed
        for identifier in sorted({identifier for identifier, _ in records}):
            row = panel.setdefault(identifier, dict(publisher_panel_id=identifier.replace('KCE', 'BKACE'),
                              aligned_sequence_sha256=sha256(key[0].encode('ascii')).hexdigest(),
                              distinct_archived_pairs=0, positive_archived_pairs=0, mixed_binary_source_pairs=0))
            row['distinct_archived_pairs'] += 1
            row['positive_archived_pairs'] += reread[key]
            row['mixed_binary_source_pairs'] += mixed
    if not panel or not reread:
        raise ValueError('The A08 reconciliation produced no observations')
    for row in panel.values():
        panel_id = row['publisher_panel_id']
        row['publisher_screening_xlsx_row'] = screen_rows.get(panel_id, '')
        clone_index, clone = clone_rows[panel_id]
        row['publisher_clone_xlsx_row'] = clone_index
        row['publisher_cloning_status'] = clone[6]
        reported = ''.join(str(clone[8] or '').split()).upper().removesuffix('*')
        row['clone_aa_field_status'] = 'no_explicit_amino_acid_sequence'
        if len(reported) > 2 and re.fullmatch('[A-Z]+', reported):
            reported_hash = sha256(reported.encode('ascii')).hexdigest()
            row['clone_aa_field_status'] = ('matches_alignment' if reported_hash == row['aligned_sequence_sha256']
                                            else 'differs_from_alignment')
    write_csv(PANEL_AUDIT, list(panel.values()))

    counts = Counter(reread.values())
    return {'pinned_curator_parser': {'sha1': PARSER_SHA, 'sha256': digest(parser_path),
                'path': parser_path.relative_to(ROOT).as_posix(),
                'source_url': f'https://api.github.com/repos/samgoldman97/enzyme-datasets/git/blobs/{PARSER_SHA}'},
            'identical_raw_alignment_bytes': True, 'identical_raw_screening_workbook_cell_values': True,
            'publisher_screening_protein_ids': len(screen_rows),
            'publisher_screening_replicate_activity_columns': sum(str(h).startswith('Activity_') for h in screen_sheet[0]),
            'legacy_binary_source_rows': len(source_records), 'legacy_labels_reproduced': len(reread),
            'legacy_positive_labels': counts[1], 'legacy_not_detected_labels': counts[0],
            'legacy_pairs_with_mixed_binary_source_values': mixed_pairs,
            'frozen_panel_ids': len(panel), 'unique_frozen_aligned_sequences': len({key[0] for key in reread}),
            'frozen_panel_ids_found_in_publisher_workbook':
                sum(bool(row['publisher_screening_xlsx_row']) for row in panel.values()),
            'clone_amino_acid_field_status': dict(Counter(row['clone_aa_field_status'] for row in panel.values())),
            'panel_ids_marked_not_cloned_in_publisher_clone_sheet': sorted(row['publisher_panel_id'] for row in panel.values()
                if row['publisher_cloning_status'] == 'not-cloned'),
            'panel_audit_path': PANEL_AUDIT.relative_to(ROOT).as_posix(), 'panel_audit_sha256': digest(PANEL_AUDIT),
            'unresolved_evidence': 'BinaryActivities.DB is the archived processed intermediate. The numeric-to-binary '
                'protocol was not reproduced from the publisher worksheet. Zero is the archived assay classification. '
                'Aligned protein sequences were verified. Their identity with full tested constructs is unconfirmed.',
            'frozen_labels_modified': False, 'new_model_inference_run': False}


def main():
    files, contents = validate_supplements()
    result = check_label_sources(contents)
    write_json(RECEIPT, {'publisher_article': ARTICLE, 'publisher_files': files, **result})
    print(f"Verified {len(files)} publisher supplements and reproduced {result['legacy_labels_reproduced']} historical labels")


if __name__ == '__main__':
    main()
