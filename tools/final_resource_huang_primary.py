"""Audit the Huang phosphatase publisher files, assay cells, and published hit summaries."""

from collections import Counter
import csv
from hashlib import sha256
from html import unescape
from io import BytesIO, StringIO
import json
from math import isfinite
import re
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCES = OUTPUT / 'source_checks'
RECEIPT = OUTPUT / 'a02_huang_primary_source_receipt.json'
SCREEN_AUDIT = OUTPUT / 'a02_huang_screen_hit_count_audit.csv'
REVIEW = OUTPUT / 'a02_huang_threshold_band.csv'
ARTICLE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4413258/'
BIOSTUDIES = 'https://www.ebi.ac.uk/biostudies/'
ACCESSION = 'S-EPMC4413258'
PDF = 'pnas.1423570112.sapp.pdf'
SUMMARY_WORKBOOK = 'pnas.1423570112.sd01.xlsx'
ASSAY_WORKBOOK = 'pnas.1423570112.sd02.xlsx'
ARCHIVE_RAW = 'A02_Phosphatase/raw/'
LOWER = 0.17
CUTOFF = 0.20
UPPER = 0.23


def source(stem, extension, url):
    path = SOURCES / f'{stem}.{extension}'
    pending = path.with_suffix('.part')
    if not pending.is_file():
        pending = path.with_suffix(path.suffix + '.part')
    body = (path if path.is_file() else pending).read_bytes()
    return body, {'local_path': path.relative_to(ROOT).as_posix(), 'official_link': url, 'bytes': len(body),
                  'sha256': sha256(body).hexdigest(), 'pending': pending}


def validate_release():
    from pypdf import PdfReader

    article, article_item = source('A02_PMC_article', 'html', ARTICLE)
    html = article.decode('utf-8')
    body = ' '.join(unescape(re.sub(r'<[^>]+>', ' ', html)).split())
    if ('10.1073/pnas.1423570112' not in html or 'greater than 0.2 ± 0.03' not in body
            or 'All plates were performed in duplicate'.casefold() not in body.casefold()):
        raise ValueError('Published article lacks the expected Huang paper or endpoint criteria')
    listing, listing_item = source('A02_BioStudies_listing', 'json', f'{BIOSTUDIES}api/v1/studies/{ACCESSION}')
    directory = json.loads(listing)
    expected = {item['path']: item['size'] for item in directory['section']['files']}
    if directory['accno'] != ACCESSION or set(expected) != {PDF, SUMMARY_WORKBOOK, ASSAY_WORKBOOK}:
        raise ValueError('The BioStudies Huang attachment inventory differs from the expected source')
    article_item['verification'] = 'DOI, duplicate-plate endpoint and published absorbance threshold checked'
    listing_item['verification'] = 'Official BioStudies dataset and listed byte sizes checked'
    items = [article_item, listing_item]
    contents = {}
    with ZipFile(ASSAYS) as archive:
        for name, expected_bytes in expected.items():
            stem, extension = name.rsplit('.', 1)
            payload, item = source('A02_BioStudies_' + stem, extension, f'{BIOSTUDIES}files/{ACCESSION}/{name}')
            if len(payload) != expected_bytes:
                raise ValueError(f'Downloaded bytes differ from the official list for {name}')
            item['expected_bytes'] = expected_bytes
            if extension == 'xlsx':
                with ZipFile(BytesIO(payload)) as book:
                    if book.testzip() is not None:
                        raise ValueError(f'XLSX member CRC failure in {name}')
                if archive.read(ARCHIVE_RAW + name) != payload:
                    raise ValueError(f'Publisher workbook differs from the frozen source: {name}')
                item['verification'] = 'Publisher size, all XLSX CRCs, and frozen member byte equivalence verified'
                item['frozen_member_identical'] = ARCHIVE_RAW + name
            else:
                if not payload.startswith(b'%PDF-') or not payload.rstrip().endswith(b'%%EOF'):
                    raise ValueError('The Huang supplemental response is not a complete PDF')
                document = PdfReader(BytesIO(payload), strict=True)
                if len(document.pages) != 74 or 'Panoramic view' not in document.pages[0].extract_text():
                    raise ValueError('Huang PDF title or page count differs from the original supplement')
                item['verification'] = 'Publisher size, PDF title and all 74 pages checked'
            items.append(item)
            contents[name] = payload
        identifiers = archive.read(ARCHIVE_RAW + 'phosphatase_sequence_file.txt').decode('utf-8-sig')
        sequences = {r['Entry']: sha256(r['Sequence'].encode('ascii')).hexdigest()
                     for r in csv.DictReader(StringIO(identifiers), delimiter='\t')}
    return contents, items, sequences


def read_published_matrices(contents):
    from openpyxl import load_workbook

    summary_book = load_workbook(BytesIO(contents[SUMMARY_WORKBOOK]), read_only=True, data_only=True)
    try:
        metadata = {str(r[0]).strip(): (str(r[1]).strip(), r[7], r[9])
                    for r in summary_book['Supplemental 2'].iter_rows(min_row=2, values_only=True) if r[0] is not None}
        roster = {r[0] for r in summary_book['Supplemental 1'].iter_rows(min_row=2, values_only=True)
                  if isinstance(r[0], int) and r[2]}
    finally:
        summary_book.close()
    if len(roster) != 167 or len(metadata) != 1313:
        raise ValueError('Unexpected subject or substrate roster in the primary summary workbook')

    book = load_workbook(BytesIO(contents[ASSAY_WORKBOOK]), data_only=True)
    try:
        lookup = {str(a).strip(): str(b).strip() for a, b in book['EFI-UniProt lookup '].iter_rows(min_row=2, values_only=True) if a}
        assay_sheets = [name for name in book.sheetnames if name.strip() in lookup]
        prototype = book[assay_sheets[0]]
        coordinates = {c.coordinate: c.comment.content.strip() for row in prototype for c in row
                       if c.comment and isinstance(c.value, (float, int)) and c.comment.content.strip().casefold() != 'blank'}
        if len(assay_sheets) != 218 or len(coordinates) != len(roster) or len(set(coordinates.values())) != len(roster):
            raise ValueError('Unexpected source matrix shape in the Huang assay workbook')
        cells = {}
        for name in assay_sheets:
            efi = name.strip()
            readings = {}
            for coordinate, substrate in coordinates.items():
                cell = book[name][coordinate]
                if (not cell.comment or cell.comment.content.strip() != substrate
                        or not isinstance(cell.value, (int, float)) or not isfinite(cell.value)):
                    raise ValueError(f'Unresolved or misaligned source assay cell: {efi}/{coordinate}')
                readings[coordinate] = cell.value
            cells[efi] = readings
    finally:
        book.close()
    return metadata, lookup, coordinates, cells


def verify_frozen(raw_cells, lookup, sequences):
    seen = set()
    counts = Counter()
    with (OUTPUT / 'assay_label_audit.csv').open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream):
            if row['dataset_id'] != 'A02':
                continue
            efi, coordinate = row['source_record'].split('/')
            value = raw_cells[efi][coordinate]
            label = 'detected' if value > CUTOFF else 'not_detected'
            if ((efi, coordinate) in seen or row['source_file'] != ARCHIVE_RAW + ASSAY_WORKBOOK
                    or float(row['measurement']) != value or row['status'] != label
                    or row['sequence_sha256'] != sequences[lookup[efi]]):
                raise ValueError(f'Frozen assay provenance differs from publisher cell {efi}/{coordinate}')
            seen.add((efi, coordinate))
            counts[label] += 1
    if len(seen) != sum(len(sheet) for sheet in raw_cells.values()):
        raise ValueError('The frozen table did not reconcile every official workbook observation')
    return counts


def compare_reported_totals(metadata, lookup, coordinates, cells):
    counts = []
    band = []
    for efi, readings in cells.items():
        accession = lookup[efi]
        identity, screened, published = metadata.get(efi, ('', '', ''))
        if identity and identity != accession:
            raise ValueError(f'Published Huang roster accession differs from the raw workbook for {efi}')
        nominal = sum(v > CUTOFF for v in readings.values())
        lower = sum(v > LOWER for v in readings.values())
        upper = sum(v > UPPER for v in readings.values())
        has_reported_count = screened == 'Y' and isinstance(published, int)
        if screened == 'Y' and not has_reported_count:
            raise ValueError(f'Screened enzyme {efi} lacks a numeric author hit count')
        counts.append({'efi_id': efi, 'uniprot_reference_accession': accession, 'workbook_observations': len(readings),
            'summary_screened_flag': screened, 'summary_reported_hit_count': published,
            'strict_nominal_hits': nominal, 'strict_lower_bound_hits': lower, 'strict_upper_bound_hits': upper,
            'summary_minus_nominal_hits': published - nominal if has_reported_count else '',
            'comparison_scope': 'numeric_summary_count' if has_reported_count else
                'summary_flag_no' if identity else 'no_row_in_summary_roster'})
        for coordinate, value in readings.items():
            if LOWER <= value <= UPPER:
                band.append({'efi_id': efi, 'workbook_cell': coordinate, 'source_substrate_label': coordinates[coordinate],
                             'reported_od650': value, 'strict_nominal_label': int(value > CUTOFF)})
    return counts, band


def main():
    contents, items, sequences = validate_release()
    metadata, lookup, coordinates, cells = read_published_matrices(contents)
    raw_count = verify_frozen(cells, lookup, sequences)
    summary, band = compare_reported_totals(metadata, lookup, coordinates, cells)
    matched_scope = [r for r in summary if r['comparison_scope'] == 'numeric_summary_count']
    differing = [r['efi_id'] for r in matched_scope if r['summary_minus_nominal_hits']]
    metadataless = [r['efi_id'] for r in summary if r['comparison_scope'] != 'numeric_summary_count']
    for item in items:
        pending = item.pop('pending')
        target = ROOT / item['local_path']
        if pending.is_file() and not target.is_file():
            pending.replace(target)
    write_csv(SCREEN_AUDIT, summary)
    write_csv(REVIEW, band)
    write_json(RECEIPT, {'dataset_id': 'A02', 'primary_article': ARTICLE, 'verified_source_files': items,
        'verified_publisher_supplement_count': 3, 'verified_supplement_pdf_pages': 74,
        'source_workbook_observations_checked': sum(raw_count.values()), 'source_assay_sheets_checked': len(cells),
        'source_substrates': len(coordinates), 'frozen_label_counts_exactly_reproduced': dict(raw_count),
        'nominal_operand': 'strict greater than 0.20 OD650', 'published_endpoint_scale': 'OD650 with nominal cutoff 0.20 and reported spread 0.03',
        'lower_cutoff_descriptive_hits': sum(r['strict_lower_bound_hits'] for r in summary),
        'upper_cutoff_descriptive_hits': sum(r['strict_upper_bound_hits'] for r in summary),
        'observations_between_cutoff_bounds_inclusive': len(band),
        'observations_exactly_on_nominal_cutoff': sum(r['reported_od650'] == CUTOFF for r in band),
        'enzymes_with_published_numeric_counts': len(matched_scope), 'enzymes_matching_published_counts': len(matched_scope) - len(differing),
        'efi_ids_with_count_differences': differing, 'efi_ids_without_numeric_authored_summary': metadataless,
        'reported_summary_total_hits_for_numeric_count_enzymes': sum(r['summary_reported_hit_count'] for r in matched_scope),
        'recomputed_total_hits_for_numeric_count_enzymes': sum(r['strict_nominal_hits'] for r in matched_scope),
        'recomputed_total_hits_for_additional_raw_sheets': sum(r['strict_nominal_hits'] for r in summary if r['efi_id'] in metadataless),
        'sequence_evidence_scope': 'Frozen UniProt database reference hashes, linked by the original assay workbook lookup.',
        'assay_metrics_or_historical_labels_rewritten': False,
        'enzyme_hit_count_audit': {'path': SCREEN_AUDIT.relative_to(ROOT).as_posix(), 'sha256': digest(SCREEN_AUDIT)},
        'local_threshold_band_evidence': {'path': REVIEW.relative_to(ROOT).as_posix(), 'sha256': digest(REVIEW)}})
    print(f'A02 verified three original attachments and {sum(raw_count.values())} published workbook cells')


if __name__ == '__main__':
    main()
