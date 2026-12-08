"""Reconcile the publicly indexed Black assay tables with the frozen workbook."""

from collections import Counter, defaultdict
import csv
from html import unescape
from io import BytesIO
import json
import re
from zipfile import ZipFile

from openpyxl import load_workbook

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, write_csv, write_json
from tools.final_resource_nitrilase import BLOBS, WORKBOOK, blob


OUTPUT = ROOT / 'results/final_data_completion'
PROJECTION = OUTPUT / 'source_checks/A04_RSC_indexed_table_projection.json'
MIRROR_DISPLAY = OUTPUT / 'source_checks/A04_independent_display_crosscheck.json'
RECEIPT = OUTPUT / 'a04_rsc_index_reconciliation_receipt.json'
FROZEN_ORDINAL = OUTPUT / 'a04_original_ordinal_readouts.csv'
DISCREPANCIES = OUTPUT / 'a04_rsc_index_discrepancies.csv'
SUPPLIER_ROWS = OUTPUT / 'a04_supplier_indexed_observations.csv'
INDEX_URL = 'https://www.rsc.org/suppdata/cc/c4/c4cc06021k/c4cc06021k1.pdf#page=6'


def indexed_tables():
    projection = json.loads(PROJECTION.read_bytes())
    if projection['source'] != INDEX_URL:
        raise ValueError('A04 indexed supplement source is inconsistent')
    tables = projection['tables']
    if [t['table'] for t in tables] != ['S1a', 'S1b', 'S2']:
        raise ValueError('The indexed A04 assay table set is incomplete')
    for table, width in zip(tables, (13, 8, 5), strict=True):
        if (len(table['column_labels']) != width or len(set(table['column_labels'])) != width
                or len(table['identifiers']) != width
                or [r['substrate_number'] for r in table['rows']] != list(range(1, 39))):
            raise ValueError(f'Unexpected A04 assay roster in {table["table"]}')
        for row in table['rows']:
            if len(row['scores']) != width or any(type(value) is not int or not 0 <= value <= 10 for value in row['scores']):
                raise ValueError(f'Invalid indexed numeric cell in {table["table"]}')
    return tables


def examine_legacy_columns(table_a, table_b):
    with ZipFile(ASSAYS) as archive:
        snapshot = archive.read(WORKBOOK)
    if blob(snapshot) != BLOBS[WORKBOOK]:
        raise ValueError('The A04 legacy workbook differs from its pinned Git blob')
    workbook = load_workbook(BytesIO(snapshot), read_only=True, data_only=True)
    try:
        header, *legacy = workbook['unedited'].values
    finally:
        workbook.close()
    populated_columns = [(position, accession) for position, accession in enumerate(header[3:], 3) if accession]
    if [accession for _, accession in populated_columns] != table_a['identifiers'] + table_b['identifiers']:
        raise ValueError('The ordered primary and legacy A04 UniProt column rosters do not match')
    labels = table_a['column_labels'] + table_b['column_labels']
    mismatch = []
    by_substrate_and_accession = {}
    for legacy_row, left, right in zip(legacy, table_a['rows'], table_b['rows'], strict=True):
        substrate = left['substrate_number']
        if legacy_row[0] != substrate or right['substrate_number'] != substrate:
            raise ValueError('A04 imported source substrate numbering differs between the table sources')
        repeats = defaultdict(list)
        for (position, accession), code, indexed in zip(populated_columns, labels, left['scores'] + right['scores'], strict=True):
            old = legacy_row[position]
            repeats[accession].append(indexed)
            if old != indexed:
                mismatch.append({'comparison': 'raw_column', 'substrate_number': substrate, 'reference_accession': accession,
                    'publisher_column': code, 'legacy_score': '' if old is None else old, 'publisher_index_score': indexed,
                    'kind': 'legacy_blank' if old is None else 'different_numeric_value'})
        by_substrate_and_accession.update({(substrate, accession): max(values) for accession, values in repeats.items()})
    return len(legacy) * len(populated_columns), by_substrate_and_accession, mismatch


def examine_frozen_labels(duplicates_collapsed):
    stats = Counter()
    mismatch = []
    consumed = set()
    with FROZEN_ORDINAL.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            key = int(row['substrate_number']), row['source_accession']
            if key in consumed:
                raise ValueError('The frozen A04 label table contains a repeated assay key')
            consumed.add(key)
            indexed = duplicates_collapsed[key]
            legacy = int(row['ordinal_score'])
            frozen_binary = int(row['published_binary_label'])
            if int(legacy > 0) != frozen_binary:
                raise ValueError('The frozen A04 ordinal value does not generate its archived label')
            stats['frozen_labels_checked'] += 1
            stats['score_matches'] += indexed == legacy
            stats['binary_matches'] += int(indexed > 0) == frozen_binary
            if indexed != legacy:
                mismatch.append({'comparison': 'frozen_duplicate_collapse', 'substrate_number': key[0],
                    'reference_accession': key[1], 'publisher_column': '', 'legacy_score': legacy,
                    'publisher_index_score': indexed,
                    'kind': 'binary_differs' if int(indexed > 0) != frozen_binary else 'binary_agrees'})
    if consumed != set(duplicates_collapsed):
        raise ValueError('The indexed A04 source and frozen roster have unequal coverage')
    return dict(stats), mismatch


def verify_supplier_catalog(identifiers):
    items = []
    for code in identifiers:
        number = code.removeprefix('PRO-NITR')
        path = OUTPUT / 'source_checks' / f'A04_Prozomix_{number}.html'
        pending = path.with_name(f'A04_Prozomix_{number}_complete.part')
        source = path if path.is_file() else pending
        document = source.read_text(encoding='utf-8')
        title = f'PRO-NITR({number}) - Prozomix'
        if f'<title>{title}</title>' not in document or not document.rstrip().endswith('</html>'):
            raise ValueError(f'Incomplete supplier catalogue page for {code}')
        text = ' '.join(unescape(re.sub(r'<[^>]+>', ' ', document)).split())
        gate = 'Primary Sequence On request (Toolkit Customer Only)'
        if gate.casefold() not in text.casefold():
            raise ValueError(f'The supplier sequence disclosure status changed for {code}')
        if source != path:
            source.replace(path)
        items.append({'supplier_product_code': code, 'title': title,
                      'official_link': f'https://prozomix.com/product/pro-nitr{number}/',
                      'local_path': path.relative_to(ROOT).as_posix(), 'bytes': path.stat().st_size, 'sha256': digest(path),
                      'current_page_verified': True, 'primary_sequence_access': 'available to toolkit customers on request',
                      'historical_construct_sequence_verified': False})
    return items


def main():
    table_a, table_b, supplier = indexed_tables()
    total, collapsed, raw_mismatches = examine_legacy_columns(table_a, table_b)
    stats, frozen_mismatches = examine_frozen_labels(collapsed)
    corroboration = json.loads(MIRROR_DISPLAY.read_bytes())
    agreeing_rows = {r['row_number'] for r in corroboration['verified_first_table_rows']
                     if r['table'] == 'S1a' and r['independent_display_agrees']}
    if {r['substrate_number'] for r in frozen_mismatches} - agreeing_rows:
        raise ValueError('A frozen disagreement lacks corroborating evidence in the indexed mirror display')
    supplier_catalog = verify_supplier_catalog(supplier['identifiers'])
    vendor = []
    for row in supplier['rows']:
        for code, supplier_id, value in zip(supplier['column_labels'], supplier['identifiers'], row['scores'], strict=True):
            vendor.append({'source_table': supplier['table'], 'paper_column': code, 'supplier_code': supplier_id,
                           'substrate_number': row['substrate_number'], 'reported_ammonia_mM': value,
                           'sequence_status': 'supplier code only in the source table'})
    write_csv(DISCREPANCIES, raw_mismatches + frozen_mismatches)
    write_csv(SUPPLIER_ROWS, vendor)
    write_json(RECEIPT, {'dataset_id': 'A04', 'publisher_index_url': INDEX_URL, 'publisher_pdf_binary_verified': False,
        'source_scope': 'Numeric table projection from the RSC PDF public text index. The supplement transfer is still outstanding.',
        'publisher_screen_tables': ['S1a', 'S1b', 'S2'], 'publisher_substrate_rows_per_table': 38,
        'raw_uniprot_columns_including_variants': len(table_a['identifiers']) + len(table_b['identifiers']),
        'unique_uniprot_accessions_in_index_tables': len(set(table_a['identifiers'] + table_b['identifiers'])),
        'raw_uniprot_cells_compared': total, 'raw_cells_exactly_match_legacy': total - len(raw_mismatches),
        'raw_cells_with_different_numeric_values': sum(r['kind'] == 'different_numeric_value' for r in raw_mismatches),
        'legacy_blanks_with_indexed_value': sum(r['kind'] == 'legacy_blank' for r in raw_mismatches),
        **stats, 'frozen_binary_difference_rows': stats['frozen_labels_checked'] - stats['binary_matches'],
        'indexed_mirror_corroborates_all_disagreement_rows': True,
        'indexed_mirror_display': {'path': MIRROR_DISPLAY.relative_to(ROOT).as_posix(), 'sha256': digest(MIRROR_DISPLAY),
                                   **corroboration},
        'supplier_identifiers_count': len(supplier['identifiers']), 'supplier_measurement_cells_preserved_locally': len(vendor),
        'verified_current_supplier_product_catalog': supplier_catalog,
        'supplier_independent_sequences_confirmed': 0, 'records_added_to_frozen_benchmark': 0,
        'discrepancies': {'path': DISCREPANCIES.relative_to(ROOT).as_posix(), 'sha256': digest(DISCREPANCIES)},
        'local_index_projection': {'path': PROJECTION.relative_to(ROOT).as_posix(), 'sha256': digest(PROJECTION)},
        'local_supplier_measurements': {'path': SUPPLIER_ROWS.relative_to(ROOT).as_posix(), 'sha256': digest(SUPPLIER_ROWS)}})
    print(f'A04 compared {total} raw cells and {stats["frozen_labels_checked"]} frozen labels')


if __name__ == '__main__':
    main()
