"""Match A12 assay IDs to the released enzyme workbook and audit sequence sources."""

from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
import re
from zipfile import ZipFile

from tools.benchmark_data_completion import OUTPUT as PREVIOUS, ROOT, digest, read_csv, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCES = OUTPUT / 'source_checks'
RECEIPT = SOURCES / 'A12_catnip_construct_source_audit.json'
CATNIP = 'https://api.github.com/repos/gomesgroup/catnip'
PROBES = {
    'A12_sequences_backend_history': f'{CATNIP}/commits?path=catnip%2Fbackend%2Fenzyme_sequences.csv&per_page=10',
    'A12_aligned_fasta_history': f'{CATNIP}/commits?path=catnip%2Fworker%2FDataInput%2FEnzyme_Sequences.fasta&per_page=10',
    'A12_author_release_list': f'{CATNIP}/releases',
    'A12_author_branches': f'{CATNIP}/branches?per_page=100',
}
AUTHOR_FILES = ('catnip/backend/enzyme_sequences.csv', 'catnip/worker/DataInput/Enzyme_Sequences.fasta')
SEQUENCE_CELL = re.compile(r'[ACDEFGHIKLMNPQRSTVWYXBZOU]{50,}')


def checked_workbook():
    from openpyxl import load_workbook

    hub = json.loads((SOURCES / 'A12_catnip_hub_receipt.json').read_bytes())
    resource, = [item for item in hub['records'] if item['resource'].endswith('SI_EnzymeTable_10012024.xlsx')]
    path, member = resource['local_path'].split('#', 1)
    with ZipFile(ROOT / path) as bundle:
        contents = bundle.read(member)
    if sha256(contents).hexdigest() != resource['sha256'] or len(contents) != resource['bytes']:
        raise ValueError('Enzyme workbook is inconsistent with the verified release')
    return load_workbook(BytesIO(contents), read_only=True, data_only=True), resource


def main():
    workbook, resource = checked_workbook()
    by_id, sheet_audit = {}, {}
    try:
        for sheet in workbook:
            cells = sheet.values
            header = next(cells)
            sheet_audit[sheet.title] = {'rows': sheet.max_row, 'columns': sheet.max_column, 'long_sequence_like_cells': 0}
            panel = sheet.title == 'Enzyme Table'
            if panel and header[:3] != ('Enzyme ID', 'Repository', 'Accession ID'):
                raise ValueError('CATNIP enzyme table identifiers have an unexpected schema')
            for row_number, row in enumerate(cells, start=2):
                sheet_audit[sheet.title]['long_sequence_like_cells'] += sum(
                    bool(SEQUENCE_CELL.fullmatch(''.join(value.split())))
                    for value in row if isinstance(value, str) and len(value) >= 50)
                if not panel or not isinstance(row[0], int):
                    continue
                key, repository, accession = row[:3]
                if str(key) in by_id or not repository:
                    raise ValueError('Published panel has an ambiguous enzyme ID or missing repository')
                by_id[str(key)] = {'panel_row': row_number, 'repository': repository, 'listed_accession': accession or ''}
    finally:
        workbook.close()
    if any(entry['long_sequence_like_cells'] for entry in sheet_audit.values()):
        raise ValueError('Review newly found sequence-like workbook cells before merging evidence')
    gaps = [row for row in read_csv(PREVIOUS / 'unresolved_sequences.csv') if row['dataset_id'] == 'A12']
    groups, seen = [], set()
    repositories = Counter()
    for gap in gaps:
        identifier = gap['id']
        panel = by_id[identifier]
        if identifier in seen or (gap['related_id'] and str(panel['listed_accession']) != gap['related_id']):
            raise ValueError(f'CATNIP published identifier differs from archived assay identity: {identifier}')
        seen.add(identifier)
        repositories[panel['repository']] += 1
        groups.append({'enzyme_id': identifier, 'assay_rows': int(gap['assay_rows']), **panel,
                       'exact_assayed_construct_recovered': False})
    if not groups:
        raise ValueError('CATNIP assay scope is empty')
    history = []
    for code, url in PROBES.items():
        path = SOURCES / f'{code}.json'
        payload = json.loads(path.read_bytes())
        names = [entry['name'] for entry in payload] if code == 'A12_author_branches' else []
        if (names != ['main'] if code == 'A12_author_branches' else payload != []):
            raise ValueError('An additional public source appeared and must be inspected')
        history.append({'url': url, 'entries': len(payload), 'branches': names,
                        'local_path': path.relative_to(ROOT).as_posix(), 'sha256': digest(path)})
    tree = json.loads((SOURCES / 'A12_catnip_git_tree.json').read_bytes())
    if tree.get('truncated'):
        raise ValueError('Archived CATNIP author Git tree is incomplete')
    paths = {entry['path'] for entry in tree['tree']}
    transfers = []
    for name in AUTHOR_FILES:
        probe = SOURCES / f"A12_{name.rsplit('/', 1)[-1]}.probe"
        headers = probe.with_suffix('.probe.headers')
        responses = re.findall(r'^HTTP/\S+ ([0-9]{3})', headers.read_text(encoding='latin-1'), re.MULTILINE)
        if name in paths or responses[-1:] != ['404'] or probe.read_bytes().strip() != b'404: Not Found':
            raise ValueError(f'CATNIP sequence source transfer needs review: {name}')
        transfers.append({'resource': name, 'official_link': f"https://raw.githubusercontent.com/gomesgroup/catnip/{tree['sha']}/{name}",
                          'http_status': 404, 'error_response_bytes': probe.stat().st_size, 'downloaded': False,
                          'response_headers_sha256': digest(headers)})
    table_path = OUTPUT / 'a12_assay_construct_source_mapping.csv'
    write_csv(table_path, groups)
    write_json(RECEIPT, {'dataset_id': 'A12', 'original_workbook': resource['local_path'],
        'workbook_public_url': resource['official_link'], 'workbook_sha256': resource['sha256'],
        'sheet_audit': sheet_audit, 'unique_panel_ids': len(by_id),
        'unresolved_ids_with_exact_panel_row': len(groups), 'assay_rows_with_identity_evidence': sum(r['assay_rows'] for r in groups),
        'panel_repositories': dict(repositories), 'exact_constructs_recovered': 0, 'source_repository_probes': history,
        'author_sequence_asset_transfers': transfers,
        'crosswalk_path': table_path.relative_to(ROOT).as_posix(), 'crosswalk_sha256': digest(table_path),
        'outcome': 'Author workbook establishes the source panel ID. The construct sequence is still unverified.'})


if __name__ == '__main__':
    main()
