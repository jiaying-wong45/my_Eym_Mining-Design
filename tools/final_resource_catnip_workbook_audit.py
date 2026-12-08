"""Compare CATNIP workbook revisions and validate frozen labels against author source cells."""

from collections import Counter, defaultdict
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
from zipfile import ZipFile

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

from tools.benchmark_data_completion import ASSAYS, AUDIT, ROOT, archive_table, digest, relative, write_csv, write_json
from tools.final_resource_catnip import API, CURRENT, HUB, MIRROR, workbook_evidence


OUTPUT = ROOT / 'results/final_data_completion'
CHECKS = OUTPUT / 'source_checks'
HISTORY = CHECKS / 'A12_hf_history'
RECEIPT = OUTPUT / 'a12_catnip_workbook_crosscheck_receipt.json'
PANE = 'A12_CATNIP_BioCatSet1'
CURRENT_SUBSTRATE = 'raw_data/SI_SubstrateTable_10242024.xlsx'
RAW_REACTIONS = f'{PANE}/raw/SI_ReactionTable_10012024.xlsx'
PROCESSED = f'{PANE}/author_processed/reaction_table.csv'
MATRICES = ('Oxidation', 'Desaturation', 'Demethylation', 'Rearrangement')


def numeric_id(value):
    matched = re.fullmatch(r'(?:Sub |Enzyme )?(\d+)', str(value).strip())
    return int(matched[1]) if matched and int(matched[1]) > 0 else None


def hub_history():
    revisions = json.loads((HISTORY / 'revisions.json').read_bytes())
    catalogues = {}
    for item in revisions:
        revision = item['id']
        path = HISTORY / ('current_tree.json' if revision == CURRENT else f'{revision[:12]}.json')
        files = [entry for entry in json.loads(path.read_bytes()) if entry['type'] == 'file']
        names = [entry['path'] for entry in files]
        if len(names) != len(set(names)):
            raise ValueError(f'Duplicate CATNIP repository asset at {revision}')
        catalogues[revision] = {'title': item['title'], 'official_link': f'{API}{revision}?recursive=true&expand=true',
            'local_path': relative(path), 'sha256': digest(path), 'file_count': len(files),
            'sequence_named_assets': [name for name in names if re.search(r'(?i)(?:enzyme_sequences|\.(?:fa|faa|fasta)$)', name)],
            'substrate_workbooks': [entry for entry in files if entry['path'].startswith('raw_data/SI_SubstrateTable_')]}
    if CURRENT not in catalogues or len(catalogues) != len(revisions):
        raise ValueError('Incomplete CATNIP Hub version history')
    return catalogues


def substrate_assets(archive, catalogues):
    release = json.loads((CHECKS / 'A12_catnip_hub_receipt.json').read_bytes())
    assets = {}
    records = [r for r in release['records'] if r['resource'].startswith('raw_data/SI_SubstrateTable_')]
    for info in records:
        resource = info['resource']
        entry, = [row for row in catalogues[info['revision']]['substrate_workbooks'] if row['path'] == resource]
        if resource == CURRENT_SUBSTRATE:
            content = archive.read(f'{PANE}/raw/{Path(resource).name}')
        else:
            content = (ROOT / info['local_path']).read_bytes()
            received = HISTORY / Path(resource).name
            if received.is_file() and received.read_bytes() != content:
                raise ValueError(f'Historical CATNIP workbook retry differs from the previously verified copy: {resource}')
        if sha256(content).hexdigest() != entry['lfs']['oid'] or len(content) != entry['size']:
            raise ValueError(f'Substrate workbook differs from its published digest: {resource}')
        evidence = {**workbook_evidence(content), 'revision': info['revision'], 'publisher_link': info['official_link'],
                    'mirror_link': f"{MIRROR}/resolve/{info['revision']}/{resource}", 'local_path': info['local_path'],
                    'sha256': entry['lfs']['oid'], 'bytes': len(content)}
        assets[resource] = (evidence, content)
    return assets


def sheet_tables(content):
    book = load_workbook(BytesIO(content), read_only=True, data_only=True, keep_links=False)
    try:
        tables = {}
        for name in ('Summary', 'MORFEUS_PCs'):
            sheet = iter(book[name].values)
            columns = [name or 'split_value (unnamed column)' for name in next(sheet)]
            indices = {}
            for row in sheet:
                if (key := numeric_id(row[0])) is None:
                    continue
                if key in indices:
                    raise ValueError(f'Duplicate substrate {key} in {name}')
                indices[key] = dict(zip(columns, row, strict=True))
            tables[name] = indices
        return tables
    finally:
        book.close()


def source_assays(content, pairs_by_enzyme):
    book = load_workbook(BytesIO(content), read_only=True, data_only=True, keep_links=False)
    observed = defaultdict(list)
    scores = defaultdict(list)
    try:
        table = iter(book['Reaction Table'].values)
        if next(table)[:6] != ('Rxn ID', 'Substrate', 'Enzyme', 'Reaction Type', 'Literature', 'Observed'):
            raise ValueError('The CATNIP reference reaction table has an unexpected schema')
        for row_number, row in enumerate(table, 2):
            rid, substrate, enzyme = map(numeric_id, row[:3])
            if rid is None or substrate not in pairs_by_enzyme.get(enzyme, ()):
                continue
            if row[5] not in {'T', None}:
                raise ValueError(f'Unexpected author observed flag at row {row_number}')
            observed[substrate, enzyme].append({'row': row_number, 'reaction_id': rid, 'class': row[3],
                'observed_flag': row[5], 'literature_flag': row[4]})
        for name in MATRICES:
            matrix = iter(book[name].values)
            columns = {numeric_id(cell): i for i, cell in enumerate(next(matrix)) if i >= 2 and numeric_id(cell)}
            for row_number, row in enumerate(matrix, 2):
                enzyme = numeric_id(row[0])
                for substrate in pairs_by_enzyme.get(enzyme, ()):
                    col = columns.get(substrate)
                    if col is not None and row[col] is not None and row[col] != ' ':
                        if row[col] not in {0, 1, 2, 3, 4}:
                            raise ValueError(f'Invalid source confidence score at {name}:{row_number}/{col + 1}')
                        scores[substrate, enzyme].append({'sheet': name, 'coord': f'{get_column_letter(col + 1)}{row_number}',
                                                           'confidence': row[col]})
    finally:
        book.close()
    return observed, scores


def run():
    revisions = hub_history()
    observations_path = AUDIT / 'observations.jsonl'
    with observations_path.open(encoding='utf-8') as stream:
        frozen = {int(row['source_record']): row for line in stream if (row := json.loads(line))['dataset_id'] == 'A12'}
    with ZipFile(ASSAYS) as archive:
        assets = substrate_assets(archive, revisions)
        raw = archive.read(RAW_REACTIONS)
        processed = archive_table(archive, PROCESSED)
    reference = sheet_tables(assets[CURRENT_SUBSTRATE][1])
    comparisons = []
    changes = []
    for name, (file, content) in assets.items():
        if name == CURRENT_SUBSTRATE:
            continue
        for title, alternative in sheet_tables(content).items():
            current = reference[title]
            common = current.keys() & alternative.keys()
            different = defaultdict(set)
            for substrate in sorted(common):
                for field in current[substrate].keys() & alternative[substrate].keys():
                    if current[substrate][field] != alternative[substrate][field]:
                        different[field].add(substrate)
            comparisons.append({'history_file': name, 'section': title, 'compared_subjects': len(common),
                'missing_in_history': sorted(current.keys() - alternative.keys()),
                'history_only': sorted(alternative.keys() - current.keys()),
                'fields_changed': {field: len(ids) for field, ids in sorted(different.items())}})
            if 'Observed Reaction?' in different:
                for substrate in sorted(different['Observed Reaction?']):
                    changes.append({'workbook': file['local_path'], 'substrate': substrate,
                        'history_flag': alternative[substrate]['Observed Reaction?'],
                        'frozen_workbook_flag': current[substrate]['Observed Reaction?']})

    pairs = defaultdict(set)
    for row in frozen.values():
        pairs[numeric_id(row['enzyme_id'])].add(numeric_id(row['substrate_id']))
    observed, scores = source_assays(raw, pairs)
    rows = []
    for coordinate, row in sorted(frozen.items()):
        key = int(row['substrate_id']), int(row['enzyme_id'])
        source = processed[coordinate - 2]
        if (source['Substrate = 119'], source['Enzyme = 163']) != (row['substrate_id'], row['enzyme_id']):
            raise ValueError(f'Frozen CATNIP row differs from the source pair at {coordinate}')
        worksheet = observed[key]
        evidence = scores[key]
        published = any(entry['observed_flag'] == 'T' for entry in worksheet)
        processed_observed = row['status'] == 'detected'
        rows.append({'experiment_id': row['experiment_id'], 'processed_source_row': coordinate, 'substrate_id': key[0],
            'panel_enzyme_id': key[1], 'frozen_status': row['status'], 'published_pair_rows': len(worksheet),
            'reaction_table_has_observed_flag': published if worksheet else '',
            'source_flag_disagreement': bool(worksheet) and published != processed_observed,
            'published_reaction_rows': json.dumps(worksheet, separators=(',', ':')),
            'published_screen_scores': json.dumps(evidence, separators=(',', ':')),
            'has_no_source_structure': not row.get('substrate_smiles') or row['substrate_smiles'] == 'N/A'})
    crosswalk = OUTPUT / 'a12_catnip_author_workbook_crosswalk.csv'
    write_csv(crosswalk, rows)
    focus = [row for row in rows if row['source_flag_disagreement'] or row['has_no_source_structure']]
    return {'dataset_id': 'A12', 'hub': HUB, 'hub_revisions': revisions, 'hub_history_sha256': digest(HISTORY / 'revisions.json'),
        'substrate_workbooks': [file for file, _ in assets.values()], 'cached_value_comparisons': comparisons,
        'observed_substrate_flag_changes': changes, 'frozen_observations': relative(observations_path),
        'frozen_observations_sha256': digest(observations_path), 'frozen_archive_sha256': digest(ASSAYS),
        'raw_reactions_workbook_member': RAW_REACTIONS, 'raw_reactions_sha256': sha256(raw).hexdigest(),
        'frozen_pair_count': len(rows), 'reaction_workbook_matching_pairs': sum(row['published_pair_rows'] > 0 for row in rows),
        'reaction_workbook_pair_counts': dict(Counter(row['published_pair_rows'] for row in rows)),
        'observed_flag_disagreements': sum(row['source_flag_disagreement'] for row in rows),
        'source_label_and_structure_followups': focus, 'crosswalk': relative(crosswalk), 'crosswalk_sha256': digest(crosswalk),
        'scope': 'Published worksheet flags and confidence scores only. A blank is an unreported flag, '
                 'and a mass-shift class is not evidence of a unique product or an exact construct sequence.',
        'frozen_observations_modified': False}


if __name__ == '__main__':
    report = run()
    write_json(RECEIPT, report)
    print(json.dumps({key: report[key] for key in ('frozen_pair_count', 'reaction_workbook_matching_pairs',
                     'observed_flag_disagreements', 'observed_substrate_flag_changes', 'crosswalk')}, indent=2))
