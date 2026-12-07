"""Recover the original A04 ordinal observations without changing its benchmark labels."""

import base64
from collections import Counter, defaultdict
import csv
from hashlib import sha1, sha256
from io import BytesIO, StringIO
import json
from urllib.parse import urlencode
from zipfile import ZipFile

from openpyxl import load_workbook

from tools.benchmark_data_completion import ASSAYS, OUTPUT as BASELINE, ROOT, digest, write_csv, write_json


GOLDMAN_BLOBS = 'https://api.github.com/repos/samgoldman97/enzyme-datasets/git/blobs/'
UNI = 'https://rest.uniprot.org/'
WORKBOOK = 'A04_Nitrilase/raw/nitrilase_data.xlsx'
BINARY = 'A04_Nitrilase/goldman_processed/nitrilase_binary.csv'
DRAWING = 'A04_Nitrilase/raw/nitrilase.cdxml'
BLOBS = {WORKBOOK: '986bfa640aa833586d8f876bd5598c3429564854',
         BINARY: '6c9da7d3c556a21ff92c8c8ab5571b54c028a44e',
         DRAWING: '2fb54303dfef319a8a73fc5ed9036e050c5113d4'}
REFORMATTER = '34922289890f4e4825d3b2136a180f9ef041f3a1'
PAPER = 'https://doi.org/10.1039/C4CC06021K'


def blob(content):
    return sha1(f'blob {len(content)}\0'.encode('ascii') + content).hexdigest()


def sequence_digest(sequence):
    if not sequence or not sequence.isascii() or not sequence.isalpha() or not sequence.isupper():
        raise ValueError('A04 sequence is empty or malformed')
    return sha256(sequence.encode('ascii')).hexdigest()


def source_asset(path, link):
    return {'local_path': path.relative_to(ROOT).as_posix(), 'official_link': link, 'bytes': path.stat().st_size,
            'sha256': digest(path)}


def resolve_accessions(sources):
    current = sources / 'A04_uniprot_accession_reference.tsv'
    references, assets = {}, []
    with current.open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            accession, sequence = row['Entry'], row['Sequence']
            archive, version = '', row['Sequence version']
            reference_url = f'{UNI}uniprotkb/{accession}.json'
            if not sequence:
                inactive = sources / f'A04_inactive_{accession}.json'
                archived = sources / f'A04_uniparc_{accession}.json'
                inactive_event, record = json.loads(inactive.read_bytes()), json.loads(archived.read_bytes())
                archive, sequence = record['uniParcId'], record['sequence']['value']
                if (inactive_event['primaryAccession'] != accession or inactive_event['entryType'] != 'Inactive'
                        or inactive_event['extraAttributes']['uniParcId'] != archive):
                    raise ValueError(f'A04 historical UniParc mapping is inconsistent: {accession}')
                xref, = [item for item in record['uniParcCrossReferences']
                         if item['id'] == accession and item['database'].startswith('UniProtKB/')]
                if xref['active']:
                    raise ValueError(f'A04 historical reference was expected to be inactive: {accession}')
                version = xref['versionI']
                assets.append(source_asset(inactive, reference_url))
                reference_url = f'{UNI}uniparc/{archive}.json'
                assets.append(source_asset(archived, reference_url))
            if accession in references or not version:
                raise ValueError(f'A04 duplicate or unversioned reference: {accession}')
            references[accession] = {'source_accession': accession, 'sequence_version': int(version), 'uniparc': archive,
                                     'sequence_sha256': sequence_digest(sequence), 'sequence_reference': reference_url}
    if len({r['sequence_sha256'] for r in references.values()}) != len(references):
        raise ValueError('A04 accessions do not map uniquely to sequences')
    query = urlencode({'query': '(' + ' OR '.join(f'accession:{a}' for a in sorted(references)) + ')',
                       'fields': 'accession,id,organism_id,sequence,sequence_version', 'format': 'tsv', 'size': '500'})
    assets.insert(0, source_asset(current, UNI + 'uniprotkb/search?' + query))
    return references, assets


def workbook_observations(raw, refs):
    book = load_workbook(BytesIO(raw), read_only=True, data_only=True)
    try:
        raw_header, *raw_rows = book['unedited'].values
        source_header, *collapsed = book['max_duplicates'].values
    finally:
        book.close()
    matching_columns = defaultdict(list)
    for index, accession in enumerate(raw_header[3:], start=3):
        if accession:
            matching_columns[accession].append(index)
    if refs.keys() != matching_columns.keys() or set(source_header[3:]) != refs.keys():
        raise ValueError('A04 source accession roster differs from the confirmed reference records')
    originals = {row[0]: row for row in raw_rows}
    measurements = {}
    for line, row in enumerate(collapsed, start=2):
        number, name, smiles, *scores = row
        original = originals[number]
        if tuple(original[:3]) != (number, name, smiles):
            raise ValueError('A04 substrate table differs between full and reduced views')
        for accession, score in zip(source_header[3:], scores, strict=True):
            source_values = [original[index] for index in matching_columns[accession]]
            present = [value for value in source_values if value is not None]
            if (not isinstance(score, int) or not 0 <= score <= 10 or not present
                    or any(not isinstance(value, int) or not 0 <= value <= 10 for value in present)):
                raise ValueError(f'A04 source readout is outside its documented ordinal scale: {number}, {accession}')
            maximum = max(present)
            sheet_status = ('matches_available_source_maximum' if score == maximum else 'source_sheets_disagree')
            ref = refs[accession]
            key = ref['sequence_sha256'], smiles
            if key in measurements:
                raise ValueError('A04 original source key is duplicated')
            measurements[key] = {**ref, 'substrate_number': number, 'substrate_name': name, 'source_smiles': smiles,
                                 'source_sheet': 'max_duplicates', 'source_worksheet_row': line, 'ordinal_score': score,
                                 'unedited_ordinal_scores': '|'.join('' if value is None else str(value) for value in source_values),
                                 'unedited_observed_max': maximum, 'source_sheet_agreement': sheet_status,
                                 'raw_accession_columns': len(source_values), 'source_workbook': WORKBOOK}
    return measurements, sorted(key for key, columns in matching_columns.items() if len(columns) > 1)


def reconcile_ordinal_readouts(output):
    sources = output / 'source_checks'
    script_path = sources / 'A04_goldman_reformat_blob.json'
    if not script_path.is_file():
        return {}
    script = json.loads(script_path.read_bytes())
    if script['sha'] != REFORMATTER or blob(base64.b64decode(script['content'])) != REFORMATTER:
        raise ValueError('A04 author processing script fails Git object validation')
    with ZipFile(ASSAYS) as archive:
        assets = {member: archive.read(member) for member in BLOBS}
    if any(blob(content) != BLOBS[member] for member, content in assets.items()):
        raise ValueError('A04 cached workbooks or processed table differ from the author Git revision')
    refs, resource_files = resolve_accessions(sources)
    measured, duplicate_columns = workbook_observations(assets[WORKBOOK], refs)
    observed = {}
    for row in csv.DictReader(StringIO(assets[BINARY].decode('utf-8-sig'))):
        key = sequence_digest(row['SEQ']), row['SUBSTRATES']
        if key in observed:
            raise ValueError('A04 released binary observation is duplicated')
        observed[key] = int(row['Conversion'])
    if measured.keys() != observed.keys() or any(int(r['ordinal_score'] > 0) != observed[key] for key, r in measured.items()):
        raise ValueError('A04 source ordinal matrix does not reproduce the published binary values')
    output_rows = []
    with (BASELINE / 'standardized_assays.csv').open(encoding='utf-8', newline='') as file:
        for row in csv.DictReader(file):
            if row['dataset_id'] != 'A04':
                continue
            key = row['sequence_sha256'], row['substrate_id']
            binary = observed.pop(key)
            if int(row['raw_label']) != binary:
                raise ValueError('A04 frozen binary label disagrees with the released numeric label')
            output_rows.append({'dataset_id': 'A04', 'experiment_id': row['experiment_id'], **measured[key],
                                'published_binary_label': binary, 'source_label_status': row['status']})
    if observed:
        raise ValueError('A04 verified source observations are absent from the frozen benchmark')
    target = output / 'a04_original_ordinal_readouts.csv'
    write_csv(target, output_rows)
    result = {'official_paper': PAPER, 'frozen_rows_reconciled': len(output_rows), 'source_accessions': len(refs),
              'source_substrates': len({item['substrate_number'] for item in output_rows}),
              'archived_uniparc_references': sum(bool(ref['uniparc']) for ref in refs.values()),
              'repeated_accessions_audited_against_unedited_columns': duplicate_columns,
              'author_sheet_maximum_disagreement_rows': sum(item['source_sheet_agreement'] == 'source_sheets_disagree'
                                                         for item in output_rows),
              'ordinal_score_counts': dict(sorted(Counter(item['ordinal_score'] for item in output_rows).items())),
              'binary_threshold_strict_gt': 0, 'published_screen_total_enzymes': 23,
              'label_values_changed': False, 'original_asset_records': [
                  {'member': member, 'git_blob': BLOBS[member], 'sha256': sha256(content).hexdigest(), 'bytes': len(content),
                   'official_link': GOLDMAN_BLOBS + BLOBS[member]} for member, content in assets.items()],
              'verified_independent_resources': [source_asset(script_path, GOLDMAN_BLOBS + REFORMATTER), *resource_files],
              'artifact': target.name, 'artifact_sha256': digest(target)}
    write_json(output / 'a04_ordinal_reconciliation_receipt.json', result)
    return result
