"""Verify the original A03 curator assets and independently reconcile its assay matrix."""

import base64
from collections import Counter
import csv
from hashlib import sha1, sha256
from io import BytesIO, StringIO
import json
from math import isclose, isfinite, log
from pathlib import PurePosixPath
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE_CHECKS = OUTPUT / 'source_checks'
CACHE = SOURCE_CHECKS / 'A03_goldman_release'
RECEIPT = OUTPUT / 'a03_curator_release_receipt.json'
CROSSWALK = OUTPUT / 'a03_curator_assay_crosswalk.csv'
DOI = 'https://doi.org/10.1021/acscatal.0c01895'
GIT = 'https://api.github.com/repos/samgoldman97/enzyme-datasets/git/blobs/'
SOURCE_OBJECTS = {
    'parser': ('bin/reformat_aminotransferases.py', '5bef9b200485bc944029f0a0b3ef0e847926e859', None),
    'download_code': ('bin/download_utils.py', '03d40d599fbf2d7b3253e503220c09c361d589fe', None),
    'worksheet': ('data/raw/aminotransferase/aminotransferase_data.xlsx', 'f33f27939cf0b25602213571ab3a820d569348a7',
                  'raw/aminotransferase_data.xlsx'),
    'sequence_lookup': ('data/raw/aminotransferase/aminotransferase_sequence_file.txt',
                        'adda18bd0b1f61714a819bb5af955834d6636ada', 'raw/aminotransferase_sequence_file.txt'),
    'regression': ('data/processed/aminotransferase.csv', 'a959e3a1ab67601b155480729bad77e178491222',
                   'goldman_processed/aminotransferase.csv'),
    'binary': ('data/processed/aminotransferase_binary.csv', 'dfe70c91a9d3aaa9fb0877784ce1470e06024cf9',
               'goldman_processed/aminotransferase_binary.csv'),
}


def verify_source_objects():
    CACHE.mkdir(parents=True, exist_ok=True)
    storage = {}
    evidence = []
    git_tree = json.loads((SOURCE_CHECKS / 'Goldman_author_git_tree.json').read_bytes())
    indexed = {item['path']: item for item in git_tree['tree']}
    with ZipFile(ASSAYS) as historical:
        for label, (source_path, git_sha, frozen_path) in SOURCE_OBJECTS.items():
            target = CACHE / PurePosixPath(source_path).name
            response = SOURCE_CHECKS / f'A03_goldman_{label}.blob.json.part'
            if target.is_file():
                payload = target.read_bytes()
            else:
                document = json.loads(response.read_bytes())
                if document['encoding'] != 'base64' or document['sha'] != git_sha:
                    raise ValueError(f'Invalid Git response for A03 {source_path}')
                payload = base64.b64decode(document['content'])
            if (sha1(f'blob {len(payload)}\0'.encode('ascii') + payload).hexdigest() != git_sha
                    or indexed[source_path]['sha'] != git_sha or indexed[source_path]['size'] != len(payload)):
                raise ValueError(f'Git object identity mismatch for A03 {source_path}')
            member = 'A03_Aminotransferase/' + frozen_path if frozen_path else ''
            if member and historical.read(member) != payload:
                raise ValueError(f'A03 archived member differs from the fixed curator release: {member}')
            if not target.is_file():
                target.write_bytes(payload)
            storage[label] = payload
            evidence.append({'label': label, 'curator_path': source_path, 'official_link': GIT + git_sha,
                'local_path': target.relative_to(ROOT).as_posix(), 'git_blob_sha1': git_sha, 'bytes': len(payload),
                'sha256': sha256(payload).hexdigest(), 'frozen_member_matched_byte_for_byte': member})
    return storage, evidence


def indexed_curator_values(payload):
    rows = list(csv.DictReader(StringIO(payload.decode('utf-8-sig'))))
    by_pair = {(row['SEQ'], row['SUBSTRATES']): (index, float(row['LogSpActivity']))
               for index, row in enumerate(rows, 2)}
    if len(rows) != len(by_pair):
        raise ValueError('A03 processed table contains repeated sequence and substrate pairs')
    return by_pair


def reconcile_curator_matrix(files):
    from openpyxl import load_workbook
    from openpyxl.utils import get_column_letter

    with ZipFile(BytesIO(files['worksheet'])) as archive:
        if archive.testzip() is not None:
            raise ValueError('The A03 curator workbook failed its ZIP CRC check')
    workbook = load_workbook(BytesIO(files['worksheet']), read_only=True, data_only=True)
    try:
        if workbook.sheetnames != ['Sheet1']:
            raise ValueError('Unexpected tabs in the fixed A03 curator workbook')
        names, headers, *matrix = workbook['Sheet1'].values
    finally:
        workbook.close()
    sequence_rows = list(csv.DictReader(StringIO(files['sequence_lookup'].decode('utf-8-sig')), delimiter='\t'))
    lookup = {row['Entry']: row for row in sequence_rows}
    if len(sequence_rows) != len(lookup):
        raise ValueError('Duplicate accession in the curator sequence lookup table')
    continuous = indexed_curator_values(files['regression'])
    binary = indexed_curator_values(files['binary'])
    seen = set()
    result = []
    for index, row in enumerate(matrix, 3):
        if not isinstance(row[1], str):
            continue
        accession = row[1].strip()
        record = lookup[accession]
        sequence = record['Sequence']
        recorded_length = record['Length'].strip()
        if not sequence or (recorded_length and len(sequence) != int(recorded_length)):
            raise ValueError(f'Curator sequence length does not match the lookup table for {accession}')
        for column, (substrate_name, substrate, value) in enumerate(zip(names[2:], headers[2:], row[2:], strict=True), 3):
            if not isinstance(value, (int, float)) or not isfinite(value) or value < 0:
                raise ValueError('Unexpected raw specific-activity value in the A03 curator workbook')
            key = sequence, substrate
            if key in seen:
                raise ValueError('Unexpected repeated assay pair in the A03 curator workbook')
            seen.add(key)
            expected_log = log(value + 0.001)
            expected_label = int(expected_log >= log(0.01))
            regression_row, stored_log = continuous[key]
            binary_row, stored_label = binary[key]
            if not isclose(expected_log, stored_log, rel_tol=0, abs_tol=1e-12) or expected_label != stored_label:
                raise ValueError(f'A03 workbook values differ from curator CSV at {accession}/{substrate_name}')
            result.append({'workbook_cell': f'{get_column_letter(column)}{index}', 'protein_label': row[0],
                'reference_accession': accession, 'reference_sequence_length': len(sequence),
                'curator_reported_reference_sequence_length': recorded_length,
                'reference_sequence_sha256': sha256(sequence.encode('ascii')).hexdigest(),
                'substrate_name_in_table': substrate_name, 'substrate_smiles_in_table': substrate,
                'curator_raw_specific_activity': value, 'curator_log_specific_activity': stored_log,
                'curator_binary_label': expected_label, 'regression_csv_row': regression_row, 'binary_csv_row': binary_row})
    if seen != set(continuous) or seen != set(binary) or set(lookup) != {row['reference_accession'] for row in result}:
        raise ValueError('A03 matrix coverage is inconsistent between workbook, lookup and released CSVs')
    return result


def verify_inactive_reference(crosswalk):
    accession = 'A0A2X4NP25'
    uniparc_id = 'UPI0005A73627'
    version = 5
    base = 'https://rest.uniprot.org/'
    endpoints = {
        'uniprot': (base + f'uniprotkb/{accession}.json', 'json'),
        'uniparc': (base + f'uniparc/search?query=accession%3A{accession}&format=json', 'json'),
        'unisave': (base + f'unisave/{accession}?format=json', 'json'),
        'uniparc_id': (base + f'uniparc/{uniparc_id}.json', 'json'),
        'unisave_fasta': (base + f'unisave/{accession}?format=fasta&versions={version}', 'fasta'),
    }
    records, artifacts, transfers = {}, [], []
    for key, (url, extension) in endpoints.items():
        path = SOURCE_CHECKS / f'A03_reference_{key}.{extension}'
        pending = path.with_suffix('.part')
        source = pending if pending.is_file() else path
        content = source.read_bytes()
        records[key] = json.loads(content) if extension == 'json' else content.decode('ascii')
        artifacts.append({'label': key, 'official_link': url, 'local_path': path.relative_to(ROOT).as_posix(),
                          'bytes': len(content), 'sha256': sha256(content).hexdigest()})
        if source == pending:
            transfers.append((pending, path))
    inactive = records['uniprot']
    history, = [item for item in records['unisave']['results'] if item['entryVersion'] == version]
    archived = records['uniparc_id']
    archive_sequence = archived['sequence']['value']
    fasta_header, *fasta_lines = records['unisave_fasta'].splitlines()
    sequence_hash = sha256(archive_sequence.encode('ascii')).hexdigest()
    reference_rows = [r for r in crosswalk if r['reference_accession'] == accession]
    if (inactive['primaryAccession'] != accession or inactive['entryType'] != 'Inactive'
            or inactive['extraAttributes']['uniParcId'] != uniparc_id or records['uniparc']['results']
            or archived['uniParcId'] != uniparc_id or history['accession'] != accession
            or accession not in fasta_header or ''.join(fasta_lines) != archive_sequence
            or archived['sequence']['length'] != len(archive_sequence)
            or {r['reference_sequence_sha256'] for r in reference_rows} != {sequence_hash}):
        raise ValueError('A03 inactive reference evidence does not match the frozen sequence')
    for source, path in transfers:
        source.replace(path)
    return {'inactive_accession': accession, 'inactive_reason': inactive['inactiveReason'],
            'uniparc_id': uniparc_id, 'unisave_entry_version': history['entryVersion'],
            'unisave_sequence_version': history['sequenceVersion'], 'sequence_length': len(archive_sequence),
            'sequence_sha256': sequence_hash, 'observations_using_reference': len(reference_rows),
            'uniparc_and_unisave_exactly_match_frozen_curator_reference': True,
            'exact_assay_construct_confirmed': False, 'validated_records': artifacts}


def main():
    files, evidence = verify_source_objects()
    rows = reconcile_curator_matrix(files)
    archived_reference = verify_inactive_reference(rows)
    write_csv(CROSSWALK, rows)
    counts = Counter(row['curator_binary_label'] for row in rows)
    if sum(counts.values()) != 450:
        raise ValueError('Unexpected number of verified A03 assay observations')
    write_json(RECEIPT, {'dataset_id': 'A03', 'original_article': DOI, 'fixed_curator_git_objects': evidence,
        'workbook_observations_reconciled': len(rows), 'sequence_reference_accessions': len({r['reference_accession'] for r in rows}),
        'accessions_without_curator_length_field': sorted({r['reference_accession'] for r in rows
                                                          if not r['curator_reported_reference_sequence_length']}),
        'distinct_substrates': len({r['substrate_smiles_in_table'] for r in rows}), 'binary_class_counts': dict(counts),
        'positive_values_below_curator_cutoff': sum(not r['curator_binary_label'] and r['curator_raw_specific_activity'] > 0 for r in rows),
        'zero_values_in_curator_workbook': sum(r['curator_raw_specific_activity'] == 0 for r in rows),
        'regression_transform': 'natural log(raw specific activity + 0.001)',
        'binary_rule': 'natural log(raw specific activity + 0.001) >= natural log(0.01)',
        'maximum_absolute_round_trip_log_tolerance': 1e-12,
        'sequence_identity_scope': 'Database reference sequences obtained by curator UniProt and UniParc lookup. Tested full construct identities are unverified.',
        'inactive_reference_provenance': archived_reference,
        'raw_value_scope': 'Curator workbook extracted from the study supplement. Original publisher PDF not verified; zero indicates a worksheet value.',
        'frozen_observations_modified': False, 'model_evaluation_run': False,
        'crosswalk_path': CROSSWALK.relative_to(ROOT).as_posix(), 'crosswalk_sha256': digest(CROSSWALK)})
    print(f'A03 verified {len(evidence)} curator Git objects and {len(rows)} distinct workbook observations')


if __name__ == '__main__':
    main()
