"""Verify the official OrganiZymeDB export and the frozen B03 assay evidence."""

from collections import Counter
import csv
from hashlib import sha256
from io import TextIOWrapper
import json
import re
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, read_csv, relative, write_csv, write_json
from tools.phase3_assay_labels import sequence_record


BASE_URL = 'https://organizymedb.org'
OUT = ROOT / 'results/final_data_completion'
SOURCE = OUT / 'source_checks'
RECEIPT = SOURCE / 'B03_official_release_receipt.json'
MEMBER = 'B03_OrganiZymeDB/measurements.csv'
EXPORT = 'B03_full_measurements.csv'
STATS = 'B03_official_stats.json'
SIDES = {'substrate': 'substrates', 'product': 'products'}
POLYMER_OR_MIXTURE = {
    'Pullulan': {'catalog_identifier': '232-945-1', 'identifier_type': 'EINECS', 'cas_number': '9057-02-7',
                 'reason': 'polymer with variable repeat count',
                 'reference': 'https://www.fao.org/4/i2358e/i2358e00.pdf#page=98'},
    'Olive oil': {'catalog_identifier': '8001-25-0', 'identifier_type': 'CAS', 'cas_number': '8001-25-0',
                  'reason': 'mixture with varying triglyceride composition',
                  'reference': 'https://echa.europa.eu/substance-information/-/substanceinfo/100.029.342'},
}


def present(value):
    return value is not None and value.strip().casefold() not in {'', 'nan'}


def sequence_evidence(annotation):
    label = annotation.strip().casefold()
    if label.startswith('inferred'):
        return 'inferred_by_database'
    if 'accession number' in label and label.startswith('explicit'):
        return 'publication_provided_accession'
    if re.fullmatch(r'explicit\s*-\s*provided', label):
        return 'database_marks_sequence_explicitly_provided'
    if label.startswith('explicit'):
        return 'database_marks_explicit_with_additional_notes'
    return 'unclassified'


def measurements(stream):
    reader = csv.DictReader(stream)
    required = {'measurement_id', 'property', 'measured_value', 'sequence', 'sequence_annotation', 'doi',
                'mutation', *SIDES.values(), *(f'{side}_smiles' for side in SIDES)}
    if not required.issubset(reader.fieldnames or ()):
        raise ValueError('OrganiZymeDB source table has an unexpected schema')
    rows = {}
    for row in reader:
        identifier = row['measurement_id']
        if None in row or None in row.values() or not identifier.isdecimal() or identifier in rows:
            raise ValueError(f'Invalid or repeated OrganiZymeDB measurement: {identifier!r}')
        rows[identifier] = row
    return rows


def official_compounds(source, expected):
    result, files, seen_ids = {}, [], set()
    page_size = 200
    total_pages = (expected + page_size - 1) // page_size
    for page in range(1, total_pages + 1):
        name = f'B03_official_compounds_page{page}.json'
        payload = json.loads((source / name).read_bytes())
        pagination = {'page': page, 'per_page': page_size, 'total': expected, 'total_pages': total_pages}
        entries = payload['data']
        if payload['pagination'] != pagination or len(entries) != min(page_size, expected - (page - 1) * page_size):
            raise ValueError(f'OrganiZymeDB compound API page {page} is incomplete')
        for row in entries:
            identifier = row['substrate_product_id']
            name_key = row['name']
            if identifier in seen_ids or name_key in result:
                raise ValueError(f'Repeated compound record: {identifier}')
            seen_ids.add(identifier)
            result[name_key] = row
        files.append((name, f'{BASE_URL}/api/compounds?per_page={page_size}&page={page}',
                      f'API page {page}/{total_pages} with {len(entries)} unique records'))
    return result, files


def audit_frozen_rows(frozen_assays, source_rows, compounds):
    coverage, chemistry, materials, seen = Counter(), Counter(), Counter(), set()
    evidence_rows = []
    for assay in frozen_assays:
        if assay['dataset_id'] != 'B03':
            continue
        identifier = assay['source_record']
        raw = source_rows[identifier]
        _, sequence_hash = sequence_record(raw['sequence'])
        if (identifier in seen or assay['source_file'] != MEMBER or assay['assay_id'] != raw['property']
                or (sequence_hash or '') != assay['sequence_sha256'] or assay['raw_label'] != raw['measured_value']
                or assay['mutation'] != raw['mutation'] or not raw['property'].startswith('Activity -')):
            raise ValueError(f'Frozen B03 row differs from the verified source: {identifier}')
        seen.add(identifier)
        label = sequence_evidence(raw['sequence_annotation']) if sequence_hash else 'sequence_missing_or_invalid'
        coverage[label] += 1
        evidence_rows.append({'measurement_id': identifier, 'experiment_id': assay['experiment_id'],
                              'sequence_sha256': sequence_hash, 'sequence_evidence': label,
                              'source_annotation': raw['sequence_annotation'], 'doi': raw['doi']})
        for side, names in SIDES.items():
            if present(raw[f'{side}_smiles']):
                continue
            tokens = raw[names].split(' | ') if present(raw[names]) else []
            entries = [compounds.get(name) for name in tokens]
            chemistry[side, 'source_smiles_missing'] += 1
            if not tokens or any(not entry for entry in entries):
                chemistry[side, 'no_exact_compound_entry_for_all_names'] += 1
                continue
            if all(present(entry['smiles']) for entry in entries):
                chemistry[side, 'all_names_have_catalog_smiles'] += 1
            elif any(present(entry['smiles']) for entry in entries):
                chemistry[side, 'some_names_have_catalog_smiles'] += 1
            elif all(any(present(entry[field]) for field in ('cas_number', 'pubchem_id')) for entry in entries):
                chemistry[side, 'catalog_identifiers_only'] += 1
            else:
                chemistry[side, 'catalog_identity_without_machine_readable_structure'] += 1
            if side == 'substrate' and len(tokens) == 1 and tokens[0] in POLYMER_OR_MIXTURE:
                material, = tokens
                if entries[0]['cas_number'] != POLYMER_OR_MIXTURE[material]['catalog_identifier']:
                    raise ValueError(f'{material} identifier changed in the compound catalog')
                materials[material] += 1
    chemistry_by_side = {side: {key: count for (role, key), count in chemistry.items() if role == side} for side in SIDES}
    return evidence_rows, dict(coverage), chemistry_by_side, materials


def main():
    path = SOURCE / EXPORT
    with path.open(encoding='utf-8-sig', newline='') as stream:
        published = measurements(stream)
    stats = json.loads((SOURCE / STATS).read_bytes())
    with ZipFile(ASSAYS) as archive:
        with archive.open(MEMBER) as stream:
            frozen = measurements(TextIOWrapper(stream, encoding='utf-8-sig', newline=''))
        with archive.open(MEMBER) as stream:
            archived_member_hash = sha256(stream.read()).hexdigest()
    if published != frozen or len(published) != stats['measurements']:
        raise ValueError('Official export differs from archived measurements or the API total')
    compounds, files = official_compounds(SOURCE, stats['compounds'])
    frozen_assay_path = OUT / 'assay_label_audit.csv'
    with frozen_assay_path.open(encoding='utf-8', newline='') as stream:
        rows, evidence, chemistry, materials = audit_frozen_rows(csv.DictReader(stream), published, compounds)
    if not rows:
        raise ValueError('Frozen B03 scope is empty')
    records = OUT / 'b03_frozen_sequence_evidence.csv'
    write_csv(records, rows)
    files = [(EXPORT, f'{BASE_URL}/download/measurements.csv',
              'Parsed all distinct measurement IDs, matched API count and every archived field'),
             (STATS, f'{BASE_URL}/api/stats', 'Validated measurement and compound totals against the official exports'), *files]
    write_json(RECEIPT, {'dataset_id': 'B03', 'license_url': 'https://creativecommons.org/licenses/by-nc/4.0/',
        'published_counts': stats, 'archive_measurement_member': MEMBER, 'archive_measurement_sha256': archived_member_hash,
        'matches_frozen_archive_field_for_field': True, 'matches_frozen_archive_byte_for_byte': digest(path) == archived_member_hash,
        'frozen_assay_audit_sha256': digest(frozen_assay_path), 'frozen_assay_rows_matched': len(rows),
        'frozen_sequence_evidence': evidence, 'sequence_evidence_path': relative(records),
        'sequence_evidence_sha256': digest(records), 'missing_smiles_catalog_review': chemistry,
        'catalog_compounds_with_smiles': sum(present(entry['smiles']) for entry in compounds.values()),
        'non_discrete_substrates': [{'name': name, 'assays': count, **POLYMER_OR_MIXTURE[name]}
                                    for name, count in sorted(materials.items())],
        'new_reaction_or_label_count': 0, 'model_inference_executed': False,
        'files': [{'file': name, 'official_link': url, 'local_path': relative(SOURCE / name),
                   'local_bytes': (SOURCE / name).stat().st_size, 'sha256': digest(SOURCE / name),
                   'verification': verification} for name, url, verification in files]})


if __name__ == '__main__':
    main()
