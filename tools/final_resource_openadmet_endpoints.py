"""Verify OpenADMET source tables and reproduce the published well aggregates."""

from collections import Counter, defaultdict
import csv
from hashlib import md5, sha1, sha256
from io import StringIO
import json
from math import isclose, isfinite, log10, log2
from statistics import mean
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, relative, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE = OUTPUT / 'source_checks'
RECEIPT = OUTPUT / 'a15_openadmet_endpoint_reconciliation.json'
HF_REPOSITORY = 'openadmet/Octant_CYP_inhibition_reactivity_blog_release'
HF_ROOT = f'https://huggingface.co/datasets/{HF_REPOSITORY}'
HISTORICAL_REVISION = '3d31264bcc9358e04eea705aa03e2e6fa139ce23'
FROZEN_MEMBERS = {'reactivity.tsv': 'reactivity.tsv', 'reactivity_wells.tsv': 'reactivity_wells.tsv', 'README.md': 'README_upstream.md'}
CONDITIONS = ('control', 'treatment')


def verified_tables():
    zenodo = json.loads((SOURCE / 'A15_admet_zenodo.json').read_bytes())
    if zenodo['id'] != 21450795:
        raise ValueError('OpenADMET data release is not the expected Zenodo version')
    publisher = {r['key']: r for r in zenodo['files']}
    hf = json.loads((SOURCE / 'A15_openadmet_hf_mirror_metadata.json').read_bytes())
    current = {item['path']: item for item in json.loads((SOURCE / 'A15_openadmet_hf_mirror_current.json').read_bytes())}
    historical = {item['path']: item for item in json.loads((SOURCE / 'A15_openadmet_hf_mirror_fixed.json').read_bytes())}
    if hf['id'] != HF_REPOSITORY or current.keys() != {item['rfilename'] for item in hf['siblings']}:
        raise ValueError('OpenADMET author repository metadata does not match its file listing')
    records, table_data = [], {}
    with ZipFile(ASSAYS) as archive:
        for name, archived in FROZEN_MEMBERS.items():
            member = 'A15_OpenADMET_CYP/' + archived
            contents = archive.read(member)
            file_digest = 'md5:' + md5(contents).hexdigest()
            if len(contents) != publisher[name]['size'] or file_digest != publisher[name]['checksum']:
                raise ValueError(f'OpenADMET frozen member does not match publisher MD5: {name}')
            record = {'file': name, 'local_path': relative(ASSAYS) + '#' + member, 'bytes': len(contents),
                      'official_link': publisher[name]['links']['self'], 'publisher_checksum': file_digest,
                      'sha256': sha256(contents).hexdigest()}
            if name.endswith('.tsv'):
                git_blob = sha1(f'blob {len(contents)}\0'.encode('ascii') + contents).hexdigest()
                metadata = current[name]
                if metadata['size'] != len(contents) or metadata['oid'] != git_blob or metadata.get('lfs'):
                    raise ValueError(f'OpenADMET mirrored publisher Git object differs: {name}')
                record['publisher_git_blob'] = git_blob
                record['hf_current_revision_url'] = f"{HF_ROOT}/blob/{hf['sha']}/{name}"
                reader = csv.DictReader(StringIO(contents.decode('utf-8-sig'), newline=''), delimiter='\t')
                table_data[name] = list(reader)
            records.append(record)
    if historical['reactivity_processed.tsv']['oid'] != current['reactivity.tsv']['oid']:
        raise ValueError('Historical processed release contains a different reactivity table')
    return records, table_data, hf['sha']


def reconcile(aggregate, well_rows):
    areas, well_locations = defaultdict(list), set()
    conditions, sums = Counter(), Counter()
    for row in well_rows:
        key = (row['ocnt_batch'], row['enzyme'], row['condition'])
        well = (*key, row['plate'], row['well'])
        value = float(row['area'])
        if well in well_locations or row['condition'] not in CONDITIONS or not isfinite(value) or value < 0:
            raise ValueError('Duplicate or invalid OpenADMET source well')
        well_locations.add(well)
        areas[key].append(value)
        conditions[row['condition']] += 1
    seen, reconciled = set(), []
    for row in aggregate:
        key = (row['ocnt_batch'], row['enzyme'])
        if key in seen:
            raise ValueError('Duplicate OpenADMET summary pair')
        seen.add(key)
        control, treatment = (areas.pop((*key, condition)) for condition in CONDITIONS)
        a, b = mean(control), mean(treatment)
        derived = {'control': a, 'treatment': b, 'log10_control': log10(a + 1), 'log10_treatment': log10(b + 1),
                   'log10fc': log10((b + 1) / (a + 1)), 'log2fc': log2((b + 1) / (a + 1)), 'pct_remaining': 100 * b / a}
        for endpoint, computed in derived.items():
            if not isclose(computed, float(row[endpoint]), rel_tol=1e-10, abs_tol=1e-10):
                raise ValueError(f'Published OpenADMET value does not match well aggregates: {key} {endpoint}')
            sums[endpoint] += 1
        reconciled.append({'compound_id': key[0], 'isozyme': key[1], 'control_wells': len(control),
                           'treatment_wells': len(treatment), 'computed_percent_remaining': derived['pct_remaining'],
                           'published_percent_remaining': row['pct_remaining'], 'verified_all_seven_derived_fields': True})
    if areas or len(seen) != 2446 or len(well_locations) != 19344:
        raise ValueError('OpenADMET summary and wells do not cover the complete frozen scope')
    return reconciled, dict(conditions), dict(sums)


def main():
    records, tables, revision = verified_tables()
    resolved, conditions, reconstructed = reconcile(tables['reactivity.tsv'], tables['reactivity_wells.tsv'])
    path = OUTPUT / 'a15_well_to_reactivity_arithmetic.csv'
    write_csv(path, resolved)
    write_json(RECEIPT, {'dataset_id': 'A15', 'publisher_source': 'https://zenodo.org/records/21450795',
        'source_assets': records, 'hf_revision': revision, 'published_metadata_obtained_via_public_mirror': True,
        'historical_path_only_rename': f'{HF_ROOT}/blob/{HISTORICAL_REVISION}/reactivity_processed.tsv',
        'matched_well_rows': sum(conditions.values()), 'matched_assay_pairs': len(resolved),
        'well_rows_by_condition': conditions, 'reconstructed_author_values': reconstructed,
        'uncapped_percent_remaining_above_100': sum(row['computed_percent_remaining'] > 100 for row in resolved),
        'endpoint_arithmetic': 'Control and treatment are arithmetic means. Logs use +1. Percent remaining uses the raw ratio.',
        'source_labels_or_values_changed': False, 'products_inferred': False,
        'arithmetic_table_path': relative(path), 'arithmetic_table_sha256': digest(path)})


if __name__ == '__main__':
    main()
