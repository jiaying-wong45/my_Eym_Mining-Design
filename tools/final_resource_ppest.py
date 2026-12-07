"""Verify the CSIRO PpEST release and link its post-incubation assay conditions."""

from collections import defaultdict
import csv
from hashlib import sha256
from io import TextIOWrapper
import json
import math
from pathlib import PurePosixPath
from statistics import fmean
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, compound, digest, reaction_quality, write_json


CSIRO_API = 'https://data.csiro.au/dap/ws/v2/collections/74912v1'
CSIRO_DOI = 'https://doi.org/10.25919/vsaq-tj88'
ARCHIVE_DIRECTORY = 'B01_PpEST_CSIRO/'
REPLICATE_TABLE = 'PpEST_replicates.csv'
CONDITIONS = {'pNP butyrate @ 60c': (60, 'PpEST_activity_butyrate_60.csv'),
              'pNP butyrate @ 90c': (90, 'PpEST_activity_butyrate_90.csv')}
AUTHOR_SUMMARY_MIN_R_SQUARED = 0.96


def assay_rows(archive, name):
    with archive.open(ARCHIVE_DIRECTORY + name) as raw, TextIOWrapper(raw, encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(line for line in stream if not line.startswith('#'))


def verify_ppest_release(output, baseline_reactions):
    evidence = output / 'source_checks/B01_DAP_74912v1'
    listing = evidence / 'official_filenames.json'
    if not listing.is_file():
        return {}
    files = set(json.loads(listing.read_bytes()))
    transfer = {row['file']: row for row in json.loads((evidence / 'transfer_receipt.json').read_bytes())}
    manifest = evidence / 'collection_import_sha256sum.txt'
    expected = {}
    for line in manifest.read_text(encoding='utf-8').splitlines():
        checksum, path = line.strip().split(maxsplit=1)
        if not path.startswith('./data/') or PurePosixPath(path).name in expected:
            raise ValueError('Invalid path or duplicate filename in the PpEST publisher checksums')
        expected[PurePosixPath(path).name] = checksum
    if files != set(expected) | transfer.keys() or set(expected) & transfer.keys():
        raise ValueError('PpEST publisher directory and author files differ')

    with ZipFile(ASSAYS) as archive:
        entries = []
        for name, checksum in sorted(expected.items()):
            member = ARCHIVE_DIRECTORY + name
            data = archive.read(member)
            actual = sha256(data).hexdigest()
            if actual != checksum:
                raise ValueError(f'PpEST assay archive member fails publisher SHA-256: {name}')
            entries.append({'file': name, 'bytes': len(data), 'sha256': actual,
                            'local_path': ASSAYS.relative_to(ROOT).as_posix() + '#' + member,
                            'validation': 'matches CSIRO SHA-256 checklist'})
        for name, row in transfer.items():
            path = evidence / name
            if not row['downloaded'] or path.stat().st_size != row['bytes'] or digest(path) != row['sha256']:
                raise ValueError(f'PpEST downloaded sidecar differs from the verified transfer: {name}')
            entries.append({'file': name, 'bytes': row['bytes'], 'sha256': row['sha256'],
                            'local_path': path.relative_to(ROOT).as_posix(), 'validation': 'CSIRO HTTPS transfer and local SHA-256'})

        raw_groups = defaultdict(lambda: defaultdict(list))
        for row in assay_rows(archive, REPLICATE_TABLE):
            if row['assay'] in CONDITIONS:
                raw_groups[row['assay']][row['accession']].append((float(row['max V']), float(row['r-squared'])))
        condition_counts = {}
        for assay, (temperature, table) in CONDITIONS.items():
            text = archive.read(ARCHIVE_DIRECTORY + table).decode('utf-8-sig')
            if f'10-minute incubation at {temperature} °C' not in text or 'p-nitrophenyl butyrate' not in text:
                raise ValueError(f'Missing PpEST assay condition in the original summary: {table}')
            original = {r['accession']: (int(r['replicates']), float(r['mean'])) for r in assay_rows(archive, table)
                        if r['replicates'] and int(r['replicates'])}
            raw = raw_groups[assay]
            selected = {accession: [maxv for maxv, r_squared in values if r_squared > AUTHOR_SUMMARY_MIN_R_SQUARED]
                        for accession, values in raw.items()}
            actual = {accession: (len(values), fmean(values)) for accession, values in selected.items() if values}
            if actual.keys() != original.keys() or any(
                    n != original[accession][0] or not math.isclose(mean, original[accession][1], abs_tol=1e-10, rel_tol=1e-12)
                    for accession, (n, mean) in actual.items()):
                raise ValueError(f'PpEST well counts or mean activity differ from the author summary: {table}')
            n_raw, n_summary = sum(map(len, raw.values())), sum(n for n, _ in actual.values())
            condition_counts[assay] = {'assay_id': assay, 'pretreatment_temperature_c': temperature,
                                       'pretreatment_minutes': 10, 'assay_rows': n_raw,
                                       'author_summary_replicates': n_summary, 'author_summary_accessions': len(actual),
                                       'retained_raw_rows_outside_author_summary': n_raw - n_summary,
                                       'source_reference': ARCHIVE_DIRECTORY + table}

    reaction, = [row for row in baseline_reactions if row['dataset_id'] == 'B01' and row['assay_id'] == 'pNP butyrate']
    canonical, quality = reaction_quality(reaction['reaction_smiles'])
    if quality != 'element_and_charge_balanced' or sha256(canonical.encode()).hexdigest() != reaction['reaction_id']:
        raise ValueError('B01 matched source reaction no longer has validated chemistry')
    substrate, product = reaction['reactants_smiles'].removesuffix('.O'), reaction['product_smiles']
    if not compound(substrate) or not compound(product) or substrate == reaction['reactants_smiles']:
        raise ValueError('B01 source target must contain the documented ester and hydrolysis water')
    receipt = {'dataset_id': 'B01', 'version': '74912v1', 'official_collection': CSIRO_DOI,
               'official_file_listing': CSIRO_API + '/files/list', 'official_files': len(files),
               'publisher_sha256_verified_data_files': len(expected), 'supporting_files_downloaded': len(transfer),
               'records': entries, 'conditions': list(condition_counts.values()),
               'verified_author_summary_r_squared_strict_gt': AUTHOR_SUMMARY_MIN_R_SQUARED,
               'existing_reaction_id': reaction['reaction_id'], 'original_measurements_and_labels_changed': False}
    write_json(output / 'b01_csiro_release_verification.json', receipt)
    return {assay: {**reaction, **info, 'compound_id': 'pNP butyrate', 'substrate_id': assay,
                    'substrate_smiles': substrate, 'construction': 'CSIRO post-incubation pNP-butyrate assay reuses the verified hydrolysis target',
                    'reaction_center_validation': 'original assay substrate and optical endpoint; stoichiometric co-product inferred'}
            for assay, info in condition_counts.items()}
