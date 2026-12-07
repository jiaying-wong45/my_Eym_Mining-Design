"""Verify a clinical-compound subset of the CYPstrate author holdout in CPython 3.8."""

from collections import Counter, defaultdict
from hashlib import sha256
from importlib.metadata import distribution, version
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import argparse
import csv
import json
import math
import platform

from cypstrate import CypstrateModel
from rdkit import Chem
import xlrd


OUTPUT = Path(__file__).resolve().parents[1] / 'results/final_data_completion'
SOURCES = OUTPUT / 'source_checks'
HOLDOUT = 'Supplementary Material-1.xls'
TRAIN = 'Supplementary Material-2.xls'
PACKAGE = 'cypstrate-0.1.6-py3-none-any.whl'
PACKAGE_SHA256 = '7346a1a8cd1d7cd0f3114766dd59b03f2d495d773b24aaee8956952fed92efec'
MODES = ('best_performance', 'full_coverage')
NATIVE_LABELS = {'Substrate': 1, 'Non-substrate': 0, 'No prediction': None}
CLINICAL_NAMES = frozenset({
    'acetaminophen', 'atorvastatin', 'caffeine', 'chlorzoxazone', 'diclofenac',
    'diphenhydramine', 'ibuprofen', 'lansoprazole', 'lidocaine', 'loratadine',
    'melatonin', 'metoprolol', 'naproxen', 'pantoprazole', 'propranolol',
    'simvastatin', 'theophylline', 'tolbutamide',
})


def canonicalize(smiles):
    molecule = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(molecule, isomericSmiles=True) if molecule else ''


def read_workbook(archive, member, split):
    book = xlrd.open_workbook(file_contents=archive.read(member), on_demand=True)
    rows = []
    for sheet in book.sheets():
        enzyme, sheet_split = sheet.name.split()
        if sheet_split != split or sheet.row_values(0) != ['Name', 'SMILES', f'substrate of {enzyme}']:
            raise ValueError(f'Unexpected author sheet {sheet.name}')
        for index in range(1, sheet.nrows):
            name, smiles, label = sheet.row_values(index)
            if str(label) not in {'0', '1'}:
                raise ValueError(f'Unexpected author label in {sheet.name}, row {index + 1}')
            rows.append({'isozyme': enzyme, 'name': str(name), 'smiles': str(smiles),
                         'label': int(label), 'sheet': sheet.name, 'row': index + 1})
    return rows


def audit_substrate_parser():
    supplement = SOURCES / 'A14_mdpi_supplement.zip'
    with ZipFile(supplement) as archive:
        originals = {}
        for member, split in ((TRAIN, 'train'), (HOLDOUT, 'test')):
            for row in read_workbook(archive, member, split):
                originals[member, f'{row["sheet"]}/{row["row"]}'] = row

    baseline = OUTPUT.parent / 'benchmark_data_completion/standardized_assays.csv'
    rows = []
    with baseline.open(encoding='utf-8', newline='') as stream:
        for assay in csv.DictReader(stream):
            if assay['dataset_id'] != 'A14' or assay['substrate_smiles']:
                continue
            raw = json.loads(assay['structured_source_record'])
            member = Path(assay['source_file']).name
            author = originals[member, assay['source_record']]
            if (author['smiles'] != raw['substrate_smiles'] or author['isozyme'] != assay['enzyme_id']
                    or author['label'] != int(assay['raw_label'])):
                raise ValueError(f"Author row does not match the normalized assay: {assay['experiment_id']}")
            original = Chem.MolFromSmiles(author['smiles'])
            canonical = Chem.MolToSmiles(original, isomericSmiles=True)
            roundtrip = Chem.MolFromSmiles(canonical)
            key = Chem.MolToInchiKey(original)
            if (not key or key != Chem.MolToInchiKey(roundtrip) or
                    canonical != Chem.MolToSmiles(roundtrip, isomericSmiles=True)):
                raise ValueError(f"Author-compatible structure did not round trip: {assay['experiment_id']}")
            rows.append({'experiment_id': assay['experiment_id'], 'source_file': assay['source_file'],
                         'source_record': assay['source_record'], 'author_structure_roundtrip': True,
                         'baseline_structure_missing': True, 'rdkit_version': version('rdkit')})
    if not rows or len({row['experiment_id'] for row in rows}) != len(rows):
        raise ValueError('Missing or duplicate A14 normalization inputs')
    out = OUTPUT / 'a14_author_structure_parser_audit.csv'
    with out.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({'source_rows': len(rows), 'identity_roundtrips': len(rows),
                      'rdkit_version': version('rdkit'), 'archive_sha256': sha256(supplement.read_bytes()).hexdigest(),
                      'source_row_audit_sha256': sha256(out.read_bytes()).hexdigest()}), flush=True)


def run():
    supplement = SOURCES / 'A14_mdpi_supplement.zip'
    wheel_path = SOURCES / PACKAGE
    installed = distribution('cypstrate')
    if installed.version != '0.1.6' or sha256(wheel_path.read_bytes()).hexdigest() != PACKAGE_SHA256:
        raise ValueError('CYPstrate release checksum or installed version mismatch')
    with ZipFile(wheel_path) as release:
        assets = [name for name in release.namelist() if name.startswith('cypstrate/')
                  and name.endswith(('.py', '.joblib', '.pkl', '.npy', '.txt'))]
        for name in assets:
            if sha256(installed.locate_file(name).read_bytes()).digest() != sha256(release.read(name)).digest():
                raise ValueError(f'Installed CYPstrate resource differs from author wheel: {name}')
    with ZipFile(supplement) as archive:
        holdout = read_workbook(archive, HOLDOUT, 'test')
        train = read_workbook(archive, TRAIN, 'train')
    distinct = list(dict.fromkeys(row['smiles'] for row in holdout
                                 if row['name'].strip().casefold() in CLINICAL_NAMES))
    if not distinct or not all(canonicalize(smiles) for smiles in distinct):
        raise ValueError('Invalid selected holdout structures')
    selected = [row for row in holdout if row['smiles'] in distinct
                and row['name'].strip().casefold() in CLINICAL_NAMES]
    train_keys = defaultdict(set)
    for row in train:
        train_keys[row['isozyme']].add(canonicalize(row['smiles']))
    overlap = [row for row in selected if canonicalize(row['smiles']) in train_keys[row['isozyme']]]
    if overlap:
        raise ValueError('Selected holdout structures have exact same-isozyme training overlap')

    start = perf_counter()
    model = CypstrateModel()
    results, timings = [], {}
    for mode in MODES:
        begin = perf_counter()
        predictions = model.predict(distinct, prediction_mode=mode)
        if list(predictions['input']) != distinct:
            raise ValueError(f'Author mode {mode} returned mismatched inputs')
        scores = {row['input']: row for row in predictions.to_dict('records')}
        for row in selected:
            enzyme = row['isozyme'].lower()
            score = scores[row['smiles']]
            native = score[f'prediction_{enzyme}']
            similarity = float(score[f'neighbor_{enzyme}'])
            if native not in NATIVE_LABELS or not (math.isfinite(similarity) and 0 <= similarity <= 1):
                raise ValueError(f'Invalid native output for {mode}, {enzyme}, {row["name"]}')
            results.append({**row, 'prediction_mode': mode, 'native_output': native,
                            'predicted_label': NATIVE_LABELS[native],
                            'nearest_training_similarity': similarity})
        timings[mode] = round(perf_counter() - begin, 3)

    out = OUTPUT / 'cypstrate_native_holdout_subset.csv'
    with out.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    counts = Counter(row['isozyme'] for row in selected)
    by_mode = {}
    for mode in MODES:
        native_rows = [row for row in results if row['prediction_mode'] == mode]
        labeled = [row for row in native_rows if row['predicted_label'] is not None]
        if not labeled:
            raise ValueError(f'Author mode {mode} produced no labels for any selected row')
        by_mode[mode] = {'requested': len(native_rows), 'classified': len(labeled),
                         'abstained': len(native_rows) - len(labeled),
                         'agreement': sum(row['predicted_label'] == row['label'] for row in labeled)}
    receipt = {
        'source': 'https://doi.org/10.3390/molecules26154678', 'dataset_id': 'A14',
        'prediction_scope': 'selected clinical compounds from the author holdout in the official test workbook',
        'native_inference_executed': True, 'formal_full_holdout_evaluation_executed': False,
        'wheel_sha256': PACKAGE_SHA256, 'installed_release_files_verified': len(assets),
        'author_test_rows': len(holdout), 'author_train_rows': len(train),
        'selected_test_rows': len(selected), 'selected_compounds': len(distinct), 'selected_rows_per_isozyme': dict(sorted(counts.items())),
        'exact_intra_isozyme_training_overlap': len(overlap), 'returned_rows': len(results), 'results_by_mode': by_mode,
        'prediction_modes': list(MODES), 'seconds_by_mode': timings, 'total_seconds': round(perf_counter() - start, 3),
        'python': platform.python_version(),
        'versions': {package: version(package) for package in ('cypstrate', 'nerdd-module', 'numpy', 'scikit-learn',
                                                               'scipy', 'rdkit', 'gensim', 'pandas')},
        'results_sha256': sha256(out.read_bytes()).hexdigest(),
    }
    path = OUTPUT / 'cypstrate_native_receipt.json'
    pending = path.with_suffix('.tmp')
    pending.write_bytes((json.dumps(receipt, ensure_ascii=False, indent=2) + '\n').encode('utf-8'))
    pending.replace(path)
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit-substrate-parser', action='store_true')
    args = parser.parse_args()
    if args.audit_substrate_parser:
        audit_substrate_parser()
    else:
        run()
