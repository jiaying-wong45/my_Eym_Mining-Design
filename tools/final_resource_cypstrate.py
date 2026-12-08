"""Evaluate the published CYPstrate 0.1.6 models in their CPython 3.8 environment."""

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
SUPPLEMENT_SHA256 = '14f9836e68ba1c7a2ace29faeebfa51200f99854fe59da3194f9cfb02b54bb07'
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


def verify_installation():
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
    return len(assets)


def run():
    supplement = SOURCES / 'A14_mdpi_supplement.zip'
    installed_files = verify_installation()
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
        'wheel_sha256': PACKAGE_SHA256, 'installed_release_files_verified': installed_files,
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


def write_result_rows(path, rows):
    pending = path.with_suffix('.tmp')
    with pending.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    pending.replace(path)


def summarize_holdout(rows):
    counts = Counter((row['label'], row['predicted_label']) for row in rows)
    tp, tn, fp, fn = (counts[1, 1], counts[0, 0], counts[0, 1], counts[1, 0])
    positives, negatives = (tp + fn + counts[1, None], tn + fp + counts[0, None])
    classified = tp + tn + fp + fn
    sensitivity = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {'requested': len(rows), 'positives': positives, 'negatives': negatives, 'classified': classified,
            'model_abstained': sum(row['status'] == 'model_abstained' for row in rows),
            'preprocess_failed': sum(row['status'] == 'preprocess_failed' for row in rows),
            'coverage': classified / len(rows) if rows else None,
            'positive_coverage': (tp + fn) / positives if positives else None,
            'negative_coverage': (tn + fp) / negatives if negatives else None,
            'accuracy_classified': (tp + tn) / classified if classified else None,
            'sensitivity_classified': sensitivity, 'specificity_classified': specificity,
            'balanced_accuracy_classified': (sensitivity + specificity) / 2 if sensitivity is not None and specificity is not None else None,
            'mcc_classified': (tp * tn - fp * fn) / denom if denom else None,
            'true_positive': tp, 'true_negative': tn, 'false_positive': fp, 'false_negative': fn}


def preprocess_structures(smiles_group):
    pipeline = CypstrateModel().preprocessing_pipeline
    records = []
    for smiles in smiles_group:
        original = Chem.MolFromSmiles(smiles)
        native, _ = pipeline.run(original)
        records.append([smiles, Chem.MolToSmiles(original) if original is not None else '',
                        Chem.MolToSmiles(native) if native is not None else ''])
    return records


def normalized_structure_keys(smiles_group):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    cache = OUTPUT / 'model_inputs/A14/cypstrate_full_holdout_cache'
    results, missing = {}, {}
    for start in range(0, len(smiles_group), 96):
        batch = smiles_group[start:start + 96]
        key = sha256(json.dumps([PACKAGE_SHA256, SUPPLEMENT_SHA256, version('rdkit'), version('nerdd-module'), batch]).encode()).hexdigest()
        path = cache / f'preprocessing_{key}.json'
        try:
            content = json.loads(path.read_bytes())
            checked = content['sha256'] == sha256(json.dumps(content['rows']).encode()).hexdigest()
            if checked and [row[0] for row in content['rows']] == batch:
                results.update((smiles, (raw, native)) for smiles, raw, native in content['rows'])
                continue
        except (OSError, ValueError, KeyError, TypeError):
            pass
        missing[path] = batch
    if missing:
        with ThreadPoolExecutor(max_workers=3) as pool:
            jobs = {pool.submit(preprocess_structures, batch): path for path, batch in missing.items()}
            for job in as_completed(jobs):
                rows = job.result()
                path = jobs[job]
                pending = path.with_suffix('.tmp')
                content = {'rows': rows, 'sha256': sha256(json.dumps(rows).encode()).hexdigest()}
                pending.write_bytes(json.dumps(content).encode())
                pending.replace(path)
                results.update((smiles, (raw, native)) for smiles, raw, native in rows)
                print(f'Native preprocessing: {len(results)}/{len(smiles_group)} distinct train/test inputs', flush=True)
    if len(results) != len(smiles_group):
        raise ValueError('Native preprocessing failed to retain the full training and holdout scope')
    return results


def native_training_keys(train, structures):
    raw_keys, native_keys = defaultdict(set), defaultdict(set)
    for row in train:
        original, native = structures[row['smiles']]
        if original:
            raw_keys[row['isozyme']].add(original)
        if native:
            native_keys[row['isozyme']].add(native)
    return raw_keys, native_keys


class InProcessPool:
    """Keep the author's feature and prediction calls in-process on Windows."""

    def __init__(self, _workers):
        pass

    @staticmethod
    def map(function, inputs):
        return list(map(function, inputs))

    @staticmethod
    def starmap(function, inputs):
        from itertools import starmap

        return list(starmap(function, inputs))

    @staticmethod
    def terminate():
        pass


def predict_holdout_chunks(model, distinct, mode):
    from importlib import import_module
    from unittest.mock import patch

    native = import_module('cypstrate.cypstrate_model')
    cache = OUTPUT / 'model_inputs/A14/cypstrate_full_holdout_cache'
    cache.mkdir(parents=True, exist_ok=True)
    scores, reused = {}, 0
    batch_size = 96
    for offset in range(0, len(distinct), batch_size):
        batch = distinct[offset:offset + batch_size]
        key = sha256(json.dumps([PACKAGE_SHA256, SUPPLEMENT_SHA256, mode, batch]).encode()).hexdigest()
        checkpoint = cache / f'{mode}_{key}.json'
        try:
            stored = json.loads(checkpoint.read_bytes())
            result = stored['results']
            checked = (stored['cache_key'] == key and stored['results_sha256'] == sha256(json.dumps(result).encode()).hexdigest()
                       and [row['input'] for row in result] == batch)
        except (OSError, ValueError, KeyError, TypeError):
            checked = False
        if checked:
            reused += 1
        else:
            with patch.object(native, 'Pool', InProcessPool):
                predictions = model.predict(batch, prediction_mode=mode)
            if list(predictions['input']) != batch:
                raise ValueError(f'Author mode {mode} returned mismatched inputs for batch offset {offset}')
            wanted = [field for field in predictions.columns
                      if field in {'input', 'preprocessed_smiles', 'errors'} or field.startswith(('prediction_', 'neighbor_'))]
            result = json.loads(predictions[wanted].to_json(orient='records', double_precision=15))
            payload = {'cache_key': key, 'results_sha256': sha256(json.dumps(result).encode()).hexdigest(), 'results': result}
            pending = checkpoint.with_suffix('.tmp')
            pending.write_bytes(json.dumps(payload).encode())
            pending.replace(checkpoint)
        scores.update((row['input'], row) for row in result)
        print(f'{mode}: compounds {len(scores)}/{len(distinct)} ({"verified cache" if checked else "computed"})', flush=True)
    return scores, reused


def full_holdout():
    from pandas import isna

    started = perf_counter()
    supplement = SOURCES / 'A14_mdpi_supplement.zip'
    if sha256(supplement.read_bytes()).hexdigest() != SUPPLEMENT_SHA256:
        raise ValueError('A14 holdout archive differs from the verified publisher supplement')
    installed_files = verify_installation()
    with ZipFile(supplement) as archive:
        holdout = read_workbook(archive, HOLDOUT, 'test')
        train = read_workbook(archive, TRAIN, 'train')
    if len(holdout) != 3105 or len(train) != 12403:
        raise ValueError('The full CYPstrate author split is incomplete')
    distinct = list(dict.fromkeys(row['smiles'] for row in holdout))
    model = CypstrateModel()
    prior_receipt = json.loads((OUTPUT / 'cypstrate_native_receipt.json').read_bytes())
    prior_path = OUTPUT / 'cypstrate_native_holdout_subset.csv'
    if (prior_receipt['wheel_sha256'] != PACKAGE_SHA256 or not prior_receipt['native_inference_executed']
            or sha256(prior_path.read_bytes()).hexdigest() != prior_receipt['results_sha256']):
        raise ValueError('Existing CYPstrate subset result cannot be validated')
    if (prior_receipt['python'] != platform.python_version()
            or any(version(name) != expected for name, expected in prior_receipt['versions'].items())):
        raise ValueError('CYPstrate holdout and checkpoint reuse require the pinned original runtime')
    with prior_path.open(encoding='utf-8', newline='') as stream:
        prior = {(row['prediction_mode'], row['sheet'], int(row['row'])): row for row in csv.DictReader(stream)}
    if len(prior) != prior_receipt['returned_rows']:
        raise ValueError('Existing CYPstrate subset has unexpected duplicate or missing outputs')

    results, timings, cached_batches = [], {}, {}
    scored = {}
    for mode in MODES:
        begin = perf_counter()
        scored[mode], cached_batches[mode] = predict_holdout_chunks(model, distinct, mode)
        timings[mode] = round(perf_counter() - begin, 3)
    print('Comparing author training structures after native preprocessing', flush=True)
    training_compounds = list(dict.fromkeys(row['smiles'] for row in train))
    structures = normalized_structure_keys(list(dict.fromkeys(training_compounds + distinct)))
    raw_keys, native_keys = native_training_keys(train, structures)
    matched_existing = 0
    for mode in MODES:
        scores = scored[mode]
        for row in holdout:
            enzyme = row['isozyme']
            score = scores[row['smiles']]
            native = score[f'prediction_{enzyme.lower()}']
            similarity = score[f'neighbor_{enzyme.lower()}']
            canonical, transformed = structures[row['smiles']]
            accepted = bool(transformed)
            errors = score['errors']
            if accepted:
                if native not in NATIVE_LABELS or not (math.isfinite(similarity) and 0 <= similarity <= 1):
                    raise ValueError(f'Invalid native {mode} output for {row["sheet"]}/{row["row"]}')
                label = NATIVE_LABELS[native]
                status = 'classified' if label is not None else 'model_abstained'
            else:
                if not isna(native) or not isna(similarity) or not errors:
                    raise ValueError(f'Unexplained preprocessing failure for {row["sheet"]}/{row["row"]}')
                similarity, native, label, status = None, '', None, 'preprocess_failed'
            if old := prior.get((mode, row['sheet'], row['row'])):
                if old['smiles'] != row['smiles'] or native != old['native_output'] or similarity != float(old['nearest_training_similarity']):
                    raise ValueError(f'Existing subset result differs in the full run: {row["sheet"]}/{row["row"]}')
                matched_existing += 1
            results.append({'isozyme': enzyme, 'sheet': row['sheet'], 'row': row['row'], 'label': row['label'],
                'prediction_mode': mode, 'predicted_label': label, 'native_output': native, 'status': status,
                'nearest_training_similarity_maccs': similarity, 'native_preprocessing_diagnostics': errors,
                'canonical_same_isozyme_training_overlap': canonical in raw_keys[enzyme],
                'native_same_isozyme_training_overlap': (transformed in native_keys[enzyme]) if accepted else None})

    if len(results) != len(holdout) * len(MODES) or matched_existing != len(prior):
        raise ValueError('The full evaluation does not cover all published rows and the existing subset')
    summaries = []
    for mode in MODES:
        mode_rows = [row for row in results if row['prediction_mode'] == mode]
        for scope, rows in (('official_holdout', mode_rows),
                            ('exclude_same_isozyme_native_overlap', [r for r in mode_rows if not r['native_same_isozyme_training_overlap']])):
            groups = defaultdict(list)
            for row in rows:
                groups[row['isozyme']].append(row)
            groups['all_isozymes'] = rows
            summaries.extend({'scope': scope, 'prediction_mode': mode, 'isozyme': enzyme, **summarize_holdout(assays)}
                             for enzyme, assays in sorted(groups.items()))
    out = OUTPUT / 'cypstrate_full_holdout_predictions.csv'
    table = OUTPUT / 'cypstrate_full_holdout_metrics.csv'
    write_result_rows(out, results)
    write_result_rows(table, summaries)
    first_mode = [row for row in results if row['prediction_mode'] == MODES[0]]
    receipt = {'dataset_id': 'A14', 'source': 'https://doi.org/10.3390/molecules26154678',
        'full_author_holdout_evaluation_executed': True, 'native_inference_executed': True, 'device': 'cpu',
        'model_retrained': False, 'wheel_sha256': PACKAGE_SHA256, 'author_supplement_sha256': SUPPLEMENT_SHA256,
        'installed_release_files_verified': installed_files, 'author_train_rows': len(train),
        'author_holdout_rows': len(holdout), 'author_holdout_raw_compounds': len(distinct),
        'author_training_raw_compounds': len(training_compounds), 'returned_rows': len(results),
        'same_isozyme_training_overlap_canonical': sum(r['canonical_same_isozyme_training_overlap'] for r in first_mode),
        'same_isozyme_training_overlap_native_preprocessing': sum(r['native_same_isozyme_training_overlap'] is True for r in first_mode),
        'training_overlap_unavailable_due_to_preprocessing': sum(r['native_same_isozyme_training_overlap'] is None for r in first_mode),
        'matched_previous_subset_outputs': matched_existing,
        'native_execution': 'Author feature, similarity and classifier functions executed in-process in 96-compound batches.',
        'verified_cached_batches_reused': cached_batches,
        'times_include_checkpoint_reads': any(cached_batches.values()),
        'similarity_definition': 'Released wheel reports MACCS Tanimoto. The article analyzes Morgan2 Tanimoto.',
        'results_by_mode': {r['prediction_mode']: r for r in summaries if r['scope'] == 'official_holdout' and r['isozyme'] == 'all_isozymes'},
        'seconds_by_mode': timings, 'total_seconds': round(perf_counter() - started, 3), 'python': platform.python_version(),
        'versions': {name: version(name) for name in prior_receipt['versions']},
        'predictions_path': out.name, 'predictions_sha256': sha256(out.read_bytes()).hexdigest(),
        'metrics_path': table.name, 'metrics_sha256': sha256(table.read_bytes()).hexdigest()}
    path = OUTPUT / 'cypstrate_full_holdout_receipt.json'
    pending = path.with_suffix('.tmp')
    pending.write_bytes((json.dumps(receipt, indent=2) + '\n').encode('utf-8'))
    pending.replace(path)
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--audit-substrate-parser', action='store_true')
    modes.add_argument('--full-holdout', action='store_true')
    args = parser.parse_args()
    if args.audit_substrate_parser:
        audit_substrate_parser()
    elif args.full_holdout:
        full_holdout()
    else:
        run()
