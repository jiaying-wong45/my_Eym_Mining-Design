"""Run the original HaloS model on author holdout rows for L-tryptophan."""

import csv
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import sys
from time import perf_counter
from zipfile import ZipFile
from zlib import crc32

import lmdb
import torch
from rdkit import Chem, rdBase


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'results/final_data_completion'
COLLECTION = OUTPUT / 'source_checks/esibank_zenodo_17129896'
ARCHIVE = COLLECTION / 'enzyme_specificity_public.zip'
RUN = OUTPUT / 'model_inputs/A11/halos_original_fold0'
MODEL = 'saved_model/finetune_halogenase_random_0/run_0/'
DATA = 'data/small_family/halogenase/'
FOLD = 'random_split/testing_datas_0.csv'
TARGET = 'N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O'


def sha256(path):
    checksum = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            checksum.update(chunk)
    return checksum.hexdigest()


def member_verified(path, size, expected_crc):
    if not path.is_file() or path.stat().st_size != size:
        return False
    checksum = 0
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            checksum = crc32(chunk, checksum)
    return checksum == expected_crc


def extract():
    receipt = json.loads((COLLECTION / 'status.json').read_bytes())
    if receipt['status'] != 'publisher_verified' or sha256(ARCHIVE) != receipt['sha256']:
        raise ValueError('Original Zenodo archive must pass whole-file verification before inference')
    data_files = {'enzymes.csv', 'substrates.csv', FOLD, 'random_split/training_datas_0.csv',
                  'random_split/val_datas_0.csv', 'enzyme_features.lmdb', 'reaction_features.lmdb',
                  'grover_fingerprint.lmdb', 'morgan_fingerprint.npy', 'structure/structure_features.lmdb',
                  'structure/str_features.lmdb'}
    model_files = {'halogenase_random_0.yml', 'models/best-checkpoint.ckpt'}
    with ZipFile(ARCHIVE) as archive:
        for source in archive.infolist():
            member = PurePosixPath(source.filename)
            if '..' in member.parts or source.is_dir():
                continue
            relative = PurePosixPath(*member.parts[1:]).as_posix()
            needed_source = relative.startswith(('src/Datasets/', 'src/Models/')) and member.suffix in {'.py', '.pyx'}
            if not (needed_source or relative == 'src/utils.py' or relative.removeprefix(DATA) in data_files
                    or relative.removeprefix(MODEL) in model_files):
                continue
            target = RUN / relative
            if member_verified(target, source.file_size, source.CRC):
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            staging = target.with_suffix(target.suffix + '.part')
            with archive.open(source) as content, staging.open('wb') as output:
                shutil.copyfileobj(content, output, length=4 * 1024 * 1024)
            staging.replace(target)
    return receipt


def read_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def keys(path):
    with lmdb.open(str(path), subdir=False, readonly=True, lock=False, readahead=False) as env:
        with env.begin() as txn, txn.cursor() as cursor:
            return {int(key) for key in cursor.iternext(values=False) if key.isdigit()}


def input_rows(folder):
    exact = Chem.MolToSmiles(Chem.MolFromSmiles(TARGET), isomericSmiles=True)
    substrates = read_rows(folder / 'substrates.csv')
    target_indices = set()
    with rdBase.BlockLogs():
        for index, row in enumerate(substrates):
            molecule = Chem.MolFromSmiles(row['substrates'])
            if molecule and Chem.MolToSmiles(molecule, isomericSmiles=True) == exact:
                target_indices.add(index)
    tests = read_rows(folder / FOLD)
    selected = [(index, row) for index, row in enumerate(tests, start=2) if int(row['reaction']) in target_indices]
    enzyme = keys(folder / 'enzyme_features.lmdb')
    grover = keys(folder / 'grover_fingerprint.lmdb')
    reaction = keys(folder / 'reaction_features.lmdb')
    structure = keys(folder / 'structure/structure_features.lmdb')
    ready = [(index, row) for index, row in selected if int(row['reaction']) in reaction & grover
             and int(row['enzyme']) in enzyme and int(row['structure_index']) in structure]
    if not ready:
        raise ValueError('The original HaloS holdout has no fully supported L-tryptophan pairs')
    chosen = folder / 'official_fold0_l_tryptophan.csv'
    with chosen.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=tests[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(row for _, row in ready)
    return ready, chosen, len(tests), len(selected)


def run():
    release = extract()
    start = perf_counter()
    sys.path.insert(0, str(RUN / 'src'))
    from Datasets.brenda import Singledataset
    from Models.ss import SS
    from utils import load_config

    folder = RUN / DATA
    rows, subset, source_count, selected_count = input_rows(folder)
    config = load_config(str(RUN / MODEL / 'halogenase_random_0.yml'))
    config.device = torch.device('cpu')
    config.num_cpus = 0
    config.num_gpus = 0
    for key, value in config.data.items():
        if isinstance(value, str) and f'/{DATA}' in value:
            config.data[key] = str(folder / value.split(f'/{DATA}', 1)[1])
    config.data.test_data_path = str(subset)
    torch.manual_seed(config.seed)
    torch.set_num_threads(2)
    model = SS(config).cpu().eval()
    checkpoint = RUN / MODEL / 'models/best-checkpoint.ckpt'
    model.load_state_dict(torch.load(checkpoint, weights_only=True, map_location='cpu')['state_dict'], strict=True)
    loader = Singledataset(config).test_dataloader()
    logits, labels = [], []
    with torch.inference_mode():
        for batch in loader:
            output, _ = model(batch.to('cpu'))
            logits.extend(output.flatten().tolist())
            labels.extend(batch.label.flatten().tolist())
    if (len(logits) != len(rows) or labels != [int(row['label']) for _, row in rows]
            or not torch.isfinite(torch.tensor(logits)).all()):
        raise ValueError('Author model outputs do not match the retained original holdout rows')
    result = OUTPUT / 'halos_native_l_tryptophan_scores.csv'
    with result.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(('original_csv_row', 'author_label', 'raw_logit'))
        writer.writerows((row_index, int(row['label']), score) for (row_index, row), score in zip(rows, logits))
    report = {'dataset_id': 'A11', 'published_release': 17129896, 'archive_sha256': release['sha256'],
              'scope': 'L-tryptophan pairs from the author HaloS fold 0 test table', 'original_holdout_rows': source_count,
              'selected_rows': selected_count, 'scored_rows': len(rows), 'missing_feature_rows': selected_count - len(rows),
              'native_model_inference_executed': True, 'formal_full_halos_evaluation_executed': False,
              'full_esibank_evaluation_executed': False, 'checkpoint': checkpoint.relative_to(ROOT).as_posix(),
              'checkpoint_sha256': sha256(checkpoint), 'result_sha256': sha256(result), 'device': 'cpu',
              'seconds': round(perf_counter() - start, 3)}
    (OUTPUT / 'halos_native_run_receipt.json').write_bytes((json.dumps(report, indent=2) + '\n').encode('utf-8'))
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    run()
