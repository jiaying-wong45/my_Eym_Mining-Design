"""Run the verified EZSpecificity release on a fixed author benzonitrile example."""

import argparse
import ast
import base64
from collections import Counter
import csv
from hashlib import new, sha1, sha256
from io import StringIO
import json
from pathlib import Path, PurePosixPath
import pickle
import shutil
import sys
from tarfile import open as open_tar
from time import perf_counter
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'results/final_data_completion'
SOURCE_CHECKS = OUTPUT / 'source_checks'
ARCHIVES = ROOT / 'output/P0-benchmarks/archives/EZSpecificity'
RUN = OUTPUT / 'model_inputs/D04/verified_author_demo'
DEMO = 'data/toy_example/'
CHECKPOINT = 'saved_model/model/run_0/models/best-checkpoint.ckpt'
CONFIG = 'saved_model/model/run_0/complete-full-random-all-0-complex.yml'
GROVER = 'data/pretrain_model/grover_large.pt'
TASK_BLOB = '44f6cb1fa60e0964dff966d955010979d09735ab'
ESM_MODEL = 'esm2_t33_650M_UR50D.pt'
ESM_CONTACT = 'esm2_t33_650M_UR50D-contact-regression.pt'
ARCHIVE_MD5 = {'data.zip': '8adabfd6d479621499745c71a1e08250', 'src.zip': 'c50d9728dfc17ffbbf02a9b81049b41b',
               'saved_model.zip': '91c4e72bad0f2676a7eee3eaaa714e43'}
CONTROL = 'N#Cc1ccccc1'


def digest(path, algorithm='sha256'):
    checksum = new(algorithm)
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            checksum.update(chunk)
    return checksum.hexdigest()


def record(path, **fields):
    return {'path': path.relative_to(ROOT).as_posix(), 'sha256': digest(path), 'bytes': path.stat().st_size, **fields}


def write_json(path, value):
    part = path.with_suffix('.tmp')
    part.write_bytes((json.dumps(value, indent=2) + '\n').encode())
    part.replace(path)


def read_rows(data):
    return list(csv.DictReader(StringIO(data.decode('utf-8-sig'))))


def extract_member(archive, name):
    member = PurePosixPath(name)
    if member.is_absolute() or '..' in member.parts:
        raise ValueError(f'Unexpected archive path: {name}')
    target = RUN.joinpath(*member.parts)
    target.parent.mkdir(parents=True, exist_ok=True)
    pending = target.with_suffix(target.suffix + '.part')
    with archive.open(name) as stream, pending.open('wb') as output:
        shutil.copyfileobj(stream, output, length=8 * 1024 * 1024)
    pending.replace(target)
    return target


def prepare():
    from rdkit import Chem

    RUN.mkdir(parents=True, exist_ok=True)
    for name, expected in ARCHIVE_MD5.items():
        if digest(ARCHIVES / name, 'md5') != expected:
            raise ValueError(f'Archive does not match the publisher MD5: {name}')
    with ZipFile(ARCHIVES / 'src.zip') as source:
        for name in source.namelist():
            if name.endswith(('.py', '.pyx')) or name in {'src/example.ipynb', 'src/example_out.csv'}:
                extract_member(source, name)
    with ZipFile(ARCHIVES / 'saved_model.zip') as source:
        for name in (CHECKPOINT, CONFIG):
            extract_member(source, name)

    task_meta = SOURCE_CHECKS / 'D04_grover_task_labels.blob.json'
    payload = json.loads(task_meta.read_bytes())
    content = base64.b64decode(payload['content'])
    blob = sha1(f'blob {len(content)}\0'.encode('ascii') + content).hexdigest()
    if payload['sha'] != TASK_BLOB or blob != TASK_BLOB:
        raise ValueError('Recovered GROVER task_labels.py differs from the official Git object')
    grover_source = RUN / 'src/other_softwares/grover_software/grover/data/task_labels.py'
    grover_source.write_bytes(content)
    official_scores = read_rows((RUN / 'src/example_out.csv').read_bytes())

    with ZipFile(ARCHIVES / 'data.zip') as source:
        for name in (GROVER, *(DEMO + filename for filename in ('Enzymes.csv', 'Substrates.csv', 'data.csv', 'testing_datas.csv'))):
            extract_member(source, name)
        substrates = read_rows(source.read(DEMO + 'Substrates.csv'))
        enzyme_rows = read_rows(source.read(DEMO + 'Enzymes.csv'))
        tests = read_rows(source.read(DEMO + 'testing_datas.csv'))
        metadata = {int(row['Dock Index']): row for row in read_rows(source.read(DEMO + 'data.csv'))}
        target, = [i for i, row in enumerate(substrates)
                   if Chem.MolToSmiles(Chem.MolFromSmiles(row['Substrate_SMILES'])) == Chem.MolToSmiles(Chem.MolFromSmiles(CONTROL))]
        selected = [(i, row) for i, row in enumerate(tests, 2) if int(row['Substrate Index']) == target]
        dock_ids = {int(row['Dock Index']) for _, row in selected}
        if len(selected) != 4 or len(dock_ids) != 4 or any(metadata[int(row['Dock Index'])] != row for _, row in selected):
            raise ValueError('Expected four unmodified official benzonitrile example rows')
        structures = RUN / DEMO / 'Structure/complex'
        structures.mkdir(parents=True, exist_ok=True)
        found, total = set(), 0
        with source.open(DEMO + 'Structure/complex.tar.gz') as stream, open_tar(mode='r|gz', fileobj=stream) as complex_archive:
            for entry in complex_archive:
                if not entry.isfile():
                    continue
                path = PurePosixPath(entry.name)
                if path.suffix != '.pdb' or not path.stem.isdecimal():
                    raise ValueError('Unexpected file in the original example structure archive')
                total += 1
                index = int(path.stem)
                if index in dock_ids:
                    if index in found:
                        raise ValueError(f'Duplicate author dock index: {index}')
                    member = complex_archive.extractfile(entry)
                    with member, (structures / path.name).open('wb') as output:
                        shutil.copyfileobj(member, output)
                    found.add(index)
        if found != dock_ids or total != 684:
            raise ValueError('Example dock index is absent or original structure archive is incomplete')

    subset = RUN / 'selected_holdout.csv'
    with subset.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=tests[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(row for _, row in selected)
    scores = {int(row['Dock Index']): row for row in official_scores if row['score']}
    expected = []
    for i, row in selected:
        check = scores[int(row['Dock Index'])]
        if any(check[k] != row[k] for k in ('Dock Index', 'Enzyme Index', 'Substrate Index', 'Label')):
            raise ValueError('Author example output does not match the selected official inputs')
        expected.append({'csv_row': i, 'dock_index': int(row['Dock Index']), 'enzyme_index': int(row['Enzyme Index']),
                         'author_example_score': float(check['score'])})
    write_json(RUN / 'source_preparation.json', {'publisher_release': 17981381, 'archive_md5': ARCHIVE_MD5,
        'author_demo_rows': len(tests), 'author_structure_members': total, 'author_enzyme_count': len(enzyme_rows),
        'author_substrate_count': len(substrates), 'selected_substrate_index': target, 'selected_rows': expected,
        'inputs': [record(path) for path in (subset, grover_source, RUN / GROVER, RUN / CHECKPOINT, RUN / CONFIG,
                    RUN / 'src/example.ipynb', RUN / 'src/example_out.csv', RUN / DEMO / 'Enzymes.csv',
                    RUN / DEMO / 'Substrates.csv', *(structures / f'{index}.pdb' for index in sorted(found)))],
        'author_demo_labels_for_model_smoke_only': True})
    print(f'Verified {total} author archive members. Staged {len(selected)} exact control pairs.', flush=True)


def verified_preparation():
    preparation = json.loads((RUN / 'source_preparation.json').read_bytes())
    for item in preparation['inputs']:
        path = ROOT / item['path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'Prepared author input differs from its receipt: {path.name}')
    return preparation


def audit_overlap():
    from rdkit import Chem, rdBase

    from tools.benchmark_data_completion import ASSAYS
    from tools.final_resource_nitrilase import BINARY, BLOBS

    source = verified_preparation()
    with ZipFile(ASSAYS) as archive:
        content = archive.read(BINARY)
    if sha1(f'blob {len(content)}\0'.encode('ascii') + content).hexdigest() != BLOBS[BINARY]:
        raise ValueError('A04 source workbook-derived binary table differs from original Git object')
    if digest(ARCHIVES / 'data.zip', 'md5') != source['archive_md5']['data.zip']:
        raise ValueError('Toy example archive is no longer the verified publisher release')
    raw = read_rows(content)
    with ZipFile(ARCHIVES / 'data.zip') as archive:
        proteins = [row['Protein sequence'] for row in read_rows(archive.read(DEMO + 'Enzymes.csv'))]
        smiles = [row['Substrate_SMILES'] for row in read_rows(archive.read(DEMO + 'Substrates.csv'))]
        panel = read_rows(archive.read(DEMO + 'data.csv'))
        test = read_rows(archive.read(DEMO + 'testing_datas.csv'))

    def canonical(compound):
        parsed = Chem.MolFromSmiles(compound)
        if parsed is None:
            raise ValueError('A04/ESIBank cross-reference contains a structure that could not be checked')
        return Chem.MolToSmiles(parsed, isomericSmiles=True)

    with rdBase.BlockLogs():
        original = {(row['SEQ'], canonical(row['SUBSTRATES'])): int(float(row['Conversion'])) for row in raw}
        normalized = [canonical(s) for s in smiles]
    if len(original) != len(raw):
        raise ValueError('A04 source contains duplicate sequence and structural keys')
    counts = {}
    for scope, rows in (('published_toy_panel', panel), ('published_toy_test', test)):
        pairs = [(proteins[int(row['Enzyme Index'])], normalized[int(row['Substrate Index'])]) for row in rows]
        distribution = Counter(int(row['Label']) for row in rows)
        counts[scope] = {'rows': len(rows), 'unique_exact_pairs': len(set(pairs)),
                         'a04_exact_pair_overlap': sum(pair in original for pair in pairs),
                         'a04_binary_table_agreement': sum(original.get(pair) == int(row['Label']) for pair, row in zip(pairs, rows, strict=True)),
                         'published_binary_labels': dict(sorted(distribution.items()))}
    write_json(OUTPUT / 'esibank_author_demo_a04_overlap.json', {'publisher_release': source['publisher_release'],
        'a04_source': BINARY, 'a04_source_sha256': sha256(content).hexdigest(), 'a04_rows': len(raw),
        'exact_protein_sequences_shared': len(set(proteins) & {p for p, _ in original}),
        'exact_substrate_structures_shared': len(set(normalized) & {m for _, m in original}),
        'scopes': counts, 'independent_validation_eligible': False, 'source_assay_labels_changed': False})


def audit_full_config():
    import yaml

    verified_preparation()
    configuration = yaml.safe_load((RUN / CONFIG).read_bytes())
    root = configuration['root_dir'].rstrip('/') + '/'
    sources = SOURCE_CHECKS / 'esibank_zenodo_17129896'
    status = json.loads((sources / 'status.json').read_bytes())
    archive_path = sources / 'enzyme_specificity_public.zip'
    if status['status'] != 'publisher_verified' or digest(archive_path) != status['sha256']:
        raise ValueError('Early release must remain verified before its files can supply dependency evidence')
    with ZipFile(archive_path) as archive:
        early = {p.filename.split('/', 1)[1] for p in archive.infolist() if not p.is_dir()}
    with ZipFile(ARCHIVES / 'data.zip') as archive:
        toy = {p.filename for p in archive.infolist() if not p.is_dir()}
    fields = ('enzyme_lmdb_path', 'reaction_lmdb_path', 'grover_path', 'morgan_path', 'structure_processed_path',
              'sequence_processed_path', 'high_quality_id_path')
    groups = ('BRENDA', 'Duf', 'Esterase', 'Gt_acceptor', 'Nitrilase', 'Phosphatase', 'Thiolase', 'halogenase')
    checks = []
    for kind in fields:
        paths = configuration['data'][kind]
        if len(paths) != len(groups):
            raise ValueError(f'Unexpected number of feature library paths: {kind}')
        for group, expected in zip(groups, paths, strict=True):
            if expected in (None, 'None'):
                continue
            if not expected.startswith(root):
                raise ValueError(f'Full configuration has an unmapped root: {kind}')
            rel = expected.removeprefix(root)
            folder = 'data/brenda/' if group == 'BRENDA' else f'data/small_family/{group}/'
            if not rel.startswith(folder):
                raise ValueError(f'Feature path group no longer matches the configured split: {rel}')
            path = PurePosixPath(rel)
            matches = sorted(p for p in early if p.startswith(folder) and PurePosixPath(p).name == path.name)
            checks.append({'group': group, 'loader_field': kind, 'expected_relative_path': rel,
                           'exact_path_in_current_data_zip': rel in toy, 'exact_path_in_early_archive': rel in early,
                           'same_group_early_path_variants': ' | '.join(p for p in matches if p != rel),
                           'status': 'archived_path_requires_exact_key_validation' if rel in early or rel in toy else
                                     'early_layout_variant_not_certified' if matches else 'full_artifact_not_located'})
    table = OUTPUT / 'esibank_config_feature_inventory.csv'
    with table.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, checks[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(checks)
    write_json(OUTPUT / 'esibank_config_feature_inventory_receipt.json', {'configuration': record(RUN / CONFIG),
        'author_expected_feature_paths': len(checks), 'author_dataset_groups': len(groups),
        'early_archive_sha256': status['sha256'], 'publisher_current_data_zip_md5': ARCHIVE_MD5['data.zip'],
        'resource_states': dict(Counter(row['status'] for row in checks)), 'inventory': record(table),
        'used_to_mark_full_scope_ready': False})


def esm_stage():
    import numpy as np
    import torch

    torch.set_num_threads(2)
    source = verified_preparation()
    pretrained = ROOT / 'output/P0-benchmarks/archives/ReactZyme/pretrained'
    sys.path.insert(0, str(pretrained / 'fair_esm_runtime'))
    from esm.pretrained import _load_model_and_alphabet_core_v2

    assets = json.loads((SOURCE_CHECKS / 'D01_reactzyme_pretrained_assets.json').read_bytes())
    required = []
    for name in (ESM_MODEL, ESM_CONTACT):
        item, = [item for item in assets['esm2'] if item['name'] == name and item['status'] == 'publisher_verified']
        path = ROOT / item['local_path']
        if digest(path) != item['sha256']:
            raise ValueError(f'Author ESM checkpoint differs from its verified receipt: {path.name}')
        required.append(path)
    with torch.serialization.safe_globals([argparse.Namespace]):
        checkpoint, regression = (torch.load(path, weights_only=True, map_location='cpu', mmap=True) for path in required)
    checkpoint['model'].update(regression['model'])
    with torch.device('meta'):
        model, alphabet, state = _load_model_and_alphabet_core_v2(checkpoint)
    model.load_state_dict(state, strict=True, assign=True)
    model.eval()
    print('Exact ESM model and regression weights loaded.', flush=True)
    rows = read_rows((RUN / DEMO / 'Enzymes.csv').read_bytes())
    features = []
    for i in sorted({row['enzyme_index'] for row in source['selected_rows']}):
        amino = rows[i]['Protein sequence']
        _, _, tokens = alphabet.get_batch_converter()([(str(i), amino)])
        # Contact prediction is a separate head. It is not used by the released
        # EZSpecificity per-residue features.
        with torch.inference_mode():
            embedding = model(tokens, repr_layers=[33], return_contacts=False)['representations'][33][0, 1:1+len(amino)]
        if list(embedding.shape) != [len(amino), 1280] or not torch.isfinite(embedding).all():
            raise ValueError(f'Invalid ESM full-sequence feature shape for author index {i}')
        path = RUN / f'esm_{i}.npy'
        np.save(path, embedding.numpy(), allow_pickle=False)
        features.append(record(path, enzyme_index=i, sequence_sha256=sha256(amino.encode('ascii')).hexdigest(), residues=len(amino)))
        print(f'ESM layer 33 verified for author index {i} ({len(amino)} residues).', flush=True)
    write_json(RUN / 'esm_receipt.json', {'torch': torch.__version__, 'layer': 33, 'device': 'cpu',
                  'weights': [record(path) for path in required], 'features': features})


def write_lmdb(name, items):
    import lmdb

    path = RUN / name
    with lmdb.open(str(path), subdir=False, map_size=128 * 1024 * 1024) as database:
        with database.begin(write=True) as transaction:
            for index, value in items:
                transaction.put(str(index).encode(), pickle.dumps(value))
    return path


def original_grover(smiles):
    import logging
    import numpy as np
    import torch

    from grover.data import MolCollator, MoleculeDatapoint
    from grover.data.task_labels import rdkit_functional_group_label_features_generator
    from grover.model.models import GroverFpGeneration

    # Verified publisher MD5 and member SHA-256 before loading this legacy checkpoint.
    state = torch.load(RUN / GROVER, map_location='cpu', weights_only=False)
    args = state['args']
    args.cuda = False
    args.bond_drop_rate = 0
    args.fingerprint_source = 'both'
    args.no_cache = True
    model = GroverFpGeneration(args).eval()
    source = state['state_dict']
    weights = {}
    for name, value in model.named_parameters():
        if name in source:
            weights[name] = source[name]
        elif name == 'readout.cached_zero_vector' and not value.requires_grad and torch.count_nonzero(value) == 0:
            weights[name] = value
        else:
            raise ValueError(f'Unverified encoder parameter: {name}')
    for name, value in model.named_buffers():
        if name in source:
            weights[name] = source[name]
        elif torch.equal(value, torch.zeros_like(value)):
            weights[name] = value
        else:
            raise ValueError(f'Unverified nonzero encoder buffer: {name}')
    model.load_state_dict(weights, strict=True)
    fg_features = rdkit_functional_group_label_features_generator(smiles)
    point = MoleculeDatapoint([smiles], features=fg_features)
    _, batch, features, _, _ = MolCollator(args=args, shared_dict={})([point])
    with torch.inference_mode():
        atom, _, embedding = model(batch, features)
    start, size = batch[5][0]
    per_atom = atom[start:start + size].numpy()
    # The publisher fingerprint writer uses the first atom tensor twice.
    result = {'embedding': np.concatenate((per_atom, per_atom), axis=1), 'total_embedding': embedding[0].numpy()}
    if result['embedding'].shape != (size, 2400) or result['total_embedding'].shape != (4885,):
        raise ValueError('Author GROVER dimensions differ from the released EZSpecificity checkpoint inputs')
    if not all(np.isfinite(values).all() for values in result.values()):
        raise ValueError('Author GROVER features contain nonfinite values')
    logging.getLogger(__name__).info('Loaded %d GROVER tensors', len(weights))
    return result


def notebook_functions(indices, required, bindings):
    cells = json.loads((RUN / 'src/example.ipynb').read_bytes())['cells']
    functions = [node for index in indices for node in ast.parse(''.join(cells[index]['source'])).body
                 if isinstance(node, ast.FunctionDef) and node.name in required]
    if {node.name for node in functions} != set(required):
        raise ValueError('Verified author notebook does not contain the expected preparation functions')
    exec(compile(ast.Module(body=functions, type_ignores=[]), 'verified_author_example.ipynb', 'exec'), bindings)
    return bindings


def prepare_complexes(source, index, smiles):
    from easydict import EasyDict
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFMCS
    import torch

    from Datasets.Structure.structure import _single_seq_process, _single_str_process

    structure = RUN / DEMO / 'Structure'
    paths = {name: structure / 'str_tmp_data' / name for name in ('raw_ligand', 'pocket', 'ligand')}
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    wanted = ('single_extract_pocket', 'distance', 'single_match', 'AssignBondOrdersFromTemplate', 'alignment_number_system',
              'assign_idx', 'check')
    bindings = notebook_functions((14, 15), wanted, {'structure_dir': structure.as_posix(), 'Chem': Chem,
                                                    'rdFMCS': rdFMCS, 'RDLogger': RDLogger})
    data = EasyDict({'pdb_dir': str(paths['pocket']), 'ligand_dir': str(paths['ligand'])})
    complexes = []
    for row in source['selected_rows']:
        dock_id = row['dock_index']
        path = (structure / f'complex/{dock_id}.pdb').as_posix()
        if bindings['single_extract_pocket']([path]) or bindings['single_match']((dock_id, smiles)):
            raise ValueError(f'Author pocket extraction or ligand mapping failed: {dock_id}')
        code, output = _single_str_process((row['csv_row'], EasyDict(data=data), index, row['enzyme_index'], row['demo_label'], dock_id))
        if code or output[1] != dock_id:
            raise ValueError(f'Author complex featurization rejected a verified dock index: {dock_id}')
        complex_features = output[2]
        align_index_dtypes(complex_features, torch)
        complexes.append((dock_id, complex_features))
    _, ligand = _single_seq_process((index, smiles))
    if ligand is None:
        raise ValueError('Author ligand-only feature preparation failed')
    align_index_dtypes(ligand, torch)
    return write_lmdb('structure_features.lmdb', complexes), write_lmdb('str_features.lmdb', [(index, ligand)])


def align_index_dtypes(features, torch):
    # The author's Linux NumPy defaults to 64-bit integer indices. Windows NumPy
    # 1.x may supply int32 to one_hot and graph indexing. Preserve values.
    for name, tensor in features:
        if isinstance(tensor, torch.Tensor) and tensor.dtype == torch.int32:
            features[name] = tensor.long()


def native_example_config(config, input_path, enzyme_db, reaction_db, grover_db, morgan,
                          complex_db, ligand_db, high_quality):
    from easydict import EasyDict
    import torch

    config.num_cpus = 0
    config.num_gpus = 0
    config.device = torch.device('cpu')
    structure_dir = RUN / DEMO / 'Structure/str_tmp_data'
    config.data = EasyDict(tag='example', representer='structure_sequence', train_data_path=str(input_path),
        val_data_path=str(input_path), test_data_path=str(input_path), enzyme_lmdb_path=str(enzyme_db),
        reaction_lmdb_path=str(reaction_db), grover_path=str(grover_db), morgan_path=str(morgan),
        structure_processed_path=str(complex_db), sequence_processed_path=str(ligand_db),
        pdb_dir=str(structure_dir / 'pocket'), ligand_dir=str(structure_dir / 'ligand'), high_quality_id_path=str(high_quality),
        full_data=True, fake_sequence_ratio=0, sample_weight=[1.0, 1.0], batch_size=16,
        max_substrate_length=280, max_enzyme_length=1450, features=['morgan', 1024, 'grover_mean', 4885],
        atom_features=['grover', 2400])
    return config


def native_example_logits(model, config, selected_rows):
    import torch
    from Datasets.brenda import Singledataset

    datamodule = Singledataset(config)
    loader = datamodule.test_dataloader()
    if list(datamodule.test_prediction_df['Dock Index']) != [row['dock_index'] for row in selected_rows]:
        raise ValueError('Native author loader did not retain the same verified rows')
    logits = []
    with torch.inference_mode():
        for batch in loader:
            scores, _ = model(batch)
            logits.extend(scores.flatten().tolist())
    if not torch.isfinite(torch.tensor(logits)).all() or len(logits) != len(selected_rows):
        raise ValueError('Native inference returned invalid logits')
    return logits


def infer():
    from importlib.metadata import version
    import numpy as np
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    import torch

    started = perf_counter()
    torch.set_num_threads(2)
    source = verified_preparation()
    esm = json.loads((RUN / 'esm_receipt.json').read_bytes())
    sys.path[:0] = [str(RUN / 'src'), str(RUN / 'src/other_softwares/grover_software')]
    from Datasets.utils import convert_protein_sequence_to_number, get_neighbor_list, check_smile_equal, parse_smile
    from Models.ss import SS
    from utils import load_config

    raw_config = load_config(str(RUN / CONFIG))
    torch.manual_seed(raw_config.seed)
    smiles_rows = read_rows((RUN / DEMO / 'Substrates.csv').read_bytes())
    substrate_id = source['selected_substrate_index']
    smiles = smiles_rows[substrate_id]['Substrate_SMILES']
    input_path = RUN / 'selected_holdout.csv'
    tests = read_rows(input_path.read_bytes())
    for selected, row in zip(source['selected_rows'], tests, strict=True):
        if int(row['Dock Index']) != selected['dock_index']:
            raise ValueError('Prepared author control row changed')
        selected['demo_label'] = int(row['Label'])
    enzymes = read_rows((RUN / DEMO / 'Enzymes.csv').read_bytes())
    embeddings = []
    for item in esm['features']:
        path = ROOT / item['path']
        seq = enzymes[item['enzyme_index']]['Protein sequence']
        if digest(path) != item['sha256'] or sha256(seq.encode('ascii')).hexdigest() != item['sequence_sha256']:
            raise ValueError('Author sequence embedding cache failed input identity check')
        embeddings.append((item['enzyme_index'], {'embedding': np.load(path, allow_pickle=False), 'active_site': 1,
                           'sequence': convert_protein_sequence_to_number(seq)}))
    enzyme_db = write_lmdb('enzyme_features.lmdb', embeddings)
    complex_db, ligand_db = prepare_complexes(source, substrate_id, smiles)
    print('Author structures aligned and represented for all four rows.', flush=True)

    # Execute the released graph function. Drop only its optional logging setup.
    code = ast.parse((RUN / 'src/Datasets/create_features.py').read_text(encoding='utf-8'))
    func, = [fn for fn in code.body if isinstance(fn, ast.FunctionDef) and fn.name == 'get_reaction_feature_single']
    if len(func.body) < 3 or not isinstance(func.body[0], ast.ImportFrom) or func.body[0].module != 'transformers':
        raise ValueError('Unexpected author graph feature function')
    func.body = func.body[2:]
    context = dict(np=np, Chem=Chem, RDLogger=RDLogger, parse_smile=parse_smile,
                   get_neighbor_list=get_neighbor_list, check_smile_equal=check_smile_equal)
    exec(compile(ast.Module(body=[func], type_ignores=[]), 'verified_author_create_features.py', 'exec'), context)
    _, _, _, reaction = context[func.name]((f'{smiles}>>{smiles}', smiles, smiles, True))
    if reaction is None:
        raise ValueError('Author substrate graph feature extraction failed')
    reaction_db = write_lmdb('reaction_features.lmdb', [(substrate_id, reaction)])
    grover_db = write_lmdb('grover_fingerprint.lmdb', [(substrate_id, original_grover(smiles))])
    print('Author substrate graph and original GROVER features generated.', flush=True)
    morgan = []
    for row in smiles_rows:
        fingerprint = AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(row['Substrate_SMILES']), 2, 1024)
        bits = np.zeros((0,), dtype=np.int8)
        DataStructs.ConvertToNumpyArray(fingerprint, bits)
        morgan.append(bits)
    morgan_path = RUN / 'morgan_fingerprint.npy'
    np.save(morgan_path, np.array(morgan), allow_pickle=False)
    high_quality = RUN / 'verified_structure_ids.txt'
    high_quality.write_text(''.join(f"{row['dock_index']}\n" for row in source['selected_rows']), encoding='ascii')

    native_example_config(raw_config, input_path, enzyme_db, reaction_db, grover_db, morgan_path,
                          complex_db, ligand_db, high_quality)
    model = SS(raw_config).eval()
    model.load_state_dict(torch.load(RUN / CHECKPOINT, weights_only=True, map_location='cpu')['state_dict'], strict=True)
    logits = native_example_logits(model, raw_config, source['selected_rows'])
    rows = [{**entry, 'raw_native_score': score, 'absolute_difference_from_author_demo': abs(score - entry['author_example_score'])}
            for entry, score in zip(source['selected_rows'], logits, strict=True)]
    result = OUTPUT / 'esibank_author_demo_scores.csv'
    with result.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    write_json(OUTPUT / 'esibank_author_demo_receipt.json', {'dataset_id': 'D04', 'device': 'cpu', 'publisher_release': 17981381,
        'author_demo_rows': source['author_demo_rows'], 'selected_and_scored_rows': len(rows), 'native_inference_executed': True,
        'formal_full_esibank_evaluation_executed': False, 'demo_labels_used_for_metrics': False,
        'released_checkpoint_selection': 'best-checkpoint.ckpt as selected by the original main_testing.py',
        'maximum_absolute_difference_from_author_demo': max(row['absolute_difference_from_author_demo'] for row in rows),
        'windows_numpy_int32_indices_widened_to_author_linux_int64': True,
        'results': record(result), 'original_pocket_features_used_for_all_selected_rows': True,
        'preparation': record(RUN / 'source_preparation.json'), 'esm': record(RUN / 'esm_receipt.json'),
        'recovered_grover_source': record(RUN / 'src/other_softwares/grover_software/grover/data/task_labels.py', publisher_git_blob=TASK_BLOB),
        'installed_versions': {name: version(name) for name in ('torch', 'rdkit', 'lmdb', 'descriptastorus', 'pandas-flavor', 'xarray')},
        'wall_time_seconds': round(perf_counter() - started, 3)})
    print(f'Native EZSpecificity inferred {len(rows)} author control rows.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'audit-overlap', 'audit-full-config', 'esm', 'infer'))
    args = parser.parse_args()
    {'prepare': prepare, 'audit-overlap': audit_overlap, 'audit-full-config': audit_full_config,
     'esm': esm_stage, 'infer': infer}[args.stage]()
