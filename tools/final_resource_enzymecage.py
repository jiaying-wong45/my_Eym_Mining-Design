"""Audit the released EnzymeCAGE inputs and verify the original checkpoint architecture."""

import argparse
from collections import Counter
import csv
from hashlib import file_digest, sha1, sha256
from io import TextIOWrapper
from importlib.metadata import version
import json
from pathlib import Path, PurePosixPath
from pickletools import genops
import re
import sys
from zipfile import ZipFile

import yaml


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'results/final_data_completion'
INCOMING = ROOT / 'tmp/public_model_bundle_20261204/incoming'
DATASET = ROOT / 'output/P0-benchmarks/archives/D02-D03_EnzymeCAGE_dataset.zip'
SOURCE = INCOMING / 'cage_repo.zip'
CHECKSUMS = INCOMING / 'cage_sha_manifest.json'
DRIVE_CHECKPOINTS = INCOMING / 'cage_ckpts_drive.zip'
HF_RELEASE = 'ac96042514a7ae321de2b79f78e746f1a790ef96'
RHEA_FILES = 'dataset/RHEA/2025-02-05'
BENCHMARKS = {'D02': 'Orphan-335', 'D03': 'Enzyme-405'}
CONFIG_FIELDS = ('protein_gvp_feat', 'esm_node_feature', 'esm_mean_feature')
MODEL_FIELDS = ('use_esm', 'use_structure', 'use_drfp', 'use_prods_info', 'esm_model', 'interaction_method',
                'rxn_inner_interaction', 'pocket_inner_interaction')


def digest(path):
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def author_source(destination=None):
    tree_path = OUTPUT / 'source_checks/D02_D03_EnzymeCAGE_author_tree.json'
    tree = json.loads(tree_path.read_bytes())
    members = {item['path']: item for item in tree['tree'] if item['type'] == 'blob'}
    stamped, configurations = {}, {}
    with ZipFile(SOURCE) as release:
        for relative, item in members.items():
            parts = PurePosixPath(relative)
            is_module = parts.parts[0] == 'enzymecage' and parts.suffix == '.py'
            is_config = relative in {f'config/infer/{name}.yaml' for name in BENCHMARKS.values()}
            if not (is_module or is_config):
                continue
            binary = release.read(f'EnzymeCAGE-HEAD/{relative}')
            oid = sha1(f'blob {len(binary)}\0'.encode('ascii') + binary).hexdigest()
            if oid != item['sha'] or len(binary) != item['size'] or '..' in parts.parts:
                raise ValueError(f'EnzymeCAGE source Git object differs: {relative}')
            stamped[relative] = oid
            if is_config:
                configurations[parts.stem] = yaml.safe_load(binary)
            elif destination is not None:
                path = destination.joinpath(*parts.parts)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(binary)
    if set(configurations) != set(BENCHMARKS.values()):
        raise ValueError('The author source archive is missing an official inference configuration')
    return configurations, {'tree': tree['sha'], 'verified_git_objects': stamped, 'archive_sha256': digest(SOURCE),
                            'archive_path': SOURCE.relative_to(ROOT).as_posix()}


def checkpoint_records():
    manifest = json.loads(CHECKSUMS.read_bytes())
    headers = CHECKSUMS.with_suffix('.json.headers').read_text(encoding='utf-8')
    manifest_hash = sha1(f'blob {CHECKSUMS.stat().st_size}\0'.encode('ascii') + CHECKSUMS.read_bytes()).hexdigest()
    if f'X-Repo-Commit: {HF_RELEASE}' not in headers or f'ETag: "{manifest_hash}"' not in headers:
        raise ValueError('EnzymeCAGE checksum manifest does not match its published Git revision')
    found = []
    for row in manifest['files']:
        seed = int(PurePosixPath(row['path']).parts[1].removeprefix('seed_'))
        path = INCOMING / f'cage_seed{seed}.pth'
        if path.stat().st_size != row['size_bytes'] or digest(path) != row['sha256']:
            raise ValueError(f'EnzymeCAGE checkpoint failed its publisher SHA-256: {path.name}')
        with ZipFile(path) as bundle:
            if damaged := bundle.testzip():
                raise ValueError(f'EnzymeCAGE checkpoint ZIP member CRC failed: {damaged}')
        found.append({**row, 'seed': seed, 'local_path': path.relative_to(ROOT).as_posix(),
                      'official_link': f'https://huggingface.co/GENTEL-Lab/EnzymeCAGE/resolve/{HF_RELEASE}/{row["path"]}',
                      'member_crcs_verified': True})
    if sorted(r['seed'] for r in found) != list(range(40, 45)):
        raise ValueError('EnzymeCAGE publisher manifest has an unexpected checkpoint set')
    return found


def drive_archive_receipt(checkpoints):
    headers = DRIVE_CHECKPOINTS.with_suffix('.zip.headers').read_text(encoding='utf-8')
    ranges = re.findall(r'(?im)^content-range:\s*bytes\s+\d+-\d+/(\d+)', headers)
    if not ranges or DRIVE_CHECKPOINTS.stat().st_size != int(ranges[-1]):
        raise ValueError('Downloaded EnzymeCAGE Drive archive differs from the official range total')
    slots = {}
    with ZipFile(DRIVE_CHECKPOINTS) as archive:
        for member in archive.infolist():
            if member.is_dir():
                continue
            with archive.open(member) as stream:
                slots[member.filename] = {'bytes': member.file_size, 'sha256': file_digest(stream, 'sha256').hexdigest()}
    if len(slots) != 20 or any(slots[f'checkpoints/{item["path"]}']['sha256'] != item['sha256'] for item in checkpoints):
        raise ValueError('EnzymeCAGE Drive archive membership or shared checkpoints differ')
    return {'official_link': 'https://drive.google.com/file/d/1LLsS_MMKEbFpU2iIOF9ro46cO86S-SCt/view',
            'local_path': DRIVE_CHECKPOINTS.relative_to(ROOT).as_posix(), 'sha256': digest(DRIVE_CHECKPOINTS),
            'bytes': DRIVE_CHECKPOINTS.stat().st_size, 'all_files_read_with_zip_crc': True,
            'byte_identical_hub_checkpoints': len(checkpoints), 'members': slots}


def table(archive, path):
    with archive.open(path) as binary, TextIOWrapper(binary, encoding='utf-8-sig', newline='') as text:
        yield from csv.DictReader(text)


def serialized_reactions(archive, member):
    raw = archive.read(member)
    # Scan strings without importing modules or executing pickle reconstruction.
    return {value for _, value, _ in genops(raw) if isinstance(value, str) and value.count('>>') == 1}


def audit_tables(configurations):
    pinned = json.loads((ROOT / 'results/p0_public_benchmarks/cage_baseline.json').read_bytes())
    checksum = digest(DATASET)
    if checksum != pinned['archive_sha256']:
        raise ValueError('EnzymeCAGE dataset archive differs from the frozen official split release')
    tables = {}
    with ZipFile(DATASET) as archive:
        names = set(archive.namelist())
        rhea_basenames = {PurePosixPath(name).name for name in names if name.startswith(RHEA_FILES + '/')}
        pocket_prefix = f'{RHEA_FILES}/pockets/pocket/'
        pocket_ids = {Path(name).stem for name in names if name.startswith(pocket_prefix) and name.endswith('.pdb')}
        protein_sequences = {row['UniprotID']: row['sequence'] for row in table(archive, f'{RHEA_FILES}/all_enzymes.csv')}
        sequences_with_pocket = {protein_sequences[uid] for uid in pocket_ids & protein_sequences.keys()}
        example = configurations['Enzyme-405']
        sdf_path = example['mol_conformation']
        conformers = {row['SMILES'] for row in table(archive, f'{sdf_path}/mol2id.csv')
                      if f'{sdf_path}/{row["ID"]}.sdf' in names}
        fp_keys = serialized_reactions(archive, example['rxn_fp'])
        center_keys = serialized_reactions(archive, example['reaction_center'])
        for dataset, name in BENCHMARKS.items():
            config = configurations[name]
            input_path = config['data_path'].removeprefix('./')
            evaluation = f'dataset/internal-test-set/{name}/{name}.csv'
            stats = Counter()
            uids, reactions = set(), set()
            for row in table(archive, evaluation):
                uid, reaction = row['UniprotID'], row['CANO_RXN_SMILES']
                uids.add(uid)
                reactions.add(reaction)
                molecules = [part.replace('*', 'C') for side in reaction.split('>>') for part in side.split('.')
                             if part != '[*H2]']
                has_sdf = reaction.count('>>') == 1 and bool(molecules) and all(mol in conformers for mol in molecules)
                stats['official_rows'] += 1
                stats['pocket_pdb_present'] += uid in pocket_ids
                stats['no_own_pdb_but_identical_catalogue_sequence_has_pocket'] += (
                    uid not in pocket_ids and row['sequence'] in sequences_with_pocket)
                stats['exact_sequence_in_author_protein_catalogue'] += protein_sequences.get(uid) == row['sequence']
                stats['drfp_title_present_in_serialized_store'] += reaction in fp_keys
                stats['reaction_center_title_present_in_serialized_store'] += reaction in center_keys
                stats['all_loader_sdf_members_present'] += has_sdf
                stats['pocket_drfp_and_sdf_members_present'] += has_sdf and reaction in fp_keys and uid in pocket_ids
            if stats['official_rows'] != {'D02': 335, 'D03': 15921}[dataset]:
                raise ValueError(f'Frozen author split count differs: {name}')
            tables[dataset] = {'split': name, 'source_table': evaluation, 'configured_inference_table': input_path,
                'configured_inference_table_present': input_path in names, 'distinct_accessions': len(uids),
                'accessions_with_pocket_pdb': len(uids & pocket_ids), 'distinct_author_reaction_keys': len(reactions),
                'coverage': dict(stats), 'required_protein_feature_stores': {
                    key: {'configured_path': config[key],
                          'matching_basename_in_dataset_archive': PurePosixPath(config[key]).name in rhea_basenames}
                    for key in CONFIG_FIELDS}}
    return {'archive': DATASET.relative_to(ROOT).as_posix(), 'archive_sha256': checksum, 'archive_members': len(names),
            'archive_pocket_pdb_members': len(pocket_ids), 'archive_SDF_index_with_members': len(conformers),
            'splits': tables, 'pickle_objects_executed': False}


def strict_native_load(checkpoints, configs, source_path):
    import torch
    from torch_geometric.data import HeteroData
    from torch_geometric.loader import DataLoader

    sys.path.insert(0, str(source_path))
    from enzymecage.model import EnzymeCAGE

    model_a, model_b = ({key: configs[name][key] for key in MODEL_FIELDS} for name in BENCHMARKS.values())
    if model_a != model_b:
        raise ValueError('The two original evaluation configurations request different model architectures')
    model = EnzymeCAGE(**model_a, device='cpu').eval()
    runtime = {name: version(name) for name in ('torch', 'torch-geometric', 'torch-scatter', 'torch-cluster')}
    # Exercise the original feature interface with synthetic tensors and no assay data.
    graph = HeteroData()
    xyz = torch.tensor([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    graph.node_xyz = xyz
    graph.esm_feature = torch.zeros(model.esm_dim)
    graph.reaction_feature = torch.zeros(2048)
    graph['protein'].num_nodes = 3
    graph['protein'].node_s = torch.zeros(3, 6)
    graph['protein'].node_v = torch.zeros(3, 3, 3)
    graph['protein'].esm_node_feature = torch.zeros(3, model.esm_dim)
    graph['protein', 'p2p', 'protein'].edge_index = torch.tensor([[0, 1, 2], [1, 2, 0]])
    graph['protein', 'p2p', 'protein'].edge_s = torch.zeros(3, 32)
    graph['protein', 'p2p', 'protein'].edge_v = torch.zeros(3, 1, 3)
    for side in ('substrates', 'products'):
        graph[side].x = torch.ones(3, 1, dtype=torch.long)
        graph[side].positions = xyz
        graph[side].reacting_center = torch.tensor([1., 0., 0.])
    loader = DataLoader([graph], batch_size=1, follow_batch=['reaction_feature', 'esm_feature'])
    for checkpoint in checkpoints:
        state = torch.load(ROOT / checkpoint['local_path'], weights_only=True, map_location='cpu')
        model.load_state_dict(state, strict=True)
        loaded = model.state_dict()
        identical = sum(
            tensor.dtype == loaded[key].dtype
            and torch.equal(tensor.contiguous().reshape(-1).view(torch.uint8),
                            loaded[key].contiguous().reshape(-1).view(torch.uint8))
            for key, tensor in state.items()
        )
        if identical != len(state) or len(loaded) != len(state):
            raise ValueError(f'Native tensor equality failed for {checkpoint["path"]}')
        output = model.predict(loader)
        if output.shape != (1,) or not torch.isfinite(output).all():
            raise ValueError(f'Invalid synthetic forward output for {checkpoint["path"]}')
        checkpoint.update(strict_native_load=True, tensor_count=len(state), bitwise_equal_tensors=identical,
                          synthetic_forward_output_sha256=sha256(output.numpy().astype('<f4').tobytes()).hexdigest())
    return {'device': 'cpu', 'runtime': runtime, 'constructor': model_a, 'synthetic_graph_forward_executed': True,
            'synthetic_graphs_per_checkpoint': 1, 'assay_inputs_used_for_forward': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', action='store_true')
    args = parser.parse_args()
    source_path = ROOT / 'tmp/enzymecage_verified_author_source' if args.native else None
    configs, source = author_source(source_path)
    checkpoints = checkpoint_records()
    audit = {'author_source': source, 'author_checkpoint_release': HF_RELEASE, 'author_checksum_manifest_sha256': digest(CHECKSUMS),
             'author_drive_archive': drive_archive_receipt(checkpoints), 'checkpoints': checkpoints,
             'dataset_inputs': audit_tables(configs), 'new_benchmark_inference_executed': False}
    if args.native:
        audit['native_load'] = strict_native_load(checkpoints, configs, source_path)
    receipt = OUTPUT / ('enzymecage_native_input_audit.json' if args.native else 'enzymecage_input_preflight.json')
    receipt.write_bytes((json.dumps(audit, indent=2) + '\n').encode('utf-8'))
    print(json.dumps({'splits': {key: row['coverage'] for key, row in audit['dataset_inputs']['splits'].items()},
                      'native_loads': sum(row.get('strict_native_load', False) for row in checkpoints)}))


if __name__ == '__main__':
    main()
