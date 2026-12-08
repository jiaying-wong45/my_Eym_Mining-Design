"""Compare the original EnzymeCAGE classifier under both verified D03 pocket layouts."""

import csv
from hashlib import sha256
from importlib.metadata import version
from io import TextIOWrapper
import json
from pathlib import Path
import sys
from time import perf_counter
from zipfile import ZipFile

import pandas as pd
import torch
from torch_geometric.loader import DataLoader

from tools.final_resource_cage_esmc_pocket_audit import MASTER_ID, RECEIPT, RUN
from tools.final_resource_cage_pockets import D03, DESTINATION, write_json
from tools.final_resource_enzymecage import DATASET, MODEL_FIELDS, OUTPUT, RHEA_FILES, ROOT, author_source, checkpoint_records, digest


GRAPH_RECEIPT = OUTPUT / 'enzymecage_pocket_feature_run.json'
SCORES = OUTPUT / 'enzymecage_d03_kojibiose_scores.csv'
SCORE_RECEIPT = OUTPUT / 'enzymecage_d03_kojibiose_classifier_audit.json'
MODES = ('published_pocket_indexing', 'residue_aligned_pocket_indexing')
REACTION = 'CANO_RXN_SMILES'


def original_inputs(archive, work):
    with archive.open(D03) as binary:
        rows = list(csv.DictReader(TextIOWrapper(binary, encoding='utf-8-sig')))
    selected = [row for row in rows if row['MASTER_ID'] == MASTER_ID]
    reactions = {row[REACTION] for row in selected}
    if len(reactions) != 1:
        raise ValueError('Expected one preserved canonical reaction for the frozen D03 query')
    components = set(next(iter(reactions)).replace('>>', '.').split('.'))
    source = f'{RHEA_FILES}/feature/reaction'
    conformer_source = f'{source}/molecule_conformation'
    with archive.open(f'{conformer_source}/mol2id.csv') as binary:
        structures = [row for row in csv.DictReader(TextIOWrapper(binary, encoding='utf-8-sig'))
                      if row['SMILES'] in components]
    if len(structures) != len(components) or {row['SMILES'] for row in structures} != components:
        raise ValueError('Released structure index does not uniquely cover the D03 reaction')
    conformers = work / 'conformers'
    conformers.mkdir(parents=True, exist_ok=True)
    prepared = {}
    for member in ('drfp/rxn2fp.pkl', 'reacting_center/reacting_center.pkl',
                   *(f'molecule_conformation/{row["ID"]}.sdf' for row in structures)):
        data = archive.read(f'{source}/{member}')
        output = (conformers if member.endswith('.sdf') else work) / Path(member).name
        output.write_bytes(data)
        prepared[member] = sha256(data).hexdigest()
    with (conformers / 'mol2id.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=structures[0])
        writer.writeheader()
        writer.writerows(structures)
    return selected, conformers, prepared


def protein_inputs(audit, graph_run, rows):
    sequences = {row['UniprotID']: row['sequence'] for row in rows}
    if len(sequences) != len(rows):
        raise ValueError('Author dataset adapter requires one independent accession per selected input row')
    means, graphs = {}, {}
    pockets = {mode: {} for mode in MODES}
    for record in audit['records']:
        uid = record['uid']
        sequence = sequences[uid]
        path = ROOT / record['feature_file']
        if sha256(sequence.encode('ascii')).hexdigest() != record['sequence_sha256'] or digest(path) != record['feature_sha256']:
            raise ValueError(f'ESM-C input does not match the verified feature record: {uid}')
        data = torch.load(path, weights_only=True, map_location='cpu', mmap=True)
        means[sequence] = data['author_sequence_mean']
        for mode in MODES:
            pockets[mode][uid] = data[mode]
    for filename, expected_hash in graph_run['shard_receipts'].items():
        path = DESTINATION / filename
        if digest(path) != expected_hash:
            raise ValueError(f'Changed graph receipt: {filename}')
        meta = json.loads(path.read_bytes())
        selected = [(row['uid'], row['sequence_sha256']) for row in meta['records'] if row['uid'] in sequences
                    and row['sequence_sha256'] == sha256(sequences[row['uid']].encode('ascii')).hexdigest()]
        if not selected:
            continue
        feature_file = path.with_suffix('.pt')
        if digest(feature_file) != meta['graph_file_sha256']:
            raise ValueError(f'Changed graph shard: {filename}')
        data = torch.load(feature_file, weights_only=True, map_location='cpu', mmap=True)
        for key in selected:
            graphs[key[0]] = data[key]
    if any(set(records) != set(sequences) for records in (graphs, *pockets.values())):
        raise ValueError('Prepared feature scope does not match all original kojibiose pairs')
    return graphs, means, pockets


def main():
    started = perf_counter()
    torch.set_num_threads(2)
    feature_audit = json.loads(RECEIPT.read_bytes())
    if not feature_audit['complete_for_query'] or digest(DATASET) != feature_audit['author_split_archive_sha256']:
        raise ValueError('Complete verified D03 feature cache is required')
    if digest(GRAPH_RECEIPT) != feature_audit['pocket_graph_receipt_sha256']:
        raise ValueError('GVP run differs from the ESM-C audit input')
    work = RUN / 'classifier'
    work.mkdir(parents=True, exist_ok=True)
    source_dir = work / 'author_source'
    conf, source = author_source(source_dir)
    sys.path.insert(0, str(source_dir))
    from enzymecage.dataset.geometric import load_geometric_dataset
    from enzymecage.model import EnzymeCAGE

    with ZipFile(DATASET) as archive:
        rows, conformers, reaction_assets = original_inputs(archive, work)
    if len(rows) != feature_audit['source_pair_rows']:
        raise ValueError('D03 classifier and ESM-C audit input rows differ')
    graphs, means, pockets = protein_inputs(feature_audit, json.loads(GRAPH_RECEIPT.read_bytes()), rows)
    frame = pd.DataFrame(rows)
    frame['Label'] = frame['Label'].astype(float)
    follow = ['protein', 'reaction_feature', 'esm_feature', 'substrates', 'products']
    settings = {key: conf['Enzyme-405'][key] for key in MODEL_FIELDS}
    model = EnzymeCAGE(**settings, device='cpu').eval()
    datasets = {mode: load_geometric_dataset(frame, graphs, str(work / 'rxn2fp.pkl'), str(conformers),
                pockets[mode], means, str(work / 'reacting_center.pkl')) for mode in MODES}
    if any(len(dataset) != len(rows) for dataset in datasets.values()):
        raise ValueError('Author input adapter dropped one or more frozen rows')
    checkpoint_outputs = {}
    checkpoints = checkpoint_records()
    for checkpoint in checkpoints:
        weights = torch.load(ROOT / checkpoint['local_path'], weights_only=True, map_location='cpu')
        model.load_state_dict(weights, strict=True)
        for mode, dataset in datasets.items():
            loader = DataLoader(dataset, batch_size=8, shuffle=False, follow_batch=follow)
            with torch.inference_mode():
                values = model.predict(loader).flatten()
            if values.shape != (len(rows),) or not torch.isfinite(values).all():
                raise ValueError(f'Invalid author classifier outputs: seed {checkpoint["seed"]}, {mode}')
            checkpoint_outputs[(mode, checkpoint['seed'])] = values
        print(f'D03 EnzymeCAGE seed {checkpoint["seed"]}: both feature layouts scored', flush=True)

    with SCORES.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['rhea_master_id', 'source_accession', *[f'{mode}_seed_{seed}' for mode, seed in checkpoint_outputs]])
        writer.writerows([MASTER_ID, row['UniprotID'], *(values[i].item() for values in checkpoint_outputs.values())]
                         for i, row in enumerate(rows))
    differences = {str(row['seed']): round((checkpoint_outputs[(MODES[0], row['seed'])]
                   - checkpoint_outputs[(MODES[1], row['seed'])]).abs().max().item(), 8) for row in checkpoints}
    report = {'dataset_id': 'D03', 'rhea_master_id': MASTER_ID, 'scope': feature_audit['scope'],
              'author_checkpoint_forward_executed': True, 'benchmark_evaluation_executed': False,
              'author_unreleased_caches_used': False, 'rows_scored_in_each_mode': len(rows),
              'score_counts': len(rows) * len(checkpoint_outputs), 'device': 'cpu', 'batch_size': 8,
              'versions': {name: version(name) for name in ('torch', 'torch-geometric', 'rdkit')},
              'author_git_tree': source['tree'], 'verified_reaction_asset_hashes': reaction_assets,
              'checkpoint_sha256_by_seed': {str(row['seed']): row['sha256'] for row in checkpoints},
              'max_absolute_score_difference_by_seed': differences,
              'protein_feature_audit_sha256': digest(RECEIPT), 'scores_sha256': digest(SCORES),
              'seconds': round(perf_counter() - started, 3)}
    write_json(SCORE_RECEIPT, report)
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
