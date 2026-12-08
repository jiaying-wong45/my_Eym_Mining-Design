"""Reproduce the author demo logits using the original GROVER batch width."""

import csv
import json
import sys

import numpy as np
import torch

from tools.final_resource_esibank_demo import (CHECKPOINT, CONFIG, DEMO, GROVER, OUTPUT, ROOT, RUN, digest,
    native_example_config, native_example_logits, read_rows, record, verified_preparation, write_json, write_lmdb)
from tools.final_resource_esibank_grover_audit import (ABS_TOL, AUTHOR_BATCH_SIZE, author_model, contexts,
    numeric_payload, read_db)


RESULTS = OUTPUT / 'esibank_author_demo_context_scores.csv'
RECEIPT = OUTPUT / 'esibank_author_demo_context_receipt.json'
ORIGINAL = OUTPUT / 'esibank_author_demo_receipt.json'


def main():
    torch.set_num_threads(2)
    source = verified_preparation()
    original = json.loads(ORIGINAL.read_bytes())
    previous_path = ROOT / original['results']['path']
    if digest(previous_path) != original['results']['sha256']:
        raise ValueError('The original singleton demo scores differ from the verified receipt')
    previous = read_rows(previous_path.read_bytes())
    catalogue = RUN / DEMO / 'Substrates.csv'
    compounds = [row['Substrate_SMILES'] for row in read_rows(catalogue.read_bytes()) if row['Substrate_SMILES']]
    catalogue_context, geometry = contexts(compounds)
    index = source['selected_substrate_index']
    smiles, author_width = catalogue_context[index]
    singleton_width = geometry[smiles][0]
    cached_width = RUN / 'grover_fingerprint.lmdb'
    with read_db(cached_width) as archive, archive.begin() as read:
        baseline_vector = numeric_payload(read.get(str(index).encode('ascii')))

    print('Generating the selected molecule with the original GROVER batch width.', flush=True)
    encode, _ = author_model()
    singleton, = encode([smiles], singleton_width)
    author_vector, = encode([smiles], author_width)
    del encode
    singleton_error = {field: float(np.max(np.abs(v - baseline_vector[field]))) for field, v in singleton.items()}
    feature_deltas = {field: float(np.max(np.abs(v - baseline_vector[field]))) for field, v in author_vector.items()}
    if max(singleton_error.values()) > ABS_TOL:
        raise ValueError('Fresh singleton encoding differs from the original trial')
    (RUN / 'demo_batch_context').mkdir(exist_ok=True)
    context_db = write_lmdb('demo_batch_context/grover_fingerprint.lmdb', [(index, author_vector)])

    sys.path.insert(0, str(RUN / 'src'))
    from Models.ss import SS
    from utils import load_config

    original_cfg = load_config(str(RUN / CONFIG))
    torch.manual_seed(original_cfg.seed)
    fixed_inputs = {'input_path': RUN / 'selected_holdout.csv', 'enzyme_db': RUN / 'enzyme_features.lmdb',
        'reaction_db': RUN / 'reaction_features.lmdb', 'morgan': RUN / 'morgan_fingerprint.npy',
        'complex_db': RUN / 'structure_features.lmdb', 'ligand_db': RUN / 'str_features.lmdb',
        'high_quality': RUN / 'verified_structure_ids.txt'}
    native_example_config(original_cfg, grover_db=cached_width, **fixed_inputs)
    model = SS(original_cfg).eval()
    model.load_state_dict(torch.load(RUN / CHECKPOINT, weights_only=True, map_location='cpu')['state_dict'], strict=True)
    singleton_logits = native_example_logits(model, original_cfg, source['selected_rows'])
    original_cfg.data.grover_path = str(context_db)
    context_logits = native_example_logits(model, original_cfg, source['selected_rows'])
    rows = []
    for old, expected, baseline, corrected in zip(previous, source['selected_rows'], singleton_logits, context_logits, strict=True):
        if int(old['dock_index']) != expected['dock_index'] or float(old['author_example_score']) != expected['author_example_score']:
            raise ValueError('The selected reference output has changed')
        author_logit = expected['author_example_score']
        previous_logit = float(old['raw_native_score'])
        rows.append({'csv_row': expected['csv_row'], 'dock_index': expected['dock_index'], 'enzyme_index': expected['enzyme_index'],
            'published_logit': author_logit, 'previous_singleton_logit': previous_logit, 'recomputed_singleton_logit': baseline,
            'author_batch_context_logit': corrected, 'singleton_absolute_difference': abs(baseline - author_logit),
            'context_absolute_difference': abs(corrected - author_logit)})
    if max(abs(row['recomputed_singleton_logit'] - row['previous_singleton_logit']) for row in rows) > ABS_TOL:
        raise ValueError('Fixed-input singleton predictions are no longer reproducible')
    with RESULTS.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    singleton_max = max(row['singleton_absolute_difference'] for row in rows)
    context_max = max(row['context_absolute_difference'] for row in rows)
    write_json(RECEIPT, {'dataset_id': 'D04', 'publisher_release': 17981381, 'device': 'cpu',
        'scope': 'Four preselected data.zip example pairs. No benchmark metric or additional experiment labels.',
        'model_versions': {'torch': torch.__version__, 'weight': record(RUN / CHECKPOINT), 'grover_weight': record(RUN / GROVER)},
        'author_batch_size': AUTHOR_BATCH_SIZE, 'substrate_index': index, 'author_catalogue': record(catalogue),
        'original_batch_start_index': index // AUTHOR_BATCH_SIZE * AUTHOR_BATCH_SIZE,
        'author_neighbor_width': author_width, 'singleton_neighbor_width': singleton_width,
        'recalculated_singleton_maximum_feature_differences': singleton_error,
        'context_to_singleton_maximum_feature_differences': feature_deltas,
        'exactly_reproduced_singleton_logits': sum(r['recomputed_singleton_logit'] == r['previous_singleton_logit'] for r in rows),
        'rows_compared': len(rows), 'absolute_tolerance': ABS_TOL, 'singleton_maximum_absolute_difference': singleton_max,
        'author_context_maximum_absolute_difference': context_max,
        'author_context_rows_within_tolerance': sum(r['context_absolute_difference'] <= ABS_TOL for r in rows),
        'non_grover_inputs': {name: record(path) for name, path in fixed_inputs.items()},
        'author_published_scores': record(RUN / 'src/example_out.csv'),
        'previous_singleton_scores': record(previous_path), 'diagnostic_inference_executed': True,
        'formal_benchmark_evaluation_executed': False, 'output': record(RESULTS)})
    print(f'{len(rows)} demo rows evaluated. Maximum error {singleton_max:.9g} -> {context_max:.9g}.', flush=True)


if __name__ == '__main__':
    main()
