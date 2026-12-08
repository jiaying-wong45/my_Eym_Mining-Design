"""Exercise downloaded ReactZyme encoder dependencies with fixed synthetic inputs."""

from argparse import ArgumentParser, Namespace
from importlib.metadata import version
import json
import os
import sys

import torch

from tools.final_resource_reactzyme_pretrained import (ESM2, ESM2_CONTACT, ESM2_DEFAULT, ESM2_DEFAULT_CONTACT,
    PRETRAINED, RECEIPT, ROOT, UNIMOL_WEIGHT, checksum, write_receipt)


INPUT = 'ACDEFGHIK'
RUNTIME_DIR = RECEIPT.parent
FAIR_WHEEL_SHA = '7dcb58828a401155d1457d071a03800bd1a50331ddf24ac79ad1dd0f2ea682a2'


def resolve_verified(name, records):
    receipt, = [row for row in records if row['name'] == name]
    if receipt['status'] != 'publisher_verified':
        raise ValueError(f'Native resource is not verified: {name}')
    path = ROOT / receipt['local_path']
    if path.stat().st_size != receipt['expected_bytes'] or checksum(path) != receipt['sha256']:
        raise ValueError(f'Native resource differs from its delivery receipt: {name}')
    return path, receipt['sha256']


def fair_esm(records, model_name, contact_name, layer):
    wheel = PRETRAINED / 'runtime_wheels/fair_esm-2.0.0-py3-none-any.whl'
    if checksum(wheel) != FAIR_WHEEL_SHA:
        raise ValueError('FAIR ESM wheel does not match its PyPI record')
    sys.path.insert(0, str(PRETRAINED / 'fair_esm_runtime'))
    from esm.pretrained import _load_model_and_alphabet_core_v2

    weights, digest = resolve_verified(model_name, records)
    regress, regress_digest = resolve_verified(contact_name, records)
    with torch.serialization.safe_globals([Namespace]):
        data = torch.load(weights, weights_only=True, map_location='cpu', mmap=True)
        regression = torch.load(regress, weights_only=True, map_location='cpu', mmap=True)
    data['model'].update(regression['model'])
    with torch.device('meta'):
        model, alphabet, state = _load_model_and_alphabet_core_v2(data)
    model.load_state_dict(state, strict=True, assign=True)
    tokens = torch.tensor(alphabet.encode(INPUT)).view(1, -1)
    with torch.inference_mode():
        embedding = model.eval()(tokens, repr_layers=[layer], return_contacts=False)['representations'][layer]
    expected_dim = 640 if layer == 30 else 1280
    verify_tensor(embedding, (1, len(INPUT), expected_dim))
    return {'model': model_name, 'weight_sha256': digest, 'regression_sha256': regress_digest,
            'fair_esm_version': version('fair-esm'), 'fair_esm_wheel_sha256': FAIR_WHEEL_SHA,
            'strict_state_dict_load': True, 'representation_layer': layer, 'representation_shape': list(embedding.shape),
            'pooled_dimension': int(embedding.mean(dim=1).shape[1]), 'actual_forward_executed': True}


def saprot(records):
    from transformers import EsmConfig, EsmForMaskedLM, EsmTokenizer

    for filename in ('config.json', 'special_tokens_map.json', 'tokenizer_config.json', 'vocab.txt'):
        resolve_verified('SaProt_650M_PDB/' + filename, records)
    checkpoint, sha = resolve_verified('SaProt_650M_PDB/pytorch_model.bin', records)
    config = EsmConfig.from_pretrained(checkpoint.parent, local_files_only=True)
    tokenizer = EsmTokenizer.from_pretrained(checkpoint.parent, local_files_only=True)
    with torch.device('meta'):
        model = EsmForMaskedLM(config)
    state = torch.load(checkpoint, weights_only=True, map_location='cpu', mmap=True)
    model.esm.embeddings.position_ids = state.pop('esm.embeddings.position_ids')
    report = model.load_state_dict(state, strict=False, assign=True)
    expected_unused = {'esm.embeddings.position_embeddings.weight', 'esm.contact_head.regression.weight',
                       'esm.contact_head.regression.bias'}
    if report.unexpected_keys or set(report.missing_keys) != expected_unused or config.position_embedding_type != 'rotary':
        raise ValueError(f'SaProt checkpoint mapping was not the expected rotary encoder mapping: {report}')
    combined = ''.join(letter + '#' for letter in INPUT)
    tokens = tokenizer(combined, return_tensors='pt')
    token_ids = tokens['input_ids'][0]
    if token_ids[1:-1].tolist() != tokenizer.convert_tokens_to_ids([letter + '#' for letter in INPUT]):
        raise ValueError('SaProt tokenizer did not preserve the intended paired residue tokens')
    with torch.inference_mode():
        outputs = model.eval()(**tokens, output_hidden_states=True)
        hidden = outputs.hidden_states[-1][:, 1:-1, :]
    verify_tensor(hidden, (1, len(INPUT), 1280))
    return {'model': 'SaProt_650M_PDB', 'weight_sha256': sha, 'transformers_version': version('transformers'),
            'unused_unstored_weights': sorted(expected_unused), 'representation_shape': list(hidden.shape),
            'pooled_dimension': int(hidden.mean(dim=1).shape[1]), 'actual_forward_executed': True}


def verify_tensor(tensor, shape):
    if tensor.shape != shape or not torch.isfinite(tensor).all():
        raise ValueError(f'Invalid encoder representation {tuple(tensor.shape)}')


def unimol(records):
    path, digest = resolve_verified('Uni-Mol/' + UNIMOL_WEIGHT, records)
    _, vocabulary = resolve_verified('Uni-Mol/mol.dict.txt', records)
    source = PRETRAINED / 'runtime_wheels/unimol_tools-0.1.2.tar.gz'
    source_digest = checksum(source)
    if source_digest != '08470e828666c6fc357f8aa2bc33b31f2e30730d987bfff10ae6734393048d80':
        raise ValueError('Uni-Mol tools source does not match its PyPI record')
    checkpoint = torch.load(path, weights_only=True, map_location='cpu', mmap=True)
    tensors = checkpoint['model']
    if not tensors or not all(torch.is_tensor(tensor) for tensor in tensors.values()):
        raise ValueError('Uni-Mol published checkpoint does not contain the expected tensor dictionary')
    sys.path.insert(0, str(PRETRAINED / 'unimol_runtime'))
    os.environ['UNIMOL_WEIGHT_DIR'] = str(path.parent)
    from unimol_tools import UniMolRepr
    from unimol_tools.data.conformer import inner_smi2coords

    # Generate the same conformer with the author helper without spawning a worker pool for one molecule.
    atoms, coords = inner_smi2coords('CCO', remove_hs=False)
    if len(atoms) != 9 or 'H' not in atoms:
        raise ValueError('Uni-Mol test did not retain both heavy atoms and hydrogens')
    model = UniMolRepr(data_type='molecule', remove_hs=False, use_gpu=False)
    result = model.get_repr({'atoms': [atoms], 'coordinates': [coords]}, return_atomic_reprs=True)
    atomic = torch.as_tensor(result['atomic_reprs'][0])
    verify_tensor(atomic, (len(atoms), 512))
    return {'model': 'Uni-Mol molecule_all_h', 'weight_sha256': digest, 'vocabulary_sha256': vocabulary,
            'checkpoint_tensors_read': len(tensors), 'tool_version': version('unimol_tools'),
            'tool_source_sha256': source_digest, 'rdkit_version': version('rdkit'),
            'pandas_version': version('pandas'), 'remove_hs': False, 'representation_shape': list(atomic.shape),
            'actual_forward_executed': True}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('model', choices=('esm2_150m', 'esm2_650m', 'saprot', 'unimol_weights'))
    model = parser.parse_args().model
    assets = json.loads(RECEIPT.read_bytes())
    torch.set_num_threads(2)
    if model == 'esm2_150m':
        result = fair_esm(assets['esm2'], ESM2, ESM2_CONTACT, 30)
    elif model == 'esm2_650m':
        result = fair_esm(assets['esm2'], ESM2_DEFAULT, ESM2_DEFAULT_CONTACT, 33)
    elif model == 'saprot':
        result = saprot(assets['saprot'])
    else:
        result = unimol(assets['unimol'])
    report = {'dataset_id': 'D01', 'device': 'cpu', 'torch_version': torch.__version__, 'input_scope': 'synthetic control',
              'formal_benchmark_evaluation_executed': False, **result}
    write_receipt(RUNTIME_DIR / f'D01_{model}_runtime.json', report)
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
