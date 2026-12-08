"""Verify the original ESM-C 600M runtime and residue-to-token offset on CPU."""

from importlib.metadata import version
import json
from pathlib import Path

import torch

from tools.final_resource_esm_c import OUTPUT as WEIGHT_DIR, KEY, PUBLISHER_BYTES, PUBLISHER_SHA256, checksum
from tools.final_resource_enzymecage import OUTPUT


def load_author_model():
    from esm.layers.rotary import RotaryEmbedding
    from esm.models.esmc import ESMC
    from esm.tokenization import get_esmc_model_tokenizers

    weight = WEIGHT_DIR / Path(KEY).name
    if weight.stat().st_size != PUBLISHER_BYTES or checksum(weight) != PUBLISHER_SHA256:
        raise ValueError('ESM-C original checkpoint differs from the publisher release')
    tokenizer = get_esmc_model_tokenizers()
    with torch.device('meta'):
        model = ESMC(d_model=1152, n_heads=18, n_layers=36, tokenizer=tokenizer).eval()
    tensors = torch.load(weight, weights_only=True, map_location='cpu', mmap=True)
    model.load_state_dict(tensors, assign=True, strict=True)
    # The author's nonpersistent rotary buffer is computed by the original library.
    for module in model.modules():
        if isinstance(module, RotaryEmbedding) and module.inv_freq.is_meta:
            module.inv_freq = module._compute_inv_freq(device=torch.device('cpu'))
    if any(tensor.is_meta for tensor in (*model.parameters(), *model.buffers())):
        raise ValueError('ESM-C model has unmaterialized parameter or buffer tensors')
    return model, tokenizer, len(tensors)


def verified_embeddings(model, tokenizer, sequence):
    from esm.sdk.api import ESMProtein, LogitsConfig
    from esm.utils.encoding import tokenize_sequence

    residue_tokens = tokenize_sequence(sequence, tokenizer, add_special_tokens=False)
    with torch.inference_mode():
        encoded = model.encode(ESMProtein(sequence=sequence))
        result = model.logits(encoded, LogitsConfig(sequence=True, return_embeddings=True))
    token_ids = encoded.sequence
    token_axis = len(sequence) + 2
    if (len(token_ids) != token_axis or token_ids[0].item() != tokenizer.bos_token_id
            or token_ids[-1].item() != tokenizer.eos_token_id or not torch.equal(token_ids[1:-1], residue_tokens)
            or result.embeddings.shape != (1, token_axis, 1152) or not torch.isfinite(result.embeddings).all()):
        raise ValueError('ESM-C output does not match the checked residue-to-token mapping')
    return result.embeddings[0], token_ids


def main():
    torch.set_num_threads(1)
    model, tokenizer, tensor_count = load_author_model()
    sequence = 'ACDEFGHIK'
    embeddings, _ = verified_embeddings(model, tokenizer, sequence)
    payload = {'source_sha256': PUBLISHER_SHA256, 'versions': {name: version(name) for name in ('esm', 'torch', 'transformers')},
               'device': 'cpu', 'native_checkpoint_tensors_loaded': tensor_count, 'synthetic_forward_executed': True,
               'synthetic_sequence_length': len(sequence), 'embedding_shape': [1, *embeddings.shape],
               'leading_special_token_rows': 1, 'trailing_special_token_rows': 1,
               'zero_based_residue_to_raw_embedding_offset': 1, 'benchmark_embeddings_computed': False}
    (OUTPUT / 'esmc_author_token_alignment.json').write_bytes((json.dumps(payload, indent=2) + '\n').encode('utf-8'))
    print(json.dumps(payload))


if __name__ == '__main__':
    main()
