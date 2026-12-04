"""Lossless protein inputs and length-aware inference utilities."""

import re


PROTEIN_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO")


def valid_protein_sequence(sequence):
    return isinstance(sequence, str) and bool(sequence) and set(sequence) <= PROTEIN_RESIDUES


def sequence_metadata(sequence, *, flag="", partial=None):
    flag = str(flag or "")
    if partial is None and re.search(r"\b(?:fragments?|partial)\b", flag, flags=re.I):
        partial = True
    elif partial is None and flag.strip().casefold() in {"complete", "full length", "full-length"}:
        partial = False
    return {
        "length": len(sequence),
        "sequence_flag": flag or None,
        "fragment": partial,
        "sequence_completeness": "fragment" if partial else "complete" if partial is False else "unreported",
    }


def residue_batches(items, max_tokens):
    """Pack (identifier, token count) by padded batch size, preserving all inputs."""
    if max_tokens < 1:
        raise ValueError("Token budget must be positive")
    batch = []
    for key, tokens in sorted(items, key=lambda item: item[1], reverse=True):
        # A sequence exceeding the batch budget can still be attempted as a singleton.
        if batch and batch[0][1] * (len(batch) + 1) > max_tokens:
            yield [item[0] for item in batch]
            batch = []
        batch.append((key, tokens))
    if batch:
        yield [item[0] for item in batch]


def windows(length, width, overlap):
    if length < 1 or not 0 <= overlap < width:
        raise ValueError("Window size must exceed the overlap and the sequence must be nonempty")
    start = 0
    while start + width < length:
        yield start, start + width
        start += width - overlap
    yield start, length


def reconstruct_residues(sequence, encode_residues, *, width, overlap):
    """Average overlapping hidden states at the original residue coordinates."""
    import numpy as np

    weights = np.zeros(len(sequence), dtype=np.int32)
    rebuilt = None
    for start, stop in windows(len(sequence), width, overlap):
        features = np.asarray(encode_residues(sequence[start:stop]), dtype=np.float32)
        if features.ndim != 2 or len(features) != stop - start or not np.isfinite(features).all():
            raise ValueError("The encoder did not return one finite vector per residue")
        if rebuilt is None:
            rebuilt = np.zeros((len(sequence), features.shape[1]), dtype=np.float32)
        if features.shape[1] != rebuilt.shape[1]:
            raise ValueError("Embedding dimension changed between windows")
        rebuilt[start:stop] += features
        weights[start:stop] += 1
    return rebuilt / weights[:, None].astype(np.float32)
