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

def aligned_windows(length, width):
    """Half-open windows with aligned termini and at least half overlap."""
    if not isinstance(length, int) or not isinstance(width, int) or length < 1 or width < 2:
        raise ValueError("invalid length or width")
    if length <= width:
        return [(0, length)]
    step = width // 2
    span = length - width
    gaps = (span + step - 1) // step
    starts = [(2 * j * span + gaps) // (2 * gaps) for j in range(gaps + 1)]
    return [(start, start + width) for start in starts]


def covered_residues(length, spans):
    """Length of the union of successful, possibly overlapping intervals."""
    covered = right = 0
    for a, b in sorted(spans):
        if not 0 <= a < b <= length:
            raise ValueError("invalid residue interval")
        covered += max(0, b - max(a, right))
        right = max(right, b)
    return covered


def coverage_weights(length, spans):
    import numpy as np
    spans = list(spans)
    if length < 1 or covered_residues(length, spans) != length:
        raise ValueError("uncovered residues")
    count = np.zeros(length, dtype=np.int64)
    for a, b in spans:
        count[a:b] += 1
    inv = 1.0 / count
    return np.array([inv[a:b].sum() / length for a, b in spans])


def stitch(length, width, windows_with_features):
    """Stitch one fold in coordinate order. Real termini have no edge penalty."""
    import numpy as np
    plan = aligned_windows(length, width)
    total = None
    mass = np.zeros(length, dtype=np.float64)
    for (a, b), (start, end, features) in zip(plan, windows_with_features, strict=True):
        h = np.asarray(features, dtype=np.float32)
        if (start, end) != (a, b) or h.ndim != 2 or not h.shape[1] or len(h) != b-a or not np.isfinite(h).all():
            raise ValueError("bad residue features or changed window")
        if total is None:
            total = np.zeros((length, h.shape[1]), dtype=np.float32)
        if h.shape[1] != total.shape[1]:
            raise ValueError("feature dimension changed")
        d = np.arange(b-a, dtype=np.float64)
        ramp = 1.0 / (1.0 + np.exp(-(d / width - 0.10) / 0.025))
        weight = np.ones(b-a)
        if a > 0:
            weight *= ramp
        if b < length:
            weight *= ramp[::-1]
        total[a:b] += h * weight.astype(np.float32)[:, None]
        mass[a:b] += weight
    if total is None or not np.all(mass > 0):
        raise ValueError("incomplete coverage")
    return total / mass.astype(np.float32)[:, None]


def fragment_id(sequence):
    from hashlib import sha256
    return sha256(sequence.encode("ascii")).hexdigest()


def split_plan(sequence, width, *, force=False):
    """For normal short proteins even the 510 experiment delegates to native."""
    if not valid_protein_sequence(sequence):
        raise ValueError("invalid sequence")
    length = len(sequence)
    if width not in (510, 1022):
        raise ValueError("unsupported experiment")
    spans = aligned_windows(length, width if force or length > 1022 else 1022)
    weights = coverage_weights(length, spans)
    return [(a, b, fragment_id(sequence[a:b]), float(w)) for (a,b), w in zip(spans, weights)]


def aggregate_scores(plan, scores):
    """Only complete batches may supply either aggregate. Keys are fragment hashes."""
    import numpy as np
    values = [scores.get(key) for _, _, key, _ in plan]
    if not values or any(type(v) not in (float, int) or not np.isfinite(v) for v in values):
        return None, None
    return float(np.mean(values, dtype=np.float64)), float(np.dot([r[3] for r in plan], values))


def five_fold_probability(logits):
    """NetSolP applies sigmoid to each scalar before averaging."""
    import numpy as np
    z = np.asarray(logits, dtype=np.float64)
    if z.shape != (5,) or not np.isfinite(z).all():
        raise ValueError("expected all five finite NetSolP logits")
    return float(np.mean(1.0 / (1.0 + np.exp(-z))))

