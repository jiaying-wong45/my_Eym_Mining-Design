"""Local, verified coordinates and residue correspondence for manual site review."""

import gzip
import json
import os
import re
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from zlib import error as CompressionError

from .checkpoints import input_signature
from .sources import ROOT

CACHE = Path(os.environ.get("ENZYME_MINER_STRUCTURE_CACHE", ROOT / "data" / "structure_review_cache"))
CACHE_VERSION = 1


def exclude_af3():
    """One process tree shares a source policy, including workbench retries."""
    return os.environ.get("ENZYME_MINER_EXCLUDE_AF3") == "1"


def permitted_source(source):
    if not exclude_af3():
        return True
    for key in ("type", "file", "provider", "source"):
        label = str((source or {}).get(key, "")).casefold()
        if "alphafold3" in re.sub(r"[ _-]", "", label) or re.search(r"(?:^|[/\\])af3(?:\b|_)", label):
            return False
    return True


def prior_sources():
    """Hints only. load_model still verifies the sequence, source and cached payload."""
    if os.environ.get("ENZYME_MINER_STRUCTURE_CACHE"):
        try:
            return json.loads((CACHE / "prior_sources.json").read_text(encoding="utf8"))
        except (ValueError, OSError):
            pass
    return {}


def model_key(sequence, source):
    return input_signature([CACHE_VERSION, sha256(sequence.encode()).hexdigest(), source])


def _read(kind, key):
    if not isinstance(key, str) or not re.fullmatch(r"[a-f0-9]{64}", key):
        return None
    try:
        body = gzip.decompress((CACHE / kind / f"{key}.json.gz").read_bytes())
        record = json.loads(body)
        if record["key"] == key and record["sha256"] == input_signature(record["value"]):
            return record["value"]
    except (OSError, ValueError, KeyError, TypeError, EOFError, CompressionError):
        pass
    return None


def _write(kind, key, value):
    folder = CACHE / kind
    folder.mkdir(parents=True, exist_ok=True)
    record = {"key": key, "sha256": input_signature(value), "value": value}
    body = gzip.compress(json.dumps(record, separators=(",", ":"), allow_nan=False).encode(), compresslevel=3)
    stream = NamedTemporaryFile(dir=folder, delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            stream.write(body)
        os.replace(temporary, folder / f"{key}.json.gz")
    finally:
        temporary.unlink(missing_ok=True)


def save_model(sequence, coordinates):
    key = model_key(sequence, coordinates.source)
    if _read("models", key) is None:
        _write("models", key, [coordinates.positions, coordinates.residues])
    return key


def load_model(sequence, source):
    from .structures import Coordinates

    if not permitted_source(source):
        return None
    if (data := _read("models", model_key(sequence, source))) is not None:
        positions, residues = data
        return Coordinates(tuple((letter, tuple(xyz), score) for letter, xyz, score in residues),
                           source, tuple(positions))
    return None


def save_correspondence(models, reference_positions, mapping):
    value = [list(models), list(reference_positions), {str(key): entry for key, entry in mapping.items()}]
    key = input_signature(value)
    if _read("alignments", key) is None:
        _write("alignments", key, value)
    return key


def load_correspondence(key, models):
    record = _read("alignments", key)
    if record is not None and input_signature(record) == key and record[0] == list(models):
        return set(record[1]), {int(position): pair for position, pair in record[2].items()}
    return None


def manual_key(models):
    return input_signature([CACHE_VERSION, "manual", list(models)])


def load_manual(models):
    key = _read("manual", manual_key(models))
    return load_correspondence(key, models)


def save_manual(models, reference_positions, mapping):
    key = save_correspondence(models, reference_positions, mapping)
    _write("manual", manual_key(models), key)
