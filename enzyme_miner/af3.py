"""Run the official AlphaFold 3 container for sequences with no usable public structure."""

import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock

from .sources import RAW, digest, write_json

INFERENCE_LOCK = Lock()
AF3_CACHE = RAW / "af3"


def prediction_name(sequence):
    return "enzyme_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()


def prediction_input(name, sequence):
    return {
        "name": name, "dialect": "alphafold3", "version": 1, "modelSeeds": [1],
        "sequences": [{"protein": {"id": "A", "sequence": sequence}}],
    }


def cached_prediction(sequence):
    name = prediction_name(sequence)
    model = AF3_CACHE / f"{name}.cif"
    receipt = AF3_CACHE / f"{name}.meta.json"
    try:
        metadata = json.loads(receipt.read_text(encoding="utf-8"))
        if metadata["sequence_id"] == name and metadata["sha256"] == digest(model):
            return model, metadata
    except (OSError, ValueError, KeyError):
        pass
    return None


def predict_missing(sequences):
    sequences = set(sequences)
    if not sequences:
        return "not_needed"
    sequences = {sequence for sequence in sequences if set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY")}
    if not sequences:
        return "unsupported_sequence"
    weights = os.getenv("ENZYME_MINER_AF3_MODELS")
    databases = os.getenv("ENZYME_MINER_AF3_DATABASES")
    docker = shutil.which("docker")
    if not (weights and databases and docker):
        return "not_configured"
    model_dir, db_dir = Path(weights).resolve(), Path(databases).resolve()
    if not (model_dir / "af3.bin.zst").is_file() or not db_dir.is_dir():
        return "missing_dependencies"
    image = os.getenv("ENZYME_MINER_AF3_IMAGE", "alphafold3")

    with INFERENCE_LOCK:
        jobs = {prediction_name(seq): seq for seq in sequences if cached_prediction(seq) is None}
        if not jobs:
            return "cached"
        AF3_CACHE.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=AF3_CACHE) as temp:
            root = Path(temp).resolve()
            inputs, outputs = root / "inputs", root / "outputs"
            inputs.mkdir()
            outputs.mkdir()
            for name, seq in jobs.items():
                write_json(inputs / f"{name}.json", prediction_input(name, seq))
            command = [
                docker, "run", "--rm", "--pull=never", "--gpus", "all",
                "--volume", f"{inputs}:/root/af_input:ro", "--volume", f"{outputs}:/root/af_output",
                "--volume", f"{model_dir}:/root/models:ro", "--volume", f"{db_dir}:/root/public_databases:ro",
                image, "python", "run_alphafold.py", "--input_dir=/root/af_input",
                "--output_dir=/root/af_output", "--model_dir=/root/models", "--db_dir=/root/public_databases",
            ]
            try:
                with (root / "af3.log").open("w", encoding="utf-8") as log:
                    result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=12 * 3600)
            except (OSError, subprocess.TimeoutExpired):
                return "prediction_failed"
            completed = 0
            for name in sorted(jobs):
                output = outputs / name / f"{name}_model.cif"
                if output.is_file():
                    metadata = {"sequence_id": name, "sha256": digest(output), "image": image}
                    os.replace(output, AF3_CACHE / f"{name}.cif")
                    write_json(AF3_CACHE / f"{name}.meta.json", metadata)
                    completed += 1
            if result.returncode or completed != len(jobs):
                shutil.copyfile(root / "af3.log", AF3_CACHE / "last_error.log")
                return "prediction_failed"
    return "predicted"
