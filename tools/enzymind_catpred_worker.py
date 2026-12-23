"""Run the pinned CatPred kcat checkpoint on one archived A00 cellobiose candidate."""

import argparse
import csv
import gzip
import hashlib
import importlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
SOURCE_ARCHIVE = ROOT / "results/phase3_ablation_final/core_assay_inputs.zip"
SOURCE_SHA = "5b8751dc832bb4c540197a4a320cf95c6206aa020630092f31f22ffd4dddf57e"
SOURCE_FILES = 45
CHECKPOINT_SHA = "cd77579e4446a2dafbdf846fa9563fc71ea1a733be1dba7e4d0276095682d5b2"
CHECKPOINT_ID = "CatPred-1.0.1/reproduce_checkpoints/kcat/seed0/fold_0/model_0"
SCHEMA = "enzymind.expert.v1"
RECEIPT_SCHEMA = "enzymind.catpred.receipt.v1"
MODEL = {"name": "CatPred", "revision": "1.0.1-seed0-model0-a00-v1", "artifact_sha256": CHECKPOINT_SHA,
         "endpoint": "kcat", "unit": "log10_s^-1"}
SAMPLE = "A00:cellobiose_hydrolysis:F4H6T9"
SEQUENCE_SHA = "2d2403df9237366815d0f6368a95f98346c3d2129e6ecaa109e5ead550f0cf68"
PROTEIN_NAME = f"seqhash_{SEQUENCE_SHA[:20]}.pdb"
FEATURE_RECORDS_SHA = "072891b96d69bc4272f01b818d9a09f0477f718e9c4561301b1a0bf5c084a388"
FEATURE_MEMBER = f"cache/catpred/external_v4/{FEATURE_RECORDS_SHA}/esm/proteins/{PROTEIN_NAME}.pt"
FEATURE_SHA = "86f0e1a07a37b9c6b2474b82340c503f11704e1cb70052d81009ef4e32c1c938"
FEATURE_PART = {"name": "EnzLoop-56ed3e9-04-external_v4.tar.gz.part0001",
                "sha256": "681971829062433159b25551409316188de610d27455b980514c6482212f3aaa"}
SUBSTRATE = "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O"
REACTION = {"rhea_direction": None, "smiles": "O." + SUBSTRATE + ">>" +
            ".".join(["OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"] * 2)}
SNAPSHOTS = {
    "gao2014_screening.json": "40b98b7f9477061791d01e66e713555b8be5deed9968a82de1b8d924fc33f677",
    "Celf_2726.uniprot.json": "9f31f0cafdff10b9d56e3ee9c6d7d79cd9d40aee42268b882bb590098f5a4b63",
}
ESM_ASSETS = {
    "esm2_t33_650M_UR50D.pt": "ea9d0522b335a8778dea6535a65301f10208dece28cd5865482b0b1fc446168c",
    "esm2_t33_650M_UR50D-contact-regression.pt": "8ffe6edbd4173dc8d45c2cd5cb27d43aad77ec26b4c768200c58ae1f96693575",
}
DEPENDENCIES = (
    "torch", "esm.pretrained", "rdkit", "numpy", "pandas", "pandas_flavor", "scipy", "sklearn",
    "matplotlib", "einops", "ipdb", "tap", "tensorboardX", "rotary_embedding_torch", "tqdm", "packaging",
    "torch_geometric", "torch_scatter", "torch_cluster",
)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_file(path, expected):
    if file_sha256(path) != expected:
        raise ValueError(f"Checksum mismatch for {path.name}")


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def progress(completed, message):
    path = os.environ.get("CCI_PROGRESS_FILE")
    if path:
        write_json(Path(path), {"completed": completed, "total": 1, "message": message})


def fixture_for(sequence):
    if sha(sequence.encode("ascii")) != SEQUENCE_SHA:
        raise ValueError("Expected the full frozen A00 cellobiose F4H6T9 sequence")
    return {"sample_id": SAMPLE, "sequence_sha256": SEQUENCE_SHA, "sequence": sequence,
            "substrate_smiles": SUBSTRATE, "protein_name": PROTEIN_NAME}


def request_for(fixture):
    request = {"schema": SCHEMA, "model": MODEL, "reaction": REACTION,
               "candidates": [{"sequence_id": SEQUENCE_SHA, "sequence": fixture["sequence"]}]}
    return {**request, "request_id": sha(json.dumps(request, sort_keys=True, allow_nan=False).encode())}


def prepare(archive):
    data = {}
    with ZipFile(archive) as bundle:
        for basename, digest in SNAPSHOTS.items():
            member, = [item for item in bundle.namelist() if item.endswith("/" + basename)]
            payload = bundle.read(member)
            if sha(payload) != digest:
                raise ValueError(f"A00 source digest changed: {member}")
            data[basename] = json.loads(payload)
    source = data["gao2014_screening.json"]
    query, = [item for item in source["queries"] if item["id"] == "cellobiose_hydrolysis"]
    if (query["substrate_id"] != "CHEBI:17057" or query["reaction_smiles"].split(">>", 1)[0] != SUBSTRATE + ".O"
            or "F4H6T9" not in query["observations"]):
        raise ValueError("The pinned A00 cellobiose assay changed")
    record, = data["Celf_2726.uniprot.json"]["results"]
    if record["primaryAccession"] != "F4H6T9":
        raise ValueError("The pinned source record is not F4H6T9")
    return fixture_for(record["sequence"]["value"])


def verify_source(source):
    files = [source / "predict.py", *sorted((source / "catpred").rglob("*.py"),
                                           key=lambda path: path.relative_to(source).as_posix())]
    manifest = "".join(f"{path.relative_to(source).as_posix()} {sha(path.read_bytes())}\n" for path in files)
    if len(files) != SOURCE_FILES or sha(manifest.encode("utf-8")) != SOURCE_SHA:
        raise ValueError("CatPred-1.0.1 native Python source does not match the pinned archive files")


def probe():
    failures = {}
    for name in DEPENDENCIES:
        try:
            module = importlib.import_module(name)
            if name == "esm.pretrained" and not hasattr(module, "esm2_t33_650M_UR50D"):
                raise ImportError("The fair-esm 2.0.0 ESM-2 interface is required")
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            failures[name] = str(error)
    if "torch" in failures:
        return {"python": sys.version.split()[0], "missing_or_broken_imports": failures, "cuda_available": False}
    import torch

    return {"python": sys.version.split()[0], "torch": torch.__version__,
            "cuda_available": torch.cuda.is_available(), "missing_or_broken_imports": failures}


def stage_embedding(embedding, receipt, cache, sequence):
    import torch

    proof = json.loads(receipt.read_bytes())
    if (proof["archive_member"] != FEATURE_MEMBER or proof["verified_parts"] != [FEATURE_PART]
            or embedding.stat().st_size != proof["bytes"] or proof["sha256"] != FEATURE_SHA):
        raise ValueError("Expected the verified EnzLoop cache member for the pinned F4H6T9 sequence")
    verify_file(embedding, FEATURE_SHA)
    features = torch.load(embedding, map_location="cpu", weights_only=True)
    if (not isinstance(features, torch.Tensor) or tuple(features.shape) != (len(sequence), 1280)
            or not features.is_floating_point() or not torch.isfinite(features).all()):
        raise ValueError("The pinned cached ESM-2 representation has invalid dimensions or values")
    path = cache / "esm/proteins" / (PROTEIN_NAME + ".pt")
    path.parent.mkdir(parents=True, exist_ok=True)
    torch.save(features, path)
    return {"mode": "release_feature_cache", **proof}


def stage_esm_cache(esm_cache):
    for filename, expected in ESM_ASSETS.items():
        verify_file(esm_cache / "hub/checkpoints" / filename, expected)
    return {"mode": "native_esm2_from_pinned_weights", "assets": ESM_ASSETS}


def run(args):
    fixture = json.loads(args.fixture.read_bytes())
    if fixture != fixture_for(fixture["sequence"]):
        raise ValueError("Expected the pinned A00 cellobiose smoke input")
    request = request_for(fixture)
    progress(0, "Verifying pinned CatPred A00 inputs")
    verify_source(args.source)
    verify_file(args.checkpoint, CHECKPOINT_SHA)
    runtime = probe()
    if runtime["missing_or_broken_imports"]:
        raise RuntimeError(json.dumps(runtime, indent=2))
    if args.device == "cuda" and not runtime["cuda_available"]:
        raise RuntimeError("CUDA was requested for CatPred but no CUDA device is visible")
    if bool(args.embedding) != bool(args.embedding_receipt):
        raise ValueError("An archive feature and its extraction receipt are required together")
    if bool(args.embedding) == bool(args.esm_cache):
        raise ValueError("Choose a pinned archive feature or a directory with both pinned native ESM-2 checkpoints")

    start = perf_counter()
    with TemporaryDirectory(prefix="enzymind-catpred-a00-") as folder:
        workspace = Path(folder)
        cache = workspace / "feature-cache"
        esm_cache = (args.esm_cache or workspace / "torch-cache").resolve()
        asset = (stage_embedding(args.embedding, args.embedding_receipt, cache, fixture["sequence"])
                 if args.embedding else stage_esm_cache(esm_cache))
        input_path = workspace / "input.csv"
        records = workspace / "proteins.json.gz"
        native_output = workspace / "native_predictions.csv"
        row_input = {"SMILES": SUBSTRATE, "sequence": fixture["sequence"], "pdbpath": PROTEIN_NAME}
        with input_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=row_input.keys())
            writer.writeheader()
            writer.writerow(row_input)
        with gzip.open(records, "wt", encoding="utf-8") as stream:
            json.dump({PROTEIN_NAME: {"name": PROTEIN_NAME, "seq": fixture["sequence"]}}, stream)

        env = os.environ.copy()
        env.update(CATPRED_CACHE_PATH=str(cache), TORCH_HOME=str(esm_cache), TRANSFORMERS_OFFLINE="1", HF_HUB_OFFLINE="1")
        for key in ("CLEAR_CACHE", "PROTEIN_EMBED_USE_CPU"):
            env.pop(key, None)
        command = [sys.executable, str(args.source.resolve() / "predict.py"), "--test_path", str(input_path),
                   "--protein_records_path", str(records), "--smiles_columns", "SMILES", "--preds_path", str(native_output),
                   "--checkpoint_path", str(args.checkpoint.resolve()), "--individual_ensemble_predictions", "--batch_size", "1"]
        if args.device == "cuda":
            command.extend(("--gpu", "0"))
        else:
            env["PROTEIN_EMBED_USE_CPU"] = "1"
            env["CUDA_VISIBLE_DEVICES"] = ""
            command.append("--no_cuda")
        subprocess.run(command, env=env, cwd=workspace, check=True, timeout=300)
        with native_output.open(newline="", encoding="utf-8") as stream:
            prediction, = list(csv.DictReader(stream))
        if any(prediction[key] != value for key, value in row_input.items()):
            raise ValueError("Native CatPred returned a record with a mismatched candidate identity")
        score = float(prediction["log10kcat_max"])
        if not math.isfinite(score):
            raise ValueError("Native CatPred returned a non-finite kcat prediction")

    response = {key: request[key] for key in ("schema", "model", "reaction", "request_id")}
    response.update(source="live", predictions=[{"sequence_id": SEQUENCE_SHA, "status": "ok", "score": score}])
    response_path = args.out / "response.json"
    write_json(response_path, response)
    write_json(args.out / "receipt.json", {
        "schema": RECEIPT_SCHEMA, "request_id": request["request_id"], "source": "live", "status": "complete",
        "dataset": "A00", "query_index": 0, "scope": "one frozen cellobiose assay candidate, one native checkpoint",
        "sample_id": SAMPLE, "sequence_sha256": SEQUENCE_SHA, "model": MODEL, "endpoint": "kcat", "unit": MODEL["unit"],
        "raw_score": score, "native_inference_executed": True, "archive_score_parity_claim": False,
        "requested": 1, "input_unavailable": 0, "actual_model_calls": 1, "actual_batches": 1,
        "actual_predictions": 1, "prediction_cache_hits": 0, "response_sha256": file_sha256(response_path),
        "checkpoint": CHECKPOINT_ID, "checkpoint_sha256": CHECKPOINT_SHA, "native_source_sha256": SOURCE_SHA,
        "device": args.device, "runtime": runtime, "feature_source": asset, "wall_seconds": round(perf_counter() - start, 3),
    })
    progress(1, "CatPred returned one native A00 kcat score")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="stage", required=True)
    prep = stages.add_parser("prepare")
    prep.add_argument("--archive", type=Path, default=SOURCE_ARCHIVE)
    prep.add_argument("--out", type=Path, required=True)
    prep.add_argument("--request", type=Path)
    diagnostics = stages.add_parser("probe")
    native = stages.add_parser("run")
    for name in ("fixture", "source", "checkpoint", "out"):
        native.add_argument("--" + name, type=Path, required=True)
    for name in ("embedding", "embedding-receipt", "esm-cache"):
        native.add_argument("--" + name, type=Path)
    for stage in (diagnostics, native):
        stage.add_argument("--dependency-overlay", type=Path)
    native.add_argument("--device", choices=("cuda", "cpu"), required=True)
    args = parser.parse_args()
    if args.stage == "prepare":
        fixture = prepare(args.archive)
        write_json(args.out, fixture)
        if args.request:
            write_json(args.request, request_for(fixture))
        return
    if args.dependency_overlay:
        overlay = args.dependency_overlay.resolve(strict=True)
        if not overlay.is_dir():
            raise ValueError("CatPred dependency overlay must be a directory")
        sys.path.insert(0, str(overlay))
        prior_paths = os.environ.get("PYTHONPATH")
        os.environ["PYTHONPATH"] = os.pathsep.join([str(overlay), prior_paths] if prior_paths else [str(overlay)])
    if args.stage == "probe":
        result = probe()
        print(json.dumps(result, indent=2))
        if result["missing_or_broken_imports"]:
            raise SystemExit(1)
    else:
        run(args)


if __name__ == "__main__":
    main()
