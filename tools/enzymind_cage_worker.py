"""Run the pinned EnzymeCAGE checkpoint on the first frozen A00 query."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from types import SimpleNamespace


ROOT = Path(__file__).resolve().parents[1]
LOCAL_TABLE2 = ROOT / "benchmark/table2"
CCI_TABLE2 = "/data/L202500764/EnzLoop/benchmark/table2"
RESULTS = "results/EnzyMind_minimum_loop"
MANIFEST = f"{RESULTS}/configs/enzymecage_a00_job.json"
REQUEST = f"{RESULTS}/configs/enzymecage_a00_request.json"
OUTPUT = f"{RESULTS}/actual_inference/enzymecage_A00"
SCHEMA = "enzymind.expert.v1"
MODEL = {
    "name": "EnzymeCAGE",
    "revision": "seed42-epoch19-a00-v1",
    "artifact_sha256": "8ab2bb4bdbde2adff9949bf645daf4292cabe4095273b1022aadc7c292ef24c2",
    "endpoint": "reaction_match_structure",
    "unit": "probability",
}
REACTION = {
    "rhea_direction": None,
    "smiles": ("O.OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O"
               ">>OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O.OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"),
}
FORMAL = "runs/gpu_formal/R5/A00"
REACTIONS = "runs/gpu_preparation/R5/structure_overlap/A00/reactions"
SOURCE = f"{FORMAL}/candidates.csv"
CHECKPOINT = "models/EnzymeCAGE/checkpoints/pretrain/seed_42/epoch_19.pth"
PINS = {
    SOURCE: "d16b2640e5953e94abd5374f5ee158705aa23ca7f437c7e520d1a1a86685dfcc",
    CHECKPOINT: MODEL["artifact_sha256"],
    f"{FORMAL}/pocket_graphs.pt": "594c188497f024d0022d0ecc3c2aba09b81e0ebb0b2fe149c30e4c406e1bfc36",
    f"{FORMAL}/pocket_esmc.pt": "ac89180e1f72379db62844776a3c69a5afbd816378fb75eefc9aaea5e3325dc3",
    f"{FORMAL}/sequence_esmc.pkl": "b5c1ccae51b8bc88c629c98cb6cda4668f012212118f46095e117fd54debda9b",
    f"{REACTIONS}/rxn2fp.pkl": "46483f61d59263604a8c331a0b7b89cd7fdaaefe2d18392cee40415d6720f925",
    f"{REACTIONS}/reacting_center.pkl": "a36881f201d364baa295318b94b3bfea4095c9f1652975d43a0296ae812f149d",
    f"{REACTIONS}/molecule_conformation/mol_graph_dict.pt": "6271d9949c37ec018ebabe9bfda3a3f75a5664d4dcdaaa9f42c6c7671597d95e",
    f"{REACTIONS}/molecule_conformation/mol2id.csv": "5ce5e08b5be21a6d260af8b21d56c9cd140b9d12e10978051147310c2121bed8",
}
FILES = ("response.json", "candidate_scores.csv", "receipt.json")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verified_path(table2, name):
    path = table2 / name
    if file_sha256(path) != PINS[name]:
        raise ValueError(f"EnzymeCAGE input checksum differs from the pinned A00 asset: {name}")
    return path


def scoped_candidates(table2):
    path = verified_path(table2, SOURCE)
    selected = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["table2_query"] != "0":
                continue
            sequence = row["sequence"]
            if row["CANO_RXN_SMILES"] != REACTION["smiles"] or not re.fullmatch("[A-Z]+", sequence):
                raise ValueError("The verified A00 query or candidate sequence changed")
            sequence_id = sha256(sequence.encode("ascii"))
            selected[sequence_id] = {"UniprotID": row["UniprotID"], "sequence": sequence,
                                     "CANO_RXN_SMILES": row["CANO_RXN_SMILES"]}
    if len(selected) != 5 or {row["UniprotID"] for row in selected.values()} != {f"P{n}" for n in range(5)}:
        raise ValueError("The pinned A00 query must contain five unique prepared candidates")
    return selected


def request_for(candidates):
    body = {"schema": SCHEMA, "model": MODEL, "reaction": REACTION, "candidates": candidates}
    return {**body, "request_id": sha256(json.dumps(body, sort_keys=True, allow_nan=False).encode())}


def validate_request(request):
    candidates = request.get("candidates")
    if not isinstance(candidates, list) or not candidates or request != request_for(candidates):
        raise ValueError("The expert request must use the pinned EnzymeCAGE model and A00 reaction")
    keys = []
    for row in candidates:
        if not isinstance(row, dict) or set(row) != {"sequence_id", "sequence"}:
            raise ValueError("The expert request must contain sequence identities only")
        sequence = row["sequence"]
        if not isinstance(sequence, str) or not re.fullmatch("[A-Z]+", sequence):
            raise ValueError("Malformed full-length sequence in expert request")
        key = row["sequence_id"]
        if key != sha256(sequence.encode("ascii")):
            raise ValueError("The expert request contains a mismatched sequence identity")
        keys.append(key)
    if keys != sorted(set(keys)):
        raise ValueError("The expert request must contain sorted unique sequence identities")
    return keys


def write_json(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temporary.write_text(json.dumps(document, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rows)


def progress(completed, total, message):
    value = os.environ.get("CCI_PROGRESS_FILE")
    if value:
        write_json(Path(value), {"completed": completed, "total": total, "message": message})


def prepare(manifest, request_path, output):
    for name in (manifest, request_path, output):
        path = PurePosixPath(name)
        if path.is_absolute() or not path.parts or ".." in path.parts or "\\" in name or ":" in name:
            raise ValueError(f"Expected a project-relative path: {name}")
    cohort = scoped_candidates(LOCAL_TABLE2)
    request = request_for([{"sequence_id": key, "sequence": cohort[key]["sequence"]} for key in sorted(cohort)])
    write_json(ROOT / request_path, request)
    worker = "tools/enzymind_cage_worker.py"
    command = ["-m", "tools.enzymind_cage_worker", "run", "--request", request_path, "--out", output]
    write_json(ROOT / manifest, {
        "inputs": [worker, request_path],
        "remote": [f"{CCI_TABLE2}/envs/enzymecage/bin/python", *command, "--table2-root", CCI_TABLE2,
                   "--device", "cuda"],
        "local": [sys.executable, *command, "--table2-root", str(LOCAL_TABLE2), "--device", "cpu"],
        "output": output,
        "publish": {"directory": output, "files": list(FILES)},
    })
    print(f"{manifest}\n{request_path}\n{request['request_id']}", flush=True)


def read_native_scores(path, cohort):
    scores = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            key = sha256(row["sequence"].encode("ascii"))
            if key not in cohort or key in scores or any(row[field] != value for field, value in cohort[key].items()):
                raise ValueError("Native EnzymeCAGE output contains mismatched or duplicate candidates")
            score = float(row["pred"])
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError("Native EnzymeCAGE output contains an invalid probability")
            scores[key] = score
    if scores.keys() != cohort.keys():
        raise ValueError("Native EnzymeCAGE output does not cover the prepared candidates")
    return scores


def run_native(table2, cohort, directory, device):
    assets = {name: verified_path(table2, name) for name in PINS if name != SOURCE}
    molecules = directory / "molecules"
    molecules.mkdir()
    for name in ("mol_graph_dict.pt", "mol2id.csv"):
        shutil.copyfile(assets[f"{REACTIONS}/molecule_conformation/{name}"], molecules / name)
    candidates_path = directory / "candidates.csv"
    write_csv(candidates_path, ("UniprotID", "sequence", "CANO_RXN_SMILES"), cohort.values())
    if device == "cpu":
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    code = table2 / "models/EnzymeCAGE/code"
    sys.path.insert(0, str(code))
    import torch
    from infer import inference
    from utils import seed_everything

    if device == "cuda" and (not torch.cuda.is_available() or torch.cuda.device_count() != 1):
        raise ValueError("The live EnzymeCAGE worker requires exactly one visible CUDA GPU")
    if device == "cpu" and torch.cuda.is_available():
        raise ValueError("The EnzymeCAGE CPU worker must have CUDA disabled")
    torch.set_num_threads(3)
    seed_everything(42)
    config = SimpleNamespace(
        model="EnzymeCAGE", interaction_method="geo-enhanced-interaction", rxn_inner_interaction=True,
        pocket_inner_interaction=True, use_prods_info=False, use_structure=True, use_drfp=True, use_esm=True,
        esm_model="ESM-C_600M", model_list=["epoch_19.pth"], batch_size=len(cohort),
        data_path=str(candidates_path), result_dir=str(directory), ckpt_dir=str(assets[CHECKPOINT].parent),
        protein_gvp_feat=str(assets[f"{FORMAL}/pocket_graphs.pt"]),
        esm_node_feature=str(assets[f"{FORMAL}/pocket_esmc.pt"]),
        esm_mean_feature=str(assets[f"{FORMAL}/sequence_esmc.pkl"]), rxn_fp=str(assets[f"{REACTIONS}/rxn2fp.pkl"]),
        reaction_center=str(assets[f"{REACTIONS}/reacting_center.pkl"]), mol_conformation=str(molecules),
    )
    started = perf_counter()
    inference(config)
    seconds = perf_counter() - started
    versions = {"torch": str(torch.__version__), "infer_py_sha256": file_sha256(code / "infer.py"),
                "model_py_sha256": file_sha256(code / "enzymecage/model.py")}
    return read_native_scores(directory / "candidates_epoch_19.csv", cohort), seconds, versions


def run(request_path, out, table2, device):
    request = json.loads(request_path.read_text(encoding="utf-8"))
    if not isinstance(request, dict):
        raise ValueError("The expert request must be a JSON object")
    ids = validate_request(request)
    scope = scoped_candidates(table2)
    cohort = {key: scope[key] for key in ids if key in scope}
    total = len(ids)
    progress(0, total, "Verifying pinned A00 EnzymeCAGE inputs")
    scores, seconds, versions = {}, None, {}
    if cohort:
        with TemporaryDirectory(prefix="enzymind-cage-") as temporary:
            scores, seconds, versions = run_native(table2, cohort, Path(temporary), device)
    response = {key: request[key] for key in ("schema", "model", "reaction", "request_id")}
    response["source"] = "live"
    response["predictions"] = [
        {"sequence_id": key, "status": "ok", "score": scores[key]} if key in scores else
        {"sequence_id": key, "status": "unavailable", "reason": "input_unavailable"} for key in ids
    ]
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "response.json", response)
    write_csv(out / "candidate_scores.csv", ("sequence_id", "status", "score", "reason"), response["predictions"])
    write_json(out / "receipt.json", {
        "schema": "enzymind.cage.receipt.v1", "request_id": request["request_id"], "dataset": "A00", "query_index": 0,
        "source": "live", "status": "complete" if len(scores) == total else "partial" if scores else "unavailable",
        "device": device, "model": MODEL, "requested": total, "input_unavailable": total - len(scores),
        "actual_model_calls": int(bool(scores)), "actual_batches": int(bool(scores)),
        "actual_predictions": len(scores), "prediction_cache_hits": 0, "wall_seconds": seconds,
        "verified_inputs": PINS if cohort else {SOURCE: PINS[SOURCE]}, "implementation": versions,
        "response_sha256": file_sha256(out / "response.json"),
        "scores_sha256": file_sha256(out / "candidate_scores.csv"),
    })
    progress(total, total, f"EnzymeCAGE returned {len(scores)} live scores for {total} candidates")
    print(f"EnzymeCAGE live scores: {len(scores)}/{total}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    stage = commands.add_parser("prepare")
    stage.add_argument("--manifest", default=MANIFEST)
    stage.add_argument("--request", default=REQUEST)
    stage.add_argument("--out", default=OUTPUT)
    worker = commands.add_parser("run")
    worker.add_argument("--request", type=Path, required=True)
    worker.add_argument("--out", type=Path, required=True)
    worker.add_argument("--table2-root", type=Path, required=True)
    worker.add_argument("--device", choices=("cpu", "cuda"), required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.manifest, args.request, args.out)
    else:
        run(args.request, args.out, args.table2_root.resolve(), args.device)


if __name__ == "__main__":
    main()
