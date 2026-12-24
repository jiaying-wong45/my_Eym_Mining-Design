"""Native batch workers for the fixed P0 model revisions."""

import argparse
import csv
import gzip
from hashlib import sha256
import json
from math import isfinite
import os
from pathlib import Path
import pickle
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from tools import enzymind_catpred_worker as catpred
from tools import enzymind_cage_worker as cage


def csv_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def load_request(path):
    request = json.loads(path.read_bytes())
    body = {key: request[key] for key in ("schema", "model", "reaction", "candidates")}
    if request["schema"] != "enzymind.expert.v1" or sha256(json.dumps(body, sort_keys=True, allow_nan=False).encode()).hexdigest() != request["request_id"]:
        raise ValueError("Invalid expert request")
    rows = {row["sequence_id"]: row["sequence"] for row in request["candidates"]}
    if not rows or len(rows) != len(request["candidates"]) or any(
            sha256(sequence.encode("ascii")).hexdigest() != key for key, sequence in rows.items()):
        raise ValueError("Invalid full-length sequence hashes")
    return request, rows


def finish(args, request, rows, scores, missing, sources=()):
    response = {key: request[key] for key in ("schema", "model", "reaction", "request_id")}
    response.update(source="live", predictions=[
        {"sequence_id": key, "status": "ok", "score": scores[key]} if key in scores else
        {"sequence_id": key, "status": "unavailable", "reason": missing.get(key, "native_output_missing")}
        for key in rows])
    cage.write_json(args.out / "response.json", response)
    cage.write_json(args.out / "receipt.json", {"request_id": request["request_id"], "device": args.device,
                    "requested": len(rows), "scored": len(scores), "inputs": sources,
                    "response_sha256": cage.file_sha256(args.out / "response.json")})
    cage.progress(len(rows), len(rows), f"{request['model']['name']} returned {len(scores)} scores")


def run_catpred(args, request, rows, work):
    import torch
    from rdkit import Chem

    checkpoint = args.checkpoint.resolve()
    catpred.verify_source(args.native_source.resolve())
    catpred.verify_file(checkpoint, catpred.CHECKPOINT_SHA)
    substrate = request["reaction"].get("substrate_smiles")
    if not substrate or Chem.MolFromSmiles(substrate) is None:
        return {}, dict.fromkeys(rows, "substrate_unconfirmed"), []
    cache = work / "features"
    embeddings = cache / "esm/proteins"
    embeddings.mkdir(parents=True)
    manifest = json.loads(args.features.read_bytes()) if args.features and args.features.is_file() else {}
    esm_cache = args.esm_cache.resolve() if args.esm_cache else None
    if esm_cache:
        catpred.stage_esm_cache(esm_cache)
    ready, missing, provenance = {}, {}, []
    for key, sequence in rows.items():
        name = f"seqhash_{key[:20]}.pdb"
        if set(sequence) - set("ACDEFGHIKLMNPQRSTVWY"):
            missing[key] = "unsupported_sequence"
            continue
        if item := manifest.get(key):
            feature = args.features.parent / Path(item["path"]).name
            try:
                if Path(item["archive_member"]).name != name + ".pt":
                    raise ValueError("Embedding sequence key differs")
                catpred.verify_file(feature, item["sha256"])
                tensor = torch.load(feature, map_location="cpu", weights_only=True)
                if not isinstance(tensor, torch.Tensor) or tensor.shape != (len(sequence), 1280) or not torch.isfinite(tensor).all():
                    raise ValueError("Invalid paired protein features")
                shutil.copyfile(feature, embeddings / (name + ".pt"))
                provenance.append({"sequence_id": key, "sha256": item["sha256"], "mode": "exact_esm2_features"})
            except (OSError, RuntimeError, ValueError, KeyError):
                if not esm_cache:
                    missing[key] = "invalid_sequence_features"
                    continue
        elif not esm_cache:
            missing[key] = "missing_sequence_features"
            continue
        else:
            provenance.append({"sequence_id": key, "mode": "native_esm2"})
        ready[name] = {"SMILES": substrate, "sequence": sequence, "pdbpath": name}
    if not ready:
        return {}, missing, provenance
    native_input, records, native_output = (work / name for name in ("input.csv", "proteins.json.gz", "output.csv"))
    cage.write_csv(native_input, ("SMILES", "sequence", "pdbpath"), ready.values())
    with gzip.open(records, "wt", encoding="utf-8") as stream:
        json.dump({name: {"name": name, "seq": row["sequence"]} for name, row in ready.items()}, stream)
    env = {**os.environ, "CATPRED_CACHE_PATH": str(cache), "TORCH_HOME": str(esm_cache or work / "torch"),
           "TRANSFORMERS_OFFLINE": "1", "HF_HUB_OFFLINE": "1"}
    for key in ("CLEAR_CACHE", "PROTEIN_EMBED_USE_CPU"):
        env.pop(key, None)
    command = [sys.executable, str(args.native_source.resolve() / "predict.py"), "--test_path", str(native_input),
               "--protein_records_path", str(records), "--smiles_columns", "SMILES", "--preds_path", str(native_output),
               "--checkpoint_path", str(checkpoint), "--individual_ensemble_predictions", "--batch_size", "16"]
    if args.device == "cuda":
        command.extend(("--gpu", "0"))
    else:
        env.update(PROTEIN_EMBED_USE_CPU="1", CUDA_VISIBLE_DEVICES="")
        command.append("--no_cuda")
    subprocess.run(command, env=env, cwd=work, check=True, timeout=1800)
    scores, seen = {}, set()
    for row in csv_rows(native_output):
        name = row["pdbpath"]
        declared = ready.get(name)
        if declared is None or name in seen or any(row.get(key) != expected for key, expected in declared.items()):
            raise ValueError("Native CatPred output does not match a unique request candidate")
        seen.add(name)
        key = catpred.sha(declared["sequence"].encode("ascii"))
        try:
            score = float(row["log10kcat_max"])
            if not isfinite(score):
                raise ValueError("Non-finite kcat")
        except (ValueError, KeyError):
            missing[key] = "invalid_native_kcat"
        else:
            scores[key] = score
    return scores, missing, provenance


def canonical_reaction(smiles):
    from rdkit import Chem

    if len(parts := smiles.split(">")) != 3:
        return None
    molecules = [Chem.MolFromSmiles(side) for side in parts[::2]]
    return ">>".join(Chem.MolToSmiles(molecule) for molecule in molecules) if all(molecules) else None


def cage_bundles(table2):
    formal = table2 / "runs/gpu_formal/R5"
    prepared = table2 / "runs/gpu_preparation/R5/structure_overlap"
    for path in sorted(formal.glob("*/candidates.csv")):
        name = path.parent.name
        protein = path.parent
        reactions = prepared / name / "reactions"
        files = {"protein_gvp_feat": protein / "pocket_graphs.pt", "esm_node_feature": protein / "pocket_esmc.pt",
                 "esm_mean_feature": protein / "sequence_esmc.pkl", "rxn_fp": reactions / "rxn2fp.pkl",
                 "reaction_center": reactions / "reacting_center.pkl", "mol_conformation": reactions / "molecule_conformation"}
        if all(p.exists() for p in files.values()):
            yield path, files


def run_cage(args, request, rows, work):
    table2 = args.table2_root.resolve()
    checkpoint = cage.verified_path(table2, cage.CHECKPOINT)
    target = canonical_reaction(request["reaction"]["smiles"])
    matched, missing, scores, provenance = set(), {}, {}, []
    for path, features in cage_bundles(table2):
        candidates = {}
        protein_matches = {}
        for row in csv_rows(path):
            key = cage.sha256(row["sequence"].encode("ascii"))
            if key not in rows or key in scores:
                continue
            matched.add(key)
            protein_matches[key] = row
            if canonical_reaction(row["CANO_RXN_SMILES"]) == target:
                candidates[key] = {field: row[field] for field in ("UniprotID", "sequence", "CANO_RXN_SMILES")}
        if not candidates and not protein_matches:
            continue
        with features["rxn_fp"].open("rb") as stream:
            reactions = pickle.load(stream)
        with features["reaction_center"].open("rb") as stream:
            centers = pickle.load(stream)
        mapped = next((rxn for rxn in reactions if rxn in centers and canonical_reaction(rxn) == target), None)
        if mapped:
            for key, row in protein_matches.items():
                candidates.setdefault(key, {"UniprotID": row["UniprotID"], "sequence": row["sequence"], "CANO_RXN_SMILES": mapped})
        candidates = {key: row for key, row in candidates.items()
                      if row["CANO_RXN_SMILES"] in reactions and row["CANO_RXN_SMILES"] in centers}
        if not candidates:
            continue
        if args.device == "cpu":
            os.environ["CUDA_VISIBLE_DEVICES"] = ""
        os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1")
        sys.path.insert(0, str(table2 / "models/EnzymeCAGE/code"))
        import torch
        from infer import inference
        from utils import seed_everything

        if args.device == "cuda" and torch.cuda.device_count() != 1:
            raise ValueError("EnzymeCAGE requires exactly one visible CUDA device")
        torch.set_num_threads(3)
        seed_everything(42)
        folder = work / str(len(provenance))
        folder.mkdir()
        source = folder / "candidates.csv"
        cage.write_csv(source, ("UniprotID", "sequence", "CANO_RXN_SMILES"), candidates.values())
        # The native loader may update its molecule index. Give it an independent copy.
        molecules = folder / "molecules"
        molecules.mkdir()
        for name in ("mol_graph_dict.pt", "mol2id.csv"):
            shutil.copyfile(features["mol_conformation"] / name, molecules / name)
        config = SimpleNamespace(model="EnzymeCAGE", interaction_method="geo-enhanced-interaction",
            rxn_inner_interaction=True, pocket_inner_interaction=True, use_prods_info=False, use_structure=True,
            use_drfp=True, use_esm=True, esm_model="ESM-C_600M", model_list=[checkpoint.name], batch_size=32,
            data_path=str(source), result_dir=str(folder), ckpt_dir=str(checkpoint.parent),
            **{key: str(molecules if key == "mol_conformation" else value) for key, value in features.items()})
        inference(config)
        native = folder / f"candidates_{checkpoint.stem}.csv"
        if not native.exists():
            continue
        for row in csv_rows(native):
            key = cage.sha256(row["sequence"].encode("ascii"))
            if key not in candidates or key in scores or any(row[name] != val for name, val in candidates[key].items()):
                raise ValueError("Mismatched or duplicate native EnzymeCAGE output")
            score = float(row["pred"])
            if isfinite(score) and 0 <= score <= 1:
                scores[key] = score
        provenance.append({"candidate_source": str(path), "candidate_sha256": cage.file_sha256(path),
                           "feature_source": str(features["rxn_fp"]), "reaction": target})
    for key in rows.keys() - scores.keys():
        missing[key] = "missing_reaction_features" if key in matched else "missing_structure_or_protein_features"
    return scores, missing, provenance


def run_ezspecificity(args, request, rows, work):
    substrate = request["reaction"].get("substrate_smiles")
    if not substrate:
        return {}, dict.fromkeys(rows, "substrate_unconfirmed"), []
    checkpoints = {"base": "58fa7296882a6e32d571aad6c0549c2651edc279b36f68a8b3a87e9ac3d57937",
                   "v2": "8d06328e9cb9d16465f2ff27f1b930ce0f4c6f438e7a36b7087ed30a3eb7d22b"}
    if request["model"]["artifact_sha256"] != checkpoints[args.checkpoint_name]:
        return {}, dict.fromkeys(rows, "native_ezspecificity_checkpoint_identity_mismatch"), []
    from rdkit import Chem

    def canonical(smiles):
        molecule = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(molecule) if molecule is not None else None

    if args.ezspecificity_bundle:
        from tools.enzymind_ezspec_worker import prepared_predictions

        return prepared_predictions(args, request, rows, work, canonical)
    if not args.complexes or not args.complexes.is_file():
        return {}, dict.fromkeys(rows, "missing_exact_enzyme_substrate_complex"), []

    selected = {}
    for row in csv_rows(args.complexes):
        key = cage.sha256(row["structure_sequence"].encode("ascii"))
        if key not in rows or canonical(row["structure_smiles"]) != canonical(substrate):
            continue
        path = (args.complexes.parent / row["complex_pdb"]).resolve()
        if path.is_file() and cage.file_sha256(path) == row["complex_sha256"]:
            selected[key] = {**row, "complex_pdb": str(path), "structure_smiles": substrate}
    missing = dict.fromkeys(rows.keys() - selected.keys(), "missing_exact_enzyme_substrate_complex")
    if len(selected) < 2:
        return {}, {**missing, **dict.fromkeys(selected, "native_minimum_two_complexes")}, []
    if not args.native_source or not args.native_source.is_file():
        return {}, {**missing, **dict.fromkeys(selected, "missing_native_ezspecificity_environment")}, []
    pairs, complexes, output = (work / name for name in ("pairs.csv", "complexes.csv", "predictions.csv"))
    # The release CLI expects an A-series transport identifier even for inference-only pairs.
    pair_fields = ("prediction_key", "source_datasets", "Protein sequence", "Substrate_SMILES", "ezspec_eligible", "Dock Index")
    cage.write_csv(pairs, pair_fields,
                   (dict(zip(pair_fields, (key, "A00", rows[key], substrate, "TRUE", index), strict=True))
                    for index, key in enumerate(sorted(selected))))
    fields = ("prediction_key", "complex_pdb", "structure_sequence", "structure_smiles")
    cage.write_csv(complexes, fields, ({"prediction_key": key, **{name: row[name] for name in fields[1:]}}
                                     for key, row in selected.items()))
    command = ["--input", str(pairs), "--complex-manifest", str(complexes), "--work", str(work / "native"),
               "--datasets", "A00", "--output", str(output), "--confirm-complexes", "--checkpoint", args.checkpoint_name]
    for phase in ("prepare", "features", "predict"):
        subprocess.run([sys.executable, str(args.native_source), phase, *command], check=True, timeout=1800)
    scores = {}
    for row in csv_rows(output):
        key = row["prediction_key"]
        if key not in selected or key in scores:
            raise ValueError("Invalid EZSpecificity prediction key")
        if row["prediction_status"] != "OK" or not row["y_pred_raw"]:
            missing[key] = "native_ezspecificity_feature_or_model_filtered"
            continue
        score = float(row["y_pred_raw"])
        if isfinite(score):
            scores[key] = score
    return scores, missing, [{"complex_manifest_sha256": cage.file_sha256(args.complexes)}]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("request", "out", "native-source", "native-config", "checkpoint", "features", "esm-cache", "table2-root", "complexes", "dependency-overlay"):
        parser.add_argument("--" + name, type=Path, required=name in {"request", "out"})
    parser.add_argument("--device", choices=("cuda", "cpu"), required=True)
    parser.add_argument("--checkpoint-name", choices=("base", "v2"), default="base")
    parser.add_argument("--ezspecificity-bundle", type=Path, action="append", default=[])
    args = parser.parse_args()
    if args.dependency_overlay:
        overlay = str(args.dependency_overlay.resolve(strict=True))
        sys.path.insert(0, overlay)
        os.environ["PYTHONPATH"] = os.pathsep.join(filter(None, (overlay, os.environ.get("PYTHONPATH"))))
    request, rows = load_request(args.request)
    model = request["model"]["name"]
    runner = {"CatPred": run_catpred, "EnzymeCAGE": run_cage, "EZSpecificity": run_ezspecificity}[model]
    cage.progress(0, len(rows), f"Preparing exact {model} inputs")
    with TemporaryDirectory(prefix="enzymind-p0-") as temporary:
        scores, missing, sources = runner(args, request, rows, Path(temporary))
    finish(args, request, rows, scores, missing, sources)


if __name__ == "__main__":
    main()
