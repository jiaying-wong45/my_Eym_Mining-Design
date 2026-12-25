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
    generated_cache = args.catpred_feature_cache
    encoder = None
    encoder_error = None
    ready, missing, provenance = {}, {}, []
    for key, sequence in rows.items():
        name = f"seqhash_{key[:20]}.pdb"
        if set(sequence) - set("ACDEFGHIKLMNPQRSTVWY"):
            missing[key] = "unsupported_sequence"
            continue
        staged = embeddings / (name + ".pt")
        if item := manifest.get(key):
            feature = args.features.parent / Path(item["path"]).name
            try:
                if Path(item["archive_member"]).name != name + ".pt":
                    raise ValueError("Embedding sequence key differs")
                catpred.verify_file(feature, item["sha256"])
                tensor = torch.load(feature, map_location="cpu", weights_only=True)
                if not isinstance(tensor, torch.Tensor) or tensor.shape != (len(sequence), 1280) or not torch.isfinite(tensor).all():
                    raise ValueError("Invalid paired protein features")
                shutil.copyfile(feature, staged)
                provenance.append({"sequence_id": key, "sha256": item["sha256"], "mode": "exact_esm2_features"})
            except (OSError, RuntimeError, ValueError, KeyError):
                pass
        if not staged.is_file() and generated_cache:
            stored = generated_cache / (key + ".pt")
            marker = stored.with_suffix(".json")
            try:
                receipt = json.loads(marker.read_bytes())
                if receipt["sequence_id"] != key or receipt["assets"] != catpred.ESM_ASSETS:
                    raise ValueError("Wrong feature cache identity")
                catpred.verify_file(stored, receipt["sha256"])
                tensor = torch.load(stored, map_location="cpu", weights_only=True)
                if tensor.shape != (len(sequence), 1280) or not torch.isfinite(tensor).all():
                    raise ValueError("Invalid cached full-length tensor")
                shutil.copyfile(stored, staged)
                provenance.append({"sequence_id": key, "sha256": receipt["sha256"], "mode": "generated_esm2_reuse"})
            except (OSError, RuntimeError, ValueError, KeyError, AttributeError):
                pass
        if not staged.is_file():
            if not esm_cache:
                missing[key] = "catpred_esm2_not_configured"
                continue
            if encoder is None and encoder_error is None:
                try:
                    catpred.stage_esm_cache(esm_cache)
                    os.environ["TORCH_HOME"] = str(esm_cache)
                    os.environ["CATPRED_CACHE_PATH"] = str(cache)
                    os.environ["PROTEIN_EMBED_USE_CPU"] = "1" if args.device == "cpu" else "0"
                    sys.path.insert(0, str(args.native_source.resolve()))
                    from catpred.data import esm_utils as encoder
                except (OSError, ImportError, RuntimeError, ValueError):
                    encoder_error = "catpred_esm2_runtime_unavailable"
            if encoder_error:
                missing[key] = encoder_error
                continue
            if len(sequence) + 2 > encoder.ESM_MAX_LENGTH:
                missing[key] = "unsupported_sequence_length"
                continue
            try:
                tensor = encoder.get_single_esm_repr(sequence).detach().cpu()
                if tensor.shape != (len(sequence), 1280) or not torch.isfinite(tensor).all():
                    raise ValueError("ESM2 did not return a full-length tensor")
                torch.save(tensor, staged)
                proof = {"sequence_id": key, "sha256": cage.file_sha256(staged), "assets": catpred.ESM_ASSETS}
                if generated_cache:
                    generated_cache.mkdir(parents=True, exist_ok=True)
                    with TemporaryDirectory(dir=generated_cache) as temporary:
                        tmp = Path(temporary) / "feature.pt"
                        shutil.copyfile(staged, tmp)
                        tmp.replace(generated_cache / (key + ".pt"))
                    cage.write_json(generated_cache / (key + ".json"), proof)
                provenance.append({**proof, "mode": "native_esm2_generated"})
            except (OSError, RuntimeError, ValueError):
                staged.unlink(missing_ok=True)
                missing[key] = "catpred_sequence_feature_generation_failed"
                continue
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


def infer_cage(args, table2, checkpoint, candidates, features, folder):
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
    folder.mkdir()
    source = folder / "candidates.csv"
    cage.write_csv(source, ("UniprotID", "sequence", "CANO_RXN_SMILES"), candidates.values())
    # The native loader may update its molecule index. Work on a private copy.
    molecules = folder / "molecules"
    original = features["mol_conformation"]
    if (original / "mol_graph_dict.pt").is_file():
        molecules.mkdir()
        for name in ("mol_graph_dict.pt", "mol2id.csv"):
            shutil.copyfile(original / name, molecules / name)
    else:
        shutil.copytree(original, molecules)
    config = SimpleNamespace(model="EnzymeCAGE", interaction_method="geo-enhanced-interaction",
        rxn_inner_interaction=True, pocket_inner_interaction=True, use_prods_info=False, use_structure=True,
        use_drfp=True, use_esm=True, esm_model="ESM-C_600M", model_list=[checkpoint.name], batch_size=32,
        data_path=str(source), result_dir=str(folder), ckpt_dir=str(checkpoint.parent),
        **{key: str(molecules if key == "mol_conformation" else value) for key, value in features.items()})
    inference(config)
    native = folder / f"candidates_{checkpoint.stem}.csv"
    scores = {}
    if native.is_file():
        for row in csv_rows(native):
            key = cage.sha256(row["sequence"].encode("ascii"))
            if key not in candidates or key in scores or any(row[name] != val for name, val in candidates[key].items()):
                raise ValueError("Mismatched or duplicate native EnzymeCAGE output")
            score = float(row["pred"])
            if isfinite(score) and 0 <= score <= 1:
                scores[key] = score
    return scores


def run_cage(args, request, rows, work):
    table2 = args.table2_root.resolve()
    checkpoint = cage.verified_path(table2, cage.CHECKPOINT)
    target = canonical_reaction(request["reaction"]["smiles"])
    matched, missing, scores, provenance = set(), {}, {}, []
    resources = list(cage_bundles(table2))
    protein_assets = []
    reaction_features = None
    reaction_name = target
    for path, features in resources:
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
            reaction_name = mapped
            reaction_features = {field: features[field] for field in ("rxn_fp", "reaction_center", "mol_conformation")}
            for key, row in protein_matches.items():
                candidates.setdefault(key, {"UniprotID": row["UniprotID"], "sequence": row["sequence"], "CANO_RXN_SMILES": mapped})
        candidates = {key: row for key, row in candidates.items()
                      if row["CANO_RXN_SMILES"] in reactions and row["CANO_RXN_SMILES"] in centers}
        if protein_matches:
            protein_assets.append((path, features, protein_matches))
        if not candidates:
            continue
        try:
            scores.update(infer_cage(args, table2, checkpoint, candidates, features, work / str(len(provenance))))
        except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
            print(f"EnzymeCAGE cached bundle could not score the batch: {error}", flush=True)
            missing.update(dict.fromkeys(candidates, "cage_cached_bundle_failed"))
        provenance.append({"candidate_source": str(path), "candidate_sha256": cage.file_sha256(path),
                           "feature_source": str(features["rxn_fp"]), "reaction": target})
    if args.cage_candidates and (remaining := rows.keys() - scores.keys()):
        from tools.enzymind_cage_open import native_modules, protein_inputs, reaction_inputs

        native_modules(table2)
        if reaction_features is None:
            for _, features in resources:
                with features["rxn_fp"].open("rb") as stream:
                    reactions = pickle.load(stream)
                with features["reaction_center"].open("rb") as stream:
                    centers = pickle.load(stream)
                chosen = next((name for name in reactions if name in centers and canonical_reaction(name) == target), None)
                if chosen:
                    reaction_name = chosen
                    reaction_features = {field: features[field] for field in ("rxn_fp", "reaction_center", "mol_conformation")}
                    break
        if reaction_features is None:
            try:
                reaction_features = reaction_inputs(table2, target, work / "directed_reaction")
            except (ImportError, OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
                print(f"EnzymeCAGE reaction preparation failed: {error}", flush=True)
                missing.update(dict.fromkeys(remaining, "cage_reaction_feature_preparation_failed"))
        if reaction_features:
            for _, features, existing in protein_assets:
                candidates = {key: {"UniprotID": row["UniprotID"], "sequence": rows[key], "CANO_RXN_SMILES": reaction_name}
                              for key, row in existing.items() if key not in scores}
                if candidates:
                    try:
                        scores.update(infer_cage(args, table2, checkpoint, candidates, {**features, **reaction_features},
                                                 work / f"separated-{len(provenance)}"))
                        provenance.append({"mode": "independently_matched_protein_and_reaction", "reaction": target})
                    except (OSError, RuntimeError, ValueError) as error:
                        print(f"EnzymeCAGE cached protein pair failed: {error}", flush=True)
                        provenance.append({"mode": "cached_protein_pair_failed", "reaction": target})
            pending = {key: rows[key] for key in rows.keys() - scores.keys()}
            if pending:
                try:
                    candidates, features, reasons, sources = protein_inputs(args, pending, reaction_name, work / "new_proteins")
                    missing.update(reasons)
                    provenance.extend(sources)
                    if candidates:
                        scores.update(infer_cage(args, table2, checkpoint, candidates, {**features, **reaction_features}, work / "new_pairs"))
                except (ImportError, OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
                    print(f"EnzymeCAGE new protein preparation failed: {error}", flush=True)
                    missing.update(dict.fromkeys(pending, "cage_protein_feature_preparation_failed"))
    for key in rows.keys() - scores.keys():
        missing.setdefault(key, "missing_reaction_features" if key in matched else "missing_structure_or_protein_features")
    missing = {key: reason for key, reason in missing.items() if key not in scores}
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

    # Mixed singleton batches have already been staged together by ezspec_assets.
    prepared, prepared_missing, prepared_sources = {}, {}, []
    if args.ezspecificity_bundle:
        from tools.enzymind_ezspec_worker import prepared_predictions

        prepared, prepared_missing, prepared_sources = prepared_predictions(args, request, rows, work, canonical)
        rows = {key: sequence for key, sequence in rows.items() if key not in prepared}
    if not args.complexes or not args.complexes.is_file():
        return prepared, {**dict.fromkeys(rows, "missing_exact_enzyme_substrate_complex"), **prepared_missing}, prepared_sources

    selected = {}
    for row in csv_rows(args.complexes):
        key = cage.sha256(row["structure_sequence"].encode("ascii"))
        if key not in rows or canonical(row["structure_smiles"]) != canonical(substrate):
            continue
        path = (args.complexes.parent / row["complex_pdb"]).resolve()
        if path.is_file() and cage.file_sha256(path) == row["complex_sha256"]:
            selected[key] = {**row, "complex_pdb": str(path), "structure_smiles": substrate}
    missing = {key: prepared_missing.get(key, "missing_exact_enzyme_substrate_complex")
               for key in rows.keys() - selected.keys()}
    if len(selected) < 2:
        return prepared, {**missing, **dict.fromkeys(selected, "native_minimum_two_complexes")}, prepared_sources
    adapter = args.ezspecificity_adapter or args.native_source
    if not adapter or not adapter.is_file():
        return prepared, {**missing, **dict.fromkeys(selected, "missing_native_ezspecificity_environment")}, prepared_sources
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
    try:
        for phase in ("prepare", "features", "predict"):
            subprocess.run([sys.executable, str(adapter), phase, *command], check=True, timeout=1800)
    except (OSError, subprocess.SubprocessError):
        return prepared, {**missing, **dict.fromkeys(selected, "native_ezspecificity_feature_or_model_failed")}, prepared_sources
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
    return {**prepared, **scores}, missing, [*prepared_sources, {"complex_manifest_sha256": cage.file_sha256(args.complexes)}]


def main():
    sys.dont_write_bytecode = True
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("request", "out", "native-source", "native-config", "checkpoint", "features", "esm-cache", "catpred-feature-cache", "table2-root", "cage-candidates", "cage-p2rank", "cage-java", "complexes", "ezspecificity-adapter", "dependency-overlay"):
        parser.add_argument("--" + name, type=Path, required=name in {"request", "out"})
    parser.add_argument("--device", choices=("cuda", "cpu"), required=True)
    parser.add_argument("--checkpoint-name", choices=("base", "v2"), default="base")
    parser.add_argument("--ezspecificity-bundle", type=Path, action="append", default=[])
    parser.add_argument("--cage-public-structures", action="store_true")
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
