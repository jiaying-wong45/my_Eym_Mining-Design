"""Run the original EZSpecificity checkpoint with verified per-pair features."""

import csv
import json
from math import isfinite
from pathlib import Path
import sys

from tools import enzymind_cage_worker as cage


FEATURE_FILES = ("enzyme_features.lmdb", "reaction_features.lmdb", "grover_fingerprint.lmdb",
                 "morgan_fingerprint.npy", "structure_features.lmdb", "str_features.lmdb")


def csv_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def prepared_predictions(args, request, rows, work, canonical):
    import numpy as np
    import torch
    from easydict import EasyDict

    if args.device != "cuda" or torch.cuda.device_count() != 1:
        raise ValueError("The original EZSpecificity inference requires one CUDA device")
    if cage.file_sha256(args.checkpoint) != request["model"]["artifact_sha256"]:
        raise ValueError("Unexpected EZSpecificity checkpoint content")
    source = args.native_source.resolve(strict=True)
    sys.path.insert(0, str(source))
    import main_testing
    from utils import load_config

    if not Path(main_testing.__file__).resolve().is_relative_to(source):
        raise ValueError("EZSpecificity was imported from a different source release")
    model = work / "model"
    alias = model / "run_0/models/best-checkpoint.ckpt"
    alias.parent.mkdir(parents=True)
    alias.symlink_to(args.checkpoint.resolve())
    substrate = canonical(request["reaction"]["substrate_smiles"])
    scores, unavailable, provenance = {}, {}, []
    for bundle in args.ezspecificity_bundle:
        receipt_path = bundle / "prepared_inputs.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        if any(cage.file_sha256(bundle / name) != sha for name, sha in receipt["files"].items()):
            raise ValueError("Prepared EZSpecificity inputs do not match their receipt")
        bundle = bundle.resolve()
        enzymes = [row["Protein sequence"] for row in csv_rows(bundle / "Enzymes.csv")]
        substrates = [canonical(row["Substrate_SMILES"]) for row in csv_rows(bundle / "Substrates.csv")]
        prepared = json.loads((bundle / "prepare.json").read_text(encoding="utf-8"))
        mapping = {}
        for row in csv_rows(bundle / "testing_datas.csv"):
            substrate_id = int(row["Substrate Index"])
            if substrates[substrate_id] != substrate:
                continue
            enzyme_id, dock = int(row["Enzyme Index"]), int(row["Dock Index"])
            key = cage.sha256(enzymes[enzyme_id].encode("ascii"))
            if key not in rows or key in scores:
                continue
            complex_path = bundle / "Structure/complex" / f"{dock}.pdb"
            expected = prepared["complex_hashes"].get(str(dock))
            derived = [bundle / "Structure/str_tmp_data" / folder / f"{dock}.{ext}"
                       for folder, ext in (("pocket", "pdb"), ("ligand", "sdf"))]
            if not all(path.is_file() and path.stat().st_size for path in derived):
                unavailable[key] = "ezspec_inputs_incomplete"
                continue
            if not expected or not complex_path.is_file() or cage.file_sha256(complex_path) != expected:
                unavailable[key] = "missing_or_unverified_exact_complex"
                continue
            if dock in mapping or any(pair[0] == key for pair in mapping.values()):
                raise ValueError("Multiple EZSpecificity feature indices match the same requested pair")
            # The official feature records embed the original inference-only dummy label.
            # It is a protocol field required by the representer, not an assay observation.
            label = int(row["Label"])
            if label not in (0, 1) or int(row["positive_reactions"]) != substrate_id:
                raise ValueError("Unexpected EZSpecificity prepared protocol fields")
            mapping[dock] = (key, substrate_id, enzyme_id, label)
        if len(mapping) < 2:
            unavailable.update((pair[0], "native_minimum_two_complexes") for pair in mapping.values())
            continue
        run = work / str(len(provenance))
        run.mkdir()
        test = run / "indexed_pairs.csv"
        fields = ("Substrate Index", "Enzyme Index", "Dock Index", "Label", "positive_reactions")
        cage.write_csv(test, fields,
                       (dict(zip(fields, (sid, eid, dock, label, sid), strict=True))
                        for dock, (_, sid, eid, label) in sorted(mapping.items())))
        config = load_config(str(args.native_config.resolve(strict=True)))
        paths = dict(zip(("enzyme_lmdb_path", "reaction_lmdb_path", "grover_path", "morgan_path",
                          "structure_processed_path", "sequence_processed_path"), FEATURE_FILES, strict=True))
        config.data = EasyDict(tag="p0_exact_feature_inputs", representer="structure_sequence", log_dir=[str(model)],
            train_data_path=[str(test)], val_data_path=[str(test)], test_data_path=[str(test)],
            **{key: str(bundle / value) for key, value in paths.items()},
            pdb_dir=str(bundle / "Structure/str_tmp_data/pocket"), ligand_dir=str(bundle / "Structure/str_tmp_data/ligand"),
            high_quality_id_path=str(bundle / "high_quality_id.txt"), full_data=False, fake_sequence_ratio=0,
            sample_weight=[1.0, 1.0], batch_size=16, max_substrate_length=280, max_enzyme_length=1450,
            features=["morgan", 1024, "grover_mean", 4885], atom_features=["grover", 2400])
        config.device = torch.device("cuda:0")
        config.root_dir = str(source.parent)
        np.random.seed(int(config.seed))
        torch.manual_seed(int(config.seed))
        output = main_testing.generate_prediction(config)
        seen = set()
        for row in output.to_dict("records"):
            dock = int(row["Dock Index"])
            if dock in seen or dock not in mapping:
                raise ValueError("Unexpected EZSpecificity output index")
            seen.add(dock)
            key, sid, eid, label = mapping[dock]
            if (sid, eid, label) != (int(row["Substrate Index"]), int(row["Enzyme Index"]), int(row["Label"])):
                raise ValueError("EZSpecificity output changed enzyme or substrate identity")
            logit = float(row["score"])
            if isfinite(logit):
                scores[key] = logit
        unavailable.update((pair[0], "native_ezspecificity_feature_or_model_filtered") for pair in mapping.values() if pair[0] not in scores)
        provenance.append({"prepared_inputs_sha256": cage.file_sha256(receipt_path), "pairs": len(mapping),
                           "main_testing_sha256": cage.file_sha256(Path(main_testing.__file__)),
                           "native_config_sha256": cage.file_sha256(args.native_config)})
    return scores, {key: unavailable.get(key, "missing_exact_enzyme_substrate_complex") for key in rows if key not in scores}, provenance
