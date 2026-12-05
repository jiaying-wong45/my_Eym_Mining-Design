"""Read verified EzHit full-length scores without invoking model inference."""

from contextlib import closing
import json
import sqlite3

from .compatibility.inputs import read_json
from .ezhit_full_store import valid_scores, value_hash
from .screening_assets import ASSETS, CHECKPOINTS, REVISIONS
from .sources import digest, write_json


def read_full_scores(directory, *, allow_incomplete=False):
    status = read_json(directory / "status.json")
    verification = read_json(directory / "resume_validation.json")
    model = status["config"]
    database = directory / "scores.sqlite3"
    database_sha = digest(database)
    expected_features = {"standardize_smiles": True, "uncharge": True, "filter_charged_single_atom": True}
    feature_versions = model.get("feature_versions")
    if ((not allow_incomplete and (not status["complete"] or not status["database_complete"]
                                   or status["failed"] or status["pending"]))
            or database_sha != verification["sqlite_backup_sha256"]
            or model["assets"] != {asset.name: asset.sha256 for asset in ASSETS}
            or model["revisions"] != REVISIONS or model["checkpoints"] != list(CHECKPOINTS)
            or (feature_versions is not None and (feature_versions.get("recipe") != "native_full_fp32_author_reaction_v1"
                                                  or not feature_versions.get("rdkit") or not feature_versions.get("drfp")))
            or model["reaction_features"] != expected_features or model["precision"] != "float32"
            or model["encoder"] != "native_full_sequence_no_truncation"):
        raise ValueError("EzHit score bundle does not match the verified full-length model contract")
    queries = {query["id"]: query["reaction_smiles"] for query in model["queries"]}
    rows = {}
    with closing(sqlite3.connect(database.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)) as cache:
        contract_hash, raw_contract = cache.execute("SELECT digest,json FROM config").fetchone()
        contract = json.loads(raw_contract)
        if value_hash(contract) != contract_hash or any(model.get(key) != value for key, value in contract.items()):
            raise ValueError("EzHit database and score bundle describe different inputs")
        for sequence_id, checksum, raw in cache.execute("SELECT sequence,digest,json FROM scores"):
            entry = json.loads(raw)
            if value_hash(entry) != checksum or not valid_scores(entry, queries, CHECKPOINTS):
                raise ValueError(f"EzHit row failed score verification for {sequence_id}")
            rows[sequence_id] = entry
    if (len(rows) != status["full_length_scored"] or len(rows) + status["failed"] + status["pending"] != status["proteins"]
            or (status["complete"] and len(rows) != status["proteins"])):
        raise ValueError("EzHit score metadata and database coverage disagree")
    return rows, queries, {"database_sha256": database_sha, "contract_sha256": contract_hash,
                           "source_library_sha256": model["library_sha256"], "assets": model["assets"],
                           "revisions": model["revisions"], "reaction_features": model["reaction_features"],
                           "feature_versions": feature_versions,
                           "checkpoints": list(CHECKPOINTS), "precision": model["precision"],
                           "original_author_input_limit_aa": 1022, "source_bundle_proteins": len(rows)}


def reuse_full_scores(library, query, output, bundle, cache, minimum, *, allow_incomplete=False,
                      expected_library_hash=None, require_feature_versions=False):
    if not 0 <= minimum <= 1:
        raise ValueError("The EzHit retrieval threshold must be between 0 and 1")
    if "rows" not in cache:
        cache["rows"], cache["queries"], cache["provenance"] = read_full_scores(bundle, allow_incomplete=allow_incomplete)
    rows, queries = cache["rows"], cache["queries"]
    if expected_library_hash and cache["provenance"]["source_library_sha256"] != expected_library_hash:
        raise ValueError("EzHit archive was generated for a different frozen protein library")
    if require_feature_versions and not cache["provenance"].get("feature_versions"):
        raise ValueError("A new EzHit run must identify its managed reaction feature versions")
    identifier = query["id"]
    if query["reaction_smiles"] != queries.get(identifier):
        raise ValueError("EzHit reaction input differs from the verified scoring run")
    hits, scores, unavailable = [], {}, []
    for sequence_id, protein in sorted(library["proteins"].items()):
        entry = rows.get(sequence_id)
        if entry is None or entry["encoded_length"] != protein["length"]:
            unavailable.append(sequence_id)
            continue
        raw = entry["scores"][identifier]
        evidence = {"probability": raw["ensemble"], "ensemble_std": raw["std"], "ensemble_mi": raw["mi"],
                    "checkpoint_outputs": raw["members"], "encoded_length": entry["encoded_length"],
                    "score_source": entry["source"], "author_encoder_truncated": False}
        scores[sequence_id] = evidence
        if raw["ensemble"] >= minimum:
            hits.append({**protein, "evidence": evidence})
    hits.sort(key=lambda result: (-result["evidence"]["probability"], result["sequence_id"]))
    scores_path = output / "scores.json"
    write_json(scores_path, scores)
    complete = library["complete"] and not unavailable
    return {"status": "complete" if complete else "incomplete", "complete": complete, "candidates": hits,
            "evaluated": len(scores), "unevaluated": len(unavailable), "unscored_sequence_ids": unavailable,
            "library_sequences": len(library["proteins"]), "library_complete": library["complete"],
            "reaction_input": query, "scores_sha256": digest(scores_path),
            "prediction_executed": False, "prediction_reused": len(scores),
            "sequence_mode": "native_full_sequence_no_truncation", "minimum_probability": minimum,
            "threshold_calibrated": False, "score_provenance": cache["provenance"]}
