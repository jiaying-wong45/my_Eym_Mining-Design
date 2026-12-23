"""Register verified, prepared P0 scores that fit a workbench input exactly."""

from functools import lru_cache
import json

from .enzymind_runtime import ModelIdentity, ModelProvider, make_response, reaction_identity, validate_request, validate_response
from .sources import ROOT, digest


CAGE_REQUEST = ROOT / "results/EnzyMind_minimum_loop/configs/enzymecage_a00_request.json"
CAGE_RESULT = ROOT / "results/EnzyMind_minimum_loop/actual_inference/enzymecage_A00"
CAGE_CHECKPOINT = "8ab2bb4bdbde2adff9949bf645daf4292cabe4095273b1022aadc7c292ef24c2"
CATPRED_REQUEST = CAGE_REQUEST.with_name("catpred_a00_request.json")
CATPRED_RESULT = CAGE_RESULT.with_name("catpred_A00")
CATPRED_CHECKPOINT = "cd77579e4446a2dafbdf846fa9563fc71ea1a733be1dba7e4d0276095682d5b2"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def prepared_scores(request_path, result_dir, model, checkpoint, receipt_schema):
    original = validate_request(read_json(request_path))
    identity = ModelIdentity(**original["model"])
    if identity.name != model or identity.artifact_sha256 != checkpoint:
        raise ValueError(f"Unexpected {model} prepared checkpoint")
    response_file = result_dir / "response.json"
    receipt = read_json(result_dir / "receipt.json")
    if (receipt.get("schema") != receipt_schema or receipt.get("source") != "live" or
            receipt.get("request_id") != original["request_id"] or receipt.get("model") != original["model"] or
            receipt.get("response_sha256") != digest(response_file)):
        raise ValueError(f"The native {model} receipt does not seal this response")
    reply = validate_response(original, read_json(response_file), source="live")
    scores = {key: row["score"] for key, row in reply.items() if row["status"] == "ok"}
    if receipt.get("actual_predictions") != len(scores):
        raise ValueError(f"The native {model} receipt disagrees with the successful candidate count")
    return original, identity, scores


def prepared_cage_scores(request_path, result_dir):
    return prepared_scores(request_path, result_dir, "EnzymeCAGE", CAGE_CHECKPOINT, "enzymind.cage.receipt.v1")


@lru_cache(maxsize=2)
def _read_bundle(request_path, result_dir, model, checkpoint, receipt_schema, request_digest, response_digest, receipt_digest):
    original, identity, scores = prepared_scores(request_path, result_dir, model, checkpoint, receipt_schema)
    if (digest(request_path) != request_digest or digest(result_dir / "response.json") != response_digest or
            digest(result_dir / "receipt.json") != receipt_digest):
        raise ValueError("The prepared score bundle changed while it was loaded")
    return original, identity, scores


def prepared_provider(mining, request_path, result_dir, model, checkpoint, receipt_schema):
    try:
        if not request_path.is_file() or not (result_dir / "response.json").is_file():
            return None
        canonical = reaction_identity(mining["reaction"])
        original, identity, scores = _read_bundle(request_path, result_dir, model, checkpoint, receipt_schema,
                                                  digest(request_path), digest(result_dir / "response.json"),
                                                  digest(result_dir / "receipt.json"))
        legacy_ids = ({row["sequence_id"] for row in mining["structure_review"].get("ranking", ())}
                      if model == "EnzymeCAGE" else set())
        if (canonical != original["reaction"] or not legacy_ids <= scores.keys() or
                not any(row["sequence_id"] in scores for row in mining["union"])):
            return None
    except (OSError, KeyError, ValueError):
        return None

    def read_prepared(request):
        ids = {row["sequence_id"] for row in request["candidates"]}
        present = {key: scores[key] for key in ids & scores.keys()}
        return make_response(request, present, source="archive",
                             failures=dict.fromkeys(ids - present.keys(), "prepared_features_unavailable"))

    return ModelProvider(identity, read_prepared, source="archive")


def prepared_workbench_models(mining):
    """Offer native results as exact cached scores for prepared candidates."""
    bundles = (
        (CAGE_REQUEST, CAGE_RESULT, "EnzymeCAGE", CAGE_CHECKPOINT, "enzymind.cage.receipt.v1"),
        (CATPRED_REQUEST, CATPRED_RESULT, "CatPred", CATPRED_CHECKPOINT, "enzymind.catpred.receipt.v1"),
    )
    return {provider.identity.name: provider for bundle in bundles
            if (provider := prepared_provider(mining, *bundle)) is not None}
