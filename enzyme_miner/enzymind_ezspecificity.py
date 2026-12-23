"""Expose the four verified original-context D04 logits as archived predictions."""

from functools import lru_cache
import json
import re

from .benchmarks import fingerprint
from .checkpoints import input_signature
from .enzymind_runtime import ModelIdentity, ModelProvider, make_response, reaction_identity, validate_request
from .sources import ROOT


ARCHIVE = ROOT / "results/EnzyMind_minimum_loop/model_integration/ezspecificity_d04_archive.json"
ARCHIVE_SIGNATURE = "8cf0d7005e1273e392cd21f12657b9f3ccbd1d9b7a5ce968e4e9450861ded5f0"
IDENTITY = ModelIdentity(
    name="EZSpecificity", revision="zenodo17981381-author-context-d04-v1",
    artifact_sha256="58fa7296882a6e32d571aad6c0549c2651edc279b36f68a8b3a87e9ac3d57937",
    endpoint="substrate_match", unit="model_score",
)


def _substrate(reaction):
    reactants = reaction["smiles"].split(">>", 1)[0].split(".")
    organic = [molecule for molecule in reactants if molecule != "O"]
    return organic[0] if len(organic) == 1 and len(reactants) <= 2 else None


@lru_cache(maxsize=1)
def _snapshot(content):
    archive = json.loads(content)
    if input_signature(archive) != ARCHIVE_SIGNATURE:
        raise ValueError("The D04 archive has changed from the verified author-context release")
    return archive["substrate_smiles"], {row["sequence_id"]: row["score"] for row in archive["predictions"]}


def prepared_ezspecificity_models(mining, *, archive_path=ARCHIVE):
    """Register verified original-context D04 logits when an exact substrate and sequence match."""
    try:
        substrate = _substrate(reaction_identity(mining["reaction"]))
        if not substrate:
            return {}
        prepared, scores = _snapshot(archive_path.read_bytes())
        if substrate != prepared or not any(
            row.get("sequence_id") in scores and isinstance(sequence := row.get("sequence"), str)
            and re.fullmatch("[A-Z]+", sequence) and fingerprint(sequence) == row["sequence_id"]
            for row in mining["union"] if isinstance(row, dict)
        ):
            return {}
    except (OSError, KeyError, TypeError, ValueError):
        return {}

    def read_prepared(request):
        validate_request(request)
        if ModelIdentity(**request["model"]) != IDENTITY:
            raise ValueError("Unexpected EZSpecificity checkpoint for the prepared D04 provider")
        ids = {row["sequence_id"] for row in request["candidates"]}
        available = ids & scores.keys() if _substrate(request["reaction"]) == prepared else set()
        return make_response(request, {key: scores[key] for key in available}, source="archive",
                             failures=dict.fromkeys(ids - available, "prepared_features_unavailable"))

    return {IDENTITY.name: ModelProvider(IDENTITY, read_prepared, source="archive")}
