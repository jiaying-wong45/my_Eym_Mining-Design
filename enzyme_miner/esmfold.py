"""Obtain and cache individual predictions from the official ESMFold server."""

import hashlib
import json
import os
from datetime import datetime
from urllib.error import HTTPError, URLError
from urllib.request import Request, build_opener
from uuid import uuid4

from .sources import RAW, digest, valid, write_json
from .swiss import NoRedirect, STANDARD_RESIDUES

ENDPOINT = "https://api.esmatlas.com/foldSequence/v1/pdb/"
SOURCE_PAGE = "https://esmatlas.com/about#api"
MAX_LENGTH = 400
# The public service is intended for individual sequences, not batch inference.
PUBLIC_REQUESTS_PER_RUN = 3
MAX_COORDINATE_BYTES = 2_000_000
ESMFOLD_STATUS_LABELS = {
    "too_long": "ESMFold 公开接口限长 400 个残基",
    "not_cached": "离线运行且暂无 ESMFold 坐标",
    "unsupported_sequence": "序列含 ESMFold 接口不支持的残基",
    "rate_limited": "ESMFold 公开接口限流",
    "source_unavailable": "ESMFold 接口暂不可用",
    "public_budget": "本次已达到 ESMFold 公开接口使用额度",
    "unusable_model": "ESMFold 坐标未通过序列或置信度校验",
}


def archived_prediction(sequence):
    key = hashlib.sha256(sequence.encode("utf-8")).hexdigest()
    path = RAW / "esmfold" / f"{key}.pdb"
    receipt = path.with_suffix(".pdb.meta.json")
    try:
        document = json.loads(receipt.read_text(encoding="utf-8"))
        if document.get("sequence_sha256") == key and document.get("requested_url") == ENDPOINT:
            if document.get("sha256") == digest(path):
                return path, document
    except (OSError, ValueError, AttributeError):
        pass
    return None


def predict(sequence, *, sync):
    if not sequence or not set(sequence) <= STANDARD_RESIDUES:
        return None, "unsupported_sequence"
    if archived := archived_prediction(sequence):
        return archived, "available"
    if len(sequence) > MAX_LENGTH:
        return None, "too_long"
    if not sync:
        return None, "not_cached"

    key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    path = RAW / "esmfold" / f"{key}.pdb"
    temporary = path.with_name(f".{path.name}.{uuid4().hex}.part")
    request = Request(ENDPOINT, data=sequence.encode("ascii"),
                      headers={"Content-Type": "text/plain", "User-Agent": "enzyme_miner/1.0"})
    try:
        with build_opener(NoRedirect()).open(request, timeout=65) as response:
            coordinates = response.read(MAX_COORDINATE_BYTES + 1)
        if len(coordinates) > MAX_COORDINATE_BYTES:
            return None, "unusable_model"
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary.write_bytes(coordinates)
        if not valid(temporary, ".pdb"):
            return None, "unusable_model"
        metadata = {
            "file": f"esmfold/{path.name}", "requested_url": ENDPOINT,
            "retrieved_at": datetime.now().astimezone().isoformat(timespec="seconds"),
            "sequence_sha256": key, "sha256": digest(temporary), "bytes": len(coordinates),
        }
        os.replace(temporary, path)
        write_json(path.with_suffix(".pdb.meta.json"), metadata)
        return (path, metadata), "available"
    except HTTPError as error:
        return None, {413: "too_long", 429: "rate_limited"}.get(error.code, "source_unavailable")
    except (URLError, OSError):
        return None, "source_unavailable"
    finally:
        temporary.unlink(missing_ok=True)
