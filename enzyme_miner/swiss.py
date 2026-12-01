"""Submit and resume SWISS-MODEL jobs through its authenticated modelling API."""

import hashlib
import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.parse import urljoin, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener
from uuid import uuid4

from .sources import RAW, digest, valid, write_json

SWISS_ORIGIN = "https://swissmodel.expasy.org"
API_TOKEN = "ENZYME_MINER_SWISSMODEL_TOKEN"
MIN_QMEAN_DISCO = 0.5
POLL_INTERVAL = 10
POLL_WINDOW = 120
STANDARD_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWY")
JOB_LOCKS = tuple(Lock() for _ in range(16))
REQUEST_LOCK = Lock()
_next_request_time = 0.0
SWISS_STATUS_LABELS = {
    "pending": "已提交，等待模型返回",
    "token_missing": "缺少 SWISS-MODEL API 令牌",
    "authorization_failed": "SWISS-MODEL API 令牌未获授权",
    "rate_limited": "SWISS-MODEL 接口限流，可续查",
    "request_failed": "SWISS-MODEL 请求失败，可重试",
    "submission_failed": "SWISS-MODEL 未返回有效任务编号",
    "prediction_failed": "SWISS-MODEL 返回建模失败",
    "no_model_returned": "SWISS-MODEL 完成任务但未返回模型",
    "project_expired": "远端任务已失效，可重新提交",
    "unsupported_sequence": "序列含有建模接口不支持的残基编码",
    "unusable_model": "建模返回的坐标或质量未通过校验",
    "offline": "当前为离线运行",
}


@dataclass(frozen=True)
class Project:
    receipt: Path
    status: str
    project_id: str | None = None
    models: tuple = ()


def coordinates_url(value):
    if not isinstance(value, str) or not value:
        return None
    url = urljoin(SWISS_ORIGIN, value)
    location = urlsplit(url)
    if location.netloc == "swissmodel.expasy.org" and location.scheme == "https":
        return url
    return None


def qmean_disco(model):
    qmean = model.get("qmean") or {}
    value = qmean.get("avg_local_score") if isinstance(qmean, dict) else None
    for score in (value, model.get("qmeanDisCo"), model.get("qmean_disco_global")):
        if isinstance(score, (int, float)) and 0 <= score <= 1:
            return score
    return None


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def authenticated_request(path, token, data=None, *, accept="application/json"):
    global _next_request_time
    url = coordinates_url(path)
    if url is None:
        raise ValueError("SWISS-MODEL endpoint is outside its API origin")
    headers = {"Authorization": f"Token {token}", "Accept": accept}
    payload = json.dumps(data).encode("utf-8") if data is not None else None
    if payload is not None:
        headers["Content-Type"] = "application/json"
    with REQUEST_LOCK:
        delay = _next_request_time - time.monotonic()
        if delay > 0:
            time.sleep(delay)
        _next_request_time = time.monotonic() + 0.45
    with build_opener(NoRedirect()).open(Request(url, headers=headers, data=payload), timeout=25) as response:
        return response.read()


def authenticated_coordinates(url, name):
    token = os.getenv(API_TOKEN)
    if not token:
        return None
    target = RAW / name
    temporary = RAW / f".{name}.{uuid4().hex}.part"
    try:
        RAW.mkdir(parents=True, exist_ok=True)
        temporary.write_bytes(authenticated_request(url, token, accept="*/*"))
        if not valid(temporary, target.suffix):
            return None
        metadata = {
            "file": name, "requested_url": url, "sha256": digest(temporary),
            "license": "SWISS-MODEL SIB", "bytes": temporary.stat().st_size,
            "retrieved_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        }
        os.replace(temporary, target)
        write_json(RAW / f"{name}.meta.json", metadata)
        return target, metadata
    except (URLError, OSError, ValueError):
        return None
    finally:
        temporary.unlink(missing_ok=True)


def project_error(error):
    return {401: "authorization_failed", 403: "authorization_failed", 429: "rate_limited"}.get(
        error.code, "request_failed",
    )


def start_project(sequence, sync, token):
    key = hashlib.sha256(sequence.encode("utf-8")).hexdigest()
    receipt = RAW / "swiss_model" / f"{key}.json"
    with JOB_LOCKS[int(key[0], 16)]:
        try:
            state = json.loads(receipt.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            state = {}
        if not isinstance(state, dict):
            state = {}
        project = state.get("project_id")
        if not isinstance(project, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", project):
            project = None
        models = state.get("models")
        if project and state.get("status") == "COMPLETED" and isinstance(models, list):
            return Project(receipt, "completed", project, tuple(models))
        if not sequence or not set(sequence) <= STANDARD_RESIDUES:
            return Project(receipt, "unsupported_sequence", project)
        if not sync:
            return Project(receipt, "pending" if project else "offline", project)
        if not token:
            return Project(receipt, "token_missing", project)
        if project:
            return Project(receipt, "pending", project)
        try:
            state = json.loads(authenticated_request("/automodel", token, {
                "target_sequences": [sequence], "project_title": "Enzyme structural comparison",
            }))
            project = state.get("project_id")
            if not isinstance(project, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", project):
                return Project(receipt, "submission_failed")
            write_json(receipt, {"project_id": project})
            return Project(receipt, "pending", project)
        except HTTPError as error:
            return Project(receipt, project_error(error))
        except (URLError, OSError, ValueError, AttributeError):
            return Project(receipt, "request_failed")


def check_project(project, token):
    identifier = project.project_id
    try:
        state = json.loads(authenticated_request(f"/project/{identifier}/models/summary/", token))
        status = state["status"]
        if status == "COMPLETED":
            models = state["models"]
            if not isinstance(models, list):
                return replace(project, status="request_failed")
            write_json(project.receipt, {"project_id": identifier, "status": status, "models": models})
            return replace(project, status="completed", models=tuple(models))
        if status in {"FAILED", "ERROR", "CANCELED", "CANCELLED", "DELETED"}:
            return replace(project, status="prediction_failed")
    except HTTPError as error:
        if error.code == 404:
            try:
                write_json(project.receipt, {"status": "EXPIRED"})
            except OSError:
                return replace(project, status="request_failed")
            return replace(project, status="project_expired", project_id=None)
        return replace(project, status=project_error(error))
    except (URLError, OSError, ValueError, KeyError, TypeError):
        return replace(project, status="request_failed")
    return project


def project_models(sequences, sync):
    """Submit every missing sequence before starting a shared polling window."""
    token = os.getenv(API_TOKEN)
    unique = list(dict.fromkeys(sequences))
    with ThreadPoolExecutor(max_workers=4) as pool:
        states = dict(zip(unique, pool.map(lambda sequence: start_project(sequence, sync, token), unique), strict=True))
        if sync and token:
            deadline = time.monotonic() + POLL_WINDOW
            pending = {sequence: state for sequence, state in states.items() if state.status == "pending"}
            while pending:
                checked = pool.map(lambda state: check_project(state, token), pending.values())
                states.update(zip(pending, checked, strict=True))
                pending = {
                    sequence: states[sequence] for sequence in pending
                    if states[sequence].status in {"pending", "request_failed", "rate_limited"}
                }
                wait = min(POLL_INTERVAL, deadline - time.monotonic())
                if not pending or wait <= 0:
                    break
                time.sleep(wait)
    return states
