"""Versioned JSON boundary for trusted EnzyMind model workers.

A registered worker accepts a request dictionary and returns a response
dictionary. A caller can send the same documents through files or JSONL.
Workers own model loading and verification of the artifacts they register.
Only reaction identity and the requested full-length sequences reach a worker.
"""

from collections import Counter
from collections.abc import Callable, Mapping
from contextlib import closing
from copy import deepcopy
from dataclasses import asdict, dataclass
from math import isfinite
from pathlib import Path
import re
import sqlite3
from subprocess import SubprocessError
from time import perf_counter

from tools.cci_job import JobStopped

from .benchmarks import fingerprint
from .checkpoints import input_signature
from .enzymind_experts import EXPERTS


SCHEMA = "enzymind.expert.v1"
DIGEST = re.compile(r"[0-9a-f]{64}")
TOKEN = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.+:-]{0,95}")
SOURCES = {"archive", "live"}
KINETIC_UNITS = {"s^-1", "log10_s^-1", "archived_monotone_kcat_score"}


@dataclass(frozen=True)
class ModelIdentity:
    """Pin the worker revision, artifact or verified artifact manifest, and score endpoint."""

    name: str
    revision: str
    artifact_sha256: str
    endpoint: str
    unit: str

    def __post_init__(self):
        if not isinstance(self.name, str) or self.name not in EXPERTS:
            raise ValueError("Unknown EnzyMind model")
        _, endpoint, unit = EXPERTS[self.name]
        units = KINETIC_UNITS if endpoint == "kcat" else {unit}
        if unit == "model_score":
            units |= {"probability"}
        if self.endpoint != endpoint or not isinstance(self.unit, str) or self.unit not in units:
            raise ValueError("The model endpoint or unit does not match its registered contract")
        if not isinstance(self.revision, str) or not TOKEN.fullmatch(self.revision):
            raise ValueError("A pinned model revision is required")
        if not isinstance(self.artifact_sha256, str) or not DIGEST.fullmatch(self.artifact_sha256):
            raise ValueError("A verified model artifact SHA-256 is required")


@dataclass(frozen=True)
class ModelProvider:
    """A worker registered by trusted application code, optionally present for cache lookup only."""

    identity: ModelIdentity
    run: Callable[[dict], dict] | None = None
    source: str = "live"
    batch_size: int = 256
    lookup: Callable[[dict], dict] | None = None
    lookup_source: str = "archive"

    def __post_init__(self):
        if not isinstance(self.identity, ModelIdentity) or not isinstance(self.source, str) or self.source not in SOURCES:
            raise ValueError("A registered model and worker source are required")
        if self.run is not None and not callable(self.run):
            raise ValueError("The worker must be a trusted callable")
        if self.lookup is not None and not callable(self.lookup) or self.lookup_source not in {"archive", "retrieval", "receipt"}:
            raise ValueError("A trusted score lookup and source are required")
        if type(self.batch_size) is not int or self.batch_size < 1:
            raise ValueError("Invalid model batch size")
        if self.source == "live" and self.identity.unit == "archived_monotone_kcat_score":
            raise ValueError("A live kinetic worker must report an explicit kcat unit")


@dataclass(frozen=True)
class ModelBatch:
    response: dict
    fresh_ids: frozenset
    attempted: int


def reaction_identity(reaction):
    """Use the same exact, directed reaction representation as the workbench structure cache."""
    from .mining_structure_review import directed_reaction

    if not isinstance(reaction, Mapping):
        raise ValueError("A workbench reaction is required")
    smiles = reaction.get("smiles")
    direction = reaction.get("rhea_direction")
    if direction is not None:
        if type(direction) not in (str, int) or not str(direction).isascii() or not str(direction).isdigit():
            raise ValueError("Invalid directed Rhea identifier")
        direction = int(direction)
        if direction < 1:
            raise ValueError("Invalid directed Rhea identifier")
    canonical = directed_reaction(smiles) if isinstance(smiles, str) else None
    if canonical is None:
        raise ValueError("An exact directed reaction is required for expert scoring")
    identity = {"rhea_direction": direction, "smiles": canonical}
    if "substrate_smiles" in reaction:
        substrate = reaction["substrate_smiles"]
        if not isinstance(substrate, str) or not substrate.strip() or ">" in substrate:
            raise ValueError("A valid substrate identity is required")
        identity["substrate_smiles"] = substrate
    return identity


def _candidate_rows(candidates):
    result = {}
    for row in candidates:
        if not isinstance(row, Mapping):
            raise ValueError("Expected full-length candidate records")
        key, sequence = row.get("sequence_id"), row.get("sequence")
        if (not isinstance(key, str) or not DIGEST.fullmatch(key) or
                not isinstance(sequence, str) or not re.fullmatch("[A-Z]+", sequence) or
                fingerprint(sequence) != key):
            raise ValueError("Full-length candidate sequence identity does not match")
        if key in result:
            raise ValueError("Duplicate candidate sequence identity")
        result[key] = {"sequence_id": key, "sequence": sequence}
    return result


def _request(model, reaction, candidates):
    body = {"schema": SCHEMA, "model": asdict(model), "reaction": reaction, "candidates": candidates}
    return {**body, "request_id": input_signature(body)}


def make_request(model, reaction, candidates):
    """Build a JSON-serializable request from verified workbench sequence IDs."""
    if not isinstance(model, ModelIdentity):
        raise ValueError("A registered model is required")
    rows = _candidate_rows(candidates)
    if not rows:
        raise ValueError("An expert request needs at least one candidate")
    return _request(model, reaction_identity(reaction), [rows[key] for key in sorted(rows)])


def validate_request(request):
    """Validate a worker request after JSON decoding, before any model is run."""
    if not isinstance(request, dict) or request.get("schema") != SCHEMA:
        raise ValueError("Unsupported expert request version")
    try:
        expected = make_request(ModelIdentity(**request["model"]), request["reaction"], request["candidates"])
    except (KeyError, TypeError) as error:
        raise ValueError("Malformed expert request") from error
    if request != expected:
        raise ValueError("Expert request identity or fields do not match")
    return request


def make_response(request, scores, *, source, failures=None):
    """Build and validate a worker reply. Missing scores receive explicit reasons."""
    validate_request(request)
    ids = [row["sequence_id"] for row in request["candidates"]]
    failures = {} if failures is None else failures
    if set(scores) - set(ids) or set(failures) - set(ids) or set(scores) & set(failures):
        raise ValueError("Worker scores or failures do not match requested candidates")
    response = {key: request[key] for key in ("schema", "model", "reaction", "request_id")}
    response["source"] = source
    response["predictions"] = [
        {"sequence_id": key, "status": "ok", "score": scores[key]} if key in scores else
        {"sequence_id": key, "status": "unavailable", "reason": failures.get(key, "no_score")}
        for key in ids
    ]
    validate_response(request, response, source=source)
    return response


def _valid_score(score, unit):
    if type(score) not in (int, float):
        return False
    try:
        if not isfinite(score):
            return False
    except OverflowError:
        return False
    if unit == "probability":
        return 0 <= score <= 1
    return unit != "s^-1" or score >= 0


def validate_response(request, response, *, source):
    """Return validated per-candidate outcomes, rejecting a mismatched batch receipt."""
    if (not isinstance(source, str) or source not in SOURCES or not isinstance(response, dict) or
            set(response) != {"schema", "model", "reaction", "request_id", "source", "predictions"} or
            response.get("source") != source or
            any(response.get(key) != request[key] for key in ("schema", "model", "reaction", "request_id"))):
        raise ValueError("Expert response provenance does not match the request")
    predictions = response["predictions"]
    if not isinstance(predictions, list) or not all(isinstance(row, dict) for row in predictions):
        raise ValueError("Expert response predictions must be a list of candidate outcomes")
    ids = {row["sequence_id"] for row in request["candidates"]}
    result = {}
    for row in predictions:
        key = row.get("sequence_id")
        if not isinstance(key, str) or key not in ids or key in result:
            raise ValueError("Expert response candidate identity does not match")
        if row.get("status") == "ok":
            if set(row) != {"sequence_id", "status", "score"} or not _valid_score(row["score"], request["model"]["unit"]):
                raise ValueError("Expert response has an invalid score")
        elif row.get("status") == "unavailable":
            if (set(row) != {"sequence_id", "status", "reason"} or not isinstance(row["reason"], str) or
                    not TOKEN.fullmatch(row["reason"])):
                raise ValueError("Expert response has an invalid unavailability reason")
        else:
            raise ValueError("Expert response has an invalid status")
        result[key] = {**row, "source": source if row["status"] == "ok" else "unavailable"}
        if row["status"] == "ok":
            result[key]["score"] = float(row["score"])
    if set(result) != ids:
        raise ValueError("Expert response did not account for every requested candidate")
    return result


class ExactScoreCache:
    """Cache successful predictions by exact reaction, registered model, and sequence digest."""

    def __init__(self, path):
        self.path = Path(path)

    def _connect(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        return sqlite3.connect(self.path, timeout=15)

    @staticmethod
    def _prepare(database):
        database.execute(
            """CREATE TABLE IF NOT EXISTS expert_scores_v1 (
                scope TEXT NOT NULL, sequence_id TEXT NOT NULL, score REAL NOT NULL,
                origin_source TEXT NOT NULL CHECK (origin_source IN ('archive', 'live')),
                PRIMARY KEY (scope, sequence_id)
            )"""
        )

    def load(self, scope, ids, unit):
        results = {}
        with closing(self._connect()) as database, database:
            self._prepare(database)
            for start in range(0, len(ids), 500):
                batch = ids[start:start + 500]
                placeholders = ",".join("?" for _ in batch)
                rows = database.execute(
                    f"SELECT sequence_id, score, origin_source FROM expert_scores_v1 "
                    f"WHERE scope = ? AND sequence_id IN ({placeholders})", (scope, *batch),
                )
                results.update(
                    (key, {"sequence_id": key, "status": "ok", "score": score, "source": "archive",
                           "cached": True, "origin_source": origin})
                    for key, score, origin in rows if _valid_score(score, unit) and origin in SOURCES
                )
        return results

    def save(self, scope, rows):
        with closing(self._connect()) as database, database:
            self._prepare(database)
            database.executemany(
                "INSERT INTO expert_scores_v1 (scope, sequence_id, score, origin_source) "
                "VALUES (?, ?, ?, ?) ON CONFLICT (scope, sequence_id) DO NOTHING",
                ((scope, row["sequence_id"], row["score"], row["source"]) for row in rows),
            )


class RuntimeExperts:
    """Request only one registered expert and record cache and inference costs separately."""

    def __init__(self, reaction, candidates, providers, *, cache=None):
        self.reaction = reaction_identity(reaction)
        self.candidates = _candidate_rows(candidates)
        if (not isinstance(providers, Mapping) or any(
                not isinstance(provider, ModelProvider) or provider.identity.name != name
                for name, provider in providers.items()
        )):
            raise ValueError("Providers must be registered for their exact model names")
        self.providers = dict(providers)
        self.cache = cache
        self.trace, self.observed, self.outcomes = [], {}, {}
        self.latest = {}

    def available(self, model):
        """Check whether the model has a trusted runtime or a registered cache identity."""
        provider = self.providers.get(model)
        return provider is not None and (provider.run is not None or provider.lookup is not None or self.cache is not None)

    def fetch(self, model, ids):
        if model not in EXPERTS:
            raise ValueError("Unknown EnzyMind model")
        ids = tuple(sorted(ids))
        if not ids or len(set(ids)) != len(ids) or any(key not in self.candidates for key in ids):
            raise ValueError("An expert request must use unique IDs from this candidate panel")

        def unavailable(key, reason):
            return {"sequence_id": key, "status": "unavailable", "source": "unavailable", "reason": reason}

        started = perf_counter()
        previous = self.outcomes.get(model, {})
        outcomes = {key: {**previous[key], "source": "same_run_reuse"} for key in ids
                    if previous.get(key, {}).get("status") == "ok"}
        same_run = len(outcomes)
        provider = self.providers.get(model)
        live_predictions = live_batches = archived_predictions = provider_calls = 0
        actual_requested = 0
        retrieval_hits = 0
        receipt_hits = 0
        provider_seconds = live_seconds = 0.0
        cache_error = None

        def lookup(source):
            keys = [key for key in ids if key not in outcomes]
            if not keys or provider.lookup is None or provider.lookup_source != source:
                return 0
            request = _request(provider.identity, self.reaction, [self.candidates[key] for key in keys])
            try:
                rows = validate_response(request, provider.lookup(deepcopy(request)), source="archive")
            except (OSError, RuntimeError, ValueError, KeyError, SubprocessError):
                return 0
            hits = {key: {**row, "source": source} for key, row in rows.items() if row["status"] == "ok"}
            outcomes.update(hits)
            return len(hits)

        cached = 0
        if provider is not None:
            retrieval_hits = lookup("retrieval")
            scope = input_signature([SCHEMA, asdict(provider.identity), self.reaction])
            if self.cache is not None:
                try:
                    persisted = self.cache.load(scope, [key for key in ids if key not in outcomes], provider.identity.unit)
                    outcomes.update(persisted)
                    cached = len(persisted)
                except (OSError, sqlite3.Error):
                    cache_error = "cache_read_failed"
            archived_predictions = lookup("archive")
            receipt_hits = lookup("receipt")
        missing = [key for key in ids if key not in outcomes]
        if provider is None or provider.run is None:
            reason = "model_not_registered" if provider is None else "no_matching_cache"
            outcomes.update((key, unavailable(key, reason)) for key in missing)
        else:
            for start in range(0, len(missing), provider.batch_size):
                keys = missing[start:start + provider.batch_size]
                request = _request(provider.identity, self.reaction, [self.candidates[key] for key in keys])
                provider_calls += 1
                if provider.source == "live":
                    actual_requested += len(keys)
                invocation = perf_counter()
                try:
                    response = provider.run(deepcopy(request))
                except JobStopped:
                    raise
                except (OSError, RuntimeError, ValueError, KeyError, SubprocessError):
                    provider_seconds += perf_counter() - invocation
                    outcomes.update((key, unavailable(key, "worker_failed")) for key in keys)
                    continue
                elapsed = perf_counter() - invocation
                fresh = set(keys)
                if isinstance(response, ModelBatch):
                    fresh = response.fresh_ids
                    if not fresh <= set(keys) or not 0 <= response.attempted <= len(keys):
                        outcomes.update((key, unavailable(key, "invalid_worker_response")) for key in keys)
                        continue
                    actual_requested += response.attempted - len(keys)
                    response = response.response
                provider_seconds += elapsed
                try:
                    rows = validate_response(request, response, source=provider.source)
                except ValueError:
                    outcomes.update((key, unavailable(key, "invalid_worker_response")) for key in keys)
                    continue
                if provider.source == "live":
                    for key, row in rows.items():
                        if row["status"] == "ok" and key not in fresh:
                            rows[key] = {**row, "source": "receipt"}
                            receipt_hits += 1
                outcomes.update(rows)
                successful = [row for row in rows.values() if row["status"] == "ok"]
                newly_scored = sum(rows[key]["status"] == "ok" for key in fresh)
                if provider.source == "live" and newly_scored:
                    live_batches += 1
                    live_predictions += newly_scored
                    live_seconds += elapsed
                if provider.source == "archive":
                    archived_predictions += len(successful)
                if self.cache is not None and successful:
                    try:
                        self.cache.save(scope, [{**row, "source": "archive" if row["source"] == "receipt" else row["source"]}
                                                for row in successful])
                    except (OSError, sqlite3.Error):
                        cache_error = "cache_write_failed"

        elapsed = perf_counter() - started
        scores = {key: row["score"] for key, row in outcomes.items() if row["status"] == "ok"}
        failures = Counter(row["reason"] for row in outcomes.values() if row["status"] == "unavailable")
        reason = next(iter(failures)) if len(failures) == 1 else "no_scores_for_requested_candidates"
        self.observed[model] = scores
        self.latest = outcomes
        self.outcomes[model] = {**previous, **{key: (previous[key] if row["source"] == "same_run_reuse" else row)
                                              for key, row in outcomes.items()}}
        score_sources = {row["source"] for row in outcomes.values() if row["status"] == "ok"}
        self.trace.append({
            "model": model, "endpoint": EXPERTS[model][1], "unit": provider.identity.unit if provider else None,
            "revision": provider.identity.revision if provider else None,
            "artifact_sha256": provider.identity.artifact_sha256 if provider else None,
            "source": next(iter(score_sources)) if len(score_sources) == 1 else "mixed" if scores else "unavailable",
            "logical_requests": len(ids), "successful_predictions": len(scores),
            "cache_hits": cached + archived_predictions + retrieval_hits + receipt_hits + same_run, "persistent_cache_hits": cached,
            "receipt_cache_hits": receipt_hits,
            "retrieval_cache_hits": retrieval_hits, "same_run_cache_hits": same_run,
            "archive_predictions": archived_predictions, "actual_predictions": live_predictions,
            "actual_requested": actual_requested,
            "actual_batches": live_batches, "actual_seconds": live_seconds if live_batches else None,
            "provider_calls": provider_calls, "provider_seconds": provider_seconds,
            "replay_seconds": elapsed - live_seconds, "failed_candidates": len(ids) - len(scores),
            "failure_reasons": dict(failures), "cache_error": cache_error, "reason": None if scores else reason,
        })
        return scores
