"""Opt-in, task-scoped kcat estimates, independent of both ranking systems."""

import csv
import math
from io import StringIO
from pathlib import Path
from uuid import uuid4

from tools.cci_job import lock

from .checkpoints import input_signature
from .chemistry import canonical_molecule
from .enzymind_p0 import with_substrate
from .enzymind_p1 import candidates_for
from .enzymind_p2_structures import match_batch
from .enzymind_p2_transport import MODELS, P2, WORKER, dispatch, read
from .enzymind_p2_transport import config_profiles as config_profiles
from .enzymind_runtime import ExactScoreCache
from .sources import ROOT, digest, write_json

PREPROCESSING = "p2-directed-full-input-exact-chain-v1"
AMINO = set("ACDEFGHIKLMNPQRSTVWY")
SCALES = {"DLKcat": "log2_s^-1", "UniKP": "log10", "DEKP": "log10"}
COLUMNS = (
    "run_type",
    "scenario",
    "task_id",
    "reaction",
    "direction",
    "substrate_smiles",
    "accession",
    "sequence_id",
    "original_length",
    "encoded_length",
    "model",
    "version",
    "weight_source",
    "model_signature",
    "checkpoint_id",
    "raw",
    "raw_scale",
    "kcat",
    "unit",
    "structure_status",
    "structure_source",
    "chain",
    "structure_sha256",
    "source_sha256",
    "prediction_key",
    "source",
    "calculation",
    "status",
    "reason",
    "submitted",
    "eligible",
    "attempt",
)


def csv_bytes(rows, *, include_repeat=False):
    columns = (*COLUMNS, "repeat_source") if include_repeat else COLUMNS
    buf = StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {
                k: ("'" + v if isinstance(v, str) and v.startswith(("=", "+", "-", "@", "\t", "\r")) else v)
                for k, v in row.items()
            }
        )
    return buf.getvalue().encode("utf-8-sig")


def substrate_options(reaction):
    text = reaction.get("smiles") or ""
    sides = text.split(">")
    if len(sides) != 3 or not sides[0] or not sides[-1]:
        return []
    if any(not canonical_molecule(sm) for side in (sides[0], sides[-1]) for sm in side.split(".")):
        return []
    return list(
        dict.fromkeys(
            canonical_molecule(sm)[0]
            for sm in sides[0].split(".")
            if canonical_molecule(sm)[0] not in {"O", "[H+]"}
        )
    )


def directed_input(reaction):
    options = substrate_options(reaction)
    target = with_substrate(reaction).get("substrate_smiles")
    if not target or target not in options or "." in target or ">" in target:
        return None
    return target


def native_values(model, row):
    if (
        row.get("model_name") != model
        or row.get("endpoint") != "kcat"
        or row.get("raw_scale") != SCALES[model]
        or row.get("prediction_unit") != "s^-1"
    ):
        raise ValueError("unverified_model_endpoint_or_unit")
    raw = float(row["y_pred_raw"])
    value = float(row["y_pred_value"])
    if not math.isfinite(raw) or not math.isfinite(value) or value <= 0:
        raise ValueError("nonfinite_or_nonpositive")
    expected = (2.0 if model == "DLKcat" else 10.0) ** raw
    if not math.isclose(value, expected, rel_tol=1e-10, abs_tol=0.0):
        raise ValueError("physical_value_mismatch")
    return dict(
        raw=raw, raw_scale=row["raw_scale"], kcat=value, unit="s^-1", checkpoint_id=row["checkpoint_id"]
    )


def map_answers(model, keys, rows):
    keyed = {r["prediction_key"]: r for r in rows}
    if len(keyed) != len(rows) or len(keys) != len(set(keys)) or set(keyed) != set(keys):
        raise ValueError("prediction_key_mismatch")
    result = {}
    for key in keys:
        r = keyed[key]
        if r.get("prediction_status") != "OK":
            result[key] = dict(status="failed", reason=r.get("error_code") or "native_error")
            continue
        try:
            result[key] = dict(status="ok", reason="", **native_values(model, r))
        except (KeyError, ValueError, OverflowError, TypeError) as exc:
            result[key] = dict(status="invalid_output", reason=str(exc)[:150])
    return result


def model_key(model, profile):
    return input_signature(
        [
            model,
            profile.get("version"),
            profile.get("assets"),
            profile.get("weight_source"),
            "kcat",
            "s^-1",
            PREPROCESSING,
            digest(ROOT / WORKER),
        ]
    )


def prediction_key(entry, task):
    return input_signature(
        [
            task,
            *[
                entry.get(k)
                for k in (
                    "task_id",
                    "reaction",
                    "direction",
                    "substrate_smiles",
                    "sequence_id",
                    "model",
                    "model_signature",
                    "chain",
                    "structure_sha256",
                    "source_sha256",
                )
            ],
        ]
    )


def eligible(row, model, profile, target, structure):
    if not target:
        return "input_pending", "请确认有向反应中的目标底物"
    if not row["sequence"] or set(row["sequence"]) - AMINO:
        return "invalid_input", "含非标准氨基酸，未修改序列"
    if model == "DEKP" and structure.get("structure_status") != "exact_chain":
        return "structure_missing", structure.get("structure_status", "no_candidate_structure")
    if model == "DEKP" and (len(row["sequence"]) + 1 > 2511 or len(target) + 2 > 555):
        return "length_limit", "超过该版本训练输入长度"
    if model in ("UniKP", "DEKP") and len(target) > 218:
        return "input_pending", "需要复核底物编码长度"
    if not profile.get("assets") or (model == "DEKP" and not profile.get("units_verified")):
        return "unconfigured", "模型资源或单位尚未核验"
    return "ready", ""


def cache_hit(path, entry, cache):
    if not path.exists():
        return None
    try:
        old = read(path)
        key = entry["prediction_key"]
        if (
            old.get("prediction_key") != key
            or any(
                old.get(field) != entry.get(field)
                for field in (
                    "model",
                    "sequence_id",
                    "task_id",
                    "reaction",
                    "direction",
                    "substrate_smiles",
                    "original_length",
                    "chain",
                    "source_sha256",
                    "structure_sha256",
                    "model_signature",
                )
            )
            or old.get("status") not in ("ok", "truncated")
            or old.get("unit") != "s^-1"
            or old.get("raw_scale") != SCALES[entry["model"]]
        ):
            return None
        scalar = cache.load(old["calculation"], [key], "s^-1").get(key)
        score = (2.0 if entry["model"] == "DLKcat" else 10.0) ** old["raw"]
        if not scalar or scalar["score"] != old["kcat"] or not math.isclose(score, old["kcat"], rel_tol=1e-10):
            return None
        n = entry["original_length"]
        expected = min(n, 1000) if entry["model"] in ("UniKP", "DEKP") else n
        if old.get("encoded_length") != expected or (old["status"] == "ok") != (n == expected):
            return None
        return {**old, "accession": entry["accession"], "source": "exact_cache", "submitted": False}
    except (ValueError, OSError, TypeError, KeyError, OverflowError):
        return None


def _one(mining, selected, rows, reaction, model, profile, workspace, force):
    target = directed_input(reaction)
    context = mining.get("p2_context", {})
    task_id = context.get("task_id", mining.get("run_id"))
    if task_id is None:
        raise ValueError("missing P2 task identifier")
    task = [
        context.get("run_type", "workbench"),
        context.get("scenario", ""),
        task_id,
        context.get("namespace", ""),
        mining.get("run_id"),
    ]
    marker = model_key(model, profile)
    cache = ExactScoreCache(workspace / "cache/p2.sqlite3")
    structures = {}
    if model == "DEKP" and target:
        structures = match_batch([selected[k] for k in rows], workspace / "structures", profile)
    entries, queue = {}, []
    paths = {}
    for sid, row in rows.items():
        structure = structures.get(sid, {})
        status, reason = eligible(row, model, profile, target, structure)
        entry = dict(
            run_type=task[0],
            scenario=task[1],
            task_id=task_id,
            reaction=reaction.get("smiles"),
            direction=reaction.get("direction") or "as_written",
            substrate_smiles=target,
            accession=selected[sid].get("accession") or sid,
            sequence_id=sid,
            original_length=len(row["sequence"]),
            encoded_length=None,
            model=model,
            version=profile.get("version"),
            weight_source=profile.get("weight_source"),
            model_signature=marker,
            source="not_submitted",
            status=status,
            reason=reason,
            submitted=False,
            eligible=status == "ready",
            kcat=None,
            raw=None,
            unit=None,
            **{k: v for k, v in structure.items() if k != "pdbpath"},
        )
        key = entry["prediction_key"] = prediction_key(entry, task)
        entries[sid] = entry
        if status != "ready":
            continue
        path = paths[sid] = workspace / "cache" / model / (key + ".json")
        if not force and (saved := cache_hit(path, entry, cache)):
            entries[sid] = saved
            continue
        request = dict(
            sequence_id=sid, sequence=row["sequence"], prediction_key=key, substrate_smiles=target, **structure
        )
        if force:
            request["forced_run"] = uuid4().hex
        retry = path.with_suffix(".retry")
        if retry.is_file():
            request["retry"] = read(retry)["attempt"]
        entry["attempt"] = 1 + request.get("retry", 0)
        queue.append(request)
    if queue:
        try:
            answers, meta = dispatch(workspace, model, profile, queue)
            mapped = map_answers(model, [r["prediction_key"] for r in queue], answers)
            for record in queue:
                sid, key = record["sequence_id"], record["prediction_key"]
                entry = entries[sid]
                entry.update(
                    mapped[key],
                    source="receipt" if meta["reused"] else "live",
                    calculation=meta["calculation"],
                    origin=meta["origin"],
                    submitted=not meta["reused"],
                )
                if entry["status"] == "ok":
                    n = entry["original_length"]
                    entry["encoded_length"] = min(n, 1000) if model in ("UniKP", "DEKP") else n
                    if entry["encoded_length"] != n:
                        entry.update(status="truncated", reason="原版蛋白编码器仅使用首尾各 500 位")
                    cache.save(meta["calculation"], [dict(sequence_id=key, score=entry["kcat"], source="live")])
                    write_json(paths[sid], entry)
                else:
                    write_json(paths[sid].with_suffix(".retry"), {"attempt": entry["attempt"]})
        except Exception as exc:
            for r in queue:
                e = entries[r["sequence_id"]]
                if e["status"] == "ready":
                    e.update(
                        status="execution_error",
                        reason=f"{type(exc).__name__}: {str(exc)[:250]}",
                        source="interrupted",
                        submitted=False,
                    )
    return entries


def predict_p2(mining, candidate_ids, reaction, config, workspace, *, models, force=False):
    """Return independent model records without modifying any input objects."""
    workspace = Path(workspace).resolve()
    if not workspace.is_relative_to(P2.resolve()):
        raise ValueError("P2 results must be isolated")
    workspace.mkdir(parents=True, exist_ok=True)
    ids = list(dict.fromkeys(candidate_ids))
    requested = list(dict.fromkeys(models))
    if not ids or not requested or not set(requested) <= set(MODELS):
        raise ValueError("Select candidates and registered P2 models")
    selected = {r["sequence_id"]: r for r in mining["union"] if r["sequence_id"] in ids}
    rows = {r["sequence_id"]: r for r in candidates_for(mining, ids)}
    results = {}
    for model in requested:
        with lock(workspace / (model + ".lock"), wait=True):
            try:
                results[model] = _one(
                    mining, selected, rows, reaction, model, config.get(model, {}), workspace, force
                )
            except Exception as exc:
                results[model] = {
                    k: dict(
                        sequence_id=k,
                        model=model,
                        accession=selected[k].get("accession") or k,
                        run_type=mining.get("p2_context", {}).get("run_type", "workbench"),
                        scenario=mining.get("p2_context", {}).get("scenario", ""),
                        task_id=mining.get("p2_context", {}).get("task_id", mining.get("run_id")),
                        reaction=reaction.get("smiles"),
                        direction=reaction.get("direction") or "as_written",
                        substrate_smiles=directed_input(reaction),
                        original_length=len(rows[k]["sequence"]),
                        version=config.get(model, {}).get("version"),
                        weight_source=config.get(model, {}).get("weight_source"),
                        status="execution_error",
                        reason=str(exc)[:240],
                        submitted=False,
                        source="not_submitted",
                        eligible=False,
                        kcat=None,
                    )
                    for k in ids
                }
    return results
