"""Opt-in long-sequence path shared by the CLI and the workbench validation."""
from dataclasses import asdict
import json
from pathlib import Path
import os
import subprocess
import sys

from .checkpoints import input_signature
from .enzymind_p1 import candidates_for, identity_for, P1
from .enzymind_runtime import ExactScoreCache, _valid_score
from .long_sequence import aggregate_scores, covered_residues, fragment_id, split_plan
from .sources import digest, ROOT, write_json

METHODS = {"TmProt": ("native", "score_mean_1022", "score_overlap_1022", "pooled_feature_1022"),
           "NetSolP": ("native", "score_mean_1022", "score_overlap_1022", "feature_510", "feature_1022")}
WORKER = "tools/enzymind_longseq_worker.py"
LAYERS = {"TmProt":"esm2_lora.classifier.input.CLS", "NetSolP":"ESM12.last_residues.folds0-4"}


def sources(model):
    return [WORKER, "enzyme_miner/long_sequence.py", "tools/enzymind_p1_worker.py"] + (
        ["tools/enzymind_longseq_netsolp.py"] if model=="NetSolP" else [])


def scope_for(model, profile):
    return input_signature({"model":asdict(identity_for(model,profile)), "layer":LAYERS[model],
                            "workers":{name:digest(ROOT/name) for name in sources(model)},
                            "threads":profile["threads"],"schema":"aligned-half-ramp-0.10-0.025-v1"})


def parent_key(scope, sid, method):
    return input_signature([scope,sid,method,510 if method.endswith("_510") else 1022,
                            "aligned-half-v1", "inverse-coverage-v1","sigmoid-0.10-0.025"])


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def dispatch(model, profile, scope, rows, workspace):
    payload = dict(model=model, rows=rows, assets=profile["assets"], threads=profile["threads"],
                   tokens=524288, scope=scope)
    directory = workspace / "native" / model / input_signature(payload)[:16]
    relative = lambda p:p.resolve().relative_to(ROOT).as_posix()
    path, target, manifest = directory/"request.json", directory/"output", directory/"cci_job.json"
    def command(side):
        return [profile.get(side+"_python") or "python", WORKER, "--root",profile.get(side+"_root") or "unconfigured",
                "--out",relative(target),"--request",relative(path),"--device","cuda" if side=="remote" else "cpu"]
    job = dict(inputs=[relative(path), *sources(model)],remote=command("remote"), local=command("local"),
               resume_remote=True, output=relative(target),publish={"directory":relative(target),"files":["check.json"]})
    for p, content in ((path,payload),(manifest,job)):
        if not p.exists():
            write_json(p,content)
        elif load(p)!=content:
            raise ValueError("Refusing to reuse changed request")
    page=workspace / (model+"_monitor.html")
    if not (directory/"published.json").exists():
        print(model,len(rows),page.as_uri(),flush=True)
        cmd=[sys.executable,"tools/cci_job.py",relative(manifest),"--monitor-page",str(page),"--wait-for-dispatch"]
        if os.environ.get("ENZYME_MINER_P1_CPU_AFTER_NOTICE")=="1" and profile.get("local_root"):
            cmd.append("--local-after-notice")
        code=subprocess.call(cmd,cwd=ROOT)
        if code and not (target/"status.json").exists():
            raise RuntimeError("Incomplete CCI run: "+relative(manifest))
        if not code:
            write_json(directory/"published.json",{"verified":True})
    status=load(target/"status.json")
    for name in ("check.json","results.json"):
        if not status["complete"] or status["files_sha256"][name]!=digest(target/name):
            raise ValueError("Invalid output checksum")
    result,check=load(target/"results.json"),load(target/"check.json")
    ids={r["sequence_id"] for r in rows}
    if (scope!=result["scope"] or check["scope"]!=scope or check["model"]!=model
            or not result["native"].keys() <= ids or not result["features"].keys() <= ids):
        raise ValueError("Invalid long sequence result identity")
    return result, check, relative(target)


def summarize(model, row, raw, scope, unit, source):
    sid, seq = row["sequence_id"], row["sequence"]
    length=len(seq)
    if fragment_id(seq)!=sid:
        raise ValueError("changed parent ID")
    plans={w:split_plan(seq,w) for w in ((1022,510) if model=="NetSolP" and length>1022 else (1022,))}
    native=raw["native"].get(sid)
    scalars=raw["scores"]
    features=raw["features"].get(sid,{})
    output={}
    unsupported=model=="TmProt" and bool(set(seq)-set("ACDEFGHIKLMNPQRSTVWY"))
    missing="cli_nonstandard_residue" if unsupported else "incomplete"
    def emit(method, spans, successes, score, *, reason=None):
        coverage=covered_residues(length,successes)
        full=len(successes)==len(spans) and (coverage==length or method in ("native","api_prefix_1022"))
        ok=full and score is not None and _valid_score(score,unit)
        output[method]=dict(original_length=length, max_window_length=max(b-a for a,b in spans),
            n_windows=len(spans), n_ok=len(successes), covered_residues=coverage, coverage=coverage/length,
            method=method, score=score if ok else None, source=source, status="ok" if ok else reason or missing,
            input_length=coverage if method in ("native","api_prefix_1022") else None,
            key=parent_key(scope,sid,method), unit=unit)
    prefix=[(0,min(1022,length))]
    reason="cli_length_limit" if model=="TmProt" and length>2000 else "no_output"
    if unsupported:
        reason="cli_nonstandard_residue"
    emit("native",prefix,prefix if _valid_score(native,unit) else [],native,reason=reason)
    if model=="TmProt" and length>2000:
        api=features.get("pooled_feature_1022",{}).get("api_prefix")
        emit("api_prefix_1022",prefix,prefix if api is not None else [],api)
    plan=plans[1022]
    spans=[(a,b) for a,b,_,_ in plan]
    success=[(a,b) for a,b,k,_ in plan if _valid_score(scalars.get(k),unit)]
    for method,score in zip(METHODS[model][1:3],aggregate_scores(plan,scalars)):
        emit(method,spans,success,score)
    for method in METHODS[model][3:]:
        result=features.get(method,{})
        cells=plans.get(510 if method.endswith("_510") else 1022,plan)
        spans=[(a,b) for a,b,_,_ in cells]
        keys=set(result.get("keys",[]))
        success=[(a,b) for a,b,key,_ in cells if key in keys]
        emit(method,spans,success,result.get("score"),reason=result.get("reason"))
    if length<=1022:
        # Real forced single-window tests are recorded by the worker separately.
        for method in METHODS[model][1:]:
            output[method]={**output["native"],"method":method,"source":"native_short",
                            "key":parent_key(scope,sid,method)}
    return output


def valid_cached(v,scope,row,method,unit):
    """Only complete matching predictions and deterministic CLI exclusions survive a resume."""
    seq=row["sequence"]
    if (not v or v.get("key")!=parent_key(scope,row["sequence_id"],method)
            or v.get("unit")!=unit or v.get("original_length")!=len(seq) or v.get("method")!=method):
        return False
    if v.get("status")=="cli_length_limit":
        return unit=="degC" and len(seq)>2000 and method=="native" and v.get("score") is None
    if v.get("status")=="cli_nonstandard_residue":
        return unit=="degC" and bool(set(seq)-set("ACDEFGHIKLMNPQRSTVWY")) and v.get("score") is None
    covered=min(len(seq),1022) if method in ("native","api_prefix_1022") else len(seq)
    return (v.get("status")=="ok" and v.get("n_windows",0)>0 and v["n_windows"]==v.get("n_ok")
            and v.get("covered_residues")==covered and _valid_score(v.get("score"),unit)
            and v.get("coverage")==covered/len(seq))


def predict_longseq(mining, candidate_ids, config, workspace, *, methods=None, compute=True):
    workspace=Path(workspace).resolve()
    if not workspace.is_relative_to(P1.resolve()):
        raise ValueError("Long-sequence output must be isolated")
    rows=candidates_for(mining,candidate_ids)
    result={}
    for model,profile in config.items():
        if model not in METHODS:
            continue
        scope=scope_for(model,profile)
        identity=identity_for(model,profile)
        location=workspace/"cache"/model/scope
        requested=[methods] if isinstance(methods,str) else tuple(methods or METHODS[model])
        requested=[m for m in requested if m in METHODS[model]]
        if not requested:
            continue
        hits, todo={},[]
        for row in rows:
            sid=row["sequence_id"]
            path=location/(sid+".json")
            saved=load(path) if path.exists() else {}
            ids_to_check=list(requested)
            if model=="TmProt" and len(row["sequence"])>2000:
                ids_to_check.append("api_prefix_1022")
            if all(valid_cached(saved.get(m),scope,row,m,identity.unit) for m in ids_to_check):
                hits[sid]={m:{**r,"source":"exact_cache"} for m,r in saved.items() if m in requested or m=="api_prefix_1022"}
            else:
                todo.append({"sequence_id":sid,"sequence":row["sequence"]})
        if todo and compute:
            raw,check,origin=dispatch(model,profile,scope,todo,workspace)
            cache=ExactScoreCache(workspace/"cache/windows.sqlite3")
            batch=[dict(sequence_id=k,score=v,source="live") for k,v in raw["scores"].items()
                   if _valid_score(v,identity.unit)]
            cache.save(scope,batch)
            saved=cache.load(scope,[v["sequence_id"] for v in batch],identity.unit)
            if any(saved[k]["score"]!=v for k,v in raw["scores"].items()):
                raise ValueError("fragment cache mismatch")
            for row in todo:
                sid=row["sequence_id"]
                values=summarize(model,row,raw,scope,identity.unit,"author")
                for rec in values.values():
                    rec["origin"]=origin
                write_json(location/(sid+".json"),values)
                hits[sid]={m:v for m,v in values.items() if m in requested or m=="api_prefix_1022"}
        result[model]=hits
    return result
