"""Isolated CCI worker for the two published P1 inference environments."""
import argparse
import json
import os
from pathlib import Path
import sys
from subprocess import CalledProcessError

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from enzyme_miner.long_sequence import fragment_id, split_plan, residue_batches
from tools.enzymind_p1_worker import compare_author, run_cli, sha, write


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def progress(done, total, message):
    if path := os.getenv("CCI_PROGRESS_FILE"):
        write(Path(path), dict(completed=done, total=total, message=message))
    print(done, total, message, flush=True)


def official(req, root, out, sequences, label):
    # Both published tools run one sequence at a time. The token budget
    # bounds one CLI invocation; failures are isolated by bisecting its input.
    name = req["model"]
    cache = out / (label + ".json")
    values = read(cache) if cache.exists() else {}
    def invoke(keys, batch):
        folder = out / label / batch
        folder.mkdir(parents=True, exist_ok=True)
        ids = {f"w{i:06d}": dict(sequence_id=key, sequence=sequences[key]) for i,key in enumerate(keys)}
        write(folder / "ids.json", {k:r["sequence_id"] for k,r in ids.items()})
        try:
            result = run_cli(name, root, folder, ids, dict(os.environ), req["threads"])
        except (CalledProcessError, ValueError) as exc:
            if len(keys) == 1:
                print("CLI error", batch, str(exc), flush=True)
                return
            mid = len(keys)//2
            invoke(keys[:mid], batch+"a")
            invoke(keys[mid:], batch+"b")
            return
        for key, value in result.items():
            values[ids[key]["sequence_id"]] = value
        write(cache, values)
    for index, batch in enumerate(residue_batches([(s,min(len(v),1022)+2) for s,v in sequences.items()],
                                                    req["tokens"])):
        todo = [k for k in batch if k not in values]
        if todo:
            progress(len(values), len(sequences), name+" CLI "+label)
            invoke(todo, str(index))
    return values


def validate_pair(req, root, out, inputs, native):
    probes = dict(list((k,s) for k,s in inputs.items() if len(s)<=510)[:2])
    if len(probes) < 2:
        return {}
    pair = official(req, root, out, dict(reversed(probes.items())), "reversed")
    return compare_author(req["model"], {k:native[k] for k in probes}, pair)


def run_tm(req, root, out, inputs, controls, report):
    import torch
    from tmprot.helpers import load_model
    from tmprot.cli import VALID_AMINO_ACIDS
    from transformers.models.esm.modeling_esm import EsmClassificationHead

    model, tokenizer = load_model("esm2_t33_650M_UR50D", root/"package/tmprot/model", req["device"])
    base = model.get_base_model()
    head = base.classifier
    if not any("lora_A" in n for n,_ in model.named_parameters()) or not any(
            isinstance(m, EsmClassificationHead) for m in head.modules()):
        raise ValueError("Missing TmProt adapter or classification head")
    if tokenizer.num_special_tokens_to_add() != 2 or tokenizer.truncation_side != "right":
        raise ValueError("Unexpected ESM tokenizer")
    captured = []
    def observe(module, args):
        captured.append(args[0][:, :1, :].detach().clone())
    handle = head.register_forward_pre_hook(observe)
    def regress(vector):
        return head(vector).item()

    @torch.inference_mode()
    def encode(seq):
        if set(seq)-VALID_AMINO_ACIDS:
            raise ValueError("unsupported_letter")
        tokens = tokenizer(seq,return_tensors="pt",truncation=True,max_length=1024,padding=True)
        if tokens["input_ids"][0].tolist() != tokenizer(seq[:1022])["input_ids"] or tokens["input_ids"].shape[1] != min(len(seq),1022)+2:
            raise ValueError("tokenizer range changed")
        captured.clear()
        value = model(**{k:v.to(req["device"]) for k,v in tokens.items()}).logits.item()
        vector, = captured
        rebuilt = regress(vector)
        if not np.isfinite([value, rebuilt]).all() or abs(rebuilt-value)>1e-5:
            raise ValueError("head reproduction failed")
        return vector, value, abs(value-rebuilt)

    plans = {sid:split_plan(seq,1022) for sid,seq in inputs.items()}
    fragments = {}
    for sid,plan in plans.items():
        for a,b,key,_ in plan:
            if len(inputs[sid])>1022:
                fragments[key] = inputs[sid][a:b]
    # Gate the batch on the actual short vectors, including the 511-1022 controls.
    for sid,seq in inputs.items():
        if len(seq)<=1022 and sid in controls:
            _,value,_ = encode(seq)
            if round(value,2) != controls[sid]:
                raise ValueError("CLI preflight mismatch")
    controls.update(official(req,root,out,{k:s for k,s in inputs.items() if len(s)>1022},"native"))
    scores = official(req, root, out, fragments, "windows")
    report.update(head="EsmClassificationHead CLS → dense → tanh → out_proj", folds=1, max_error=0.0,
                  short_checked=0, first_window_error=0.0)
    results = {}
    cache = out.parent / "tm_features.json"
    memo = read(cache) if cache.exists() else {}
    keys = sorted(inputs, key=lambda k: len(inputs[k])>1022)
    with torch.inference_mode():
        for i,sid in enumerate(keys):
            if i%25==0:
                progress(i,len(keys),"TmProt LoRA + CLS")
                write(cache,memo)
            seq, plan = inputs[sid], plans[sid]
            ok, raw = [], []
            if len(seq)<=1022:
                if sid not in controls:
                    results[sid] = {}
                    continue
                scores[sid] = controls[sid]
            elif sid in controls and plan[0][2] in scores:
                delta = compare_author("TmProt", {plan[0][2]:controls[sid]},scores)
                report["first_window_error"] = max(report["first_window_error"],*delta.values())
            for a,b,key,w in plan:
                if key not in scores:
                    continue
                if key not in memo:
                    try:
                        vec, value, err = encode(seq[a:b])
                    except torch.cuda.OutOfMemoryError:
                        torch.cuda.empty_cache()
                        continue
                    if round(value,2)!=scores[key]:
                        raise ValueError(f"CLI precision mismatch at {key}: {value} vs {scores[key]}")
                    memo[key] = [vec.flatten().cpu().tolist(),value,err]
                vector, v, err = memo[key]
                report["max_error"] = max(report["max_error"],err)
                raw.append(v)
                ok.append(key)
            rec = {"keys":ok}
            if len(ok)==len(plan):
                vectors = torch.tensor([memo[key][0] for key in ok],device=req["device"],dtype=torch.float32)
                weights = torch.tensor([row[3] for row in plan],device=req["device"],dtype=torch.float64)
                merged = (vectors.double()*weights[:,None]).sum(0).float()[None,None,:]
                answer = regress(merged)
                if not np.isfinite(answer):
                    raise ValueError("nonfinite regression")
                if len(seq)<=1022:
                    if round(answer,2)!=controls[sid]:
                        raise ValueError("single window discrepancy")
                    report["short_checked"]+=1
                rec.update(score=answer, raw=raw)
                # Display the separate model API prefix result only for the
                # published CLI's length guard. It is never a native CLI hit.
                if len(seq)>2000:
                    token_check = tokenizer(seq,truncation=True,max_length=1024)["input_ids"]
                    if token_check != tokenizer(seq[:1022])["input_ids"]:
                        raise ValueError("invalid extended prefix")
                    rec["api_prefix"] = raw[0]
            results[sid] = {"pooled_feature_1022":rec}
        handle.remove()
    report["unique_feature_windows"] = len(memo)
    return scores, results


def main():
    ap = argparse.ArgumentParser()
    for arg in ("root","out","request"):
        ap.add_argument("--"+arg, type=Path, required=True)
    ap.add_argument("--device",choices=("cuda","cpu"),required=True)
    args = ap.parse_args()
    root, out = args.root.resolve(), args.out.resolve()
    req = read(args.request)
    req["device"] = args.device
    out.mkdir(parents=True,exist_ok=True)
    os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1",
                      PYTHONNOUSERSITE="1", PYTHONUTF8="1", CUDA_VISIBLE_DEVICES="0" if args.device=="cuda" else "")
    dirs = [str(root/d) for d in ("longseq_deps","package","deps")]
    os.environ["PYTHONPATH"]=os.pathsep.join(dirs)
    sys.path[:0]=dirs
    os.chdir(root)
    import torch
    if args.device == "cuda" and torch.cuda.device_count()!=1:
        raise RuntimeError("CCI job needs exactly one visible GPU")
    for path, expected in req["assets"].items():
        if sha(root/path)!=expected:
            raise ValueError("asset mismatch: "+path)
    inputs={r["sequence_id"]:r["sequence"] for r in req["rows"]}
    if len(inputs)!=len(req["rows"]) or any(fragment_id(v)!=k for k,v in inputs.items()):
        raise ValueError("duplicate or mismatched sequence")
    name=req["model"]
    report=dict(model=name,scope=req["scope"],device=args.device,planned=len(inputs))
    short={k:v for k,v in inputs.items() if len(v)<=1022}
    long={k:v for k,v in inputs.items() if len(v)>1022}
    controls=official(req,root,out,short,"short")
    report["cli_reverse"] = validate_pair(req,root,out,short,controls)
    if name=="TmProt":
        scores,features = run_tm(req,root,out,inputs,controls,report)
    elif name=="NetSolP":
        from tools.enzymind_longseq_netsolp import run_ns
        scores,features = run_ns(req,root,out,inputs,controls,report,official,progress)
    else:
        raise ValueError(name)
    report["native_success"]=len(controls)
    report["completed"]={m:sum("score" in r.get(m,{}) for r in features.values())
                         for m in sorted({m for r in features.values() for m in r})}
    write(out/"results.json",dict(scope=req["scope"],native=controls,scores=scores,features=features))
    write(out/"check.json",report)
    write(out/"status.json",dict(complete=True,files_sha256={p:sha(out/p) for p in ("results.json","check.json")}))
    progress(len(inputs),len(inputs),name+" done")


if __name__=="__main__":
    main()
