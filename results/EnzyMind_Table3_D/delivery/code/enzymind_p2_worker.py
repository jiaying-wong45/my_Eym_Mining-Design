"""Run a single frozen A/B script in a model-specific environment with explicit files."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(2**20),b""):
            h.update(block)
    return h.hexdigest()


def dump(path, data):
    path.parent.mkdir(exist_ok=True,parents=True)
    temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2),encoding="utf8")
    os.replace(temp,path)


def progress(done,total,msg):
    if os.environ.get("CCI_PROGRESS_FILE"):
        dump(Path(os.environ["CCI_PROGRESS_FILE"]),dict(completed=done,total=total,message=msg))
    print(done,total,msg,flush=True)


def main():
    parser=argparse.ArgumentParser()
    for k in ("request","root","out"):
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--device",choices=("cuda","cpu"),required=True)
    args=parser.parse_args()
    req=json.loads(args.request.read_text(encoding="utf-8-sig"))
    base=args.root.resolve()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    model=req["model"]
    if model not in ("DLKcat","UniKP","DEKP"):
        raise ValueError("unknown adapter")
    key=model.lower()
    inputs=req["rows"]
    keys=[r["prediction_key"] for r in inputs]
    if not keys or len(set(keys))!=len(keys):
        raise ValueError("invalid input keys")
    n=len(keys)
    progress(0,n,model+" verify")
    for rel,expected in req["assets"].items():
        if sha(base/rel)!=expected:
            raise ValueError("asset mismatch "+rel)
    env=dict(os.environ,ENZYMIND_MODELS=str(base/"public_models"),ENZYMIND_ENVS=str(base/"envs"),
             ENZYMIND_CACHE=str(base/"cache"),PYTHONNOUSERSITE="1",PYTHONDONTWRITEBYTECODE="1",
             HF_HUB_OFFLINE="1",TRANSFORMERS_OFFLINE="1",OMP_NUM_THREADS="4",MKL_NUM_THREADS="4",
             OPENBLAS_NUM_THREADS="2",CUDA_VISIBLE_DEVICES="0" if args.device=="cuda" else "")
    script=base/"ab"/(key+".py")
    exe=base/"envs"/key/"bin/python"
    cmd=[str(exe),str(script),"--device",args.device]
    if model!="DLKcat":
        cmd.extend(["--endpoint","kcat"])
    rows=[]
    fields=["prediction_key","sequence","substrate_smiles"]
    if model=="DEKP":
        fields=["prediction_key","sequence","SMILES","pdbpath"]
    for r in inputs:
        if hashlib.sha256(r["sequence"].encode("ascii")).hexdigest()!=r["sequence_id"]:
            raise ValueError("invalid sequence digest")
        entry=dict(prediction_key=r["prediction_key"],sequence=r["sequence"])
        if model=="DEKP":
            pdb=Path(r["pdbpath"]).resolve()
            if not pdb.is_relative_to(Path.cwd()) or sha(pdb)!=r["structure_sha256"]:
                raise ValueError("structure changed in transport")
            entry.update(pdbpath=str(pdb),SMILES=r["substrate_smiles"])
        else:
            entry.update(substrate_smiles=r["substrate_smiles"])
        rows.append(entry)
    with tempfile.TemporaryDirectory(prefix="native-",dir=out.parent) as name:
        work=Path(name)
        env["ENZYMIND_WORK"]=str(work)
        inp,dest=work/"queries.csv",work/"kcat.csv"
        with inp.open("w",encoding="utf8",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        if model=="DEKP":
            if not req.get("units_verified") or not all(r.get("structure_status")=="exact_chain" for r in inputs):
                raise ValueError("missing DEKP confirmations")
            relative=Path("raw_predictions/DEKP_v4/kcat/replay_audit/report.json")
            prior=base/"verified"/relative
            report=work/relative
            report.parent.mkdir(exist_ok=True,parents=True)
            if prior.exists():
                shutil.copyfile(prior,report)
            else:
                progress(0,n,"DEKP validate frozen reproduction")
                subprocess.run(cmd+["--replay-only"],cwd=work,env=env,check=True)
                checked=json.loads(report.read_text())
                if checked["status"]!="PASS" or checked["failures"] or len(checked["runs"])!=3:
                    raise ValueError("DEKP validation failed")
                dump(prior,checked)
            cmd+=["--confirm-native-units","--confirm-structure-mapping","--skip-replay"]
        measured=req["kind"] not in ("legacy","independent")
        if measured:
            sys.path.insert(0,str(Path.cwd()))
            from enzymind_full_inputs import stage_adapter
            cmd[1]=str(stage_adapter(script,work,env,model,compare=req.get("compare",False)))
        cmd+=["--input",str(inp),"--output",str(dest)]
        progress(0,n,model+" "+req["kind"])
        subprocess.run(cmd,cwd=work,env=env,check=True)
        manifest=json.loads(dest.with_suffix(".csv.run_config.json").read_text(encoding="utf8"))
        if (sha(inp)!=manifest["input_sha256"] or sha(dest)!=manifest["output_sha256"]
                or not str(manifest["device"]).startswith(args.device)):
            raise ValueError("native receipt mismatch")
        with dest.open(encoding="utf-8-sig",newline="") as f:
            predicted=list(csv.DictReader(f))
        if len(predicted)!=n or set(keys)!={x["prediction_key"] for x in predicted}:
            raise ValueError("native prediction keys differ")
        for x in predicted:
            if x["model_name"]!=model or x["endpoint"]!="kcat":
                raise ValueError("unexpected model/endpoint")
            if x["prediction_status"]=="OK":
                z,v=float(x["y_pred_raw"]),float(x["y_pred_value"])
                expected=2.**z if model=="DLKcat" else 10.**z
                if (not math.isfinite(v) or v<=0 or not math.isclose(v,expected,rel_tol=1e-10)
                        or x["prediction_unit"]!="s^-1" or x["raw_scale"]!=("log2_s^-1" if model=="DLKcat" else "log10")):
                    raise ValueError("unverified physical unit")
        shutil.copyfile(dest,out/"kcat.csv")
        if measured:
            traces={}
            for r in inputs:
                f=work/"coverage"/(r["sequence_id"]+".json")
                if f.exists():
                    traces[r["prediction_key"]]=json.loads(f.read_text())
            manifest["residue_proofs"]=traces
        dump(out/"native.json",manifest)
    ok=sum(r["prediction_status"]=="OK" for r in predicted)
    check=dict(model=model,scope=req["scope"],kind=req["kind"],count=n,ok=ok,failed=n-ok,
               input_sha256=manifest["input_sha256"],output_sha256=manifest["output_sha256"],
               device=manifest["device"])
    dump(out/"check.json",check)
    dump(out/"status.json",dict(complete=True,files_sha256={name:sha(out/name) for name in
                                                            ("check.json","native.json","kcat.csv")}))
    progress(n,n,model+" finished")


if __name__=="__main__":
    main()
