"""Protein encoders only. No substrate is assigned to unpaired proteins."""
from pathlib import Path
import csv
import hashlib
import json
import os
import subprocess
import sys
import tempfile


def probe(out):
    import gzip
    from enzyme_miner.enzymind_p2 import P2,config_profiles,read,write_json
    from enzyme_miner.enzymind_p2_transport import relative
    from enzyme_miner.sources import digest,ROOT
    from enzyme_miner.checkpoints import input_signature
    from enzyme_miner.mining_frozen import CURRENT_LIBRARY
    from enzyme_miner.long_sequence import aligned_windows,covered_residues,stitch
    import numpy as np
    library=json.loads(gzip.decompress(CURRENT_LIBRARY.read_bytes()))["proteins"]
    lengths=[len(x["sequence"]) for x in library.values()]
    total=0
    for n in lengths:
        if n<=1000:continue
        plan=aligned_windows(n,1000)
        assert all(b-a==1000 for a,b in plan) and covered_residues(n,plan)==n
        x=np.arange(n,dtype=np.float32)[:,None]
        np.testing.assert_allclose(stitch(n,1000,[(a,b,x[a:b])for a,b in plan]),x,rtol=2e-6,atol=1e-5)
        total+=len(plan)
    hist=[sum(n<=1000 for n in lengths),sum(1000<n<=1022 for n in lengths),sum(1022<n<=2510 for n in lengths),sum(n>2510 for n in lengths)]
    write_json(out/"A"/"preflight.json",dict(distribution=hist,max=max(lengths),windows=total,source=digest(CURRENT_LIBRARY)))
    selected=[next(r["sequence"] for r in library.values() if r["accession"]=="F4GY55"),
              min(library.values(),key=lambda r:abs(len(r["sequence"])-2510))["sequence"],
              max(library.values(),key=lambda r:len(r["sequence"]))["sequence"]]
    config=config_profiles()
    profile=config["UniKP"]
    names=[Path("tools/enzymind_residue_probe.py"),Path("tools/enzymind_full_inputs.py"),Path("enzyme_miner/long_sequence.py")]
    payload=dict(sequences=selected,assets={**config["DLKcat"]["assets"],**profile["assets"]},
                 code=[digest(ROOT/f) for f in names])
    folder=out/"probe"/input_signature(payload)[:16]
    req=folder/"input.json"; dest=folder/"out"
    manifest=folder/"cci_job.json"
    def command(side):
        return [profile.get(side+"_python") or "python",str(names[0].as_posix()),profile.get(side+"_root") or "unconfigured",relative(req),relative(dest),"cuda" if side=="remote" else "cpu"]
    write_json(req,payload)
    job=dict(inputs=[relative(req),*[s.as_posix() for s in names]],remote=command("remote"),local=command("local"),
             output=relative(dest),resume_remote=True,publish=dict(directory=relative(dest),files=["verification.json"]))
    write_json(manifest,job)
    if not (folder/"published.json").exists():
        subprocess.run([sys.executable,"tools/cci_job.py",relative(manifest),"--monitor-page",str(out/"probe_monitor.html"),"--wait-for-dispatch"],cwd=ROOT,check=True)
        write_json(folder/"published.json",{"ok":True})
    record=read(dest/"verification.json")
    assert record["code"]==payload["code"] and record["lengths"]==list(map(len,selected))
    write_json(out/"A"/"encoder_probe.json",record)


def run(base,request,dest,device):
    sys.path.insert(0,str(Path.cwd()))
    import numpy as np
    import torch
    from enzymind_full_inputs import hidden,identity,merge_hidden,protein
    request=json.loads(request.read_text())
    for rel,sha in request["assets"].items():
        h=hashlib.sha256()
        with (base/rel).open("rb") as f:
            for block in iter(lambda:f.read(2**20),b""):h.update(block)
        if sha!=h.hexdigest():raise ValueError("unverified dependency "+rel)
    seqs=request["sequences"]
    dest.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        tmp=Path(tmp).resolve()
        os.environ.update(ENZYMIND_CACHE=str(base/"cache"),ENZYMIND_MODELS=str(base/"public_models"),
                          ENZYMIND_WORK=str(tmp),ENZYMIND_ENVS=str(base/"envs"),P2_TRACE=str(tmp),
                          HF_HUB_OFFLINE="1",TRANSFORMERS_OFFLINE="1",
                          PYTHONPATH=os.pathsep.join([str(base/"ab"),str(Path.cwd()),str(Path.cwd()/"tools")]))
        os.environ["CUDA_VISIBLE_DEVICES"]="0" if device=="cuda" else ""
        prefix=(base/"ab/dlkcat.py").read_text().split("    t0 = time.time()")[0]
        if "def get_seq_tensor" not in prefix:raise ValueError("unexpected DLKcat source")
        script=tmp/"encoder_only.py"
        script.write_text(prefix+"""
    from enzymind_full_inputs import dlk_readback
    with torch.no_grad():
        for row in inputs:
            seq=row["sequence"]
            ids=get_seq_tensor(seq)
            dlk_readback(net,off,seq,ids,lambda:net.embed_word(ids.to(device)))
main()
""")
        inp=tmp/"only.csv"
        with inp.open("w",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(["prediction_key","sequence","substrate_smiles"])
            writer.writerows([[identity(s),s,""] for s in seqs])
        subprocess.run([str(base/"envs/dlkcat/bin/python"),str(script),"--device",device,"--input",str(inp),"--output",str(tmp/"unused.csv")],check=True)
        for i,seq in enumerate(seqs):
            protein(seq,probe=i==0)
            print("DLKcat & shared ProtT5",i+1,len(seqs),len(seq),flush=True)
        s=seqs[0]
        h=hidden(s[:1000]); other,_=merge_hidden(s[:1000],hidden)
        assert np.allclose(h,other,atol=1.e-6)
        x=s[:500]+s[500:-500][::-1]+s[-500:]
        left,right=hidden(s),hidden(x)
        assert left.shape==right.shape and s[:500]==x[:500] and s[-500:]==x[-500:]
        delta=float(np.max(np.abs(left[500:-500]-right[500:-500])))
        if not delta>0:raise ValueError("test did not expose middle of chain")
        result=dict(code=request["code"],lengths=list(map(len,seqs)),hidden_middle_delta=delta,
                    single_window_delta=float(np.max(np.abs(h-other))),
                    measurements=[json.loads((tmp/(identity(s)+".json")).read_text()) for s in seqs])
        (dest/"verification.json").write_text(json.dumps(result,allow_nan=False))
        (dest/"status.json").write_text(json.dumps(dict(complete=True,files_sha256={"verification.json":hashlib.sha256((dest/"verification.json").read_bytes()).hexdigest()})))


if __name__=="__main__":
    if len(sys.argv)>1:run(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4])
    else:
        from tools.enzymind_longseq_baseline import OUT
        probe(OUT)
