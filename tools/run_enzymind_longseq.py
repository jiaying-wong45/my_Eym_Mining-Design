"""One entry point for the isolated P1 long sequence evaluation."""
import argparse
from collections import Counter
import re
import traceback

from enzyme_miner.enzymind_p1 import P1, predict_p1, config_profiles
from enzyme_miner.enzymind_longseq import METHODS, predict_longseq
from enzyme_miner.long_sequence import covered_residues, split_plan, fragment_id
from tools.enzymind_longseq_data import labels
from tools.run_enzymind_p1 import frozen, read_library, CURRENT_LIBRARY


def inputs(out, mode):
    cases, rows = frozen()
    sequences = {r["sequence_id"]: r["sequence"] for r in rows}
    samples = [dict(dataset="fixed", condition=c, sample_id=case["accessions"][sid],
                    sequence_id=sid, sequence=sequences[sid]) for c,case in cases.items()
               for sid in case["decision"]["candidate_ids"]]
    if mode=="fixed":
        return samples, {}
    test, info = labels(out)
    samples.extend(test)
    library, checksum = read_library(CURRENT_LIBRARY)
    items = library["proteins"]
    long = sorted((k for k,v in items.items() if len(v["sequence"])>1022),
                  key=lambda k:(-len(items[k]["sequence"]),k))
    counts = Counter()
    for sid in long:
        row = items[sid]
        s = row["sequence"]
        samples.append(dict(dataset="library", condition="", sample_id=row.get("accession") or sid,
                            sequence_id=sid, sequence=s))
        if fragment_id(s)!=sid:
            raise ValueError("invalid library ID")
        for width in (1022,510):
            plan = split_plan(s,width)
            spans = [(a,b) for a,b,_,_ in plan]
            if (covered_residues(len(s),spans)!=len(s) or any(not 0<v-u<=width//2
                    for (u,_),(v,_) in zip(spans,spans[1:])) or any(b-a!=width or
                    fragment_id(s[a:b])!=k for a,b,k,w in plan) or abs(sum(w for *_,w in plan)-1)>1e-10):
                raise ValueError("invalid window plan")
            counts[str(width)] += len(plan)
    info["library"]=dict(sha256=checksum, n=len(items), long=len(long), windows=dict(counts),
                         longest=max(len(r["sequence"]) for r in items.values()))
    print(info["library"],Counter(r["dataset"] for r in samples),flush=True)
    return samples, info


def run(out, mode, selected):
    samples,info=inputs(out,mode)
    if mode=="plan":
        print(info)
        return
    profiles=config_profiles()
    results, failed = {}, []
    for name in selected:
        if not profiles.get(name):
            failed.append(name)
            continue
        candidates = {r["sequence_id"]:r for r in samples if r.get("model",name)==name}
        pool={"union":[dict(sequence_id=k,sequence=r["sequence"]) for k,r in candidates.items()]}
        try:
            config={name:profiles[name]}
            current=predict_p1(pool,list(candidates),config,out,longseq_methods=METHODS[name])[name]
            replay=predict_longseq(pool,list(reversed(candidates)),config,out,compute=False)[name]
            if current.keys()!=replay.keys() or any(v["score"]!=replay[k][m]["score"]
                    for k,d in current.items() for m,v in d.items()):
                raise ValueError("reverse cache replay failed")
            results[name]=current
            print(name, len(current),Counter((m,v["status"]) for d in current.values()
                                             for m,v in d.items()),flush=True)
        except Exception:
            traceback.print_exc()
            failed.append(name)
    if mode=="full" and len(selected)==2 and results:
        from tools.enzymind_longseq_workbench import validate
        try:
            info["workbench"]=validate(out,samples,results,profiles)
        except Exception:
            traceback.print_exc()
            failed.append("workbench")
    if len(selected)==2 and results:
        from tools.enzymind_longseq_results import write_results
        write_results(out,samples,info,results,mode)
    if failed:
        raise SystemExit("Incomplete: "+", ".join(failed)+"; resume with --resume")


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--mode",choices=("plan","fixed","full"),required=True)
    parser.add_argument("--run-id",required=True)
    parser.add_argument("--model",choices=tuple(METHODS),help="Run just one model, then resume without --model to combine")
    parser.add_argument("--resume",action="store_true")
    args=parser.parse_args()
    if not re.fullmatch(r"longseq_[A-Za-z0-9_-]+",args.run_id):
        parser.error("Use a new longseq_ run ID")
    out=P1/args.run_id
    if out.exists() and not args.resume:
        parser.error("Directory already exists. Use --resume or a fresh --run-id")
    out.mkdir(parents=True,exist_ok=True)
    run(out,args.mode,[args.model] if args.model else list(METHODS))


if __name__=="__main__":
    main()
