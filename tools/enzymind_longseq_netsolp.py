"""NetSolP 1.0 ESM12-S. Expose pre-pooling states only in memory."""
import csv
import json
import pickle
import sys

import numpy as np

from enzyme_miner.long_sequence import five_fold_probability, split_plan, stitch
from tools.enzymind_p1_worker import compare_author, write


class Fold:
    def __init__(self, path, req):
        import onnx
        from onnx import helper as h, TensorProto
        import onnxruntime as ort
        model = onnx.load(path)
        g = model.graph
        nodes = list(g.node)
        tail = nodes[-12:]
        if [n.op_type for n in tail]!=["Constant","Unsqueeze","Cast","Mul","Constant","ReduceSum",
                                       "Constant","Unsqueeze","Cast","Div","Gemm","Squeeze"]:
            raise ValueError("unexpected ESM12 head")
        self.layer = tail[3].input[0]
        if (tail[1].input[0]!="non_pad_mask" or tail[7].input[0]!="lengths"
                or nodes[-13].output[0]!=self.layer or nodes[-13].input[1]!="final_ln.bias"):
            raise ValueError("pooling inputs changed")
        weight_names = set(tail[-2].input[1:])
        initializers = [w for w in g.initializer if w.name in weight_names]
        if weight_names!={"clf_head.weight","clf_head.bias"} or len(initializers)!=2:
            raise ValueError("missing original classification weights")
        self.dim = max(max(w.dims) for w in initializers)
        layer = h.make_tensor_value_info(self.layer, TensorProto.FLOAT, [1, "positions", self.dim])
        inputs = [layer] + [v for v in g.input if v.name in ("lengths","non_pad_mask")]
        graph = h.make_graph(tail, "published_pool_and_classifier", inputs, [g.output[0]], initializers)
        head = h.make_model(graph, opset_imports=list(model.opset_import), ir_version=model.ir_version)
        g.output.extend([layer])
        opts=ort.SessionOptions()
        opts.intra_op_num_threads=opts.inter_op_num_threads=req["threads"]
        opts.execution_mode=ort.ExecutionMode.ORT_SEQUENTIAL
        opts.log_severity_level=3
        providers = ["CPUExecutionProvider"]
        if req["device"]=="cuda":
            providers.insert(0,"CUDAExecutionProvider")
        def session(proto):
            obj=ort.InferenceSession(proto.SerializeToString(), sess_options=opts,providers=providers)
            if providers[0] not in obj.get_providers():
                raise RuntimeError("Missing requested ONNX execution provider")
            return obj
        self.encoder = session(model)
        self.head = session(head)

    def encode(self, item):
        logit, h=self.encoder.run(None,item)
        n=int(item["lengths"][0])
        vec=h[item["non_pad_mask"]]
        if vec.shape!=(n,self.dim) or not np.isfinite(vec).all() or not np.isfinite(logit).all():
            raise ValueError("invalid pre-pooling state")
        return float(logit.item()), vec

    def classify(self, residues):
        # Keep the masked BOS position to reproduce the author's reduction order.
        n=len(residues)
        full=np.zeros((1,n+1,self.dim),dtype=np.float32)
        full[0,1:]=residues
        mask=np.ones((1,n+1),dtype=bool)
        mask[0,0]=False
        value=self.head.run(None,{self.layer:full,"lengths":np.array([n],dtype=np.int64),
                                  "non_pad_mask":mask})[0].item()
        if not np.isfinite(value):
            raise ValueError("invalid classification logit")
        return float(value)


def prepare_batch(converter, rows):
    tokens,lengths,mask,labels=converter(rows)
    result={}
    for i,key in enumerate(labels):
        n=int(lengths[i])
        if n!=len(rows[i][0]) or mask[i].sum().item()!=n or not mask[i,1:1+n].all().item():
            raise ValueError("unexpected non-residue token")
        # Published quantized inference uses one example per forward pass. Do
        # not let padding change dynamic quantization ranges for another row.
        result[key]=dict(tokens=tokens[i:i+1,:n+1].numpy(),lengths=lengths[i:i+1].numpy(),
                         non_pad_mask=mask[i:i+1,:n+1].numpy())
    return result


def fold_references(out):
    data={}
    for csv_path in (out/"short").glob("*/output.csv"):
        ids=json.loads((csv_path.parent/"ids.json").read_text())
        with csv_path.open(encoding="utf-8-sig",newline="") as f:
            for row in csv.DictReader(f):
                data[ids[row["sid"]]]=[float(row[f"predicted_solubility_model_{i}"]) for i in range(5)]
    return data


def run_ns(req,root,out,inputs,controls,report,official,progress):
    sys.path.insert(0,str(root/"ns"))
    from data import BatchConverter
    directory=root/"ns/models"
    with (directory/"ESM12_alphabet.pkl").open("rb") as f:
        alphabet=pickle.load(f)
    if not alphabet.prepend_bos or alphabet.append_eos:
        raise ValueError("ESM12 alphabet changed")
    converter=BatchConverter(alphabet)
    folds=[Fold(directory/f"Solubility_ESM12_{i}_quantized.onnx",req) for i in range(5)]
    refs=fold_references(out)
    report.update(folds=5, layer=[f.layer for f in folds], dimension=folds[0].dim,
                  short_checked={"510":0,"1022":0},max_error=0.,fold_max_error=[0.]*5,
                  reversed_padded_error=0.,first_window_error=0.)
    short={k:s for k,s in inputs.items() if len(s)<=1022}
    long={k:s for k,s in inputs.items() if len(s)>1022}
    for w in (510,1022):
        rows=[(s,k) for k,s in short.items() if len(s)<=w]
        if not rows:
            continue
        for k,item in prepare_batch(converter,rows).items():
            logits=[]
            for i,fold in enumerate(folds):
                logit,h=fold.encode(item)
                merged=stitch(len(h),w,[(0,len(h),h)])
                if not np.array_equal(merged,h):
                    raise ValueError("single-window mismatch")
                rebuilt=fold.classify(merged)
                logits.append(rebuilt)
                err=max(abs(float(1/(1+np.exp(-v)))-refs[k][i]) for v in (logit,rebuilt))
                report["fold_max_error"][i]=max(err,report["fold_max_error"][i])
                if err>2**-23:
                    raise ValueError(f"fold {i} error {err}, logit {logit}, head {rebuilt}, reference {refs[k][i]}")
            err=compare_author("NetSolP",{k:controls[k]},{k:five_fold_probability(logits)})
            report["max_error"]=max(report["max_error"],err[k])
            report["short_checked"][str(w)]+=1
        for k,item in prepare_batch(converter,list(reversed(rows[:3]))).items():
            pred=five_fold_probability([f.encode(item)[0] for f in folds])
            err=compare_author("NetSolP",{k:controls[k]},{k:pred})
            report["reversed_padded_error"]=max(report["reversed_padded_error"],err[k])
    controls.update(official(req,root,out,long,"native"))
    plans = {(k,w):split_plan(s,w) for k,s in long.items() for w in (510,1022)}
    fragments={key:long[k][a:b] for k in long for a,b,key,_ in plans[k,1022]}
    scores=official(req,root,out,fragments,"windows")
    scores.update({k:controls[k] for k in short if k in controls})
    for k in long:
        first=plans[k,1022][0][2]
        if k in controls and first in scores:
            err=compare_author("NetSolP",{first:controls[k]},scores)[first]
            report["first_window_error"]=max(report["first_window_error"],err)
    cache = out.parent/"ns_features.json"
    features = json.loads(cache.read_text()) if cache.exists() else {}
    for index,(sid,seq) in enumerate(long.items()):
        if index%5==0:
            progress(index,len(long),"NetSolP five folds, 510 + 1022")
            write(cache,features)
        row=features.setdefault(sid,{})
        for w in (510,1022):
            method=f"feature_{w}"
            if row.get(method,{}).get("score") is not None:
                continue
            cells=plans[sid,w]
            tokens=prepare_batch(converter,[(seq[a:b],key) for a,b,key,_ in cells])
            logits=[]
            ok={k:0 for k in tokens}
            def stream(fold):
                for a,b,key,_ in cells:
                    _,h=fold.encode(tokens[key])
                    if len(h)!=b-a:
                        raise ValueError("changed fragment size")
                    ok[key]+=1
                    yield a,b,h
            try:
                for fold in folds:
                    merged=stitch(len(seq),w,stream(fold))
                    logits.append(fold.classify(merged))
                    del merged
                row[method]=dict(keys=[k for _,_,k,_ in cells],score=five_fold_probability(logits),
                                 logits=logits)
            except (RuntimeError,ValueError,MemoryError) as exc:
                row[method]=dict(keys=[k for k,n in ok.items() if n==5*sum(k==z[2] for z in cells)],
                                 reason="feature_error")
                print(sid,w,repr(exc),flush=True)
    write(cache,features)
    return scores,features
