"""Measured protein-branch coverage in the isolated native P2 environment.

The launcher verifies the upstream code/weight digests before producing private
entry scripts. Each insertion is single-site and fails closed on upstream drift.
"""
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path

import numpy as np
from enzyme_miner.long_sequence import aligned_windows, covered_residues, stitch

VERSION = "residue-readback-v1"
WIDTH = 1000


def identity(seq):
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def trace(seq, branch, plan, **data):
    sid=identity(seq)
    folder=Path(os.environ["P2_TRACE"])
    path=folder/(sid+".json")
    if covered_residues(len(seq),plan)!=len(seq):
        raise ValueError("incomplete_input")
    value=json.loads(path.read_text()) if path.exists() else {"sequence_id":sid,"branches":{}}
    value["branches"][branch]=dict(spans=plan,covered=len(seq),windows=len(plan),**data)
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value,allow_nan=False))
    tmp.replace(path)


def dlk_readback(net, off, seq, words, invoke):
    padded="-"+seq+"="
    triples=[padded[i:i+3] for i in range(len(padded)-2)]
    if "".join(w[1] for w in triples)!=seq or [off.word_dict[w] for w in triples]!=words.tolist():
        raise ValueError("3-mer centers do not match input")
    seen=[]
    def called(module,inputs,output):
        if inputs[0].flatten().tolist()!=words.tolist() or output.numel()!=len(seq)*module.embedding_dim:
            raise ValueError("Network received different word indices")
        seen.append(int(inputs[0].numel()))
    h=net.embed_word.register_forward_hook(called)
    try:
        result=invoke()
    finally:
        h.remove()
    if seen!=[len(seq)]:
        raise ValueError("word embedding not observed")
    trace(seq,"3mer",[(0,len(seq))],padded_length=len(padded),network_words=seen[0],centers=[0,len(seq)//2,len(seq)-1])
    return result


@lru_cache(1)
def prot_model():
    import torch
    from transformers import T5Tokenizer,T5EncoderModel
    path=os.path.join(os.environ["ENZYMIND_CACHE"],"pretrained","prot_t5_xl_half_uniref50-enc")
    tok=T5Tokenizer.from_pretrained(path,do_lower_case=False,local_files_only=True)
    net=T5EncoderModel.from_pretrained(path,local_files_only=True,torch_dtype=torch.float32)
    return tok,net.to("cuda:0" if torch.cuda.is_available() else "cpu").eval()


def verify_tokens(tok,seq,tokens,mask=None):
    letters=[tok.encode(aa,add_special_tokens=False) for aa in sorted(set(seq))]
    if any(len(v)!=1 or v[0]==tok.unk_token_id for v in letters):
        raise ValueError("Tokenizer has no unambiguous single residue encoding")
    mapping=dict(zip(sorted(set(seq)),letters))
    expected=[mapping[aa][0] for aa in seq]+[tok.eos_token_id]
    n=len(expected)
    if tokens[:n]!=expected or any(v!=tok.pad_token_id for v in tokens[n:]):
        raise ValueError("Residue token truncation, padding or identity mismatch")
    if mask is not None and mask != [1]*n+[0]*(len(tokens)-n):
        raise ValueError("Incorrect attention mask")
    return n-1


def hidden(seq):
    import torch
    tok,model=prot_model()
    encoded=tok.batch_encode_plus([" ".join(seq)],add_special_tokens=True,truncation=False,padding=True)
    ids=encoded["input_ids"][0]
    mask=encoded["attention_mask"][0]
    n=verify_tokens(tok,seq,ids,mask)
    with torch.no_grad():
        tensor=model(input_ids=torch.tensor([ids],device=model.device),
                     attention_mask=torch.tensor([mask],device=model.device)).last_hidden_state
    if list(tensor.shape)!=[1,n+1,1024]:
        raise ValueError("Wrong ProtT5 output layout")
    result=tensor[0,:n].float().cpu().numpy()
    if not np.isfinite(result).all():
        raise ValueError("Non-finite ProtT5 output")
    return result


def merge_hidden(seq,read,folder=None):
    plan=aligned_windows(len(seq),WIDTH)
    items=[]
    for i,(a,b) in enumerate(plan):
        path=folder/f"{i}.npz" if folder else None
        h=None
        if path and path.is_file():
            try:
                with np.load(path,allow_pickle=False) as previous:
                    if previous["id"].item()==identity(seq[a:b]) and tuple(previous["span"])==(a,b):
                        h=previous["h"]
            except (OSError,KeyError,ValueError,EOFError):
                h=None
        if h is None or len(h)!=b-a or not np.isfinite(h).all():
            h=read(seq[a:b])
            if h.ndim!=2 or len(h)!=b-a or not np.isfinite(h).all():
                raise ValueError("bad window")
            if path:
                path.parent.mkdir(parents=True,exist_ok=True)
                temp=path.with_suffix(".stage.npz")
                np.savez(temp,h=h,id=identity(seq[a:b]),span=(a,b))
                temp.replace(path)
        items.append((a,b,h))
    return stitch(len(seq),WIDTH,items), plan


def average(matrix):
    # Match the published loops' residue order and float64 accumulators.
    return np.add.reduce(matrix,axis=0,dtype=np.float64)/len(matrix)


def protein(seq, *, probe=False):
    import torch,gc
    plan=[(0,len(seq))]
    h=None
    for _ in range(2):
        try:
            h=hidden(seq)
            break
        except torch.cuda.OutOfMemoryError:
            pass
        gc.collect()
        torch.cuda.empty_cache()
    check={}
    if h is None:
        if len(seq)<=WIDTH:
            raise RuntimeError("Unable to encode a single protein window")
        folder=Path(os.environ["P2_TRACE"])/"windows"/identity(seq)
        h,plan=merge_hidden(seq,hidden,folder)
    elif probe:
        via_windows,spans=merge_hidden(seq,hidden)
        check=dict(comparison_spans=spans,comparison_covered=covered_residues(len(seq),spans),
                   max_embedding_abs=float(np.max(np.abs(average(via_windows)-average(h)))))
        np.save(Path(os.environ["P2_TRACE"])/(identity(seq)+".npy"),average(via_windows))
    trace(seq,"ProtT5",plan,hidden_rows=len(h),features=h.shape[1],
          middle_digest=hashlib.sha256(h[len(seq)//2].tobytes()).hexdigest(),**check)
    return average(h)


def encode_t5(sequences):
    return np.stack([protein(s,probe=os.getenv("P2_COMPARE")=="1" and len(s)>1000) for s in sequences])


def de_forward(model, batch, tokenizer, t5, device):
    import torch
    graph,protein_tokens,smi,feature,_,keys,seqs=batch[:7]
    cap=model.seq_encoder.pos_emb.num_embeddings
    lengths=[]
    for j,seq in enumerate(seqs):
        n=verify_tokens(tokenizer,seq,protein_tokens[j].tolist())
        g=int(graph.ptr[j+1]-graph.ptr[j])
        if g!=n or not np.array_equal(feature[j,-1024:].numpy(),np.asarray(t5[seq],dtype=np.float32).reshape(-1)):
            raise ValueError("DEKP graph nodes or fused ProtT5 input differs")
        lengths.append(n)
    old=model.seq_encoder.forward
    observed=[]
    def wrapped(x):
        if not torch.equal(x.cpu(),protein_tokens):
            raise ValueError("Unexpected protein branch")
        if max(lengths)<cap:
            out=old(x[:,:cap])
            if out.shape[-1]!=cap:
                raise ValueError("Unexpected sequence feature count")
            observed.extend([[(0,n)] for n in lengths])
            return out
        if len(lengths)!=1:
            raise ValueError("An extended chain must be isolated")
        n=lengths[0]
        # The learned positional table is finite. Use complete CNN windows,
        # and restore a single chain before the unmodified normalization and head.
        plan=aligned_windows(n,cap-1)
        parts=[]
        for a,b in plan:
            tokens=torch.cat([x[:,a:b],x[:,n:n+1]],1)
            values=old(tokens)
            if values.shape[-1]!=cap:
                raise ValueError("DEKP window length mismatch")
            parts.append((a,b,values[0,:,:b-a].T.cpu().numpy()))
        merged=stitch(n,cap-1,parts)
        observed.append(plan)
        return torch.cat([torch.from_numpy(merged.T.copy()).to(x.device)[None],values[:,:,-1:]],dim=2)
    model.seq_encoder.forward=wrapped
    try:
        result=model(graph.to(device),protein_tokens.to(device),smi.to(device),feature.to(device))
    finally:
        model.seq_encoder.forward=old
    if len(observed)!=len(seqs):
        raise ValueError("Missing token branch observation")
    for seq,plan,n in zip(seqs,observed,lengths,strict=True):
        trace(seq,"DEKP_tokens",plan,token_count=n,position_capacity=cap,experimental=n>=cap)
        trace(seq,"DEKP_graph",[(0,n)],nodes=n,inter_window_edges_retained=True)
    return result


def stage_adapter(script,work,env,model,*,compare=False):
    """Only adapt the measured input branches. Keep upstream checks and output layout."""
    trace_dir=work/"coverage"
    trace_dir.mkdir(exist_ok=True)
    env.update(P2_TRACE=str(trace_dir),P2_COMPARE="1" if compare else "0",
               PYTHONPATH=os.pathsep.join([str(script.parent),str(Path(__file__).parent),
                     str(Path(__file__).resolve().parents[1]),env.get("PYTHONPATH","")]))
    text=script.read_text(encoding="utf8")
    def change(before,after):
        nonlocal text
        if text.count(before)!=1:
            raise ValueError("Unsupported adapter revision: "+before[:60])
        text=text.replace(before,after)
    if model=="DLKcat":
        call="net.forward([fp_t.to(device), adj_t.to(device), word_t.to(device)])"
        change(call,"measured.dlk_readback(net, off, x['sequence'], word_t, lambda: "+call+")")
    elif model=="UniKP":
        change("mod.Seq_to_vec,a.protein_chunk_size","measured.encode_t5,a.protein_chunk_size")
        change("    pred=dict(zip(","    measured.compare_trees(model,x,valid,z)\n    pred=dict(zip(")
    elif model=="DEKP":
        change("del graphs, state","del graphs, state\n    t5={}  # historical features are replay-only")
        change("if len(seq)+1>config['protein_len'] or len(smi)+2>config['smi_len']:",
               "if len(smi)+2>config['smi_len']:")
        change("ds=Dataset(df); ys=[]",
               "ds=Dataset(df); ys=[]\n        extended=max(map(len,ds.seq))+1>config['protein_len'] if hasattr(ds,'seq') else False\n        if extended: ds.max_prolen=max(map(len,ds.seq))+1")
        change("ds,batch_size=256","ds,batch_size=1 if extended else 256")
        change("model(graph.to(device),protein.to(device),smi.to(device),feature.to(device))",
               "measured.de_forward(model,batch,seq_tokenizer,t5,device) if not replaying else model(graph.to(device),protein.to(device),smi.to(device),feature.to(device))")
        change("    def predict(df,graphs,t5,trfm):","    replaying=True\n    def predict(df,graphs,t5,trfm):")
        change("        pred=predict(frame","        replaying=False\n        pred=predict(frame")
        change("        text=extractor.read_text()","        text=extractor.read_text().replace('from Encode.extract_prott5_feature import Seq_to_vec','from enzymind_full_inputs import encode_t5 as Seq_to_vec')\n        if 'import encode_t5 as Seq_to_vec' not in text: raise ValueError('Unrecognized DEKP extractor')")
    else:
        raise ValueError("unknown native adapter")
    change("from settings import MODELS_DIR", "import enzymind_full_inputs as measured\nfrom settings import MODELS_DIR")
    path=work/script.name
    compile(text,str(path),"exec")
    path.write_text(text,encoding="utf8")
    return path


def compare_trees(model,x,rows,predictions):
    if os.getenv("P2_COMPARE")!="1":
        return
    for i,r in enumerate(rows):
        seq=r["sequence"]
        path=Path(os.environ["P2_TRACE"])/(identity(seq)+".npy")
        if path.is_file():
            comparison=model.predict(np.concatenate([x[i,:1024],np.load(path)])[None])
            trace(seq,"control",aligned_windows(len(seq),WIDTH),
                  raw_difference=float(comparison[0]-predictions[i]))
