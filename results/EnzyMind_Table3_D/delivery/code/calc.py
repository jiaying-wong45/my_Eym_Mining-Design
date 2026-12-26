"""Evaluate mode D. Labels are isolated from scoring features. Outputs are separate from the original project."""
from core import *
import time,gzip,multiprocessing as mp,sys
def inputs(path):
    global data,held
    data={};held={}
    for ds,qs in raw.items():
        if not qs:continue
        held[ds]=set(s for q in qs for s in q.seq)
        data[ds]=[]
        for q in qs:
            ok=np.isfinite(q.x).any(1)
            z=q.subset(ok)
            if z.valid():
                z.sample=q.sample[ok];z.subtask=q.subtask[ok];data[ds].append(prepare(z))
def fit(ds):
    banned=held[ds]
    t0=time.time()
    test=data[ds];tr=[]
    for src,qs in data.items():
        if src==ds:continue
        ban=held[src]&banned
        for q in qs:
            v=select(q,ban)
            if v is not None:tr.append(v)
    assert not banned.intersection(s for q in tr for s in q.seq)
    assert ds not in {q.ds for q in tr}
    assert len({q.ds for q in tr})>=4
    yh=learned(tr,test)
    assert np.isfinite(yh).all()
    info=dict(dataset=ds,training_sources=','.join(sorted({q.ds for q in tr})),
              train_queries=len(tr),train_n=sum(len(q.y) for q in tr),overlap_sequences=0,
              fitted_pairs=sum(len(q.i) for q in tr),all_train_pairs=sum(pair_count(q.y) for q in tr),
              test_queries=len(test),test_n=sum(len(q.y) for q in test))
    print(ds,len(test),len(tr),round(time.time()-t0,2),flush=True)
    return ds,yh,stack(test,'rw'),info
def one(q,yh,rw):
    use=q.a.sum(1);wt=np.array([3,3,2,1,1,1,1])
    s12=np.nansum(q.p*wt,axis=1)/(q.a@wt)
    s13=np.nansum(1/(60+q.r),axis=1)
    a=np.column_stack((np.full(len(q.y),.5),q.x,q.mu,s12,s13,yh))
    out=pd.DataFrame(dict(dataset=q.ds,group=q.key,subtask=q.subtask,sample_id=q.sample,sequence_hash=q.seq,
                          label=q.y,n_models=use,model_mask=[''.join(v.astype(int).astype(str)) for v in q.a]))
    for k in range(1,len(F)):out[F[k]]=a[:,k]
    for name,w in zip(M,rw.T):out['F18_w_'+name]=w
    res=[];nmin=5 if q.ds=='B04' else 2
    for ix,f in enumerate(F):
        if ix==0:continue
        ok=np.isfinite(a[:,ix]);y=q.y[ok]
        assert ok.all() or 1<=ix<=7
        if len(y)<nmin or np.ptp(y)==0:continue
        s=np.round(a[ok,ix],12)
        val=concord(y,s)
        res.append(dict(dataset=q.ds,group=q.key,method=f,n=len(y),value=val,pairs=pair_count(y),
            solo=int(np.sum(use[ok]==1)) if ix>=8 else 0,constant=int(np.ptp(s)==0),
            low_n=int(len(y)<=2),pool=hashlib.sha256('|'.join(sorted(q.seq[ok])).encode()).hexdigest()[:16]))
    return res,out
def run(root,out,workers=2):
    global raw
    out.mkdir(parents=True,exist_ok=True)
    gaps=[];stats={};folds=[];cells=[];queries=[]
    raw={ds:eligible(root,ds,gaps,stats) for ds in DS}
    inputs(root)
    print("Prepared",len(data),"datasets",flush=True)
    if workers>1 and 'fork' in mp.get_all_start_methods():
        with mp.get_context('fork').Pool(workers) as pool:
            outcomes=pool.map(fit,list(data),chunksize=1)
    else:outcomes=list(map(fit,data))
    outs={ds:(s,r,info) for ds,s,r,info in outcomes}
    for ds in DS:
        qs=raw[ds];N=sum(len(q.y) for q in qs)
        if ds in SKIP:
            for f,name in zip(F,names):
                cells.append(dict(dataset=ds,method=f,name=name,n=0,N=0,q=0,Q=0,pairs=0,value=None,
                    status=SKIP[ds],solo=0,constant_queries=0,n_available=0))
            continue
        s,r,info=outs[ds];folds.append(info)
        dq=[dict(dataset=ds,group=q.key,method='F01',n=len(q.y),value=.5,pairs=pair_count(q.y),solo=0,
                 low_n=int(len(q.y)<=2),constant=0,
                 pool=hashlib.sha256('|'.join(sorted(q.seq)).encode()).hexdigest()[:16]) for q in qs]
        rows=[];start=0
        for q in data[ds]:
            sl=slice(start,start+len(q.y));start+=len(q.y)
            res,mat=one(q,s[sl],r[sl]);rows.append(mat);dq.extend(res)
        assert start==len(s)
        mat=pd.concat(rows,ignore_index=True)
        mat.to_csv(out/(ds+'_trace.csv.gz'),index=False,compression={'method':'gzip','compresslevel':3},float_format='%.17g')
        for ix,(f,name) in enumerate(zip(F,names)):
            selected=[q for q in dq if q['method']==f]
            n=sum(q['n'] for q in selected)
            if ix==0:available=N
            elif ix<=7:available=sum(np.isfinite(q.x[:,ix-1]).sum() for q in qs)
            else:available=sum(np.isfinite(q.x).any(1).sum() for q in qs)
            status='已计分' if selected else ('组内不可比' if available else '无分数')
            cells.append(dict(dataset=ds,method=f,name=name,n=n,N=N,q=len(selected),Q=len(qs),
                  pairs=sum(q["pairs"] for q in selected),
                  value=float(np.mean([q['value'] for q in selected])) if selected else None,
                  status=status,solo=sum(q["solo"] for q in selected),
                  constant_queries=sum(q["constant"] for q in selected),n_available=available))
        queries.extend(dq)
    a=pd.DataFrame(cells)
    a['coverage']=a.n/a.N.replace(0,np.nan)
    a['query_coverage']=a.q/a.Q.replace(0,np.nan)
    a.to_csv(out/'cells.csv',encoding='utf-8-sig',index=False)
    pd.DataFrame(queries).to_csv(out/'queries.csv.gz',index=False)
    pd.DataFrame(folds).to_csv(out/'folds.csv',index=False)
    pd.concat(gaps,ignore_index=True).to_csv(out/'score_gaps.csv.gz',index=False)
    a['display']=a.apply(lambda v:f'{v.value:.5f}' if pd.notna(v.value) else v.status,axis=1)
    for n,field in [('table3_D','display'),('coverage','coverage'),('candidate_n','n'),('query_n','q')]:
        a.pivot(index=['method','name'],columns='dataset',values=field).reindex(columns=DS).to_csv(out/(n+'.csv'),encoding='utf-8-sig')
    meta=dict(version='mode-D v2',seed=SEED,fit_pair_cap=CAP,datasets=stats,
          source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.glob('[AB]??.csv.gz'))})
    (out/'run.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
    print(a.status.value_counts(),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args();run(a.source,a.out,a.workers)

