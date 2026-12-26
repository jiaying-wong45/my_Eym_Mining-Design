"""Validate the frozen source and create a resumable per-measurement offline queue."""
from pathlib import Path
import csv,gzip,json,sys,hashlib
import numpy as np
import pandas as pd
from core import DS,F,M,SKIP,CONT,eligible
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
key=['dataset_id','subtask','sample_id']
idcols=key+['sequence_hash','group']
models=dict(zip(F[1:8],M))
planned=[
 {'F05':'A08 A02 A10 A14 A15 B01'},
 {'F05':'B03','F08':'A05 A06 A15'},
 {'F02':'B03','F03':'B03'},
 {m:'A05 A06 A09 A10 A11 B01' for m in ('F02','F03')},
 {m:'A14 A15' for m in ('F02','F03')},
 {'F03':'B04','F05':'B04'},
 {'F05':'A05 A06','F08':'A01 A08 A09 A10 A14 B04','F06':'B04','F07':'B04','F09':'B04'}]
batch={(m,d):i+1 for i,b in enumerate(planned) for m,items in b.items() for d in items.split()}
def verify(t3,out):
    ix=['method','dataset']
    a,b=[pd.read_csv(d/'cells.csv',float_precision='round_trip').set_index(ix,verify_integrity=True).sort_index() for d in (t3,out)]
    assert len(a)==len(b)==320 and a.index.equals(b.index)
    assert a.value.count()==258 and a.value.isna().equals(b.value.isna())
    for field in ('n','N','q','Q','pairs','status','n_available','constant_queries'):
        assert a[field].equals(b[field]),(field,a[field].compare(b[field]).head(10))
    print('maximum deviation',abs(a.value-b.value).max(), 'over tolerance',int((abs(a.value-b.value)>1e-8).sum()))
    np.testing.assert_allclose(a.value,b.value,atol=1e-8,rtol=0,equal_nan=True)
    assert tuple(b.loc['F11'][['N','Q','n','q']].sum())==(81331,2107,81322,2106)
    print(b.status.value_counts().to_dict())
def queue(t3,ab,out):
    ix=['method','dataset']
    issues=pd.read_csv(t3/'issues.csv')
    actual=set(issues.loc[~issues.dataset.isin(SKIP),ix].itertuples(index=False,name=None))
    assert len(actual)==30 and actual=={k for k,v in batch.items() if v<=6}
    cells=pd.read_csv(t3/'cells.csv')
    low=cells.loc[(cells.coverage<0.10)&cells.value.notna(),ix]
    assert len(low)==11 and set(low.itertuples(index=False,name=None))=={k for k,v in batch.items() if v==7}
    proofs=json.loads((t3/'run.json').read_text(encoding='utf8'))
    assert proofs['source_sha256']=={p.name:digest(p) for p in ab.glob('[AB]??.csv.gz')}
    old=pd.read_csv(t3/'score_gaps.csv.gz',dtype=str,keep_default_na=False)
    assert len(old)==177539
    gaps=[];stats={};scope=[]
    for d in DS:
        if d in SKIP:continue
        qs=eligible(ab,d,gaps,stats)
        assert stats[d]==proofs['datasets'][d]
        data=pd.read_csv(ab/(d+'.csv.gz'),dtype=str,keep_default_na=False)
        label='label_continuous' if d in CONT else 'label_binary'
        d0=data.loc[data[label].ne('')].copy()
        if d=='A13':d0=d0[~d0.subtask.str.contains('overview')]
        group=['dataset_id','group','sequence_hash']
        keep=pd.DataFrame([(d,q.key,s,sub,sid) for q in qs for s,sub,sid in zip(q.seq,q.subtask,q.sample)],columns=group+['kept_subtask','kept_sample_id'])
        joined=d0.merge(keep,on=group,validate='m:1')
        for (m,dataset),n in batch.items():
            if d!=dataset:continue
            model=models[m]
            req=old.loc[(old.model==model)&(old.dataset_id==d)]
            joined_req=joined.merge(req.rename(columns={'sample_id':'kept_sample_id','subtask':'kept_subtask'}),on=list(keep),validate='m:1')
            assert len(joined_req.drop_duplicates(group))==len(req)
            assert (joined_req[model].eq('')|joined_req[model+'_source'].eq('missing')).all()
            task=joined_req[idcols+['kept_subtask','kept_sample_id','model']].copy()
            task['method']=m;task['batch']=n
            task['version']='AB-484f6dff/V4'
            task['status']='pending_identity'
            task['input_key']='';task['artifact']='';task['reason']=''
            scope.append(task)
    recomputed=pd.concat(gaps,ignore_index=True).astype(str)[list(old)]
    cols=list(old)
    pd.testing.assert_frame_equal(recomputed.sort_values(cols).reset_index(drop=True),old.sort_values(cols).reset_index(drop=True),check_dtype=False)
    work=pd.concat(scope,ignore_index=True).sort_values(['batch','method','dataset_id','group','sample_id'])
    assert not work.duplicated(key+['model']).any()
    out.parent.mkdir(exist_ok=True,parents=True)
    if not out.exists():work.to_csv(out,index=False)
    else:
        saved=pd.read_csv(out,dtype=str,keep_default_na=False)
        assert saved[key+['model']].equals(work[key+['model']].reset_index(drop=True))
    print('positions',work.drop_duplicates(['method','dataset_id','group','sequence_hash']).groupby('batch').size().to_dict())
    print('measurements',work.groupby('batch').size().to_dict())
if __name__=='__main__':
    W=Path(sys.argv[1]).resolve();base=W/'T3/EnzyMind_Table3_D/results'
    if 'verify' in sys.argv:verify(base,W/'baseline')
    if 'queue' in sys.argv:queue(base,W/'EnzyMind-main/results/benchmark1',W/'queue.csv.gz')
