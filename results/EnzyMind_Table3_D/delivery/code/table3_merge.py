"""Deterministic cumulative incremental merge via evaluation.merge with string assay IDs."""
import json,hashlib,os,sys,shutil
from pathlib import Path
import pandas as pd
import numpy as np
from table3_queue import key,models,digest,CONT
from evaluation.merge import merge
cols=key+['sequence_hash','label_binary','label_continuous','group']
def load(path):
    return pd.read_csv(path,dtype=str,keep_default_na=False,encoding='utf-8-sig',low_memory=False)
def install(path,t):
    if path.exists():
        pd.testing.assert_frame_equal(load(path),t.reset_index(drop=True),check_dtype=False)
        return
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name('tmp_'+path.name)
    t.to_csv(tmp,encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(load(tmp),t.reset_index(drop=True),check_dtype=False)
    tmp.replace(path)
def update(w,path,tag=None):
    batch,ds,method=path.name.split('.')[0].split('_')
    label=tag or f'{batch}_{ds}_{method}'
    model=models[method];source=model+'_source'
    before=w/'benchmark1'/(ds+'.csv.gz')
    original=w/'EnzyMind-main/results/benchmark1'/(ds+'.csv.gz')
    target=w/'merged'/(label+'.csv.gz')
    raw=load(before);frozen=load(original)
    pd.testing.assert_frame_equal(raw[cols],frozen[cols])
    if raw.duplicated(key).any():raise ValueError('duplicate frozen measurement')
    packet=load(path)
    assert packet.dataset_id.eq(ds).all() and packet.model.eq(model).all()
    ok=packet.loc[packet.prediction_status.eq('OK')].copy()
    assert not ok.empty and not ok.duplicated(key).any()
    assert np.isfinite(ok.score.astype(float)).all() and ok.source.str.strip().ne('').all()
    assert (ok.prediction_key.str.len()>0).all()
    incoming=ok.merge(frozen[cols],on=key+['group','sequence_hash'],how='left',validate='1:1',indicator=True)
    assert incoming._merge.eq('both').all()
    incoming[model]=incoming['score']
    incoming[source]=incoming['source']
    incoming=incoming[cols+[model,source]]
    if target.exists():
        prev=load(target)
        pd.testing.assert_frame_equal(prev[cols],raw[cols])
        assert prev[model].equals(raw[model]) or (raw[model].ne('')|prev[model].eq('')).all()
        assert (prev.loc[prev[model].ne(''),model]==raw.loc[prev[model].ne(''),model]).all()
        print(label,'verified existing',flush=True)
        return
    b=raw.set_index(key,verify_integrity=True)
    a=incoming.set_index(key,verify_integrity=True)
    present=b.loc[a.index,model].ne('')
    if present.any():
        np.testing.assert_allclose(b.loc[a.index[present],model].astype(float),a.loc[present,model].astype(float),atol=1e-8,rtol=0)
        a=a.loc[~present]
    if not len(a):
        print(label,'no new measurements',flush=True)
        return
    patch=a.reset_index()
    if ds not in CONT: assert patch.label_binary.ne('').all()
    else:assert patch.label_continuous.ne('').all()
    install(w/'batches'/(label+'.csv.gz'),patch)
    work=raw.copy();new=patch.copy()
    work[model]=work[model].replace('',np.nan).astype(float)
    new[model]=new[model].astype(float)
    calc=merge(work,new).set_index(key).reindex(b.index)
    assert calc.index.equals(b.index)
    output=b.copy()
    output.loc[a.index,[model,source]]=a[[model,source]]
    assert output[source].equals(calc[source])
    np.testing.assert_array_equal(output[model].replace('',np.nan).astype(float).values,calc[model].values)
    final=output.reset_index()[list(raw)]
    pd.testing.assert_frame_equal(final.drop(columns=[model,source]),raw.drop(columns=[model,source]))
    assert (raw[model].ne('') & raw[model].ne(final[model])).sum()==0
    assert raw[model].eq('').sum()-final[model].eq('').sum()==len(patch)
    # D rejects a whole sequence-group if one observed replicate is missing.
    labelcol='label_continuous' if ds in CONT else 'label_binary'
    group=['group','sequence_hash']
    for field in models.values():
        if field!=model:continue
        def conflict(t):
            vals=t.loc[t[labelcol].ne('')]
            return set(vals.groupby(group)[field].nunique(dropna=False).loc[lambda v:v>1].index)
        more=conflict(final)-conflict(raw)
        if more:raise ValueError(('new conflicts in merged scores',sorted(more)[:3]))
    install(target,final)
    staging=before.with_suffix('.pending')
    shutil.copyfile(target,staging);staging.replace(before)
    print(label,'new measurements',len(patch),'unique prediction keys',ok.prediction_key.nunique(),flush=True)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    for stem in sys.argv[2:]:update(w,w/'evidence'/(stem+'.csv.gz'))
