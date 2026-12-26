"""Read-back checks of the rendered scores and direct counting on held-out query rankings."""
from core import *
import sys
def check(d):
    d=Path(d)
    a=pd.read_csv(d/'cells.csv')
    q=pd.read_csv(d/'queries.csv.gz',dtype={'group':'str'})
    cv=pd.read_csv(d/'folds.csv')
    assert len(a)==320 and set(a.method)==set(F) and set(a.dataset)==set(DS)
    assert not a.duplicated(["dataset","method"]).any()
    assert (a.value.notna()==a.status.eq('已计分')).all() and a.value.dropna().between(0,1).all()
    assert a[a.dataset.isin(SKIP)].value.isna().all() and a[a.method=="F01"].value.dropna().eq(.5).all()
    assert (a.n<=a.N).all() and (a.q<=a.Q).all() and (a.n<=a.n_available).all()
    assert not q.duplicated(["dataset","group","method"]).any()
    fusion=q[q.method.isin(F[8:])].groupby(['dataset','group'])
    assert fusion.pool.nunique().eq(1).all() and fusion.size().eq(8).all()
    agg=q.groupby(['dataset','method']).agg(q=('value','count'),n=('n','sum'),value=('value','mean'),pairs=('pairs','sum')).sort_index()
    aa=a.dropna(subset='value').set_index(['dataset','method']).sort_index()
    assert aa.index.equals(agg.index)
    for col in ['q','n','value','pairs']:np.testing.assert_allclose(aa[col],agg[col],atol=1e-12)
    for row in cv.itertuples():
        assert row.dataset not in row.training_sources.split(',') and row.overlap_sequences==0
    tests=0;tot=0
    for ds in cv.dataset:
        sample=pd.read_csv(d/(ds+'_trace.csv.gz'),dtype={'group':str,'model_mask':str},float_precision='round_trip')
        assert not sample.duplicated(['sequence_hash','group']).any()
        bs=sample[F[1:8]].to_numpy();w=sample[['F18_w_'+m for m in M]].to_numpy()
        assert (sample.n_models==np.isfinite(bs).sum(1)).all() and (w[~np.isfinite(bs)]==0).all()
        np.testing.assert_allclose(w.sum(1),1,atol=1e-10)
        assert np.isfinite(sample[F[8:]]).all().all()
        levels={key:g for key,g in sample.groupby('group',sort=False)}
        qmap={k:{r.method:r for r in v.itertuples()} for k,v in q[q.dataset==ds].groupby('group',sort=False)}
        for key,g in levels.items():
            y=g.label.to_numpy();m=g[F[1:]].to_numpy();i,j=np.where(y[:,None]>y[None,:])
            assert len(i)>0
            dct=qmap[key]
            for col,method in enumerate(F[1:]):
                v=m[:,col];finite=np.isfinite(v)
                if method not in dct:
                    assert finite.sum()<(5 if ds=='B04' else 2) or np.unique(y[finite]).size<2
                    continue
                r=dct[method]
                assert finite.sum()==r.n
                ok=finite[i]&finite[j]
                diff=np.round(v[i[ok]],12)-np.round(v[j[ok]],12)
                direct=(np.sum(diff>0)+.5*np.sum(diff==0))/len(diff)
                assert len(diff)==r.pairs,(ds,key,method,len(diff),r.pairs)
                if abs(direct-r.value)>1e-9:
                    raise AssertionError((ds,key,method,direct,r.value))
                tests+=1;tot+=len(diff)
    print('PASS: 320 cells. Direct comparisons validated:',tests,'method-query groups and',tot,'pairs')
if __name__=='__main__':check(sys.argv[1])

