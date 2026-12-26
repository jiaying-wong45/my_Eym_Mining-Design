"""Additional matched-pool checks for RRF and annotated missing cells."""
from core import *
import sys
def run_context(out):
    for p in [out.parent/'review',Path(__file__).resolve().parent.parent/'review']:
        if (p/'issues_input.json').is_file():return p
    raise FileNotFoundError("Missing run review. Execute table3_review.py on the prepared workspace.")
def describe(records,ds,method,status):
    r=records.get(ds+'_'+method,records.get(ds+'_all'))
    if not r:raise ValueError(('Please investigate a new missing cell',ds,method,status))
    return r
def diag(out):
    cells=pd.read_csv(out/'cells.csv');rows=[]
    context=run_context(out)
    records=json.loads((context/'issues_input.json').read_text(encoding='utf8'))
    issue=[]
    for e in cells[cells.value.isna()].itertuples():
        meta=dict(describe(records,e.dataset,e.method,e.status))
        if e.n_available and e.status=='组内不可比':meta['case']=e.status
        issue.append(dict(dataset=e.dataset,method=e.method,name=e.name,status=e.status,n_available=e.n_available,N=e.N,**meta))
    pd.DataFrame(issue).to_csv(out/'issues.csv',index=False,encoding='utf-8-sig')
    for file in sorted(out.glob('???_trace.csv.gz')):
        tab=pd.read_csv(file,dtype={'group':'str'},float_precision='round_trip')
        ds=file.name[:3]
        for g,t in tab.groupby('group',sort=False):
            y=t.label.to_numpy();num=t.n_models.to_numpy();a=t.F13.to_numpy()
            scores=t[F[1:8]].to_numpy()
            r=np.zeros(len(t))
            for v in scores.T:
                ok=np.isfinite(v)
                if ok.any():r[ok]+=1/(60+rankdata(-v[ok]))
            np.testing.assert_allclose(a,r,rtol=1e-11)
            line={'dataset':ds,'group':g,'n':len(t),'count_varies':int(np.ptp(num)>0),
                'solo':int((num==1).sum()),'multi':int((num>=2).sum())}
            for name,v in [('RRF',a),('count_only',num),('mean_rrf',a/num),('F18',t.F18.to_numpy()),('F12',t.F12.to_numpy()),('F16',t.F16.to_numpy())]:
                line[name]=concord(y,np.round(v.astype(float),12))
            rows.append(line)
    obs=pd.DataFrame(rows)
    obs.to_csv(out/'sensitivity_query.csv',index=False,encoding='utf-8-sig')
    per=obs.groupby('dataset').agg({'group':'size','n':'sum','solo':'sum','multi':'sum','count_varies':'sum',**{m:'mean' for m in ['RRF','count_only','mean_rrf','F18','F12','F16']}})
    per.to_csv(out/'sensitivity.csv',encoding='utf-8-sig')
    print(per.iloc[:,-6:].mean().to_dict())
    for m,col in [('F13','RRF'),('F18','F18'),('F12','F12'),('F16','F16')]:
        np.testing.assert_allclose(cells[cells.method==m].set_index('dataset').loc[per.index,'value'],per[col],atol=1e-9)
if __name__=="__main__":diag(Path(sys.argv[1]))

