"""Attach native scalar outputs and receipts to full measurement identities."""
from table3_ez import load_json,index,rows
from table3_queue import digest
from table3_merge import load,install
from pathlib import Path
import sys,math,pandas as pd
def collect(w,mode):
    hit=mode=='hit'
    links=load(w/'review'/('B03_join.csv.gz'if hit else 'DLKcat_join.csv.gz'))
    data=[]
    for name in (['hitpilot','hitmain']if hit else ['dlb04']):
        d=w/'jobs'/name;out=d/'out';check=load_json(out/'check.json')
        if hit:
            inputs=index(rows(d/'inputs.csv'),'prediction_key')
            assert check['input']==digest(d/'inputs.csv')
            cfg=load_json(out/'scores.manifest.json')
            assert digest(out/'scores_official.csv')==cfg['raw_prediction_sha256']
            assert cfg['prediction_sha256']==check['output']==digest(out/'scores.csv')
            assert cfg['flags']==load_json(d/'expected.json')['flags']
            for k,t in load_json(d/'expected.json')['resource_sha256'].items():
                for fn,h in t.items():assert cfg['resource_sha256'][k][fn]==h
        else:
            inputs=index(load_json(d/'request.json')['rows'],'prediction_key')
            cfg=load_json(out/'native.json')
            assert cfg['output_sha256']==check['output_sha256']==digest(out/'kcat.csv')
        path=out/('scores.csv'if hit else 'kcat.csv')
        scores=index(rows(path),'prediction_key')
        assert inputs.keys()==scores.keys()
        for k,s in scores.items():
            assert s['model_name']==('EzHit'if hit else 'DLKcat')
            assert s['endpoint']==('reaction_compatibility' if hit else 'kcat')
            if s['prediction_status']=='OK':
                v=float(s['y_pred_score']);assert math.isfinite(v)
                if hit:assert 0<=v<=1 and v==float(s['y_pred_raw'])
                else:assert s['raw_scale']=='log2_s^-1' and math.isclose(float(s['y_pred_value']),2**float(s['y_pred_raw']),rel_tol=1e-8)
            data.append(dict(prediction_key=k,prediction_status=s['prediction_status'],error_code=s['error_code'],score=s['y_pred_score'],source='CCI_V4_'+name,output_sha256=digest(path),checkpoint_id=s['checkpoint_id']))
    if hit:links['model']='EzHit'
    assert set(links.prediction_key)=={r['prediction_key']for r in data}
    t=links.merge(pd.DataFrame(data),on='prediction_key',validate='m:1')
    print(mode,t.groupby(['group','prediction_status','error_code']).size().to_dict())
    install(w/'evidence'/('03_B03_F02.csv.gz' if hit else '07_B04_F06.csv.gz'),t)
if __name__=='__main__':collect(Path(sys.argv[1]).resolve(),sys.argv[2])
