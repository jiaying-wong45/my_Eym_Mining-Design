"""Convert CCI/archived V4 records to measured sample keys. No label selection."""
import sys,json,zipfile,math,collections
from pathlib import Path
import pandas as pd
from table3_queue import digest
from table3_ez import rows,h,index,load_json
from table3_merge import load,install
def gpu_ez(d):
    out=d/'out';check=load_json(out/'check.json')
    assert digest(d/'request.zip')==check['source']
    cfg=load_json(out/'scores.csv.run_config.json')
    assert digest(out/'scores.csv')==check['output']==cfg['output_sha256']
    assert cfg['checkpoint_sha256']==check['checkpoint']=='8d06328e9cb9d16465f2ff27f1b930ce0f4c6f438e7a36b7087ed30a3eb7d22b'
    assert check['dataset']=='A02' and cfg['datasets']==['A02']
    native=index(rows(out/'native_predictions_v2.csv'),'Dock Index')
    mapping=index(rows(out/'mapping.csv'),'prediction_key')
    scores=index(rows(out/'scores.csv'),'prediction_key')
    with zipfile.ZipFile(d/'request.zip')as z:inputs=index(json.loads(z.read('pairs.json')),'prediction_key')
    assert inputs.keys()==mapping.keys()==scores.keys() and len(scores)==check['requested']
    data=[]
    for k,r in scores.items():
        p,m=inputs[k],mapping[k]
        assert r['model_name']=='EZSpecificity' and r['raw_scale']=='logit' and r['endpoint']=='specificity'
        assert r['dock_index']==m['original_dock_index']==str(p['Dock Index'])
        assert h(p['Protein sequence'],20)==p['sequence_hash'] and len(p['Protein sequence'])<=1000
        di=r['native_dock_index']
        if r['prediction_status']=='OK':
            assert di==m['Dock Index'] and cfg['complex_hashes'][di]==p['complex_sha256']
            assert math.isclose(float(native[di]['score']),float(r['y_pred_score']),abs_tol=1e-12,rel_tol=1e-12)
            assert math.isfinite(float(r['y_pred_score'])) and float(r['y_pred_score'])==float(r['y_pred_raw'])
        data.append(dict(dataset_id='A02',model='EZSpecificity',sequence_hash=p['sequence_hash'],substrate=p['Substrate_SMILES'],prediction_key=k,
              prediction_status=r['prediction_status'],error_code=r['error_code'],score=r['y_pred_score'],source='CCI_V4_v2_'+d.name,checkpoint_sha256=check['checkpoint'],output_sha256=check['output'],dock_index=str(p['Dock Index']),native_dock_index=di,complex_sha256=p['complex_sha256']))
    assert sum(r['prediction_status']=='OK'for r in data)==check['ok']
    return pd.DataFrame(data)
def gpu_dk(d):
    out=d/'out';req=load_json(d/'request.json');check=load_json(out/'check.json');cfg=load_json(out/'native.json')
    for f,expected in load_json(out/'status.json')['files_sha256'].items(): assert digest(out/f)==expected
    assert digest(out/'kcat.csv')==check['output_sha256']==cfg['output_sha256']
    assert cfg['native_units_confirmed'] and cfg['structure_mapping_confirmed'] and cfg['replay_audit']['status']=='PASS'
    inputs=index(req['rows'],'prediction_key')
    scores=index(rows(out/'kcat.csv'),'prediction_key')
    assert inputs.keys()==scores.keys()
    data=[]
    for k,r in scores.items():
        p=inputs[k]
        assert r['model_name']=='DEKP' and r['raw_scale']=='log10' and r['endpoint']=='kcat' and r['prediction_unit']=='s^-1'
        if r['prediction_status']=='OK':
            assert cfg['pdb_sha256'][k]==p['structure_sha256']
            assert math.isfinite(float(r['y_pred_score'])) and float(r['y_pred_score'])==float(r['y_pred_raw'])
        data.append(dict(model='DEKP',sequence_hash=p['sequence_id'][:20],substrate=p['substrate_smiles'],prediction_key=k,
              prediction_status=r['prediction_status'],error_code=r['error_code'],score=r['y_pred_score'],source='CCI_V4_'+d.name,checkpoint_id=r['checkpoint_id'],output_sha256=check['output_sha256'],structure_sha256=p['structure_sha256']))
    assert sum(r['prediction_status']=='OK'for r in data)==check['ok']
    return pd.DataFrame(data)
def join(w,mode,jobs):
    v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4'
    lab=pd.read_csv(v/'labels_v4/DEKP_v4_label_map.csv',dtype=str,keep_default_na=False,usecols=['dataset_id','subtask','sample_id','sequence_hash','dekp_key','substrate_smiles'])
    keys=['dataset_id','subtask','sample_id','sequence_hash']
    q=pd.read_csv(w/'queue.csv.gz',dtype=str,keep_default_na=False)
    method='F05' if mode=='ez' else 'F08'
    q=q[q.method==method].merge(lab[keys+['dekp_key','substrate_smiles']],on=keys,validate='m:1')
    q=q.rename(columns={'dekp_key':'prediction_key','substrate_smiles':'substrate'})
    if mode=='ez':
        p=pd.concat([load(w/'verified'/f'{ds}_F05.csv.gz')for ds in ['A02','A10','B03']]+[gpu_ez(w/'jobs'/name)for name in jobs],ignore_index=True)
        p=p[p.prediction_status=='OK']
        cols=['dataset_id','model','sequence_hash','substrate','prediction_key']
    else:
        p=pd.concat([gpu_dk(w/'jobs'/name)for name in jobs],ignore_index=True)
        cols=['model','sequence_hash','substrate','prediction_key']
    assert not p.duplicated(['prediction_key']).any()
    result=q[['batch','dataset_id','group','sample_id','subtask','model','sequence_hash','substrate','prediction_key']].merge(p,on=cols,validate='m:1')
    print('input',len(p),'matched',result.prediction_key.nunique(),result.groupby(['dataset_id','source','prediction_status']).size().to_dict())
    for (batch,ds),t in result.groupby(['batch','dataset_id']):
        t=t.drop(columns=['batch']).reset_index(drop=True)
        if (t.prediction_status=='OK').any():install(w/'evidence'/f'{int(batch):02d}_{ds}_{method}.csv.gz',t)
if __name__=='__main__':join(Path(sys.argv[1]).resolve(),sys.argv[2],sys.argv[3:])
