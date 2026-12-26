"""B04 non-residue formatting audit. No altered residues or changed measurement IDs."""
import sys,re,hashlib,json,math
from pathlib import Path
from table3_merge import load,install
from table3_queue import digest
from table3_ez import load_json,h,rows,index
import pandas as pd
def run(w):
    p=w.parents[2];v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4';i=v/'model_inputs_v4'
    t=v/'server_predictions/UniKP';cfg=load_json(t/'kcat_retry.csv.run_config.json');prior=load_json(t/'kcat.csv.run_config.json')
    for k in ['checkpoint_id','endpoint','assets_sha256','protein_chunk_size','feature_order']:assert cfg[k]==prior[k]
    assert digest(t/'kcat_retry.csv')==cfg['output_sha256'] and digest(i/'retry_unikp/kcat_retry.csv')==cfg['input_sha256']
    q=load(w/'queue.csv.gz')
    keys=['dataset_id','subtask','sample_id','sequence_hash']
    b=q[(q.dataset_id=='B04')&q.method.isin(['F06','F07'])].merge(pd.read_csv(v/'labels_v4/DEKP_v4_label_map.csv',usecols=keys+['unikp_key','dlkcat_key','substrate_smiles'],dtype=str,keep_default_na=False),on=keys,validate='m:1')
    ky=['prediction_key'];audit=load(i/'retry_unikp/kcat_sequence_cleaning_audit.csv')
    r=b.merge(audit,left_on='unikp_key',right_on='prediction_key',validate='m:1')
    inputs=index(rows(i/'retry_unikp/kcat_retry.csv'),'prediction_key');scores=index(rows(t/'kcat_retry.csv'),'prediction_key')
    out=[];tasks={};links=[]
    for x in r.itertuples():
        raw=x.sequence_raw;clean=''.join(raw.split()).removesuffix('*')
        assert re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',clean) and h(raw,20)==x.sequence_hash
        assert clean==x.sequence_clean==inputs[x.unikp_key]['sequence'] and inputs[x.unikp_key]['substrate_smiles']==x.substrate_smiles
        assert x.unikp_key==h('UniKP:kcat|'+raw+'|'+x.substrate_smiles,20)
        link={k:getattr(x,k)for k in keys+['group','model','whitespace_removed','terminal_stop_removed']}
        link.update(clean_sha256=h(clean,64),substrate=x.substrate_smiles,format_audit=digest(i/'retry_unikp/kcat_sequence_cleaning_audit.csv'))
        if x.method=='F07':
            s=scores[x.unikp_key]
            assert s['prediction_status']=='OK'and s['checkpoint_id']==cfg['checkpoint_id'] and s['endpoint']=='kcat' and s['raw_scale']=='log10' and s['prediction_unit']=='s^-1'
            assert float(s['y_pred_score'])==float(s['y_pred_raw']) and math.isclose(float(s['y_pred_value']),10**float(s['y_pred_raw']),rel_tol=1e-9)
            link.update(prediction_key=x.unikp_key,prediction_status='OK',score=s['y_pred_score'],source='V4_UniKP_retry',error_code='',output_sha256=cfg['output_sha256'])
            out.append(link)
        elif x.method=='F06':
            k=h('DLKcat|'+clean+'|'+x.substrate_smiles,20)
            tasks[k]=dict(prediction_key=k,sequence=clean,sequence_id=h(clean,64),substrate_smiles=x.substrate_smiles)
            link.update(prediction_key=k,original_key=x.dlkcat_key)
            links.append(link)
    print(len(out),len(links),len(tasks))
    install(w/'evidence/07_B04_F07.csv.gz',pd.DataFrame(out))
    install(w/'review/DLKcat_join.csv.gz',pd.DataFrame(links))
    cfg=load_json(p/'results/EnzyMind_P2/resources_v1/runtime.json')['DLKcat']
    assert cfg['assets']['ab/dlkcat.py']==digest(w/'EnzyMind-main/models/ab/dlkcat.py')
    assert load_json(v/'server_predictions_v4/DLKcat/kcat.csv.run_config.json')['checkpoint_sha256'] in cfg['assets'].values()
    d=w/'jobs/dlb04';d.mkdir(exist_ok=True)
    req=dict(model='DLKcat',scope='Table3_D_B04',kind='legacy',rows=list(tasks.values()),assets=cfg['assets'])
    worker='tools/enzymind_p2_worker.py';prefix=d.relative_to(p).as_posix()+'/'
    request=prefix+'request.json';outdir=prefix+'out'
    def cmd(dev):return [cfg['remote_python'] if dev=='cuda' else str(w/'venv/Scripts/python.exe'),worker,'--device',dev,'--root',cfg['remote_root'] if dev=='cuda' else 'results/EnzyMind_P2/resources_v1','--request',request,'--out',outdir]
    manifest=dict(inputs=[worker,request],remote=cmd('cuda'),local=cmd('cpu'),output=outdir,publish=dict(directory=outdir,files=['check.json']))
    for f,obj in [('request.json',req),('cci_job.json',manifest)]:
        if (d/f).exists():assert load_json(d/f)==obj
        else:(d/f).write_text(json.dumps(obj,indent=2),encoding='utf8')
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
