"""Mean over intact seed ensembles only, after verification of every keyed prediction."""
import sys,math,hashlib,json
import pandas as pd
from pathlib import Path
from table3_ez import h,load_json,index,rows
from table3_merge import install,load
from table3_queue import digest
def assemble(w,name):
    d=w/'jobs'/name;out=d/'out';check=load_json(out/'check.json')
    cat=check['model']=='CatPred'
    members=list(range(0,90,10) if cat else range(40,45))
    data=[]
    if cat:
        links=load(w/'review/CatPred_join.csv.gz');method='07_B04_F09'
        assert digest(d/'info.json')==check['assets']
    else:
        links=load(w/'review/B03_join.csv.gz')
        links=links[(links.author_wt=='True')&(links.database_id=='UniProt: P0A3G2')].copy()
        links['model']='EnzymeCAGE';links['prediction_key']=[h('EnzymeCAGE|'+r['sequence']+'|'+r['CANO_RXN_SMILES'],20) for r in rows(d/'input.csv')]
        method='03_B03_F03'
        assert digest(d/'P0A3G2.pdb')==check['structure']
    for phase in (['pilot','rest'] if cat else ['input']):
        inputs=index(rows(d/(phase+'.csv')),'prediction_key')
        scores={}
        for seed in members:
            f=out/(f'{phase}_{seed}.csv' if cat else f'predictions_seed{seed}.csv')
            assert digest(f)==check['files'][f.name]
            scores[seed]=index(rows(f),'prediction_key')
            assert inputs.keys()==scores[seed].keys()
        for k,r in inputs.items():
            a={seed:scores[seed][k]for seed in members}
            assert all(q['prediction_status']=='OK' for q in a.values())
            if cat:
                assert k==h('CatPred:kcat|'+r['sequence']+'|'+r['SMILES'],20)
                assert all(q['endpoint']=='kcat'and q['raw_scale']=='log10'and q['checkpoint_id'].endswith('/seed'+str(i))for i,q in a.items())
                assert hashlib.sha256(r['sequence'].encode()).hexdigest()==links.set_index('prediction_key').loc[k,'clean_sha256']
            else:
                assert all(all(q[s]==r[s]for s in ['sequence','CANO_RXN_SMILES','UniprotID'])for q in a.values())
                assert h(r['sequence'],20)==links.iloc[0].sequence_hash and r['CANO_RXN_SMILES']==links.iloc[0].reaction_smiles
            values=[float(q['y_pred_score'])for q in a.values()]
            assert all(map(math.isfinite,values))
            data.append(dict(prediction_key=k,prediction_status='OK',score=repr(math.fsum(values)/len(values)),source='CCI_V4_'+name,error_code='',receipt_sha256=digest(out/'check.json'),**{'seed_'+str(i):r['y_pred_score']for i,r in a.items()}))
    assert len(data)==check['ok'] and set(links.prediction_key)=={r['prediction_key']for r in data}
    frame=links.merge(pd.DataFrame(data),on='prediction_key',validate='m:1')
    install(w/'evidence'/(method+'.csv.gz'),frame)
    print(method,len(frame),len(data),len(members))
if __name__=='__main__':assemble(Path(sys.argv[1]).resolve(),sys.argv[2])
