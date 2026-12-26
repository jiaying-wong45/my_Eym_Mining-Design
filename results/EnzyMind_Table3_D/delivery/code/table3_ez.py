"""Verify archived v2 specificity predictions against exact model inputs and complexes."""
from pathlib import Path
import csv,sys,hashlib,gzip,json,math,collections
from table3_queue import digest
def rows(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt',encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))
def index(data,k):
    result={r[k]:r for r in data}
    assert len(result)==len(data)
    return result
def h(s,n):return hashlib.sha256(s.encode()).hexdigest()[:n]
def load_json(p):return json.loads(p.read_bytes())
def save(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():
        assert rows(p)==[{k:str(v) for k,v in x.items()} for x in data],str(p)
        return
    with gzip.open(p,'wt',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader();w.writerows(data)
def validate(root,ds):
    extra=ds in ('A02','A10','B03')
    base=root/'additional' if extra else root/ds
    native=base/ds
    work=native/'work'
    profile=load_json(native/'scores.csv.run_config.json')
    prep=load_json(work/'prepare.json')
    assert all(profile[k]==v for k,v in prep.items())
    assert profile['checkpoint_sha256']=='8d06328e9cb9d16465f2ff27f1b930ce0f4c6f438e7a36b7087ed30a3eb7d22b'
    assert profile['datasets']==[ds] and profile['checkpoint']=='best-checkpoint-v2.ckpt'
    assert digest(native/'scores.csv')==profile['output_sha256']
    pairfile=base/'pairs.csv'
    pairs=index(rows(pairfile),'prediction_key')
    pairs={k:r for k,r in pairs.items() if ds in r['source_datasets']}
    scores=index(rows(native/'scores.csv'),'prediction_key')
    mapping=index(rows(work/'mapping.csv'),'prediction_key')
    assert scores.keys()==mapping.keys()==pairs.keys()
    assert digest(pairfile)==prep['input_sha256']
    manifest=base/'docking_v4/reports'/ds/'complex_manifest.csv'
    if manifest.is_file():assert digest(manifest)==prep['complex_manifest_sha256']
    info=index([load_json(p)for p in (base/'docking_v4/docking').glob('*/complex_info.json')],'prediction_key')
    info={k:r for k,r in info.items() if k in pairs}
    enzymes=rows(work/'Enzymes.csv');subs=rows(work/'Substrates.csv')
    native_file=work/'native_predictions_v2.csv'
    pred=index(rows(native_file),'Dock Index')
    sources=index(rows(work/'data.csv'),'Dock Index')
    assert len(pred)==len(sources)==len(info)==prep['n_pairs']==load_json(work/'features.done.json')['n_valid_complexes']
    assert len(enzymes)==prep['n_enzymes'] and len(subs)==prep['n_substrates']
    assert pred.keys()==sources.keys()==prep['complex_hashes'].keys()
    verified={}
    for k,p in pairs.items():
        m,r=mapping[k],scores[k]
        seq,smi=p['Protein sequence'],p['Substrate_SMILES']
        assert ds in p['source_datasets'] and p['sequence_hash']==h(seq,20)
        assert p['Dock Index']==m['original_dock_index']==r['dock_index']
        assert r['checkpoint_id']=='Zenodo17981381/best-checkpoint-v2.ckpt'
        assert r['model_name']=='EZSpecificity' and r['endpoint']=='specificity' and r['raw_scale']=='logit'
        key=(p['sequence_hash'],h(smi,12) if ds=='A08' else smi)
        assert key not in verified
        if ds=='B01':assert smi=='CCCC(=O)Oc1ccc([N+](=O)[O-])cc1'
        rec=dict(dataset_id=ds,model='EZSpecificity',sequence_hash=p['sequence_hash'],substrate=smi,prediction_key=k,
                 prediction_status=r['prediction_status'],error_code=r['error_code'],score=r['y_pred_score'],
                 source='archive_v4_v2',checkpoint_sha256=profile['checkpoint_sha256'],output_sha256=profile['output_sha256'],
                 dock_index=p['Dock Index'],native_dock_index=m['Dock Index'],complex_sha256='')
        if r['prediction_status']!='OK':
            assert r['error_code']==m['error_code'] and r['error_code'] and not rec['score']
            verified[key]=rec;continue
        di=m['Dock Index'];x=pred[di];proof=info[k]
        assert di==r['native_dock_index'] and not r['error_code']
        assert p['ezspec_eligible'].upper()=='TRUE' and len(seq)<=1000
        assert all(x[col]==sources[di][col] for col in ('Enzyme Index','Substrate Index','Dock Index'))
        assert seq==enzymes[int(x['Enzyme Index'])]['Protein sequence']==proof['protein_sequence']
        assert smi==subs[int(x['Substrate Index'])]['Substrate_SMILES']==proof['substrate_smiles']
        assert str(proof['Dock Index'])==p['Dock Index']
        ch=digest(work/f'Structure/complex/{di}.pdb')
        assert ch==prep['complex_hashes'][di]==proof['complex_sha256']
        assert math.isfinite(float(rec['score'])) and math.isclose(float(rec['score']),float(x['score']),abs_tol=1e-12,rel_tol=1e-12)
        assert float(r['y_pred_raw'])==float(rec['score'])
        rec['complex_sha256']=ch
        verified[key]=rec
    assert sum(bool(r['score']) for r in verified.values())==len(pred)
    print(ds,'verified',len(pred),'input file exact',digest(pairfile)==prep['input_sha256'],flush=True)
    return verified
def recover(w,ds):
    v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4'
    data=validate(v/'auxiliary/v4_auxiliary/structures',ds)
    if ds in ('A02','A10','B03'):
        save(w/'verified'/f'{ds}_F05.csv.gz',list(data.values()))
        return
    task=rows(w/'EnzyMind-main/results/benchmark1'/f'{ds}.csv.gz')
    mapping=[]
    for r in task:
        sub=r['sample_id'].split(':')[-1]
        if ds=='B01':
            assert sub=='pNP-butyrate' and r['subtask']=='proxy_pNP-butyrate'
            sub='CCCC(=O)Oc1ccc([N+](=O)[O-])cc1'
        t=data[(r['sequence_hash'],sub)]
        mapping.append(dict(subtask=r['subtask'],sample_id=r['sample_id'],group=r['group'],**t))
    assert {t['prediction_key']for t in mapping}=={t['prediction_key']for t in data.values()}
    save(w/'evidence'/f'01_{ds}_F05.csv.gz',mapping)
    print('mapped',ds,len(mapping),collections.Counter(r['prediction_status'] for r in mapping))
if __name__=='__main__':
    for d in (sys.argv[2:] or ('A08','B01','A02','A10','B03')):recover(Path(sys.argv[1]).resolve(),d)
