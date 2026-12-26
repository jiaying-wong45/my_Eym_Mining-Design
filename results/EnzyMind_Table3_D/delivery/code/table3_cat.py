from pathlib import Path
import sys,json,csv,hashlib,shutil,gzip
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def read(p):
    with (gzip.open if p.suffix=='.gz'else open)(p,'rt',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def h(s):return hashlib.sha256(s.encode()).hexdigest()[:20]
def make(w,name='cpb04'):
    p=w.parents[2];v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4'
    d=w/'jobs'/name;d.mkdir(exist_ok=True)
    packed=w/'packed/cat';assets={}
    for seed in range(0,90,10):
        cfg=load(v/f'server_predictions_v4/CatPred/kcat/seed{seed}.csv.run_config.json')
        for k,g in cfg['checkpoints'].items():assets[f'kcat/seed{seed}/'+k]=g
        for k,g in cfg['source_sha256'].items():
            if 'source/'+k in assets:assert assets['source/'+k]==g
            assets['source/'+k]=g
    for key,expected in assets.items():
        f=packed/key
        if key.startswith('source/')and not f.exists():
            f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p/'results/EnzyMind_P0/resources/CatPred'/key,f)
        assert sha(f)==expected,key
    links=read(w/'evidence/07_B04_F07.csv.gz')
    cleaned={x['prediction_key']:x for x in read(v/'model_inputs_v4/retry_unikp/kcat_retry.csv')}
    records={};items={'pilot':{},'rest':{}};mapped=[];g=sorted({x['group']for x in links},key=int)[0]
    for x in links:
        z=cleaned[x['prediction_key']];seq=z['sequence'];smi=z['substrate_smiles']
        assert hashlib.sha256(seq.encode()).hexdigest()==x['clean_sha256']and smi==x['substrate']
        k=h('CatPred:kcat|'+seq+'|'+smi);f='seqhash_'+h(seq)+'.pdb'
        records[f]=dict(name=f,seq=seq)
        items['pilot'if x['group']==g else 'rest'][k]=dict(prediction_key=k,SMILES=smi,sequence=seq,pdbpath=f)
        mapped.append({**{col:x[col]for col in ['dataset_id','subtask','sample_id','group','sequence_hash','clean_sha256','whitespace_removed','terminal_stop_removed','substrate','format_audit']},'model':'CatPred','prediction_key':k})
    assert not set(items['pilot']).intersection(items['rest'])
    def save(f,r):
        with (gzip.open if f.suffix=='.gz'else open)(f,'wt',encoding='utf8',newline='')as s:
            wr=csv.DictWriter(s,fieldnames=list(r[0]));wr.writeheader();wr.writerows(r)
    save(w/'review/CatPred_join.csv.gz',mapped)
    for phase,rows in items.items():save(d/(phase+'.csv'),list(rows.values()))
    (d/'records.json.gz').write_bytes(gzip.compress(json.dumps(records).encode(),mtime=0))
    (d/'info.json').write_text(json.dumps(dict(assets=assets),sort_keys=True))
    for file in [w/'eval/cat_worker.py',w/'EnzyMind-main/models/ab/settings.py',w/'EnzyMind-main/models/ab/catpred.py']:shutil.copyfile(file,d/file.name)
    prefix=d.relative_to(p).as_posix()+'/';out=prefix+'out'
    def cmd(device):return ['/data/L202500764/EnzLoop/benchmark/table2/envs/enzymecage/bin/python' if device=='cuda' else str(w/'venv/Scripts/python.exe'),prefix+'cat_worker.py','--out',out,'--device',device]
    inputs=[prefix+f for f in ['cat_worker.py','catpred.py','settings.py','pilot.csv','rest.csv','records.json.gz','info.json']]
    if name=='cpb04':inputs+=[(packed/k).relative_to(p).as_posix()for k in sorted(assets)]
    obj=dict(inputs=inputs,remote=cmd('cuda'),local=cmd('cpu'),output=out,publish=dict(directory=out,files=['check.json']))
    (d/'cci_job.json').write_text(json.dumps(obj,indent=2))
    print(len(records),{k:len(v)for k,v in items.items()},len(inputs))
if __name__=='__main__':make(Path(sys.argv[1]).resolve(),*sys.argv[2:])
