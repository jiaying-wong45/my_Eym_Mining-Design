"""Native V4 CatPred. Confirm all 88 checkpoint hashes before deserialization."""
import sys,os,hashlib,json,math,gzip,csv,shutil,subprocess,argparse,tempfile
from pathlib import Path
def sha(path):
    h=hashlib.sha256()
    with path.open('rb')as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def save(path,data):
    tmp=path.with_suffix('.part');tmp.write_text(json.dumps(data,indent=2));tmp.replace(path)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--device',required=True);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();d=Path(__file__).resolve().parent;out=args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    info=json.loads((d/'info.json').read_bytes());assets=info['assets']
    def progress(n,msg):
        print(n,msg,flush=True)
        if 'CCI_PROGRESS_FILE'in os.environ:save(Path(os.environ['CCI_PROGRESS_FILE']),dict(completed=n,total=18,message=msg))
    progress(0,'Verify source and all 88 checkpoints')
    runtime=Path('/data/L202500764/EnzLoop/enzymind-runtime')
    weight=d.parents[1]/'packed/cat'
    cache=runtime/'table3_d'/('catpred-'+sha(d/'info.json')[:20]);cache.mkdir(exist_ok=True,parents=True)
    for k,s in assets.items():
        p=weight/k;c=cache/k
        if not c.is_file()or sha(c)!=s:
            assert sha(p)==s
            c.parent.mkdir(exist_ok=True,parents=True)
            tmp=c.with_suffix('.partial');shutil.copyfile(p,tmp);tmp.replace(c)
        assert sha(c)==s
    with tempfile.TemporaryDirectory(prefix='v4-cat-')as scratch:
        root=Path(scratch)
        mod=root/'public_models/08_CatPred'
        for path,src in [(mod/'source/CatPred-1.0.1',cache/'source'),(mod/'training/data/pretrained/reproduce_checkpoints',cache),(root/'envs/catpred',Path(sys.prefix)),(root/'cache/torch',runtime/'p0-v3/catpred_torch')]:
            path.parent.mkdir(exist_ok=True,parents=True);path.symlink_to(src,target_is_directory=True)
        env=dict(os.environ,ENZYMIND_MODELS=str(root/'public_models'),ENZYMIND_ENVS=str(root/'envs'),ENZYMIND_CACHE=str(root/'cache'),ENZYMIND_WORK=str(root/'work'),PYTHONDONTWRITEBYTECODE='1',PYTHONPATH=str(runtime/'catpred/deps'),OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
        # Keep the approved package overlay visible to the native subprocess.
        text=(d/'catpred.py').read_text();old="env['PYTHONPATH']=str(SOURCE)"
        assert text.count(old)==1
        (root/'catpred.py').write_text(text.replace(old,old+"+os.pathsep+os.environ['PYTHONPATH']"))
        shutil.copyfile(d/'settings.py',root/'settings.py')
        for idx,phase in enumerate(['pilot','rest']):
            inputs=d/(phase+'.csv');data=list(csv.DictReader(inputs.open()))
            values={x['prediction_key']:[]for x in data}
            for j,seed in enumerate(range(0,90,10)):
                target=out/f'{phase}_{seed}.csv'
                progress(idx*9+j,phase+' seed '+str(seed))
                cmd=[sys.executable,str(root/'catpred.py'),'--input',str(inputs),'--protein-records',str(d/'records.json.gz'),'--endpoint','kcat','--seed',str(seed),'--device',args.device,'--output',str(target)]
                subprocess.run(cmd,check=True,cwd=root,env=env)
                cfg=json.loads((out/(target.name+'.run_config.json')).read_bytes())
                assert cfg['input_sha256']==sha(inputs)and cfg['output_sha256']==sha(target)and cfg['device']==args.device
                for k,h in cfg['checkpoints'].items():assert assets[f'kcat/seed{seed}/'+k]==h
                for k,h in cfg['source_sha256'].items():assert assets['source/'+k]==h
                for r in csv.DictReader(target.open()):
                    assert r['model_name']=='CatPred' and r['endpoint']=='kcat' and r['raw_scale']=='log10'
                    if r['prediction_status']=='OK':
                        assert math.isfinite(float(r['y_pred_score']))
                        values[r['prediction_key']].append(float(r['y_pred_score']))
            n=sum(len(a)==9 for a in values.values())
            assert n>0
            if not idx:total=ok=0
            total+=len(values);ok+=n
            print(phase,len(values),n,flush=True)
        save(out/'check.json',dict(model='CatPred',device=args.device,requested=total,ok=ok,failed=total-ok,assets=sha(d/'info.json'),seeds=9,weight_count=88,files={p.name:sha(p) for p in out.glob('*.csv')}))
        progress(18,'Done')
if __name__=='__main__':main()
