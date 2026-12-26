"""CCI worker for archived protocol V4. No labels or group outcomes are sent to the model."""
import argparse,os,sys,hashlib,subprocess,tempfile,shutil,json,csv,math,tarfile,gzip,zipfile,time,contextlib
from pathlib import Path
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,"sha256").hexdigest() if hasattr(hashlib,'file_digest') else hashlib.sha256(f.read()).hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(path,obj):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,ensure_ascii=False),encoding="utf8")
    tmp.replace(path)
def write(p,rows):
    with p.open('w',encoding='utf8',newline='')as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--device',required=True)
    parser.add_argument('--batch',type=Path,required=True)
    parser.add_argument('--package',type=Path)
    parser.add_argument('--runtime',type=Path,default='/data/L202500764/EnzLoop/enzymind-runtime')
    a=parser.parse_args()
    proj=Path.cwd()
    output=a.out.resolve();output.mkdir(parents=True,exist_ok=True)
    archive=a.batch.resolve(); adapter=Path(__file__).with_name("ezspecificity.py").resolve()
    info=json.loads(archive.with_suffix(".json").read_bytes())
    size=info["total"]
    def progress(n,msg):
        print(msg,n,size,flush=True)
        if os.getenv('CCI_PROGRESS_FILE'):save(Path(os.environ['CCI_PROGRESS_FILE']),dict(completed=n,total=size,message=msg))
    if a.device!='cuda':raise RuntimeError('The verified V4 structure encoder requires CUDA.')
    rt=a.runtime/'table3_d'
    rt.mkdir(exist_ok=True,parents=True)
    cache=rt/('assets-'+info['asset_hash'][:20]+'.zip')
    if not cache.exists():
        assert a.package and sha(a.package)==info['asset_hash']
        tmp=cache.with_suffix('.tmp');shutil.copyfile(a.package,tmp);tmp.replace(cache)
    if sha(cache)!=info['asset_hash']:raise ValueError('Asset digest mismatch')
    progress(0,'Verified V4 package')
    with tempfile.TemporaryDirectory(prefix='t3eval-') as name:
        d=Path(name)
        with zipfile.ZipFile(cache)as pack:pack.extractall(d/'public/04_EZSpecificity/source')
        (d/'envs').mkdir()
        (d/'envs/ezspecificity').symlink_to(Path(sys.prefix).resolve(),target_is_directory=True)
        (d/'cache').mkdir()
        (d/'cache/torch').symlink_to(a.runtime/'p0-v3/catpred_torch',target_is_directory=True)
        env={**os.environ,'ENZYMIND_MODELS':str(d/'public'),'ENZYMIND_CACHE':str(d/'cache'),'ENZYMIND_ENVS':str(d/'envs'),'ENZYMIND_WORK':str(d/'work'),
            'PYTHONUNBUFFERED':'1','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1',
            'PYTHONPATH':os.pathsep.join([str(a.runtime/'ezspecificity/deps'),os.environ.get("PYTHONPATH","")]),
            'CUDA_VISIBLE_DEVICES':'0','HF_HUB_OFFLINE':'1','TORCH_HOME':str(d/'cache/torch')}
        deps=d/'deps'
        for wheel in (archive.parent/'deps').glob('*.whl'):
            with zipfile.ZipFile(wheel) as z:z.extractall(deps)
        env['PYTHONPATH']=str(deps)+os.pathsep+env['PYTHONPATH']
        source=(d/'public/04_EZSpecificity/source/src')
        # RDKit stores either [0,1,] or [0,1]. Accept only a full atom permutation.
        util=source/'Datasets/utils.py'
        code=util.read_text(encoding='utf8')
        old='mapping_idx = list(map(int, tmp_mol.GetProp("_smilesAtomOutputOrder")[1:-2].split(",")))'
        new='mapping_idx = list(__import__("ast").literal_eval(tmp_mol.GetProp("_smilesAtomOutputOrder")))\n    if sorted(mapping_idx) != list(range(tmp_mol.GetNumAtoms())):raise ValueError("Incomplete RDKit atom permutation")'
        assert code.count(old)==1
        util.write_text(code.replace(old,new).replace('dtype=np.compat.long','dtype=np.int64'),encoding='utf8')
        for u in source.rglob("*.py"):
            code=u.read_text(encoding='utf8')
            fix=code.replace('dtype=np.float)','dtype=float)').replace('dtype=np.compat.long','dtype=np.int64')
            if fix!=code:u.write_text(fix,encoding='utf8')
        path=adapter.read_text(encoding='utf8')
        # Keep the existing dependency overlay for subprocesses launched by the V4 adapter.
        old="str(SRC/'other_softwares/grover_software')"
        assert old in path
        path=path.replace(old,old+"+':'+os.environ.get('PYTHONPATH','')",1)
        (d/'ezspecificity.py').write_text(path,encoding='utf8')
        shutil.copyfile(adapter.with_name('settings.py'),d/'settings.py')
        with zipfile.ZipFile(archive)as z:
            inputs=json.loads(z.read('pairs.json'))
            assert len(inputs)==size
            for inp in inputs:
                k=inp['prediction_key']
                f=d/(k+'.pdb')
                f.write_bytes(gzip.decompress(z.read(k+'.pdb.gz')))
                assert sha(f)==inp['complex_sha256']
        write(d/'pairs.csv',[{k:r[k]for k in ['prediction_key','source_datasets','Protein sequence','Substrate_SMILES','ezspec_eligible','Dock Index']} for r in inputs])
        write(d/'cm.csv',[dict(prediction_key=r['prediction_key'],complex_pdb=r['prediction_key']+'.pdb',structure_sequence=r['Protein sequence'],structure_smiles=r['Substrate_SMILES'])for r in inputs])
        for phase in ['prepare','features','predict']:
            progress(0,'V4 '+phase)
            args=[sys.executable,str(d/'ezspecificity.py'),phase,'--input',str(d/'pairs.csv'),'--complex-manifest',str(d/'cm.csv'),'--work',str(d/'work'),'--datasets',info['ds'],'--checkpoint','v2','--output',str(d/'scores.csv')]
            if phase=='prepare':args.append('--confirm-complexes')
            subprocess.run(args,env=env,cwd=d,check=True)
        run=json.loads((d/'scores.csv.run_config.json').read_bytes())
        scores=rows(d/'scores.csv')
        assert run['checkpoint_sha256']==info['weight'] and sha(d/'scores.csv')==run['output_sha256']
        assert len(scores)==size and {r['prediction_key']for r in scores}=={r['prediction_key']for r in inputs}
        okay=sum(r['prediction_status']=='OK' and math.isfinite(float(r['y_pred_score']))for r in scores)
        assert okay>0
        for f in ['scores.csv','scores.csv.run_config.json','work/mapping.csv','work/native_predictions_v2.csv','work/features.done.json']:
            shutil.copyfile(d/f,output/Path(f).name)
        save(output/'check.json',dict(dataset=info['ds'],model='EZSpecificity',version='V4-v2',checkpoint=run['checkpoint_sha256'],requested=size,ok=okay,failed=size-okay,device=a.device,source=sha(archive),output=run['output_sha256']))
        progress(size,'Completed and verified')
if __name__=='__main__':main()
