"""One confirmed natural-enzyme observation. Frozen EnzymeCAGE V4 ensemble, all five seeds."""
from pathlib import Path
import argparse,csv,json,os,subprocess,hashlib,sys,tempfile,zipfile,shutil,math
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path);ap.add_argument('--device');ap.add_argument('--base',type=Path);a=ap.parse_args()
    base=a.base.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    d=Path(__file__).resolve().parent
    assert a.device=='cuda'
    jar=base/'tools/jre17/jdk-17.0.21.1+2-jre';pr=base/'tools/p2rank-2.5.1/p2rank_2.5.1'
    with tempfile.TemporaryDirectory(prefix='cage-table3-')as tmp:
        root=Path(tmp);models=root/'public_models';cache=root/'cache';work=root/'work'
        dst=models/'02_EnzymeCAGE/source/EnzymeCAGE-HEAD'
        with zipfile.ZipFile(d/'assets.zip')as z:z.extractall(dst)
        target=cache/'pretrained/ESM-C-600M/data/weights/esmc_600m_2024_12_v0.pth'
        target.parent.mkdir(parents=True);target.symlink_to(base/'models/EnzymeCAGE/ESMC-600M'/target.name)
        runner=dst/'repro/run_feature_local.py'
        text=runner.read_text()
        import re
        text=re.sub(r'/[^\s"\']*/ESM-C-600M/data/weights/esmc_600m_2024_12_v0.pth',lambda _:str(target),text)
        runner.write_text(text.replace('/data1/sjx/cache/pretrained/ESM-C-600M',str(cache/'pretrained/ESM-C-600M')))
        env=dict(os.environ,ENZYMIND_MODELS=str(models),ENZYMIND_ENVS=str(base/'envs'),ENZYMIND_CACHE=str(cache),ENZYMIND_WORK=str(root),JAVA_HOME=str(jar),PATH=str(jar/'bin')+os.pathsep+os.environ['PATH'],PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2')
        cmd=[sys.executable,str(d/'enzymecage.py'),'--input',str(d/'input.csv'),'--workdir',str(work),'--structure-dir',str(d),'--p2rank-home',str(pr),'--confirm-wildtype']
        try:subprocess.run(cmd,env=env,cwd=root,check=True)
        except subprocess.CalledProcessError:
            for f in sorted((work/'logs').glob('*')):print(f.name,f.read_text(errors='replace')[-900:],flush=True)
            raise
        report=json.loads((work/'run_config.json').read_bytes())
        assert report['seeds']==list(range(40,45)) and report['n_ready']==1 and report['input_sha256']==sha(d/'input.csv')
        files={}
        for seed in report['seeds']:
            f=work/f'predictions_seed{seed}.csv';row,=csv.DictReader(f.open())
            assert row['prediction_status']=='OK'and math.isfinite(float(row['y_pred_score']))
            files[f.name]=sha(f);shutil.copyfile(f,out/f.name)
        for f in ['feature_audit.csv','pocket_provenance.csv','run_config.json']:
            if (work/f).exists():shutil.copyfile(work/f,out/f)
        (out/'check.json').write_text(json.dumps(dict(model='EnzymeCAGE',input=sha(d/'input.csv'),files=files,ok=1,failed=0,seeds=5,structure=sha(d/'P0A3G2.pdb')),indent=2))
if __name__=='__main__':main()
