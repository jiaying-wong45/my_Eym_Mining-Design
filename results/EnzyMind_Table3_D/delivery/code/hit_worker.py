"""Use frozen A/B EzHit with the original five checkpoints and ProtT5 files."""
from pathlib import Path
import csv,hashlib,json,math,os,subprocess,sys,argparse
def sha(p):
    h=hashlib.sha256()
    with p.open('rb')as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def load(p):return json.loads(p.read_text())
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--device',required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--base',type=Path,required=True)
    a=ap.parse_args();out=a.out.resolve();out.mkdir(exist_ok=True,parents=True)
    folder=Path(__file__).resolve().parent
    base=a.base.resolve()
    expected=load(folder/'expected.json')
    inputs=folder/'inputs.csv'
    env=dict(os.environ,CUDA_VISIBLE_DEVICES='0'if a.device=='cuda'else '',HF_HUB_OFFLINE='1',TRANSFORMERS_OFFLINE='1',PYTHONDONTWRITEBYTECODE='1')
    args=[sys.executable,str(folder/'ezhit.py'),'--source',str(base/'code/predict.py'),'--prott5',str(base/'ProtT5'),'--checkpoint']+[str(base/'checkpoints'/f'binarycls_best_val_seed{i}.pt')for i in range(40,45)]+['--input',str(inputs),'--output',str(out/'scores.csv')]
    import torch
    if a.device=='cuda':assert torch.cuda.is_available()
    print('EzHit V4',a.device,flush=True)
    subprocess.run(args,check=True,cwd=folder,env=env)
    cfg=load(out/'scores.manifest.json')
    assert cfg['flags']==expected['flags'] and cfg['protocol']==expected['protocol']
    for block,values in expected['resource_sha256'].items():
        for key,value in values.items():assert cfg['resource_sha256'][block][key]==value,(block,key)
    assert sha(inputs)==cfg['input_sha256'] and sha(out/'scores.csv')==cfg['prediction_sha256']
    result=list(csv.DictReader((out/'scores.csv').open()))
    assert all(r['prediction_status']=='OK'and 0<=float(r['y_pred_score'])<=1 for r in result)
    assert [r['prediction_key']for r in result]==[r['prediction_key']for r in csv.DictReader(inputs.open())]
    (out/'check.json').write_text(json.dumps(dict(model='EzHit',ok=len(result),failed=0,device=a.device,input=sha(inputs),output=sha(out/'scores.csv'),protocol=cfg['protocol']),indent=2))
if __name__=='__main__':main()
