"""Export the unfilled measurement identities. Rejoin verified scores only from a separate compatible V4 run."""
import argparse,csv,gzip,sys,shutil,subprocess,tempfile,math
from pathlib import Path
from table3_merge import update,load
from table3_queue import models
from replay import stage
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('method',choices=list(models));parser.add_argument('dataset')
    parser.add_argument('output',type=Path,help='new working folder')
    parser.add_argument('--snapshot',type=Path)
    parser.add_argument('--verified-evidence',type=Path,help='Run the native checkpoint and identity checks first')
    a=parser.parse_args()
    home=Path(__file__).resolve().parent.parent
    dest=a.output.resolve()
    dest.mkdir(parents=True,exist_ok=False)
    with gzip.open(home/'review/queue.csv.gz','rt',encoding='utf8')as s:
        records=[r for r in csv.DictReader(s)if r['method']==a.method and r['dataset_id']==a.dataset and r['status']=='blocked']
    if not records:raise ValueError('No pending measurement in this scope')
    with (dest/'pending.csv').open('w',encoding='utf-8-sig',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=list(records[0]));wr.writeheader();wr.writerows(records)
    print(len(records),'measurement rows',len({(r['group'],r['sequence_hash'])for r in records}),'positions')
    if not a.verified_evidence:return
    if not a.snapshot:parser.error('--snapshot required for merging')
    w=dest/'work';stage(home,a.snapshot.resolve(),w)
    ev=load(a.verified_evidence)
    keys=['dataset_id','subtask','sample_id','sequence_hash','group','model']
    known={tuple(r[k]for k in keys):r for r in records}
    assert {'output_sha256','prediction_key','score','prediction_status','source',*keys}.issubset(set(ev.columns))
    for r in ev.to_dict('records'):
        x=known[tuple(r[k]for k in keys)]
        assert r['prediction_status']=='OK'and math.isfinite(float(r['score']))
        assert len(r['output_sha256'])==64 and r['source']not in ('','missing')
        if x['input_key']:assert x['input_key']==r['prediction_key']
    f=w/f'08_{a.dataset}_{a.method}.csv.gz'
    ev.to_csv(f,index=False)
    update(w,f)
    print('Review the new source logs and regenerate issues_input.json before issuing a new delivery.')
    subprocess.run([sys.executable,str(Path(__file__).with_name('run.py')),str(w/'benchmark1'),str(w/'preview')],check=True)
if __name__=='__main__':main()
