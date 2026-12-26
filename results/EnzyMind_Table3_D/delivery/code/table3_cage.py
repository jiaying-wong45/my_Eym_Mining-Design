"""Pair a source-verified WT with its exact V4 chain. Do not route mutants."""
import hashlib,gzip,csv,json,zipfile,sys,shutil
from pathlib import Path
def read(p):
    with (gzip.open if p.suffix=='.gz'else open)(p,'rt',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def h(s):return hashlib.sha256(s.encode()).hexdigest()
def make(w,name):
    src=w/'packed/cage/source/EnzymeCAGE-HEAD'
    mapper=src/'feature/pkgs/rxnmapper/models/transformers/albert_heads_8_uspto_all_1310k/pytorch_model.bin'
    if not mapper.exists():
        import io,tarfile
        sys.path.insert(0,str(w.parents[2]))
        from tools.enzymind_p0_assets import SplitArchive
        parts=sorted(Path(r'F:\wjy\复现内容').glob('*-03-02_EnzymeCAGE.tar.gz.part*'))
        with SplitArchive(parts)as stream,gzip.GzipFile(fileobj=io.BufferedReader(stream,1024**2),mode='rb')as gz,tarfile.open(fileobj=gz,mode='r|',stream=True,bufsize=128*1024)as t:
            for m in t:
                if m.name.endswith(mapper.relative_to(src).as_posix()):
                    assert m.size==3212952
                    mapper.write_bytes(t.extractfile(m).read());break
    assert mapper.stat().st_size==3212952
    v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4'
    assert all((src/x).is_file()for x in ('repro/run_feature_local.py','scripts/mining_utils.py','scripts/extract_p2rank_pockets.py','infer.py'))
    wt=[r for r in read(w/'review/B03_join.csv.gz') if r['author_wt']=='True']
    structure={s['seq_hash']:s for s in read(v/'structure_manifest.csv')}
    feasible=[x for x in wt if structure[x['sequence_hash'][:16]]['status']=='OK_EXACT_MATCH']
    assert len({r['sequence_hash']for r in feasible})==1 and all(r['database_id']=='UniProt: P0A3G2' for r in feasible)
    r=feasible[0];ident=r['sequence_hash']
    seq=next(x['protein_sequence']for x in read(v/'data/observations/B03/B03_kcat.csv')if x['observation_id']==r['sample_id'])
    assert h(seq)[:20]==ident
    rx=r['reaction_smiles'];uid='P0A3G2'
    k=h('EnzymeCAGE|'+seq+'|'+rx)[:20]
    d=w/'jobs'/name;d.mkdir(exist_ok=True)
    with (d/'input.csv').open('w',newline='')as f:
        wr=csv.writer(f);wr.writerow(['prediction_key','UniprotID','sequence','CANO_RXN_SMILES']);wr.writerow([k,uid,seq,rx])
    shutil.copyfile(v/f'auxiliary/v4_auxiliary/structures/additional/structures/{ident}.pdb',d/(uid+'.pdb'))
    for f in [w/'eval/cage_worker.py',w/'EnzyMind-main/models/ab/settings.py',w/'EnzyMind-main/models/ab/enzymecage.py']:shutil.copyfile(f,d/f.name)
    with zipfile.ZipFile(d/'assets.zip','w')as z:
        for f in sorted(src.rglob('*')):
            if not f.is_file():continue
            sub=f.relative_to(src).as_posix()
            if sub.startswith('repro/') and sub!='repro/run_feature_local.py':continue
            if sub.endswith(('.py','.yaml','.pth','.bin','.yml','.json','.txt')):z.write(f,sub)
    prefix=d.relative_to(w.parents[2]).as_posix()+'/';out=prefix+'out'
    def cmd(device):
        root='/data/L202500764/EnzLoop/benchmark/table2'
        return [root+'/envs/enzymecage/bin/python'if device=='cuda'else str(w/'venv/Scripts/python.exe'),prefix+'cage_worker.py','--out',out,'--device',device,'--base',root if device=='cuda'else 'benchmark/table2']
    files=[prefix+x for x in ['cage_worker.py','enzymecage.py','settings.py','input.csv',uid+'.pdb','assets.zip']]
    (d/'cci_job.json').write_text(json.dumps(dict(inputs=files,remote=cmd('cuda'),local=cmd('cpu'),output=out,publish=dict(directory=out,files=['check.json'])),indent=2))
    print(len(wt),len(feasible),(d/'assets.zip').stat().st_size)
if __name__=='__main__':make(Path(sys.argv[1]).resolve(),sys.argv[2])
