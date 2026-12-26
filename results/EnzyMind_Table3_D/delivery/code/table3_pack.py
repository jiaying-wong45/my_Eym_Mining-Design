"""Prepare exact archived A02 candidate complexes in full substrate groups."""
from pathlib import Path
import sys,json,csv,hashlib,zipfile,shutil,collections
from table3_ez import rows,index,h,load_json
from table3_queue import digest
def pack(w,stage):
    proj=w.parents[2]
    def rel(p):return p.relative_to(proj).as_posix()
    base=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4/auxiliary/v4_auxiliary/structures'
    cfg=load_json(base/'additional/A02/scores.csv.run_config.json')
    ad=w/'EnzyMind-main/models/ab'
    src=proj/'results/EnzyMind_P0/resources/EZSpecificity/source/src'
    assets=w/'packed/zenodo';asset=w/'packed/ez-v2.zip'
    if not asset.exists():
        with zipfile.ZipFile(asset.with_suffix('.tmp'),'w') as zipout:
            for name,ref in cfg['source_hashes'].items():
                assert digest(src/name)==ref
                zipout.write(src/name,'src/'+name)
            assert digest(assets/'src/example.ipynb')==cfg['notebook_sha256']
            assert digest(assets/'saved_model/model/run_0/models/best-checkpoint-v2.ckpt')==cfg['checkpoint_sha256']
            for name in ['src/example.ipynb','data/pretrain_model/grover_large.pt','saved_model/model/run_0/models/best-checkpoint-v2.ckpt','saved_model/model/run_0/complete-full-random-all-0-complex.yml']:
                zipout.write(assets/name,name)
        asset.with_suffix('.tmp').replace(asset)
    group=base/'docking_v4/reports/A02'
    inputs=index(rows(group/'selected_tasks.csv'),'prediction_key')
    cm=index(rows(group/'complex_manifest.csv'),'prediction_key')
    au=index(rows(group/'complex_audit.csv'),'prediction_key')
    assert cm.keys()==au.keys()
    done={x['prediction_key'] for x in rows(base/'additional/A02/scores.csv') if x['prediction_status']=='OK'}
    by=collections.defaultdict(list)
    for k,r in cm.items():
        if k in done:continue
        p=inputs[k]
        assert r['identity_audit']=='PASS' and p['ezspec_eligible']=='TRUE' and 'A02' in p['source_datasets']
        assert p['Protein sequence']==r['structure_sequence']==au[k]['protein_sequence']
        assert p['Substrate_SMILES']==r['structure_smiles']==au[k]['substrate_smiles']
        assert p['sequence_hash']==h(p['Protein sequence'],20)
        assert p['Dock Index']==r['Dock Index']==au[k]['Dock Index']
        by[int(p['Substrate Index'])].append(dict(p,complex_sha256=au[k]['complex_sha256']))
    ids=sorted(by)
    keys=ids[:1] if stage.startswith('pilot') else ids[1:]
    tasks=[x for key in keys for x in by[key]]
    js=w/'jobs'/stage
    js.mkdir(parents=True,exist_ok=True)
    print('queries',len(ids),'selected',len(keys),'positions',len(tasks))
    bundle=js/'request.zip'
    if not bundle.exists():
        with zipfile.ZipFile(bundle.with_suffix('.tmp'),'w')as z:
            z.writestr('pairs.json',json.dumps(tasks))
            for t in tasks:
                f=w/'packed'/(t['prediction_key']+'.pdb.gz')
                z.write(f,f.name)
        bundle.with_suffix('.tmp').replace(bundle)
    def write(p,x):p.write_text(json.dumps(x,indent=2),encoding='utf8')
    write(js/'request.json',dict(ds='A02',asset_hash=digest(asset),weight=cfg['checkpoint_sha256'],total=len(tasks),substrate_ids=keys))
    for s in ['ezspecificity.py','settings.py']:shutil.copyfile(ad/s,js/s)
    shutil.copyfile(w/'eval/ez_worker.py',js/'ez_worker.py')
    files=[js/'ez_worker.py',js/'ezspecificity.py',js/'settings.py',bundle,js/'request.json']
    for f in sorted((w/'packed/deps').glob('*.whl')):
        if f.name.startswith("xarray-2023.10.1"):continue
        (js/'deps').mkdir(exist_ok=True)
        shutil.copyfile(f,js/'deps'/f.name)
        files.append(js/'deps'/f.name)
    assert len(files)>=9
    command=[rel(js/'ez_worker.py'),'--out',rel(js/'out'),'--batch',rel(bundle)]
    if stage=='pilot':
        files.append(asset);command+=['--package',rel(asset)]
    cfg=dict(inputs=list(map(rel,files)),remote=['/data/L202500764/EnzLoop/benchmark/table2/envs/enzymecage/bin/python',*command,'--device','cuda'],
         local=[sys.executable,*command,'--device','cpu'],output=rel(js/'out'),publish=dict(directory=rel(js/'out'),files=['check.json']))
    write(js/'cci_job.json',cfg)
if __name__=='__main__':pack(Path(sys.argv[1]).resolve(),sys.argv[2])
