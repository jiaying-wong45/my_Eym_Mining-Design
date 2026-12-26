"""Check the complete V4 chain against the full assay sequence before staging the frozen worker."""
import csv,sys,json,hashlib,shutil,collections,functools
from pathlib import Path
from table3_ez import rows,load_json,h
from table3_queue import digest
from table3_merge import load
AA=dict(zip("ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),"ARNDCEQGHILKMFPSTWYV"))
@functools.lru_cache(None)
def chain(file,expected):
    assert digest(file)==expected
    residues={}
    for line in file.open():
        if line.startswith('ATOM  ') and line[12:16].strip()=='CA':
            k=line[21:27]
            assert k not in residues
            residues[k]=AA.get(line[17:20],'?')
    assert len({k[0]for k in residues})==1
    return ''.join(residues.values())
def prepare(w):
    p=w.parents[2];v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4'
    cfg=load_json(p/'results/EnzyMind_P2/resources_v1/runtime.json')['DEKP']
    for file in ['dekp.py','settings.py']:
        assert digest(w/'EnzyMind-main/models/ab'/file)==cfg['assets']['ab/'+file]
    keys=['dataset_id','subtask','sample_id','sequence_hash']
    q=load(w/'queue.csv.gz');q=q[q.method=='F08'].merge(load(v/'labels_v4/DEKP_v4_label_map.csv'),on=keys,validate='m:1')
    inp=load(v/'model_inputs_v4/DEKP_v4_kcat_structured_ugt.csv')
    assert not inp.prediction_key.duplicated().any()
    n=q.merge(inp,left_on=['dekp_key','sequence_hash','substrate_smiles'],right_on=['prediction_key','sequence_hash','substrate_smiles'],validate='m:1')
    tasks={};states=collections.Counter()
    for r in n.itertuples():
        f=v/'DEKP_structures/reference_pdb'/Path(r.pdbpath).name
        assert r.sequence==r.Sequence and r.substrate_smiles==r.SMILES==r.Smiles and h(r.sequence,20)==r.sequence_hash
        assert r.dataset_id in r.source_datasets and r.structure_status=='READY'
        if chain(f,r.pdb_sha256)!=r.sequence:
            states[r.dataset_id,'inexact']+=1;continue
        assert r.structure_source=='AFDB_EXACT'
        states[r.dataset_id,'exact']+=1
        tasks[r.prediction_key]=dict(prediction_key=r.prediction_key,sequence=r.sequence,sequence_id=h(r.sequence,64),substrate_smiles=r.SMILES,pdbpath=f.relative_to(p).as_posix(),structure_status='exact_chain',structure_sha256=r.pdb_sha256)
    print(states,'unique',len(tasks))
    pending=n[n.prediction_key.isin(tasks)]
    a=pending[pending.dataset_id=='A15']
    pilot=set(a.loc[a.group==a.group.iloc[0],'prediction_key'])
    part2=set(a.prediction_key)-pilot
    for name,ids in [('dkpilot',pilot),('dkmain',part2),('dklow',set(tasks)-pilot-part2)]:
        d=w/'jobs'/name;d.mkdir(exist_ok=True)
        req=dict(model='DEKP',scope='Table3_D_'+name,kind='legacy',units_verified=True,rows=[tasks[k]for k in sorted(ids)],assets=cfg['assets'])
        assert req['rows']
        worker='tools/enzymind_p2_worker.py'
        prefix=d.relative_to(p).as_posix()+'/'
        request=prefix+'request.json';out=prefix+'out'
        files=sorted(set(tasks[k]['pdbpath']for k in ids))
        def command(device):
            return [cfg['remote_python'] if device=='cuda' else str(w/'venv/Scripts/python.exe'),worker,'--device',device,'--root',cfg['remote_root'] if device=='cuda' else 'results/EnzyMind_P2/resources_v1','--request',request,'--out',out]
        manifest=dict(inputs=[worker,request]+files,remote=command('cuda'),local=command('cpu'),output=out,publish=dict(directory=out,files=['check.json']))
        for filename,obj in [('request.json',req),('cci_job.json',manifest)]:
            if (d/filename).exists():assert load_json(d/filename)==obj
            else:(d/filename).write_text(json.dumps(obj,indent=2),encoding='utf8')
        print(name,len(ids),len(files))
if __name__=='__main__':prepare(Path(sys.argv[1]).resolve())
