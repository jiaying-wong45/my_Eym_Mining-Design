"""Find rank-1 full-length AF2 chains in the same V4 auxiliary archive."""
import sys,csv,hashlib,json,collections,gzip
from pathlib import Path
from table3_dekp import chain
from table3_ez import load_json,h
from table3_queue import digest
def stream(f):
    with (gzip.open if f.suffix=='.gz'else open)(f,'rt',encoding='utf-8-sig')as s:yield from csv.DictReader(s)
def a01(w,v,z):
    import json,collections
    d=w/'packed/a01struct';d.mkdir(exist_ok=True)
    work=z/'A01/work';cfg=load_json(work/'prepare.json')
    meta={r['prediction_key']:r for r in stream(z/'docking_v4/reports/A01/complex_audit.csv')}
    lookup={r['seq_hash']:r for r in stream(v/'structure_manifest.csv')}
    matrices={r['Dock Index']:r for r in stream(work/'data.csv')}
    enzymes=list(stream(work/'Enzymes.csv'))
    found={};records={}
    for r in stream(work/'mapping.csv'):
        if r['error_code']:continue
        di=r['Dock Index'];row=meta[r['prediction_key']]
        seq=enzymes[int(matrices[di]['Enzyme Index'])]['Protein sequence'];k=h(seq,20)
        if k in found:continue
        item=lookup.get(k[:16],{})
        if item.get('status')!='OK_EXACT_MATCH':continue
        assert item['uniprot_id']==Path(row['protein_path']).stem
        assert row['identity_audit']=='PASS' and row['protein_sequence']==seq and row['Dock Index']==r['original_dock_index']
        assert not row['receptor_excluded_residue']and row['alphafill_applied']=='False'
        src=work/f'Structure/complex/{di}.pdb'
        assert digest(src)==row['complex_sha256']==cfg['complex_hashes'][di]
        lines=src.read_text().splitlines()[:int(row['protein_atoms'])]
        assert all(t.startswith('ATOM  ')for t in lines)
        f=d/(k+'.pdb')
        content=('\n'.join(lines)+'\nTER\nEND\n').encode('ascii')
        if f.exists():assert f.read_bytes()==content
        else:f.write_bytes(content)
        assert chain(f,digest(f))==seq
        found[k]=(seq,f,digest(f))
        records[k]=dict(sequence_hash=k,uniprot=item['uniprot_id'],protein_sha256=row['protein_sha256'],complex_sha256=row['complex_sha256'],native_dock_index=di,atoms=len(lines),extracted_sha256=digest(f))
    (w/'review/A01_chains.json').write_text(json.dumps(records,indent=2))
    print('verified complete ATOM records',len(found))
    return found
def make(w,group):
    p=w.parents[2];v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4';z=v/'auxiliary/v4_auxiliary/structures'
    files={};counts=collections.Counter()
    for ds in ['A08','A13','additional','halo','B04/cage']:
        for file in (z/ds/'structures').glob('*.pdb'):
            ch=digest(file)
            try:seq=chain(file,ch)
            except (AssertionError,UnicodeError):continue
            if not seq or '?'in seq:continue
            key=h(seq,20)
            if key!=file.stem:continue
            files.setdefault(key,(seq,file,ch))
    if group=='a01':files=a01(w,v,z)
    print('full identity chains',len(files),flush=True)
    sets={'a01':{'A01'},'a08':{'A08'},'halo':{'A05','A06'},'others':{'A01','B04','A09','A10','A14'}}
    ids={(x['dataset_id'],x['subtask'],x['sample_id'],x['sequence_hash']) for x in stream(w/'queue.csv.gz') if x['method']=='F08' and x['dataset_id'] in sets[group]and x['sequence_hash']in files}
    records={}
    for r in stream(v/'labels_v4/DEKP_v4_label_map.csv'):
        if (r['dataset_id'],r['subtask'],r['sample_id'],r['sequence_hash']) in ids and r['dekp_key']:
            records[r['dekp_key']]=(r['sequence_hash'],r['substrate_smiles'])
    prior={r['prediction_key']for name in ['dkpilot','dkmain','dklow']for r in load_json(w/'jobs'/name/'request.json')['rows']}
    tasks={}
    for r in stream(v/'model_inputs_v4/DEKP_v4_kcat.csv'):
        k=r['prediction_key']
        if k not in records or k in prior:continue
        code,smiles=records[k];seq,file,sh=files[code]
        assert r['sequence']==seq and r['substrate_smiles']==smiles and h(seq,20)==code
        tasks[k]=dict(prediction_key=k,sequence=seq,sequence_id=h(seq,64),substrate_smiles=smiles,pdbpath=file.relative_to(p).as_posix(),structure_status='exact_chain',structure_sha256=sh)
        counts[r['source_datasets']]+=1
    print(group,len(ids),len(tasks),counts,flush=True)
    if not tasks:return
    name='af'+group
    d=w/'jobs'/name;d.mkdir(exist_ok=True)
    cfg=load_json(p/'results/EnzyMind_P2/resources_v1/runtime.json')['DEKP']
    req=dict(model='DEKP',scope='Table3_D_'+name,kind='legacy',units_verified=True,rows=list(tasks.values()),assets=cfg['assets'])
    worker='tools/enzymind_p2_worker.py';prefix=d.relative_to(p).as_posix()+'/'
    request=prefix+'request.json';outdir=prefix+'out'
    def cmd(dev):return [cfg['remote_python'] if dev=='cuda' else str(w/'venv/Scripts/python.exe'),worker,'--device',dev,'--root',cfg['remote_root'] if dev=='cuda' else 'results/EnzyMind_P2/resources_v1','--request',request,'--out',outdir]
    manifest=dict(inputs=[worker,request]+sorted(set(x['pdbpath']for x in tasks.values())),remote=cmd('cuda'),local=cmd('cpu'),output=outdir,publish=dict(directory=outdir,files=['check.json']))
    for f,obj in [('request.json',req),('cci_job.json',manifest)]:
        if (d/f).exists():assert load_json(d/f)==obj
        else:(d/f).write_text(json.dumps(obj,indent=2),encoding='utf8')
if __name__=='__main__':make(Path(sys.argv[1]).resolve(),sys.argv[2])
