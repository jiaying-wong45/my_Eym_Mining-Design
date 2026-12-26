"""Join V4 B03 to source measurement IDs. Validate named products, full sequence and groups."""
import csv,io,json,gzip,sys,zipfile,collections,hashlib,shutil
from pathlib import Path
from rdkit import Chem,RDLogger
from rdkit.Chem import rdMolDescriptors
RDLogger.DisableLog('rdApp.warning')
def load(file):
    with (gzip.open if file.suffix=='.gz'else open)(file,'rt',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def can(s):return Chem.MolToSmiles(Chem.MolFromSmiles(s))
def rxn(r,g,ref):
    sub=r['substrate_smiles'];prod=r['product_smiles'].replace(' | ','.')
    if g=='0':
        assert r['products']=='Butyric Acid | p-Nitrophenol'
        assert ref['raw_reaction_smiles']==sub+'>>'+r['product_smiles']
        value=ref['reaction_smiles']
        assert can(value.split('>>')[0])==can(sub+'.O') and can(value.split('>>')[1])==can(prod)
    elif g=='1':
        assert r['products'].replace('–','-')=='N-succinyl-Ala-Ala-Pro-Phe | p-Nitroaniline'
        assert r['substrates']=='N-succinyl-Ala-Ala-Pro-Phe-p-nitroanilide'
        assert sub.count('C(=O)NC3=CC=C(C=C3)[N+](=O)[O-]')==1
        # The named acid is absent from the SMILES column. Retain every stereocentre.
        acid=sub.replace('C(=O)NC3=CC=C(C=C3)[N+](=O)[O-]','C(=O)O')
        value=can(sub)+'.O>>'+can(acid)+'.'+can(prod)
    elif g=='11':
        assert r['products']=='2-Bromoethanol | Bromide ion' and r['substrates']=='1,2-Dibromoethane'
        value=can(sub)+'.O>>'+can(prod)+'.[H+]'
    else:
        # Same study, ETH dissertation ch.3 table 3.S6 explicitly gives D to L.
        assert g=='16' and r['doi']=='10.1002/bit.27449' and r['substrates']=='D-ornithine' and r['products']=='L-ornithine'
        assert r['solvent_name']=='Methanol' and r['solvent_concentration']in ('10','20','40')
        value=can(sub)+'>>'+can(prod)
    def formula(x):return rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(x))
    l,p=value.split('>>')
    assert formula(l)==formula(p) and can(l)!=can(p)
    return value
def main(w):
    p=w.parents[2];v=w/'resources/02-benchmark_v4/EnzLoop/benchmark_v4'
    q=[r for r in load(w/'queue.csv.gz')if r['dataset_id']=='B03' and r['method']=='F02']
    m=load(p/'results/final_data_completion/new_b03_reaction_mappings.csv')
    obs={r['observation_id']:r for r in load(v/'data/observations/B03/B03_kcat.csv')}
    with zipfile.ZipFile(p/'output/测试集.zip')as z:
        source={r['measurement_id']:r for r in csv.DictReader(io.TextIOWrapper(z.open('B03_OrganiZymeDB/measurements.csv'),encoding='utf-8-sig'))}
    ref,=[s for s in m if s['literature']=='10.1002/pro.2271' and s['assay_id']=='Activity - Michaelis-Menten']
    links=[];tasks=collections.defaultdict(dict)
    for x in q:
        g=x['group'];sample=x['sample_id'];num=sample.split(':')[-1];r=source[num];s=obs[sample];seq=s['protein_sequence']
        assert x['subtask']=='native_kcat' and s['source_record_locator'].startswith('measurement_id='+num+';')
        assert r['doi']==s['source_study_id'] and r['property']=='Activity - Michaelis-Menten'
        assert float(r['measured_value'])==float(s['source_measured_value'])
        assert r['substrate_smiles']==s['substrate_smiles'] and r['products']==s['reaction_information']
        assert sha(seq)==s['protein_sequence_hash'] and sha(seq)[:20]==x['sequence_hash']
        assert 'VERIFIED' in s['sequence_evidence_level']
        reaction=rxn(r,g,ref)
        key=sha('EzHit|'+seq+'|'+reaction)[:20]
        tasks[g][key]=dict(prediction_key=key,sequence=seq,reaction_smiles=reaction)
        direct=[a for a in m if a['assay_id']==r['property'] and a['literature']==r['doi']and a['raw_reaction_smiles']==r['substrate_smiles']+'>>'+r['product_smiles']]
        links.append({**{k:x[k] for k in ['dataset_id','subtask','sample_id','sequence_hash','group']},'measurement_id':num,'doi':r['doi'],'source_locator':s['source_record_locator'],'sequence_evidence':s['sequence_evidence_level'],'author_wt':r['mutation']=='WT','database_id':r['database_id'],'direct_mapping':bool(direct),'reaction_smiles':reaction,'prediction_key':key,'review':{'0':'author products + matched hydrolysis','1':'named peptide acid restored from conserved stereochemistry, author p-nitroaniline','11':'author products + water and proton balance','16':'D to L per substrate, products and ETH 20.500.11850/122042 Table 3.S6 (procedure field contradictory)'}[g],'endpoint_note':'procedure mentions kcat/Km, original D labels preserved'if 'kcat/Km'in r['procedure']else ''})
    print({g:len(t)for g,t in tasks.items()},len(links),sum(r['direct_mapping']for r in links))
    assert len(links)==73 and sum(map(len,tasks.values()))==35
    def write(f,rows):
        with (gzip.open if f.suffix=='.gz'else open)(f,'wt',encoding='utf8',newline='')as stream:
            wr=csv.DictWriter(stream,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    write(w/'review/B03_join.csv.gz',links)
    actual=json.loads((v/'server_predictions/EzHit/reaction_compatibility_v4_valid.manifest.json').read_bytes())
    for name,groups in [('hitpilot',['0']),('hitmain',['1','11','16'])]:
        d=w/'jobs'/name;d.mkdir(exist_ok=True)
        write(d/'inputs.csv',[row for g in groups for row in tasks[g].values()])
        (d/'expected.json').write_text(json.dumps({k:actual[k]for k in ['resource_sha256','flags','protocol']},indent=2))
        for s in [w/'eval/hit_worker.py',w/'EnzyMind-main/models/ab/ezhit.py',w/'EnzyMind-main/models/ab/settings.py']:shutil.copyfile(s,d/s.name)
        prefix=d.relative_to(p).as_posix()+'/';out=prefix+'out'
        base='/data/L202500764/EnzLoop/benchmark/table2/'
        def args(cuda):
            return [base+'envs/ezhit/bin/python' if cuda else str(p/'.venv-test/Scripts/python.exe'),prefix+'hit_worker.py','--device','cuda' if cuda else 'cpu','--out',out,'--base',base+'models/EzHit' if cuda else 'data/tools/ezhit']
        manifest=dict(inputs=[prefix+k for k in ['inputs.csv','expected.json','ezhit.py','settings.py','hit_worker.py']],remote=args(True),local=args(False),output=out,publish=dict(directory=out,files=['check.json']))
        (d/'cci_job.json').write_text(json.dumps(manifest,indent=2))
if __name__=='__main__':main(Path(sys.argv[1]).resolve())
