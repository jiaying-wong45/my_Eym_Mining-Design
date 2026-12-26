"""Offline replay from the frozen wide table, measured keys and native score records."""
import argparse,sys,csv,zipfile,shutil,subprocess,tempfile,json,os,hashlib,gzip
from pathlib import Path
from table3_merge import update,load
from table3_queue import digest
from core import DS,F
import pandas as pd
import numpy as np
def identity(f):
    with (gzip.open if f.suffix=='.gz'else open)(f,'rt',encoding='utf-8-sig')as s:
        return hashlib.sha256(s.read().encode()).hexdigest()
def stage(package,original,work):
    src=work/'EnzyMind-main/results/benchmark1'
    src.mkdir(exist_ok=True,parents=True)
    expected=json.loads((package/'review/frozen.json').read_text())
    if original.is_file():
        with zipfile.ZipFile(original) as z:
            for fn in expected:
                loc,=[n for n in z.namelist() if n.endswith('results/benchmark1/'+fn)and '__MACOSX'not in n]
                (src/fn).write_bytes(z.read(loc))
    else:
        if (original/'results/benchmark1').is_dir():original=original/'results/benchmark1'
        for fn in expected:shutil.copyfile(original/fn,src/fn)
    for fn,hashval in expected.items():assert digest(src/fn)==hashval,'Wrong baseline '+fn
    shutil.copytree(src,work/'benchmark1')
    shutil.copytree(package/'review',work/'review')
    for f in sorted((package/'evidence').glob('*.csv.gz')):
        update(work,f)
        assert identity(work/'batches'/f.name)==identity(package/'batches'/f.name),'Batch changed '+f.name
    for ds in DS:
        if ds=='A12':continue
        fn=ds+'.csv.gz'
        assert identity(work/'benchmark1'/fn)==json.loads((package/'review/merged.json').read_text())[fn],fn
def main():
    p=argparse.ArgumentParser()
    p.add_argument('snapshot',type=Path);p.add_argument('target',type=Path)
    p.add_argument('--verify-inputs-only',action='store_true')
    a=p.parse_args()
    code=Path(__file__).resolve().parent;package=code.parent
    target=a.target.resolve()
    if target.exists():p.error('Use a new output directory')
    target.parent.mkdir(parents=True,exist_ok=True)
    for loc,expected in json.loads((package/'review/files.json').read_text()).items():
        assert digest(package/loc)==expected,loc
    with tempfile.TemporaryDirectory(dir=target.parent)as tmp:
        work=Path(tmp)
        stage(package,a.snapshot.resolve(),work)
        print('All merged data match the delivery.')
        if a.verify_inputs_only:return
        subprocess.run([sys.executable,str(code/'run.py'),str(work/'benchmark1'),str(work/'output')],check=True)
        subprocess.run([sys.executable,str(code/'accept_table3.py'),str(package/'review/baseline'),str(work/'output')],check=True)
        ref=pd.read_csv(package/'cells.csv').sort_values(['dataset','method'])
        new=pd.read_csv(work/'output/cells.csv').sort_values(['dataset','method'])
        fields=['dataset','method','n','N','q','Q','pairs','status']
        assert ref[fields].equals(new[fields])
        np.testing.assert_allclose(ref.value,new.value,rtol=0,atol=1e-8,equal_nan=True)
        shutil.copytree(work/'output',target)
        print('Verified all 320 cells')
if __name__=='__main__':main()
