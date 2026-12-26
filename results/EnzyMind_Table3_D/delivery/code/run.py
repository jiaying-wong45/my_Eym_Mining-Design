"""Run Table 3 on a local archive, an EnzyMind directory or its benchmark1 subfolder."""
from pathlib import Path
import tempfile, sys, shutil, zipfile, subprocess, argparse
from calc import DS,run
from view import render
from diagnose import diag
p=argparse.ArgumentParser()
p.add_argument('source',type=Path)
p.add_argument('target',type=Path)
a=p.parse_args()
if a.target.exists() and any(a.target.iterdir()):
    p.error("Choose a new output folder. Previous measurements are retained.")
with tempfile.TemporaryDirectory() as tmp:
    src=a.source
    if src.is_file():
        with zipfile.ZipFile(src) as z:
            for ds in DS:
                if ds=='A12':continue
                suffix='results/benchmark1/'+ds+'.csv.gz'
                found=[n for n in z.namelist() if n.endswith(suffix) and '__MACOSX' not in n]
                if len(found)!=1:raise ValueError('Expected a single file: '+suffix)
                with z.open(found[0]) as f,(Path(tmp)/(ds+'.csv.gz')).open('wb') as w:
                    shutil.copyfileobj(f,w)
        src=Path(tmp)
    elif (src/'results/benchmark1').is_dir():src=src/'results/benchmark1'
    run(src,a.target)
    subprocess.run([sys.executable,str(Path(__file__).with_name("check.py")),str(a.target)],check=True)
    diag(a.target)
    render(a.target)

