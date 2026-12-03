"""Check local files first. Optional remote comparison and replays use no existing scratch data."""
import argparse
import os
import re
import subprocess as sp
import sys
import tempfile
from pathlib import Path
from io import BytesIO
from zipfile import ZipFile
from hashlib import sha256
import json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
def pinned(fetch):
    rows=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(rows)==87
    for line in rows:
        digest,name=line.split('  ',1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    if fetch:
        from urllib.request import urlopen
        for slug,(ref,digest,n) in json.loads((HERE/'upstream.json').read_text()).items():
            url=('https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/'
                 f'{ref}/research/propagated-inner-arms-2026-12-03/wilson-{slug}-2026-12-03.zip')
            with urlopen(url,timeout=90) as response:buf=response.read()
            assert sha256(buf).hexdigest()==digest
            with ZipFile(BytesIO(buf)) as z:
                assert len(z.namelist())==n
                assert all((ROOT/key).read_bytes()==z.read(key) for key in z.namelist())
            print('public',slug,n,digest,flush=True)
def lean():
    src=(HERE/'Arms.lean').read_text()
    names=re.findall(r'^theorem (\w+)',src,re.M)
    assert len(names)==25
    src+=''.join('\n#print axioms ArmCut.'+x for x in names)+'\n'
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=ROOT,capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('ArmCut.'+x in p.stdout for x in names)
    print('25 scalar checks, no sorryAx',flush=True)
def replay(mode,jobs):
    from engine import run
    import linear,mix
    with tempfile.TemporaryDirectory() as td:
        a=Path(td)/'original';b=Path(td)/'update'
        a.mkdir();b.mkdir()
        run(a,mode,jobs)
        linear.replay(a,mode)
        mix.generate(b,mode,jobs)
        mix.reduce(a,b,mode)
def main():
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--lean',action='store_true')
    p.add_argument('--replay',choices=['sample','full'])
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    assert a.jobs>0
    pinned(a.fetch)
    for name in ['cut-balance','radial-cap','star-deletion','cut-stability']:
        sp.run([sys.executable,'-B',str(HERE.parent/name/'check.py'),*(['--lean'] if a.lean else [])],check=True,cwd=ROOT)
    for name in ['support','cross','defect','strength','measure','contrast','stability']:
        x=sp.check_output([sys.executable,'-B',str(HERE/(name+'.py'))],cwd=ROOT)
        assert x==(HERE/(name+'.json')).read_bytes(),name
        print(name,'byte-for-byte OK',flush=True)
    if a.lean:lean()
    if a.replay:replay(a.replay,a.jobs)
if __name__=='__main__':main()
