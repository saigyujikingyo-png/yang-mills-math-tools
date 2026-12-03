"""Offline audit by default. No chain writes. --fetch checks the one upstream ZIP."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import argparse
import json
import os
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
UPSTREAM=('https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/'
          'ab9e667290387d81f5742f636cb7df0c87d11117/research/propagated-inner-arms-2026-12-03/'
          'wilson-midpoint-cells-2026-12-03.zip')
def command(path,*args):
    return [sys.executable,'-B',str(path),*args]
def fetch():
    from urllib.request import urlopen
    with urlopen(UPSTREAM,timeout=90) as response:
        data=response.read()
    assert sha256(data).hexdigest()=='40be221c74832f07dcf4b3d812477a9618c09efcfd4e9c3abb1056f935a37dfc'
    with ZipFile(BytesIO(data)) as z:
        assert len(z.namelist())==16
        for name in z.namelist():
            assert (ROOT/name).read_bytes()==z.read(name),name
    print('16 original midpoint-cells files match the fixed public ZIP',flush=True)
def lean():
    src=(HERE/'Blocks.lean').read_text()
    names=re.findall(r'^theorem (\w+)',src,re.M)
    assert len(names)==14
    src+=''.join('\n#print axioms Blocks.'+x for x in names)+'\n'
    p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=ROOT,env=ENV,capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('Blocks.'+x in p.stdout for x in names)
    print('14 scalar Lean checks, no sorryAx',flush=True)
def main():
    if not __debug__:raise RuntimeError('Run without Python optimizations')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lean',action='store_true')
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--replay',choices=['sample','full'])
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    assert a.jobs>0
    lines=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(lines)==43
    for line in lines:
        h,path=line.split('  ',1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    assert sha256((HERE/'blocks.npz').read_bytes()).hexdigest()=='f921bb0fa02a3767b902702e4c1c2531510d2724e853a4d2c450c1bde41a34d8'
    print('43 upstream inputs and 6144 new frame summaries pinned',flush=True)
    if a.fetch:fetch()
    subprocess.run(command(HERE.parent/'midpoint-cells/check.py',*(['--lean'] if a.lean else [])),env=ENV,cwd=ROOT,check=True)
    if a.lean:lean()
    for name in ['audit','measure','budget','angles']:
        raw=subprocess.check_output(command(HERE/(name+'.py')),env=ENV,cwd=ROOT)
        assert raw==(HERE/(name+'.json')).read_bytes(),name
        if name=='measure':
            rows=[z for b in json.loads(raw)['boxes'] for s in b['slabs'] for z in s['rows']['Pz2']['6']['net_quarter']]
            assert len(rows)==12 and all(z['lo']<0<z['hi'] for z in rows)
        print(name,'byte-for-byte OK',flush=True)
    if a.replay:
        subprocess.run(command(HERE/'replay.py',a.replay,'--jobs',str(a.jobs)),env=ENV,cwd=ROOT,check=True)
if __name__=='__main__':main()
