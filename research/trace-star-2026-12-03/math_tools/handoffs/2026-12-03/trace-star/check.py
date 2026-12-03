"""Replay field, exact rational and inherited checks on an unpacked release."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')

def run(file,*args):
    subprocess.run([sys.executable,'-B',str(file),*args],check=True,cwd=ROOT,env=ENV)

def main():
    if not __debug__:raise ValueError('enable assertions')
    p=argparse.ArgumentParser()
    for k in ('full','lean','raw'):p.add_argument('--'+k,action='store_true')
    flags=p.parse_args()
    lines=(HERE/'inputs.sha256').read_text().splitlines()
    for line in lines:
        h,name=line.split('  ',1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==h,name
    print(len(lines),'fixed inputs match',flush=True)
    for key in ('star','angle','fibre','control'):
        got=subprocess.check_output([sys.executable,'-B',str(HERE/(key+'.py'))],cwd=ROOT,env=ENV)
        assert json.loads(got)==json.loads((HERE/(key+'.json')).read_text()),key
    for key in ('frames','split'):
        run(HERE/(key+'.py'),*(['--raw','--compare'] if flags.raw else []))
    if flags.lean:
        src=(HERE/'TraceStar.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==11
        query=src+''.join('#print axioms TraceStar.'+n+'\n' for n in names)
        proof=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=query,text=True,
            capture_output=True,cwd=ROOT/'math_tools/lean',env=ENV)
        if proof.returncode:raise RuntimeError(proof.stdout+proof.stderr)
        assert 'sorryAx' not in proof.stdout and all('TraceStar.'+n in proof.stdout for n in names)
        print('11 local Lean identities',flush=True)
    if flags.full:
        run(HERE.parent/'edge-dual/check.py','--full',*(['--lean'] if flags.lean else []))
    print('Trace-star replay passed.',flush=True)

if __name__=='__main__':main()
