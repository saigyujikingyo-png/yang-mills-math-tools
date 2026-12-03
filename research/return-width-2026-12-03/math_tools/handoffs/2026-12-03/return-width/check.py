"""Replay independently packaged source checks. Source reports are read-only."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
UP=HERE.parent/'moving-cut'
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')


def run():
    if not __debug__:raise RuntimeError('Do not disable assertions')
    parser=argparse.ArgumentParser()
    for arg in ('lean','full'):
        parser.add_argument('--'+arg,action='store_true')
    args=parser.parse_args()
    files=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(files)==135
    for row in files:
        h,path=row.split('  ',1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    print('135 pinned input files match',flush=True)
    for name in ('sphere','check_wall','labels','width','windows'):
        output=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],cwd=ROOT,env=ENV)
        assert json.loads(output)==json.loads((HERE/(name+'.json')).read_text()),name
        print(name,'replayed',flush=True)
    if args.lean:
        s=(HERE/'ReturnWidth.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==20
        s+='\n'+''.join('#print axioms ReturnWidth.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,
                   env=ENV,cwd=ROOT/'math_tools/lean')
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('ReturnWidth.'+n in out.stdout for n in names)
        print('20 additional Lean scalar checks without sorryAx',flush=True)
    if args.full:
        sp.run([sys.executable,'-B',UP/'check.py','--full']+(['--lean'] if args.lean else []),
                cwd=ROOT,env=ENV,check=True)
    if args.full and args.lean:
        sp.run([sys.executable,'-B',UP.parent/'return-current'/'check.py','--lean'],cwd=ROOT,env=ENV,check=True)
    print('Return width checks completed',flush=True)


if __name__=='__main__':run()
