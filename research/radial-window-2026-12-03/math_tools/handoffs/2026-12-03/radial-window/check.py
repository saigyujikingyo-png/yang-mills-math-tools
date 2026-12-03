"""Read-only replay for the radial-window packet."""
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
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')

def main():
    if not __debug__:raise ValueError('enable Python assertions')
    p=argparse.ArgumentParser()
    for k in ('full','lean'):p.add_argument('--'+k,action='store_true')
    a=p.parse_args()
    files=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(files)==226
    for line in files:
        h,f=line.split('  ',1)
        assert sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    print('225 upstream and one additional source files match',flush=True)
    for name in ('uniform','electric','verify_sphere','radial','kernel'):
        raw=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],env=ENV,cwd=ROOT)
        assert json.loads(raw)==json.loads((HERE/(name+'.json')).read_text())
        print(name,'replay passed',flush=True)
    if a.lean:
        s=(HERE/'Radial.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==20
        text=s+''.join('#print axioms RadialWindow.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],text=True,input=text,
            capture_output=True,env=ENV,cwd=ROOT/'math_tools/lean')
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('RadialWindow.'+n in out.stdout for n in names)
        print('20 scalar identities checked without sorryAx',flush=True)
    if a.full:
        sp.run([sys.executable,'-B',HERE.parent/'radial-contrast'/'check.py','--full']+(['--lean'] if a.lean else []),
            env=ENV,cwd=ROOT,check=True)
    print('Radial-window replay passed.',flush=True)

if __name__=='__main__':main()
