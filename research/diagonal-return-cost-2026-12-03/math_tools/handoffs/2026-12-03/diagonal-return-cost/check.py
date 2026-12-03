"""Read-only replay for the diagonal-return-cost packet."""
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
    assert len(files)==213
    for line in files:
        h,f=line.split('  ',1)
        assert sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    print('207 upstream and six additional source files match',flush=True)
    for name in ('price','cone','height'):
        raw=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],env=ENV,cwd=ROOT)
        assert json.loads(raw)==json.loads((HERE/(name+'.json')).read_text())
        print(name,'replay passed',flush=True)
    if a.lean:
        s=(HERE/'Cost.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==15
        text=s+''.join('#print axioms DiagonalCost.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],text=True,input=text,
            capture_output=True,env=ENV,cwd=ROOT/'math_tools/lean')
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('DiagonalCost.'+n in out.stdout for n in names)
        print('15 scalar identities checked without sorryAx',flush=True)
    if a.full:
        other=HERE.parent/'height-table'
        r=sp.check_output([sys.executable,'-B',other/'short.py'],env=ENV,cwd=ROOT)
        assert json.loads(r)==json.loads((other/'short.json').read_text())
        print('SHORT independently replayed',flush=True)
        sp.run([sys.executable,'-B',HERE.parent/'diagonal-table'/'check.py','--full']+(['--lean'] if a.lean else []),
            env=ENV,cwd=ROOT,check=True)
    print('Diagonal-return-cost replay passed.',flush=True)

if __name__=='__main__':main()
