"""Read-only checks. Use --full for the fixed input and --lean for elementary algebra."""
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
    if not __debug__:raise ValueError("do not disable assertions")
    parser=argparse.ArgumentParser()
    for k in ('full','lean'):parser.add_argument('--'+k,action='store_true')
    a=parser.parse_args()
    files=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(files)==246
    for line in files:
        h,f=line.split('  ',1)
        assert sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    print('246 upstream files match',flush=True)
    for name in ('tube','local','shift','spatial'):
        raw=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],env=ENV,cwd=ROOT)
        assert json.loads(raw)==json.loads((HERE/(name+'.json')).read_text())
        print(name,'replay passed',flush=True)
    if a.lean:
        s=(HERE/'Tube.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==24
        text=s+''.join('#print axioms RitzTube.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],text=True,input=text,
            capture_output=True,env=ENV,cwd=ROOT/'math_tools/lean')
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('RitzTube.'+n in out.stdout for n in names)
        print('24 scalar identities checked without sorryAx',flush=True)
    if a.full:
        for s,args in [('ritz.py',[]),('check.py',['--full']+(['--lean'] if a.lean else []))]:
            sp.run([sys.executable,'-B',HERE.parent/'unfolded-cone'/s]+args,env=ENV,cwd=ROOT,check=True)
    print('Ritz tube replay passed.',flush=True)
if __name__=='__main__':main()
