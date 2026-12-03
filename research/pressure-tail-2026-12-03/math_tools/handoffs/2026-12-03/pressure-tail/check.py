"""Run from a complete unpacked archive or the project root."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import subprocess as sp
import sys
from measure import BASE,ROOT,replay

def checksums(path,n):
    rows=(BASE/path).read_text().splitlines()
    assert len(rows)==n
    for row in rows:
        sha,name=row.split('  ',1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha,name
    print(path,n,'OK',flush=True)

def main():
    if not __debug__:raise RuntimeError("Use Python without -O")
    p=argparse.ArgumentParser()
    p.add_argument('--lean',action='store_true')
    p.add_argument('--full',action='store_true')
    p.add_argument('--replay',action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    checksums('inputs.sha256',54)
    checksums('frozen.sha256',3)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    for module in ['audit','measure']:
        got=sp.check_output([sys.executable,'-B',BASE/(module+'.py')],cwd=ROOT,env=env)
        assert json.loads(got)==json.loads((BASE/(module+'.json')).read_bytes()),module
        print(module,'OK',flush=True)
    if a.lean:
        src=(BASE/'PressureTail.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==20
        src+=''.join('\n#print axioms PressureTail.'+n for n in names)+'\n'
        proc=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,cwd=ROOT/'math_tools/lean',
                    text=True,capture_output=True,env=env)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        assert 'sorryAx' not in proc.stdout and all('PressureTail.'+n in proc.stdout for n in names)
        print('20 scalar Lean checks OK',flush=True)
    if a.full:
        cmd=[sys.executable,'-B',BASE.parent/'seed-envelope'/'check.py','--full']
        if a.lean:cmd.append('--lean')
        sp.run(cmd,env=env,cwd=ROOT,check=True)
    if a.replay:replay(a.jobs)

if __name__=='__main__':main()
