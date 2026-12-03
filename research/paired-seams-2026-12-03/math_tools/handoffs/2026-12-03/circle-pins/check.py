"""Reproduce in a clean unpacked tree. No downloads or archive writes."""
import argparse
import hashlib
import os
import re
import subprocess as sp
import sys
import json
from measure import BASE,ROOT,replay

def sums(file,n):
    lines=(BASE/file).read_text().splitlines()
    assert len(lines)==n
    for line in lines:
        digest,name=line.split('  ',1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    print(file,n,'OK',flush=True)

def main():
    if not __debug__:raise RuntimeError('Enable Python assertions')
    p=argparse.ArgumentParser()
    for name in ('full','lean','replay'):p.add_argument('--'+name,action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    sums('inputs.sha256',98)
    sums('frozen.sha256',3)
    for module in ('measure','radial','audit'):
        out=sp.check_output([sys.executable,'-B',BASE/(module+'.py')],env=env,cwd=ROOT)
        src=json.loads((BASE/(module+'.json')).read_bytes())
        obj=json.loads(out)
        if module=='radial':
            assert len(src)==len(obj)==6
            for row,ref in zip(obj,src):
                assert row['p']==ref['p'] and row['q']==ref['q']
                for k in ('KL','h','restored_KL','restored_h','constant_half'):
                    assert abs(row[k]-ref[k])<2.e-8
        else:assert obj==src,module
        print(module,'OK',flush=True)
    sp.run([sys.executable,'-B',BASE/'pins.py','test'],env=env,cwd=ROOT,check=True)
    if a.lean:
        src=(BASE/'CirclePins.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==20
        src+=''.join('\n#print axioms CirclePins.'+n for n in names)+'\n'
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],cwd=ROOT/'math_tools/lean',
                 input=src,text=True,capture_output=True,env=env)
        if r.returncode:raise RuntimeError(r.stdout+r.stderr)
        assert 'sorryAx' not in r.stdout and all('CirclePins.'+n in r.stdout for n in names)
        print('20 scalar Lean checks OK',flush=True)
    if a.full:
        for name in ('thermal-return','seed-envelope'):
            cmd=[sys.executable,'-B',BASE.parent/name/'check.py','--full']
            if a.lean:cmd.append('--lean')
            sp.run(cmd,check=True,cwd=ROOT,env=env)
    if a.replay:replay(a.jobs)
if __name__=='__main__':main()
