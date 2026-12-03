"""Run at archive root. All replay outputs are temporary."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys
from replay import BASE, ROOT, DATA, replay

def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--lean',action='store_true')
    p.add_argument('--original',action='store_true',help='Requires the 72 original bank archives in the workspace')
    p.add_argument('--replay',action='store_true',help='Compile original sources and replay all original paired roots')
    p.add_argument('--maximum',type=int,default=32768,help='Largest K for the optional stochastic replay')
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    entries=(BASE/'inputs.sha256').read_text().splitlines()
    assert len(entries)==47
    manifest={}
    for item in entries:
        dg,rel=item.split('  ',1)
        manifest[Path(rel).name]=dg
        assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==dg,rel
    assert all(manifest[name]==h for name,h in json.loads((DATA/'run.json').read_text())['sources'].items())
    keys=json.loads((BASE/'roots.json').read_text())
    old=json.loads((DATA/'data_sha256.json').read_text())
    assert len(keys)==24 and all(keys[str(i)][0]==old[f'root{i:02d}.f64'] for i in range(24))
    print('47 inputs, six frozen source hashes, 24 original anchors OK',flush=True)
    opts=(['--original'] if a.original else [])+(['--lean'] if a.lean else [])
    sp.run([sys.executable,'-B',BASE.parent/'net-orbit/check.py',*opts],cwd=ROOT,check=True,env=env)
    for name in ('audit','measure'):
        data=sp.check_output([sys.executable,'-B',BASE/(name+'.py')],cwd=ROOT,env=env)
        assert json.loads(data)==json.loads((BASE/(name+'.json')).read_bytes()),name
        print(name,'OK',flush=True)
    if a.lean:
        src=(BASE/'Transport.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==18
        src+=''.join('\n#print axioms ArmTransport.'+n for n in names)+'\n'
        proc=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,cwd=ROOT/'math_tools/lean',
                    text=True,capture_output=True,env=env)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        assert 'sorryAx' not in proc.stdout and all('ArmTransport.'+n in proc.stdout for n in names)
        print('18 scalar Lean checks OK',flush=True)
    if a.replay:replay(a.jobs,a.maximum)

if __name__=='__main__':main()
