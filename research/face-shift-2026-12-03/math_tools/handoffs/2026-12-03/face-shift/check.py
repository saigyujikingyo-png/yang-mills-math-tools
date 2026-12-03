"""Read-only replay from the project or the standalone release. Use Python -B."""
from pathlib import Path
import os
import sys
import re
import json
import hashlib
import argparse
import subprocess as sp

base=Path(__file__).resolve().parent
root=base.parents[3]
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
def run():
    if not __debug__:raise RuntimeError('Enable Python assertions')
    p=argparse.ArgumentParser()
    for k in ('full','lean','replay'):p.add_argument('--'+k,action='store_true')
    p.add_argument('--jobs',type=int,default=2)
    args=p.parse_args()
    lines=(base/'inputs.sha256').read_text().splitlines()
    assert len(lines)==146
    for line in lines:
        h,n=line.split('  ',1)
        assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    print('Upstream inputs',len(lines),flush=True)
    out=sp.check_output([sys.executable,'-B',base/'tests.py'],cwd=root,env=env)
    assert json.loads(out)==json.loads((base/'report.json').read_bytes())
    print('Signed products, single-face and seam controls checked',flush=True)
    z=sp.check_output([sys.executable,'-B',base/'sample.py'],cwd=root,env=env)
    assert json.loads(z)==json.loads((base/'pair.json').read_text())
    print('6144 same-circle matrix rows OK',flush=True)
    t=sp.check_output([sys.executable,'-B',base/'cut.py'],cwd=root,env=env)
    assert json.loads(t)==json.loads((base/'cut.json').read_text())
    print('Rational density degree certificates checked',flush=True)
    if args.lean:
        s=(base/'FaceShift.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==22
        s+=''.join('\n#print axioms FaceShift.'+n for n in names)+'\n'
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,env=env,
                 cwd=root/'math_tools/lean',capture_output=True)
        if r.returncode:raise RuntimeError(r.stdout+r.stderr)
        assert 'sorryAx' not in r.stdout and all('FaceShift.'+n in r.stdout for n in names)
        print('22 Lean scalar checks OK',flush=True)
    if args.full:
        for name in ('face-polynomial',):
            cmd=[sys.executable,'-B',base.parent/name/'check.py','--full']
            if args.lean:cmd.append('--lean')
            sp.run(cmd,check=True,cwd=root,env=env)
    if args.replay:
        from replay import replay as calc
        assert calc(args.jobs)==(base/'pair.csv').read_bytes()
        print('All 1536 original frames and both depths and sources matched',flush=True)
    print('All requested face-shift checks completed',flush=True)
if __name__=='__main__':run()
