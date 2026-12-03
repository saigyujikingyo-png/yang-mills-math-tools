"""Run at package root with Python 3. Writes no files in the package."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[3]
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')


def main():
    if not __debug__:
        raise RuntimeError('do not disable assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('--lean',action='store_true')
    parser.add_argument('--replay',action='store_true')
    parser.add_argument('--jobs',type=int,default=4)
    args=parser.parse_args()
    lines=(BASE/'inputs.sha256').read_text().splitlines()
    assert len(lines)==39
    for line in lines:
        digest,rel=line.split('  ')
        assert sha256((ROOT/rel).read_bytes()).hexdigest()==digest,rel
    print('39 fixed upstream files verified',flush=True)
    for name in ('finite','physical'):
        got=sp.check_output([sys.executable,'-B',BASE/(name+'.py')],cwd=ROOT,env=ENV)
        assert json.loads(got)==json.loads((BASE/(name+'.json')).read_bytes()),name
        print(name,'OK',flush=True)
    if args.lean:
        source=(BASE/'Annulus.lean').read_text()
        names=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(names)==14
        source+=''.join('\n#print axioms TransverseAnnulus.'+name for name in names)+'\n'
        run=sp.run(['lean','-DwarningAsError=true','--stdin'],cwd=ROOT/'math_tools/lean',
                   env=ENV,input=source,text=True,capture_output=True)
        if run.returncode:
            raise RuntimeError(run.stdout+run.stderr)
        assert 'sorryAx' not in run.stdout
        assert all('TransverseAnnulus.'+name in run.stdout for name in names)
        print('14 Lean scalar checks OK',flush=True)
    options=['--jobs',str(args.jobs)]
    if args.lean:
        options.append('--lean')
    if args.replay:
        options.append('--replay')
    sp.run([sys.executable,'-B',BASE.parent/'corner-arms/check.py',*options],env=ENV,cwd=ROOT,check=True)
    print('frozen upstream and two annulus reports OK',flush=True)


if __name__=='__main__':
    main()
