"""Self-contained verification. --replay rebuilds the 32 original chains in a temporary directory."""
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
        raise RuntimeError('assertions disabled')
    parser=argparse.ArgumentParser()
    parser.add_argument('--lean',action='store_true')
    parser.add_argument('--replay',action='store_true')
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--raw',type=Path)
    args=parser.parse_args()
    lines=(BASE/'inputs.sha256').read_text().splitlines()
    assert len(lines)==70
    for item in lines:
        h,rel=item.split('  ',1)
        assert sha256((ROOT/rel).read_bytes()).hexdigest()==h,rel
    print('70 upstream files OK',flush=True)
    if args.lean:
        src=(BASE/'Prediction.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==16
        src+=''.join('\n#print axioms Prediction.'+name for name in names)+'\n'
        proc=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,cwd=ROOT/'math_tools/lean',
                    text=True,capture_output=True,env=ENV)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        assert 'sorryAx' not in proc.stdout and all('Prediction.'+s in proc.stdout for s in names)
        print('16 scalar Lean checks OK',flush=True)
    sp.run([sys.executable,'-B',BASE.parent/'axis-orbit/check.py']+(['--lean'] if args.lean else []),
           cwd=ROOT,env=ENV,check=True)
    for name in ('audit','response'):
        opt=[]
        if name=='response':
            opt+=['--jobs',str(args.jobs)]
            if args.replay:
                opt.append('--replay')
            if args.raw:
                opt+=['--raw',str(args.raw.resolve())]
        got=sp.check_output([sys.executable,'-B',BASE/(name+'.py'),*opt],cwd=ROOT,env=ENV)
        assert json.loads(got)==json.loads((BASE/(name+'.json')).read_bytes()),name
        print(name,'OK',flush=True)
    if args.replay or args.raw:
        print('32 source hashes, 12288 frozen rows and 16 disjoint pair rows matched',flush=True)


if __name__=='__main__':
    main()
