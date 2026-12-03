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
UP=HERE.parent/'casimir-plane'
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')


def run():
    if not __debug__:raise RuntimeError('Do not disable assertions')
    parser=argparse.ArgumentParser()
    for arg in ('lean','full','replay','all'):
        parser.add_argument('--'+arg,action='store_true')
    parser.add_argument('--jobs',type=int,default=4)
    args=parser.parse_args()
    files=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(files)==237
    for row in files:
        h,path=row.split('  ',1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    print('237 original input files match',flush=True)
    for name in ('buffer','coverage'):
        output=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],cwd=ROOT,env=ENV)
        assert json.loads(output)==json.loads((HERE/(name+'.json')).read_text()),name
        print(name,'replayed',flush=True)
    if args.lean:
        s=(HERE/'BufferedFace.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==21
        s+='\n'+''.join('#print axioms BufferedFace.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,
                   env=ENV,cwd=ROOT/'math_tools/lean')
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('BufferedFace.'+n in out.stdout for n in names)
        print('21 additional Lean scalar checks without sorryAx',flush=True)
    if args.full:
        sp.run([sys.executable,'-B',UP/'check.py','--full']+(['--lean'] if args.lean else []),
                cwd=ROOT,env=ENV,check=True)
        sp.run([sys.executable,'-B',UP.parent/'face-tower'/'check.py']+(['--lean'] if args.lean else []),
               cwd=ROOT,env=ENV,check=True)
    if args.replay or args.all:
        assert 1<=args.jobs<=16
        code="import replay; " + ("replay.runall(replay.here,"+str(args.jobs)+")" if args.all
                                  else "replay.corners("+str(args.jobs)+")")
        code+="; import innovation_checked as a; from concurrent.futures import ThreadPoolExecutor; a.ThreadPoolExecutor=lambda n:ThreadPoolExecutor("+str(args.jobs)+"); a.generate()"
        sp.run([sys.executable,'-B','-c',code],cwd=UP,env=ENV,check=True)
    print('Buffered face checks completed',flush=True)


if __name__=='__main__':run()
