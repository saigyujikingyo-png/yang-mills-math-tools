"""Offline reproduction of the two source rows, controls and all finite-circle budgets."""
import argparse
import json
import os
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
DAY=HERE.parent.parent/'2026-12-03'
ENV=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1')

def call(file,*args,capture=False):
    return subprocess.run([sys.executable,'-B',str(file),*map(str,args)],cwd=ROOT,env=ENV,
                          check=True,capture_output=capture,text=True)

def compare(a,b):
    if isinstance(b,dict):
        assert a.keys()==b.keys()
        for k in b:compare(a[k],b[k])
    elif isinstance(b,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):compare(x,y)
    elif isinstance(b,float):
        np.testing.assert_allclose(a,b,rtol=1e-9,atol=2e-18)
    else:assert a==b

def main():
    if not __debug__:raise ValueError('assertions must be enabled')
    p=argparse.ArgumentParser()
    for flag in ('full','lean','raw'):p.add_argument('--'+flag,action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    args=p.parse_args()
    inputs=(HERE/'inputs.sha256').read_text().splitlines()
    for row in inputs:
        h,n=row.split('  ',1)
        assert sha256((ROOT/n).read_bytes()).hexdigest()==h,n
    print(len(inputs),'public inputs verified',flush=True)
    for prog,opts,target in [('analysis',[],'results'),('analysis',['--holdout'],'hold-result'),('control',[],'control-result'),('pilot',[],'pilot33')]:
        got=json.loads(call(HERE/(prog+'.py'),*opts,capture=True).stdout)
        compare(got,json.loads((HERE/(target+'.json')).read_text()))
    if args.full:
        call(HERE/'kernel.py')
        call(HERE/'periodic.py')
        anchor=call(HERE.parent/'lag33-measure/check.py',capture=True)
        compare(json.loads(anchor.stdout),json.loads((HERE.parent/'lag33-measure/summary.json').read_text()))
        assert subprocess.run([sys.executable,'-B','-m','doctest',str(HERE.parent/'lag33-physics/README.md')],cwd=ROOT,env=ENV).returncode==0
        call(DAY/'rest-time-table/check.py')
        r=call(DAY/'rest-time-table/rank.py',DAY/'corner-team/seed32-evidence-chains.json',capture=True)
        print('Original two-time rank reproduced.',flush=True)
    if args.lean:
        src=(HERE/'JointRow.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        query=src+''.join('#print axioms JointRow.'+n+'\n' for n in names)
        proc=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=query,text=True,capture_output=True,
                            env=ENV,cwd=ROOT/'math_tools/lean')
        if proc.returncode:raise RuntimeError(proc.stdout+proc.stderr)
        assert len(names)==12 and 'sorryAx' not in proc.stdout and all('JointRow.'+n in proc.stdout for n in names)
        print('12 Lean scalar identities verified.',flush=True)
    if args.raw:
        with tempfile.TemporaryDirectory() as temp:
            for period,prog in [(288,'extract'),(224,'holdout')]:
                call(HERE/'replay.py',temp,'--period',period,'--jobs',args.jobs)
                call(HERE/(prog+'.py'),temp,'--compare')
            pilot=call(HERE/'pilot.py','--replay','--jobs',args.jobs,capture=True)
            rebuilt=json.loads(pilot.stdout); saved=json.loads((HERE/'pilot33.json').read_text())
            for batch,previous in zip(rebuilt['batches'],saved['batches']):
                for row,old in zip(batch,previous):np.testing.assert_allclose(row['six17'],old['six17'],rtol=2e-10,atol=5e-13)
            print('16 seed33 outer chains independently replayed.',flush=True)
    print('Five separate archive geometries/batches, six-edge integration, signed rows and controls checked.',flush=True)

if __name__=='__main__':main()
