"""Reproduce the same-wave prefix diagnostic and all costs from a portable release."""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import numpy as np
from read import HERE,JOINT,check_geometry,data
sys.path.insert(0,str(JOINT))
ROOT=HERE.parents[3]
ENV=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1')
def run(file,*args,fetch=False):
    return subprocess.run([sys.executable,'-B',str(file),*map(str,args)],cwd=ROOT,env=ENV,
                          check=True,text=True,capture_output=fetch)
def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k in x:compare(x[k],y[k])
    elif isinstance(y,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):compare(a,b)
    elif isinstance(y,float):np.testing.assert_allclose(x,y,atol=2e-18,rtol=1e-8)
    else:assert x==y

def negative_control():
    groups=[defaultdict(lambda:[F(0),F(0)]) for _ in range(2)]
    pairs=list(product((-1,1),repeat=2))
    c=d=h=F(0)
    for state in product(pairs,repeat=4):
        weight=F(1)
        for x,z in state:weight*=(1+F(3,4)*x*z)/4
        wave=F(sum(x for x,z in state),2)
        x,z=state[0]
        c+=weight*wave*x;d+=weight*wave**2;h+=weight*(F(3,4)*z)**2
        for group,key in zip(groups,((state[3],),(state[3],x))):
            group[key][0]+=weight;group[key][1]+=weight*wave
    norms=[sum(s*s/p for p,s in g.values()) for g in groups]
    assert c*c-d*h==F(-5,16) and norms[1]-norms[0]==F(1,4)

def main():
    p=argparse.ArgumentParser()
    for k in ('full','lean','raw'):p.add_argument('--'+k,action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    assert __debug__
    for row in (HERE/'inputs.sha256').read_text().splitlines():
        digest,name=row.split('  ',1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    negative_control()
    for L in (4,6):
        check_geometry(L)
        trials,_=data('train',L)
        matrix=trials.mean(axis=0)[1:3,:2].T
        vec=np.linalg.svd(matrix,full_matrices=False)[2][-1]
        assert round(-4096*vec[0]/vec[1])==(244 if L==4 else 232)
    report=json.loads(run(HERE/'audit.py',fetch=True).stdout)
    compare(report,json.loads((HERE/'report.json').read_text()))
    if a.lean:
        src=(HERE/'PrefixCost.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==5
        proc=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=src+''.join('#print axioms PrefixCost.'+k+'\n' for k in names),
             cwd=ROOT/'math_tools/lean',capture_output=True,text=True,env=ENV)
        if proc.returncode:raise RuntimeError(proc.stdout+proc.stderr)
        assert 'sorryAx' not in proc.stdout and all('PrefixCost.'+k in proc.stdout for k in names)
    if a.full:
        run(JOINT/'check.py','--full',*(['--lean'] if a.lean else []))
    if a.raw:
        rows=json.loads(run(HERE/'read.py','--jobs',a.jobs,fetch=True).stdout)
        saved=json.loads((HERE/'chains.json').read_text())
        same=0
        for b,prev in zip(rows,saved,strict=True):
            assert (b['side'],b['batch'])==(prev['side'],prev['batch'])
            for r,old in zip(b['rows'],prev['rows'],strict=True):
                same+=int(r['sha256']==old['sha256'])
                np.testing.assert_allclose(r['frame_mean'],old['frame_mean'],rtol=2e-10,atol=5e-13)
        print(same,'of 152 per-chain field hashes match.')
    print('Prefix geometry, matrices, signed contrasts and working screens reproduced.')
if __name__=='__main__':main()
