"""Five ordinary Wilson time lengths. All errors refer to independent chain summaries."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import math
import json
import hashlib
import tempfile
import subprocess as sp
import numpy as np
BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[3]

def replay(jobs):
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'probe'
        sp.run(['g++','-O3','-std=c++17','-ffp-contract=off',BASE/'probe.cpp','-o',exe],check=True)
        def run(k):
            return sp.check_output(['nice','-n','12',exe,str(4+k//16),str(k%16)])
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            got=b''.join(pool.map(run,range(80)))
        assert got==(BASE/'frames.csv').read_bytes()
    print('80 chains, 7680 frames verified byte for byte',flush=True)

def se(x):
    return float(np.std(x,ddof=1)/math.sqrt(len(x)))
def info(x):
    return dict(mean=float(x.mean()),se=se(x),cold=float(x[::2].mean()),hot=float(x[1::2].mean()))
def bound(diff,s,t):
    return float(diff**2/(diff**2+(s+t)**2))
def run():
    f=BASE/'frames.csv'
    arr=np.loadtxt(f,delimiter=',').reshape(5,16,96,9)
    assert np.isfinite(arr).all() and np.max(abs(arr[:,:,:,:8]))<=1.00000001
    assert (arr[1::2,:,:,4:]==0).all()
    assert (arr[:,:,:,1:8:2]+1.e-14>=arr[:,:,:,0:8:2]**2).all()
    x=arr.mean(axis=2)
    means=x.mean(axis=1)
    s=np.sqrt(np.maximum(0.,means[:,1:8:2]-means[:,:8:2]**2))
    bylength={}
    for i in range(5):
        bylength[str(i+4)]={name:info(x[i,:,k]) for k,name in zip([0,2,4,6,8],['A','B','G','shift','J']) if k<4 or i%2==0}
    pairs={}
    for i in range(3):
        co={}
        for k,name in enumerate(('A','B','G')):
            if k==2 and i==1:continue
            p=x[i,:,2*k];q=x[i+2,:,2*k]
            diff=p.mean()-q.mean()
            co[name]=dict(delta=float(diff),se=math.hypot(se(p),se(q)),D_proxy=bound(diff,s[i,k],s[i+2,k]))
        pairs[f'{4+i}-{6+i}']=co
    a=x[2,:,4]-x[2,:,6]
    u=bound(a.mean(),s[2,2],s[2,3])
    shifts=dict(unshifted_minus_shifted=info(a),symmetrized=info(2*x[2,:,8]/3),
                delta_proxy=float(1-math.sqrt(1-u)))
    lower=[max(c['D_proxy'] for c in pairs[label].values()) for label in ('4-6','5-7','6-8')]
    cost=[-math.log1p(-d) for d in lower]
    prior=json.loads((BASE.parent/'thermal-return'/'report.json').read_text())['archive_point_diagnostics']['separate_runs']
    matched={}
    for label,rec in prior.items():
        X=rec['X']
        matched[label]=dict(X=X,naive=1-1/X,net=1-math.exp(2*cost[1]+cost[2])/X,
                            surplus=math.log(X)-cost[0]-2*cost[1]-cost[2])
    return dict(sha256=hashlib.sha256(f.read_bytes()).hexdigest(),chains=80,frames=7680,
                lengths=bylength,pairs=pairs,shift=shifts,
                point_only_max_D=lower,point_only_archived=matched)
if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
