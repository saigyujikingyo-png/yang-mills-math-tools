"""Independent-chain estimates of separated faces. Entries denote diagnostics only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
import math
import subprocess as sp
import tempfile
import numpy as np

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[3]

def raw():
    return (BASE/'frames.csv').read_bytes()

def replay(jobs):
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'probe'
        sp.run(['g++','-O3','-ffp-contract=off','-std=c++17',BASE/'probe.cpp','-o',exe],check=True)
        def run(i):
            return sp.check_output(['nice','-n','10',exe,str(i)])
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            obs=b''.join(pool.map(run,range(16)))
        if obs!=raw():
            raise RuntimeError('Replay failed byte comparison. See PLAN.md and toolchain notes.')
    print('16 chains, 1536 frames exactly replayed',flush=True)

def point(a):
    y=a[:,:,:10]-.6
    m=y.mean(axis=(1,2))
    N=len(m)
    mean2=(np.sum(m)**2-np.dot(m,m))/(N*(N-1))
    # The independent-chain product exactly removes the squared stationary mean.
    c=np.array([(y*np.roll(y,j,axis=2)).mean()-mean2 for j in (5,4,3)])
    c0,c1,c2=c
    b=c1-c0
    gram=(c2+c0)/2-2*c1+c0
    filt=c0-.5*b+gram/16
    assert np.allclose(filt,(51*c0-20*c1+c2)/32,rtol=1e-10,atol=1e-18)
    return dict(plaquette=.6+m.mean(),C0=c0,C1=c1,C2=c2,linear=b,Gram=gram,
                fixed=filt,opposite_dot=a[:,:,10].mean(),D12=a[:,:,11].mean())

def summary(a):
    n=len(a)
    ref=point(a)
    deleted=[point(np.delete(a,i,axis=0)) for i in range(n)]
    cold,hot=point(a[::2]),point(a[1::2])
    out={}
    for k,v in ref.items():
        d=np.array([z[k] for z in deleted])
        out[k]=dict(mean=float(v),chain_se=float(math.sqrt(n-1)*d.std(ddof=0)),
                    cold=float(cold[k]),hot=float(hot[k]))
    return out

def run():
    data=raw()
    x=np.loadtxt(io.BytesIO(data),delimiter=',').reshape(16,96,12)
    assert np.isfinite(x).all() and np.abs(x[:,:,:11]).max()<=1+1e-13
    assert (np.abs(x[:,:,11])<=math.expm1(.02)).all()
    # An independent expansion uses the raw normalized faces and explicit chain pairs.
    y=x[:,:,:10]
    mu=y.mean(axis=(1,2))
    mean2=sum(mu[i]*mu[j] for i in range(16) for j in range(i))/120
    rep=summary(x)
    for k in range(3):
        val=sum((y[:,:,t]*y[:,:,(t+5+k)%10]).mean() for t in range(10))/10-mean2
        assert abs(val-rep['C'+str(k)]['mean'])<5e-16
    return dict(frames=1536,chains=16,sha256=hashlib.sha256(data).hexdigest(),stats=rep)

if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
