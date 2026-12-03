"""The two pre-specified events have different seeds and separate risks."""
from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.stats import t
import json,math
p=Path(__file__).resolve().parent

def stats(x):
    return dict(mean=float(x.mean()),se=float(x.std(ddof=1)/math.sqrt(len(x))),
                cold=float(x[::2].mean()),hot=float(x[1::2].mean()))
def read(name,denom):
    a=np.load(p/name,allow_pickle=False)['rows']
    assert a.shape==(32,64,2,2,12) and np.isfinite(a).all()
    error=np.max(abs(a[...,4:7]-a[...,7:10]))
    assert error<1e-13
    b=a.mean(1)
    ch=b[:,1,0];D=ch[:,0];H=ch[:,4]
    score=H-D/denom
    info=stats(score)
    crit=t.ppf(.95,31)
    info.update(lower=info['mean']-crit*info['se'],denom=denom,critical=crit,risk=.05)
    assert np.max(abs(score-(ch[:,7]-D/denom)))<1e-16
    cov=np.cov(np.stack([H,D]))/32
    assert abs(np.array([1,-1/denom])@cov@np.array([1,-1/denom])-info['se']**2)<1e-26
    # These are exploratory. Only lag two in time has a pre-specified event.
    diagnostic={}
    for kind,i in [('unaveraged',0),('conditioned',1)]:
        ts=[]
        for j in (0,1):
            x=b[:,i,j]
            ts.append(dict(D=stats(x[:,0]),gram=[stats(x[:,l]) for l in (1,2,3)],
                         event=[stats(x[:,l]) for l in (4,5,6)],
                         opposite_event=stats(x[:,10]),sum_event=stats(x[:,11]),
                         diff=stats(x[:,4]-x[:,0]/denom)))
        diagnostic[kind]=ts
    return dict(predeclared=info,frame_identity_error=float(error),
                Diagnostic=diagnostic,all_sources=True,hash=sha256((p/name).read_bytes()).hexdigest())
def pretty(x):
    if isinstance(x,dict):return {k:pretty(v) for k,v in x.items()}
    if isinstance(x,list):return [pretty(v) for v in x]
    if isinstance(x,float):return float('%.11g'%x)
    return x
if __name__=='__main__':
    seeds=[base+1000003*i+d for base in [7301327431193,39246570381389] for i in range(32)
           for d in [0,500000000003,600000000011]]
    assert len(set(seeds))==192
    out=dict(first=read('rows.npz',16),second=read('block.npz',2),
             disjoint_seeds=len(set(seeds)),frames=4096,same_frame_comparisons=4096*2*2*3,
             first_layer_only=True,pooled=False,physical_bound=False,stationarity_certified=False)
    print(json.dumps(pretty(out),sort_keys=True,indent=2))
