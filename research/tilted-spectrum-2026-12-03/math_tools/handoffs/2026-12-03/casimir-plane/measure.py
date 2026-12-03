"""Line spectrum at two times, using frozen whole-chain endpoints."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import json,sys
from scipy.stats import t
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
scale=10**14
rows={4:[[1,2,1,0],[1,0,-1,0],[1,-2,1,0]],
      6:[[1,2,2,1],[1,1,-1,-1],[1,-1,-1,1],[1,-2,2,-1]]}
def error(L):
    s,n,b={4:(Q(43,100),224,8),6:(Q(27,100),132,6)}[L]
    return 8*L*s**((n-3)//b)
def one(a,L):
    # Frames, time shifts and spatial profiles are paired before the chain SE.
    u=(a[:,:,:3]-3*a[:,:,1:4])@np.array(rows[L]).T
    x=u.mean(axis=1)
    assert x.shape==(64,3,L//2+1)
    crit=t.isf(.02/28,63)
    assert abs(crit+stdtrit(63,.02/28))<1e-10
    y=x.mean(axis=0)
    se=x.std(axis=0,ddof=1)/8
    pad=-((-scale*error(L))//1)
    lo=np.floor((y-crit*se)*scale).astype('int64')-pad
    hi=np.ceil((y+crit*se)*scale).astype('int64')+pad
    out=[]
    for i in range(len(rows[L])):
        a0,b,c=map(int,lo[:,i])
        d=int(hi[1,i])
        h=max(abs(b),abs(d))
        det=a0*c-h*h
        ok=bool(a0>0 and c>0 and det>0)
        shift=det//(a0+c) if ok else None
        if ok: assert min(a0,c)>=shift and (a0-shift)*(c-shift)>=h*h
        out.append(dict(mode=i,lower=[a0,b,c],upper_cross=d,det=det,passed=ok,
                        floor_Aover3_minus_H=shift//3 if ok else None))
    return dict(critical=crit,pad=pad,mean=y,se=se,cold=x[::2].mean(axis=0),
                hot=x[1::2].mean(axis=0),endpoints=out)
def reduce(x):
    if isinstance(x,(np.float64,float)):return float('%.12g'%x)
    if isinstance(x,np.ndarray):return reduce(x.tolist())
    if isinstance(x,dict):return {k:reduce(v) for k,v in x.items()}
    if isinstance(x,list):return [reduce(v) for v in x]
    return x
def data(L):
    v=np.load(here/('box%d.npz'%L),allow_pickle=False)['x']
    assert v.shape==(64,56,5,5,4) and np.all(np.isfinite(v))
    assert np.array_equal(v[:,:,0,0],v[:,:,1,0])
    if L==4:assert np.array_equal(v[...,1],v[...,3])
    return reduce(dict(arms=one(v[:,:,1],L),raw_diagnostic=one(v[:,:,0],L)))
if __name__=='__main__':
    print(json.dumps({str(L):data(L) for L in ([int(k) for k in sys.argv[1:]] or [4,6])},indent=2))
