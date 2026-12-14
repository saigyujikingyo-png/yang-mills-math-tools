"""Small positive-kernel and orbit-volume checks of local sewing."""
import numpy as np
from itertools import product
from finite import rot_exp


def cheb(t,k,z):
    x=1.+t*0.
    y=t
    sums=np.zeros_like(t)
    for j in range(1,k+1):
        sums+=z**j*y/j
        x,y=y,2*t*y-x
    return sums


def matrices(t=6):
    # Two copies on Z/t with one vertex and three spatial holonomies.
    # This is a finite matrix check, not a large-box probability example.
    rng=np.random.default_rng(426)
    A=np.stack([rot_exp(.44*v) for v in rng.normal(size=(2*t*4,3))])
    for a,b in product((0,1),repeat=2):
        d=np.zeros((2*t*12,2*t*3))
        for i,j in product(range(2*t),range(4)):
            u=i//t
            p=i%t
            v=u^(a if p==0 else b if p==t//2 else 0)
            dest=v*t+((p+1)%t) if j==0 else i
            row=slice(12*i+3*j,12*i+3*j+3)
            d[row,3*i:3*i+3]-=np.eye(3)
            d[row,3*dest:3*dest+3]+=A[i*4+j]
        yield d.T@d


def scan(t):
    ev=np.stack([np.linalg.eigvalsh(A) for A in matrices(t)])
    x0=.995*float(ev.min())
    x1=16.
    z=(np.sqrt(x1)-np.sqrt(x0))/(np.sqrt(x1)+np.sqrt(x0))
    assert 0<x0<ev.max()<x1
    f=np.array([1,-1,-1,1])
    logs=np.log(ev).sum(axis=1)/2
    cross=float(f@logs)
    normalized=(x1+x0-2*ev)/(x1-x0)
    vals=[]
    for k in (1,2,t-1,t,2*t+1,4*t+2):
        sums=cheb(normalized,k,z)
        lk=ev.shape[1]*np.log((np.sqrt(x1)+np.sqrt(x0))/2)-sums.sum(axis=1)
        err=ev.shape[1]*z**(k+1)/((k+1)*(1-z))
        assert np.max(abs(logs-lk))<err+1e-12
        if k<t:
            assert abs(f@lk)<1e-12
            assert abs(cross)<=4*err+1e-12
        vals.append([k, round(float(f@lk),12)])
        s=x0*np.geomspace(1.e-9,.9999,180)
        low=2*np.log((np.sqrt(x1)+np.sqrt(x0))/2)-2*cheb((x1+x0-2*s)/(x1-x0),k,z)
        assert np.min(low-np.log(s))>=-1.e-13
        assert np.max(low-np.log(x0))<=2*err/ev.shape[1]+1.e-13
    return dict(t=t,minimum=round(float(ev.min()),8),interaction=round(cross,12),
                truncated=vals)


def run():
    return [scan(t) for t in (6,8,10)]


if __name__=="__main__":
    print(run())
