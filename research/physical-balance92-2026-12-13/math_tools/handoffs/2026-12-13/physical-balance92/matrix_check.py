"""Independent exact verification of finite certificates for MATRIX (23).
All stored real parameters are integers in units of 1/SCALE.
"""
from functools import lru_cache
from math import comb
from pathlib import Path
from fractions import Fraction as F
import json
import numpy as np
from rotor import wilson, information, rootq, SCALE, logq, cut

CASES=tuple((d,b) for d in (2,3) for b in (2,4,8,12))


def characters(k):
    return [[sum((-1)**((i & mask).bit_count()) for mask in range(2**k)
                 if mask.bit_count()==j)
             for j in range(k+1)] for i in (2**j-1 for j in range(k+1))]


@lru_cache(maxsize=12)
def source(k,b):
    T,W=wilson(b,k)
    V=np.linalg.matrix_power(T,b)
    J=V*V.T
    mass=W.T@J@W
    # k=2 uses Gray order in rotor
    if k==2:
        mass=mass[[0,1,3,2]][:,[0,1,3,2]]
    den=mass.sum()
    assert den==(2**(2*k))*J.sum()
    p=[F(mass[0,(1<<j)-1],den) for j in range(k+1)]
    for (i,j),z in np.ndenumerate(mass):
        assert p[(i^j).bit_count()]==F(z,den)
    c=information(J)[1]-information(mass)[0]
    assert c>=0
    return p,c


def psd(table):
    a=[row[:] for row in table]
    for i in range(len(a)):
        if a[i][i]<0:
            return False
        if not a[i][i]:
            if any(a[i][i+1:]):
                return False
            continue
        for j in range(i+1,len(a)):
            for k in range(j,len(a)):
                a[j][k] -= a[i][j]*a[i][k]/a[i][i]
    return True


def bound_cell(v,h,tau):
    # Minimum of convex v e+h(1-e^2)-tau log e on (0,1].
    assert tau>0 and tau>=2*h
    lo,hi=F(0),F(1)
    for _ in range(84):
        x=(lo+hi)/2
        if v*x-tau-2*h*x*x>0:
            hi=x
        else:
            lo=x
    x=hi
    df=v-tau/x-2*h*x
    return v*x+h*(1-x*x)-tau*logq(x)[1]+min(-x*df,(1-x)*df)


def certify(k,b,candidate):
    assert all(type(x) is int for x in candidate)
    N=2**k
    p,c=source(k,b)
    weights=[comb(k,i) for i in range(k+1)]
    z=k+1
    params=[F(x,SCALE) for x in candidate]
    a,neg,t,n,g,d=[params[i*z:i*z+z] for i in range(6)]
    tau,M=params[6*z:]
    assert min(a+neg+t+n+g)>=0 and 0<M<=1
    def trace(x):
        return sum(w*u for w,u in zip(weights,x))
    a=[x/max(trace(a),1) for x in a]
    C=characters(k)
    def radial(values):
        return [sum(t*v for t,v in zip(row,values))/N for row in C]
    H=[-u-v for u,v in zip(radial(t),n)]
    tau=max([tau]+[2*h for h in H])
    # exact positive shift for all columns, exploiting translation on cube
    shift=F(1,SCALE)
    for _ in range(42):
        G=radial([x+shift for x in g])
        mat=[[G[(i^j).bit_count()]-(2*H[i.bit_count()] if i==j else 0)
              for i in range(N)] for j in range(N)]
        if psd(mat):
            break
        shift*=2
    else:
        raise AssertionError('unverified PSD')
    g=[x+shift for x in g]
    e=[v*v/x for x,v in zip(g,d)]
    W=radial([ap-am+2*di-M*gi for ap,am,di,gi in zip(a,neg,d,g)])
    total=-trace(e)-tau*c/2
    for w,h,pi,mu in zip(W,H,p,weights):
        low=w/rootq(pi)[int(w>=0)]
        total+=N*mu*pi*bound_cell(low,h,tau)
    result=min(total,M)
    assert 0<result<=1
    return {'l_lower':cut(result),'K_upper':-cut(-1/result**2),
            'shift':cut(shift),'tau':cut(tau),'M':cut(M)}


def verify(path):
    inputs=json.loads(Path(path).read_text())
    assert len(inputs)==len(CASES)
    out={}
    for d,b in CASES:
        key=f'{d}-{b}'
        v=inputs[key]
        assert len(v)==2
        out[key]=[certify(d,b,row) for row in v]
    return out


if __name__=='__main__':
    print(json.dumps(verify(Path(__file__).with_name("dual.json")),indent=2,sort_keys=True))
