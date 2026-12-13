"""Enclose the largest thermal weight with small exact marginal tables."""
from fractions import Fraction as F
from math import isqrt
from collections import defaultdict
import numpy as np
from quaternion import sectors


def lower_root(x,B):
    return isqrt((x.numerator*B*B)//x.denominator)


def ceil(x):
    return -((-x.numerator)//x.denominator)


def certificate(vectors,labels,N=10**24):
    w,z,v=vectors
    names=list(dict.fromkeys(labels))
    a=[names.index(x) for x in labels]
    n=len(names)
    items=defaultdict(int)
    quad=defaultdict(int)
    total=[0]*n
    for i,x in enumerate(a):
        total[x]+=w[i]
        for j,y in enumerate(a):
            d=v[i,j]
            items[x,y]+=d
            div=w[i]*w[j]
            quad[x,y]+=(N*N*d*d+div-1)//div
    assert sum(total)==z
    low=np.zeros((n,n),object)
    high=low.copy()
    chi=F(0)
    for x in range(n):
        for y in range(n):
            b=items[x,y]
            q=F(b,z)
            # Upper bound for 1+chi^2, rounded up once more on a common grid.
            h=ceil(F(total[x]*total[y]*quad[x,y],N*b*b))
            assert h>=N
            chi+=q*(h-N)/N
            low[x,y]=lower_root(q*N/h,N)
            high[x,y]=1+lower_root(q,N)
    assert np.array_equal(low,low.T) and np.array_equal(high,high.T)
    # No eigensolver. Each of these integers is recomputed from the lattice.
    u=np.ones(n,dtype=object)*N
    r=u.copy()
    for _ in range(32):
        u=(low@u)//N
        r=(high@r)//N
    assert min(u)>0 and min(r)>0
    floor=F(u@(low@u),N*(u@u))**2
    roof=min(F(1),max(F(y,N*x) for x,y in zip(r,high@r))**2)
    assert 0<floor<=roof
    scale=10**10
    return dict(classes=n,chi_upper=ceil(chi*scale),K_lo=(scale/roof)//1,K_hi=ceil(scale/floor))


def run(b):
    data={}
    for _ in sectors(b,data):
        pass
    v=data['M']
    for _ in range(3):
        v=v@v
    prob=v*v.T
    w=prob.sum(axis=1)
    z=w.sum()
    assert type(z) is int and all(type(a) is int for a in w) and min(w)>0
    reps=data['reps']
    scalar=lambda x: (1,-1)[x//4] if x%4==0 else 0
    cases=[[0]*len(w),[tuple(x%4 for x in row) for row in reps],
           [tuple(scalar(x) for x in row) for row in reps],reps]
    rows=[certificate((w,z,prob),lab) for lab in cases]
    assert [r['classes'] for r in rows]==[1,64,27,176]
    assert rows[2]["chi_upper"]<rows[1]["chi_upper"]//30
    assert all(x["K_lo"]<=rows[3]["K_hi"] and x["K_hi"]>=rows[3]["K_lo"] for x in rows)
    return dict(b=b,Z16=str(z),rows=rows)


def verify():
    return [run(10),run(12)]


if __name__=='__main__':
    for row in verify():
        print(row["b"],row["rows"])
