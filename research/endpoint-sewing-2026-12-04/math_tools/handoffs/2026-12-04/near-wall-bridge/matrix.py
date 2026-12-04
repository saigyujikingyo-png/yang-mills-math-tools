"""Rational three-direction transport of the original single-slice Wilson readers."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
sys.path.insert(0, str(DAY / "innovation41"))
import rank as original

# Retrospective coordinates. The existing full twelve-dimensional ellipsoid
# covers all linear functionals, also after choosing these two matrices.
CHARTS = {
    "winding": (
        [[2019,-2731,896],[0,45422,-26949],[0,0,100000]],
        [[182896,33491,4813],[-124717,246364,25057],[539626,-1888646,137084]], 2, F(".8861")
    ),
    "old_winding": (
        [[1347,-3190,907],[0,45170,-27710],[0,0,100000]],
        [[247983,95791,20290],[-115157,240578,27312],[545431,-1765556,136118]], 3, F(".8820")
    ),
}
VOLUME = 4**3
SUP = (8,32,8)
SOURCE_SUP = 16
PAD = F(1,10**9)
NHEIGHT = 288
PREC = 10**60


def root(x, upper=True):
    x=F(x)
    if x < 0:
        raise ValueError("square root of negative budget")
    a=isqrt(x.numerator*PREC**2//x.denominator)
    return F(a+int(upper and a*a*x.denominator < x.numerator*PREC**2), PREC)


def tail(side,n):
    ell,r,z=(8,F(".420"),F(".898")) if side==4 else (6,F(".256"),F(".797"))
    if n < ell:
        raise ValueError("shorter than the measured purity circle")
    return r**(n//ell)*z**(n%ell)


def s3_tail(side):
    ell, r, z, y, lower = ((8,F(".420"),F(".898"),F(".803728741"),F(".583473007"))
                            if side==4 else (6,F(".256"),F(".797"),F(".698840310"),F(".675653956")))
    assert (1+r*r)/(1+r)**2 < lower and z**ell >= r
    assert (1+2*y**(2*ell))/(1+2*y**ell)**2 < lower
    return ell,r,z,y


def positive(a):
    # Sylvester criterion by exact symmetric elimination, including the last pivot.
    a=sp.Matrix(a)
    for j in range(a.rows-1):
        if a[j,j] <= 0:
            return False
        col=a[j+1:,j]
        a[j+1:,j+1:] -= col*col.T/a[j,j]
    return bool(a[-1,-1] > 0)


def operator_upper(a):
    """A strict upper Loewner endpoint. Floating eigenvalues only suggest the bound."""
    import numpy as np
    top=max(0.,np.linalg.eigvalsh(np.array(a,dtype=float))[-1])
    tick=F(1,10**8)
    candidate=int(top*10**8+2)*tick
    while not positive(sp.eye(a.rows)*candidate-a):
        candidate+=tick
    return candidate


def weighted_l1(a, weights):
    # sum_i weights_i |(a z)_i|, for |z|_2=1.
    return root(sum(sum(weights[i]*abs(a[i,j]) for i in range(a.rows))**2
                    for j in range(a.cols)))


def gram_vertices(rows, prefix, names):
    entries=[(i,j) for i in range(len(names)) for j in range(i,len(names))]
    for signs in product(("lo","hi"),repeat=len(entries)):
        g=sp.zeros(len(names))
        for (i,j),end in zip(entries,signs):
            band=rows[prefix+"_"+names[i]+names[j]]
            pad=F(1,10**16)*(1 if end=="hi" else -1)
            g[i,j]=g[j,i]=band[end]+pad
        yield g


def single_chart(key, chains, rows):
    n0,s0,ix,delta=CHARTS[key]
    n=sp.Matrix(n0);s=sp.Matrix(s0)/10**6
    reader=("M","B","Q" if ix==2 else "h")
    old=[]
    for sample in chains:
        m=s*sp.Matrix([sample[i] for i in (0,1,ix)])*n
        old.append((m+m.T)/2)
    mean=sum(old,sp.zeros(3))/len(old)
    # The 6 real coordinates are the monomials
    # x_i^2, x_2*x_3, x_1*x_3, x_1*x_2. Norm squared is bounded by |x|^4.
    def coefficients(a):
        return sp.Matrix([a[i,i] for i in range(3)]+[2*a[i,j] for i,j in ((1,2),(0,2),(0,1))])
    centered=[coefficients(a-mean) for a in old]
    cov=64*sum((t*t.T for t in centered),sp.zeros(6))/(32*31)
    assert positive(delta**2*sp.diag(1,1,1,2,2,2)-cov)
    mean_error=max(sum(abs(x) for x in (sp.eye(3)-mean).row(i)) for i in range(3))
    num_allowance=PAD*weighted_l1(s.T,[1]*3)*weighted_l1(n,[1]*3)
    heat=F(1-mean_error-delta-num_allowance)
    finite_arc=[tail(4,288-j)+tail(4,288) for j in (1,2,3)]
    change=SOURCE_SUP*weighted_l1(s.T,SUP)*weighted_l1(n,finite_arc)
    vac=heat-change
    assert vac>F(".11")
    wc=list(gram_vertices(rows,"W",reader))
    dc=list(gram_vertices(rows,"D",("1","2","3")))
    w=max(operator_upper(s*m*s.T) for m in wc)
    d=max(operator_upper(n.T*m*n) for m in dc)
    ncost=operator_upper(n.T*n)
    zn=1+tail(4,288)
    wv=w*zn;dv=d*zn
    absolute=vac**2/(wv*ncost)
    # For old_winding all three original readers lie at the old and next two
    # layers. Moving only h onto the next layer changes its cross costs.
    two_w=w
    if ix==3:
        # Uniform cost after the third row moves: its diagonal remains measured.
        # The first two rows move together and retain their original cross.
        two_w=max((root(operator_upper(s[:,:2]*m[:2,:2]*s[:,:2].T))
                   +root(sum(s[i,2]**2 for i in range(3))*m[2,2]))**2
                  for m in wc)
    eps=F("8.288744e-64")
    return dict(key=key, left=s,right=n,heat=heat,vac=vac,thermal_error=change,
                w=w,d=d,wv=wv,dv=dv,two_w=two_w,
                absolute=absolute,eta=vac**2/(wv*dv),
                three_wall=2*eps*vac**2/(3*wv*dv),two_wall=eps*vac**2/(2*two_w*zn*dv),
                column_norm=root(sum(s[i,2]**2 for i in range(3))),
                reader_sup=weighted_l1(s.T,SUP))


def calculate():
    data=json.loads((DAY/"innovation41/report.json").read_text(),parse_float=F)
    chains,_=original.read_chains()
    return {k:single_chart(k,chains,data["boxes"]["4"]["rows"]) for k in CHARTS}


if __name__=="__main__":
    for k,t in calculate().items():
        print(k,{n:float(t[n]) for n in ("heat","vac","thermal_error","w","d","absolute","eta","three_wall","two_wall")})
