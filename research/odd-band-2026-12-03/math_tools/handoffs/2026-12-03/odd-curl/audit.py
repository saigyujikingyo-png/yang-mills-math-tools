"""Exact one-axis windows, periodic paired transitions and the saved stage 265 check."""
from fractions import Fraction as Q
from math import comb
import json,sys
from pathlib import Path

def coeff(n):
    if n<0:raise ValueError(n)
    a,b=[1],[1,2]
    for _ in range(n):
        c=[0]*(len(b)+1)
        for j,x in enumerate(b):
            c[j]+=2*x
            c[j+1]+=4*x
        for j,x in enumerate(a):c[j]-=x
        a,b=b,c
    assert min(a)>0
    return a

def row(n):
    c=coeff(n)
    return [Q((-1)**k*sum(c[k:]),sum(c)) for k in range(n+1)]

def calc(w,z):
    return sum(u*x*(1 if j==0 else 2) for j,(u,x) in enumerate(zip(w,z)))
def bern(p):
    n=len(p)-1
    return [sum(Q(comb(k,i),comb(n,i))*p[i] for i in range(k+1)) for k in range(n+1)]
def certify(p,depth=12):
    if min(bern(p))>=0:return 1
    assert depth>0
    lo=[Q(y,2**i) for i,y in enumerate(p)]
    hi=[sum(comb(i,k)*lo[i] for i in range(k,len(p))) for k in range(len(p))]
    return certify(lo,depth-1)+certify(hi,depth-1)

def pair_bound(m,M):
    # |F(x)+x^(2M-1)F(1/x)| <= (1+x)(1+x^(2M-2))/T_m(3) for these specific pairs.
    c=coeff(m)
    u=[0]*(2*M);v=u[:]
    for k,y in enumerate(c):
        u[k]+=(-1)**k*y;u[-1-k]+=(-1)**k*y
    for i in [0,1,2*M-2,2*M-1]:v[i]+=1
    return [certify([a+e*b for a,b in zip(v,u)]) for e in [1,-1]]

def run():
    tests=0
    for n in range(33):
        c=coeff(n);w=row(n)
        assert sum(abs(z) for z in w)*2-1<=2*n+1
        assert sum(c)>=(5**n//2)
        for j in range(33):
            x=Q(j,32)
            f=sum(t*(-x)**k for k,t in enumerate(c))/sum(c)
            assert abs(f)*sum(c)<=1
            assert 1+(1+x)*sum(w[k]*x**(k-1) for k in range(1,n+1))==f
            tests+=1
    # On an even sublattice the periodic alternating sum has paired, not truncated, tails.
    circles=0
    for M in range(2,10):
        for m in range(1,M):
            c=coeff(m);w=row(m)
            for j in range(17):
                x=Q(j,16)
                z=[Q(7)]+[-(x**(k-1)+x**(2*M-k-1)) for k in range(1,2*M)]
                exact=sum((-1)**k*a for k,a in enumerate(z))
                err=exact-calc(w,z)
                assert err==2*sum(t*(-1)**k*(x**k+x**(2*M-1-k)) for k,t in enumerate(c))/(sum(c)*(1+x))
                circles+=1
    # First alias at pi/2. Prove log(4) < 1.387 < pi/2 < 1.609 < log(5) < acosh 3.
    def exp(x):
        lo=1;s=Q(1)
        for i in range(1,21):
            s=s*x/i;lo+=s
        return lo,lo+s*x/21/(1-x/22)
    assert exp(Q(1387,1000))[0]>4 and exp(Q(1609,1000))[1]<5
    # Machin formula with alternating-series enclosures.
    def atan(y):
        s=sum((-1)**i*y**(2*i+1)/(2*i+1) for i in range(10))
        return s,s+y**21/21
    x,y=atan(Q(1,5)),atan(Q(1,239))
    assert 16*x[0]-4*y[1]>Q(31415,10000) and 16*x[1]-4*y[0]<Q(31416,10000)
    assert Q(1609,1000)**2-Q(15708,10000)**2>4*Q(174,1000)**2
    assert Q(31415,20000)**2-Q(1387,1000)**2>4*Q(97,1000)*Q(1387,1000)
    # An omitted axis can carry a common sign. Odd derivatives of an iid sign have distance-two covariance -1.
    import numpy as np
    for N in (4,6,8,12,16):
        e=np.eye(N)
        v=np.roll(e,1,axis=0)-np.roll(e,-1,axis=0)
        assert np.linalg.eigvalsh(v@v.T).max()<=4+1e-9
        assert np.linalg.eigvalsh(np.ones((N,N))).max()>=N-1e-9
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'charged-inverse'))
    import importlib.util
    spec=importlib.util.spec_from_file_location('charged_audit',Path(sys.path[0])/'audit.py')
    a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
    return dict(identities=tests,periodic=circles,three_cell_bernstein=[pair_bound(m,3) for m in (1,2)],
                half_rows={m:[str(x) for x in row(m)] for m in (1,2,3,4,8)},stage265=a.old())
if __name__=='__main__':print(json.dumps(run(),indent=2))
