"""Wilson temporal-layer checks for round 102. No network or new chains."""
import collections
from itertools import product
from math import exp, log, pi
from pathlib import Path
import re
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e
import predict


def independent_integrals():
    # Scaled heat kernel. Variable u=1/sqrt(t) at infinity.
    b=i0e
    f=lambda t:b(2*t)**3
    def large(u):
        return 2*f(1/u**2)/u**3
    def log_small(t):
        return (np.exp(-t)-f(t))/t if t else 5.
    def log_large(u):
        return 2*(np.exp(-1/u**2)-f(1/u**2))/u
    I=lambda z:quad(z,0.,1.,epsabs=2.e-14,epsrel=3.e-13)[0]
    g=I(f)+I(large)
    w=I(log_small)+I(log_large)
    assert .25273100985<g<.25273100987
    assert 1.67338930<w<1.67338931
    print("g3,b3,dual per SU2 site",round(g,12),round(w,12),round(1.5*(log(6)-w),12))
    # Two dimensions of cancellation. Re-evaluate (24) on a periodic Fourier mesh.
    for k in (1,3,16):
        a=predict.coefficient(k,93)
        n=60
        P=2-2*np.cos(np.arange(n)*2*pi/n)
        X=P[:,None,None]+P[None,:,None]
        Z=P[None,None,:]
        d=X+Z
        den=d.copy()
        den[0,0,0]=1
        vals=sum(np.cos(2*pi*i/n)/(d+q if i else den) for i,q in enumerate(P))/n
        y=float(np.mean(X*Z**k*vals))
        assert abs(a-y)<1e-7*a
        print("k, normalized coefficient",k,round(a/4**k,12))
    # Independent small boxes check tr log and covariance operator formulas.
    for l in range(1,6):
        k=2*np.eye(l)-np.eye(l,k=1)-np.eye(l,k=-1)
        p=np.arange(1,l+1)
        d=2-2*np.cos(p*pi/(l+1))
        s=sum(np.kron(np.eye(l**i),np.kron(k,np.eye(l**(2-i)))) for i in range(3))
        lhs=np.linalg.slogdet(s)[1]
        rhs=sum(log(x+y+z) for x,y,z in product(d,repeat=3))
        assert abs(lhs-rhs)<2.e-11 and lhs/l**3>w
    x=np.linspace(0,12,401)
    K=1-x/12
    G=np.zeros_like(K)
    for j in range(1,201):
        H=G+K**(j-1)/12
        assert np.max(1/H-x)<12/j+2.e-11
        if j>1:
            assert np.max(np.log(H/G)-2*K**((j-1)//2)/(j-1))<1.e-12
        G=H
    print("five boxes, 80200 spectral nodes")


def stop_test():
    # Only integer arithmetic. Exact endpoint survival, harmonic extension, and mass.
    incs=[]
    e0=(0,0,0)
    for axis in range(3):
        for sign in (1,-1):
            a=list(e0)
            a[axis]=sign
            incs.append(tuple(a))
    def dist(x):
        return max(map(abs,x))
    def value(x):
        i,j,k=x
        return (2*i-j)*(i+2*j+7*k)+k**4+4*i**2*j**2+5
    def add(x,h):
        return tuple(a+b for a,b in zip(x,h))
    steps=0
    for radius in range(1,6):
        active={e0:1}
        esc=collections.defaultdict(int)
        paid=0
        for m in range(1,27):
            b=collections.defaultdict(int)
            d=collections.defaultdict(int)
            for x,n in esc.items():
                d[x]+=12*n
            q=0
            for x,n in active.items():
                b[x]+=6*n
                q+=6*n*value(x)
                for e in incs:
                    y=add(x,e)
                    (b if dist(y)<=radius else d)[y]+=n
                    q-=n*value(y)
            active=b
            esc=d
            paid=12*paid+q
            e=sum(n*value(x) for x,n in active.items())+sum(n*value(x) for x,n in esc.items())
            assert e+paid==value(e0)*12**m
            assert sum(active.values())+sum(esc.values())==12**m
            steps+=1
    print("integer stopped walks",steps)


def directed():
    rng=np.random.default_rng(13244)
    def kernel(d):
        v=rng.normal(size=(d,4))
        return predict.matrix(v/np.linalg.norm(v,axis=1,keepdims=True))
    used=0
    # One-dimensional paths realize noncommuting pair transports. Add a free transverse axis.
    for n in range(3,10):
        X=kernel(n)
        Y=kernel(n)
        Q=kernel(n)
        F=rng.normal(size=(n,3,3))
        T=predict.tr
        def lap(x,y,f):
            return 2*f-x@np.roll(f,-1,axis=0)@T(y)-np.roll(T(x)@f@y,1,axis=0)
        A=F@T(Q)
        rhs=(F-X@np.roll(F,-1,axis=0)@T(Y))@T(Q)
        rhs+=X@np.roll(F,-1,axis=0)@T(Y)@T(Q-X@np.roll(Q,-1,axis=0)@T(Y))
        assert np.max(abs(rhs-A+X@np.roll(A,-1,axis=0)@T(X)))<1.e-13
        # Leave all variables outside the active positions fixed, including the boundary edges.
        for r in range(1,n+1):
            D=(lap(X,Y,F)/12)[:r]
            V=F.copy()
            W=F.copy()
            G=0.
            for j in range(1,16):
                G=G+D
                tmp=np.pad(D,((0,n-r),(0,0),(0,0)))
                D=D-(lap(X,Y,tmp)/12)[:r]
                V[:r]-=(lap(X,Y,V)/12)[:r]
                assert np.max(abs(G+V[:r]-F[:r]))<1e-13
                used+=1
    print("noncommuting stopped recursions",used)


def checks():
    independent_integrals()
    stop_test()
    directed()
    r=predict.old()
    assert np.max(abs(r.mean(axis=0)-[.60184534,.6031323,.31920118,.03153605,.02797989]))<1e-7
    path=Path(__file__).resolve().parent
    numbers=[]
    for f in sorted(path.glob("*.md")):
        t=f.read_text(encoding="utf-8")
        for n in re.findall(r'\\tag\{(\d+)\}',t):
            numbers.append(int(n))
    assert sorted(numbers)==list(range(1,47)),sorted(numbers)
    print("equations 1 through 46 checked for numbering only")


if __name__=="__main__":
    checks()
