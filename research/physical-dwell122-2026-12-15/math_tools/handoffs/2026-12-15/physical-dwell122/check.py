"""Finite positive semigroups, direct spectral compression and exact three-trace checks."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from math import pi, cos, exp, sqrt, factorial, prod
import numpy as np

def elementary(x,r):
    a=[F(1)]+[F(0)]*r
    for item in x:
        for j in range(r,0,-1):
            a[j]+=item*a[j-1]
    return a[r]

def score(x,r):
    den=elementary(x,r-1)
    return r*elementary(x,r)/den if den else F(0)

def three():
    cases=ratios=0
    for n in range(1,9):
        for raw in combinations_with_replacement(range(1,6),n):
            p=[F(i,sum(raw)) for i in raw[::-1]]
            x2=[i*i for i in p]
            p2=sum(x2)
            p3=sum(i**3 for i in p)
            u=(1-3*p2+2*p3)/(1-p2) if n>1 else 0
            assert score(p,3)==u
            assert sum(p[2:])**2<=1-3*p2+2*p3
            assert 2*p[0]>=1-u
            for r in range(2,n+2):
                v=score(p,r)
                assert sum(p[r-1:])<=v<=r*sum(p[r-1:])
                assert score(x2,r)<=v*v
                ratios+=1
            cases+=1
    for k in range(1,6):
        for x in product(range(1,7),repeat=k):
            normal=[F(7),F(2),F(1)]
            z=normal+list(x)*2
            p=sorted((j/sum(z) for j in z),reverse=True)
            assert F(4*sum(x),7)<=8*score(p,3)/(1-score(p,3))
    # 2/(cL)=1/(sqrt(2)L) < 5/(7L). Bound exp(x) by 1/(1-x).
    # e^336 < [sum from 0 to 16 of 1/k! + 18/(17*17!)]^336.
    eupper=sum(F(1,factorial(k)) for k in range(17))+F(18,17*factorial(17))
    L=226
    assert 64*(1+L)==14528
    # log(20/9)<1, hence exp(L*a_L*log K0) < e.
    assert L*F(5,7*L-5)<1 and F(20,9)<F(5,2)
    assert 4*F(2,9)**L*eupper**337<1
    print("U1-U5",cases,"spectra",ratios,"ratios, length threshold verified")

def dense():
    gen=np.random.default_rng(122)
    tests=0
    for d in [3,4,5,7]:
        swap=np.arange(2*d)^1
        I=np.eye(2*d)
        P=(I-I[swap])/2
        for _ in range(15):
            a=gen.uniform(size=(2*d,2*d))
            a=a+a.T+I*(3*d)
            a=.5*(a+a[np.ix_(swap,swap)])
            a/=np.linalg.eigvalsh(a)[-1]
            H=np.diag(np.repeat(gen.uniform(size=d)<.65,2))
            for k in (1,2,4,16,128):
                B=np.linalg.matrix_power(a,k)
                V=np.linalg.matrix_power(H@a@H,k)
                diff=np.trace(P@(B-V))
                assert -1e-12<=diff<=k*np.trace(P@B@(I-H))+1e-12
                assert np.linalg.norm(P@(B-V))**2<=np.trace(P@(B@B-V@V))+1e-12
                tests+=1
    phi=np.array([sqrt(3)/2,.5])
    v=np.outer(phi,phi)
    K=v+exp(-1)*(np.eye(2)-v)
    h=np.sqrt(np.diag(K))
    assert (K@h)[0]>h[0] and (K@h)[1]<h[1]
    print("D4 rejected, D5",tests,"positive kernels and time powers")

def rings():
    # Fourier blocks only. We never materialize the large state space.
    tests=0
    for l in (18,64,200,1024,4096):
        D=l**(4/3)
        q=l**(1/12)
        E=32*D**1.5/q
        for n in [4,6,8,24,64]:
            modes=[n*n/(2*pi**2)*(1-cos(2*pi*j/n)) for j in range(n)]
            loss=[]
            vS=vC=0.
            for j in range(1,n,2):
                w=modes[j]
                b=D+E*w-1-w
                eta=2*D/(sqrt(b*b+4*D)+b)
                assert eta>0 and (eta>=D/(3*E) or j not in (1,n-1))
                z=eta**2/(D+eta**2)
                vS+=exp(-1-w+eta)*z+exp(min(0,l-D-E*w))
                vC+=exp(-1-w+eta)*(1-z)
                loss.append(eta)
            # For m large, X/m<=2. The omitted denominator contains the zero modes.
            assert 16*(D+1)*vS<q*q/D
            assert vC>.25
            # Relative odd trace in the continuous killing limit, including degeneracies.
            def ratio(t):
                omega=modes[1]
                a=sum(exp(-t*(v-omega)) for v in modes[1::2])
                b=sum(exp(t*(loss[i]-v+omega)) for i,v in enumerate(modes[1::2]))
                return a/b
            assert ratio(l)<ratio(1)<1
            tests+=1
    print("D11-D14",tests,"Fourier cut comparisons, no physical data")

if __name__=="__main__":
    dense()
    rings()
    three()
