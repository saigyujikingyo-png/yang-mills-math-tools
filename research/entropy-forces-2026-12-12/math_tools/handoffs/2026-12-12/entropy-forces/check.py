#!/usr/bin/env python3
"""Test entropy identities, score brackets, link series and strict countermodels."""
from fractions import Fraction as F
from itertools import product
from math import factorial, exp, log
import numpy as np
from scipy.special import ive


def certain():
    # Rational bounds for the SU(2) heat kernel and tilted score truncation.
    e=F(271,100)
    assert sum(F(1,factorial(k)) for k in range(6))>e
    tail=4/e**3+(9/e**8)/(1-F(16,9)/e**7)
    assert 1-tail>F(79,100)
    print("h1 certified lower > %.6f"%(int((1-tail)*10**6)/10**6))
    for x in (F(2299188,10**6), F(2510363,10**6)):
        u=12*x
        K=6*x
        def r(j): return u**(j+1)/factorial(j+1)/(1-u/(j+2))
        for j in range(int(u)+1,300):
            if r(j)<1 and 2*K*r(j-1)/(1-r(j))<F(1,10**12): break
        assert j<299
        err=2*K*r(j-1)/(1-r(j))
        print("beta",float(x),"order",j,"error < 1e-12; integer ceiling times 1e15",
              -((-err*10**15)//1))


def rel(p,q):
    return np.sum(p*np.log(p/q))


def heat_ch(p,u,axis=-1):
    return u*p+(1-u)*p.mean(axis=axis,keepdims=True)


def finite():
    # Positive definite symmetric kernels, all entries positive, full multiplicities.
    rng=np.random.default_rng(1251226)
    cnt=0
    for d in (2,3,5,9):
        for k in range(20):
            W=rng.random((d,d))**3
            T=W@W.T+.25*np.eye(d)
            T/=np.linalg.eigvalsh(T)[-1]
            for n in (4,6,8):
                K=np.linalg.matrix_power(T,n//2)
                Z=np.sum(K*K)
                pop=np.linalg.eigvalsh(K)**2/Z
                H=-(pop@np.log(pop))
                s2=-np.log(pop@pop)
                p=K*K/Z
                m=p.sum(axis=0)
                inf=rel(p,np.outer(m,m))
                assert log(Z)<=inf+1e-12 and inf<=H+1e-12
                assert s2<=2*inf+1e-12
                assert H <= n*log(np.sum(np.linalg.eigvalsh(T)**(n-1)))-(n-1)*log(Z)+1e-12
                u=.21
                j=inf-rel(heat_ch(p,u),np.outer(m,heat_ch(m,u)))
                assert .79*inf-1e-12<=j<=inf+1e-12
                ref=np.einsum("ij,kl->ijkl",p,p)
                alt=np.einsum("jk,li->ijkl",p,p)
                R=np.sqrt(ref*alt)
                assert abs(R.sum()-exp(-s2))<3e-12
                R/=R.sum()
                assert max(abs(rel(R,g)-s2) for g in (ref,alt))<5e-12
                raw=diff=0.
                while R.ndim:
                    D=rel(R,ref)
                    HD=rel(heat_ch(R,u),heat_ch(ref,u))
                    R,ref=R.sum(axis=-1),ref.sum(axis=-1)
                    base=rel(R,ref)
                    assert .79*(D-base)-1e-11<=D-HD<=D-base+1e-11
                    raw+=D-base
                    diff+=D-HD
                assert abs(raw-s2)<1e-11 and .79*s2-1e-11<=diff<=s2+1e-11
                cnt+=1
    print("positive circles and four-cut KL",cnt)


def branch():
    rng=np.random.default_rng(12800)
    cnt=0
    sharp=0
    def norm(x,w): return np.sum(w*np.sum(x*x,axis=-1))
    for it in range(26):
        # P+ reveals A,B. P- reveals only A. Vary the local law.
        w=rng.random((2,3,5))+.08
        w/=w.sum()
        sigma=rng.normal(size=w.shape+(3,))
        def P(x,axes):
            return np.sum(w[...,None]*x,axis=axes,keepdims=True)/np.sum(w,axis=axes,keepdims=True)[...,None]
        a=P(sigma,(2,))
        b=P(sigma,(1,2))
        d=norm(a-b,w)
        plus=rng.random((2,3,1,1))
        minus=rng.random((2,1,1,1))
        for l,fitted in product((0,1,3,7),(True,False)):
            gt=a if fitted else rng.normal(size=a.shape)
            bt=b if fitted else rng.normal(size=b.shape)
            kp=a+plus**l*(sigma-a)
            km=b+minus**l*(sigma-b)
            up=norm(kp-bt,w)
            lo=2*np.sum(w[...,None]*sigma*gt)-norm(gt,w)-norm(km,w)
            assert up>=d-1e-11 and lo<=d+1e-11
            assert abs(up-d-norm(kp-a,w)-norm(bt-b,w))<1e-11
            assert abs(d-lo-norm(km-b,w)-norm(gt-a,w))<1e-11
            cnt+=1
        # Hidden one-link density W, given the remaining environment.
        W=rng.random(w.shape+(4,))+.04
        W/=W.sum(axis=-1,keepdims=True)
        p=P(W,(2,))
        q=P(W,(1,2))
        r=rng.random(q.shape)+.05
        r/=r.sum(axis=-1,keepdims=True)
        def dkl(v,u): return np.sum(w[...,None]*v*np.log(v/u))
        for l in (0,1,2,10):
            p1=p+plus**l*(W-p)
            leak=dkl(p,q)
            extra=dkl(p1,r)-leak
            assert abs(extra-dkl(p1,p)-dkl(q,r))<2e-12 and extra>=-1e-12
            sharp+=1
    print("stationary score brackets",cnt,"posterior KL gaps",sharp)


def wrong():
    # A known product parity. Omitting the true prefix misses the information.
    z=np.zeros((2,2,2))
    for a,b,y in product(range(2),repeat=3):
        z[a,b,y]=(.95 if a^b==y else .05)/4
    e=0.
    for k in (0,1):
        u=z.sum(axis=k)
        e+=rel(u,np.outer(u.sum(axis=0),u.sum(axis=1)))
    whole=rel(z,z.sum(axis=2,keepdims=True)*z.sum(axis=(0,1),keepdims=True))
    assert abs(e)<1e-14 and whole>.49
    print("discarded-prefix example: separate %.3f, joint %.8f"%(e,whole))
    for L in (4,16,64,256):
        n=8
        d=L+1
        eps=d**-4/n
        T=(1-eps)*np.diag([1.]+[L**(-1/n)]*L)+eps/d
        K=np.linalg.matrix_power(T,n//2)
        p=K*K/np.sum(K*K)
        pop=np.linalg.eigvalsh(K)**2/np.sum(K*K)
        ent=-log(pop@pop)
        I=rel(p,np.outer(p.sum(axis=0),p.sum(axis=1)))
        assert abs(I-(log(2)+log(L)/2))<.03
        assert ent<log(4)+.001
        print("tail multiplicity",L,"I %.7f, S2 %.7f"%(I,ent))


def approx():
    # SU(2) radial polynomials in U_j, attenuated by the true heat eigenvalues.
    # Taylor partial sums formed recursively with x U_j=(U_{j-1}+U_{j+1})/2.
    # Compare normalised force with Bessel series; moderate fields only.
    x=np.linspace(-.94,.94,111)
    th=np.arccos(x)[:,None]
    j=np.arange(90)
    U=np.sin((j+1)*th)/np.sin(th)
    D=((j+1)*np.cos((j+1)*th)-U*np.cos(th))/np.sin(th)
    cnt=0
    for H in (.2,1.,2.,4.,6.):
        coef=np.zeros(len(j))
        coef[0]=1.
        term=coef.copy()
        for m in range(1,80):
            term=(H/m)*(term+0.5*(np.r_[term[1:],0.]+np.r_[0.,term[:-1]]))
            coef+=term
        exact=(j+1)*ive(j+1,H)/ive(1,H)
        for s in (0.,.001,.07,.25,1.):
            att=np.exp(-s*j*(j+2))
            a=coef*att
            v=exact*att
            r=(D@a)/(U@a)
            assert max(abs(r-(D@v)/(U@v)))<8e-9
            if s==0:
                assert max(abs(r+H*np.sin(th[:,0])))<8e-9
            cnt+=1
    print("tilted force Taylor and Bessel comparisons",cnt)


if __name__=="__main__":
    certain()
    finite()
    branch()
    wrong()
    approx()
    print("all entropy diagnostics passed")
