"""Rational tests of (5), numerical checks of (6)-(17) on nonscalar laws."""
from fractions import Fraction as Fr
from math import log, sqrt, comb
from itertools import product
import numpy as np
import sheet


def integer():
    checks=0
    for n,seed in product((2,3,5),range(6)):
        rng=np.random.default_rng(seed)
        B=rng.integers(1,9,(n,n)).astype(object)
        A=B@B.T+(seed+1)*np.eye(n,dtype=object)
        P=[np.eye(n,dtype=object)]
        for _ in range(46):
            P.append(P[-1]@A)
        for q,k,l in product(range(1,6),range(1,6),range(1,6)):
            # t-q=kl, T-t=2l.  No Perron normalization needed.
            t=q+k*l
            T=t+2*l
            for i in range(n):
                lhs=sum(Fr(P[t][i,j]**(k+2),P[T][i,j]**k) for j in range(n))
                assert lhs<=P[2*q][i,i]
                checks+=1
    return checks


def row(T,K,g,r,h):
    # Marginal of two centers and the two arm ends between them. Check (10)
    # directly, without taking a log ratio of two conditional means.
    def ct(i):
        return np.sum(T(i)*T(r-i)*np.log(T(i)))/K(r)
    e=ct(g-2*h)-ct(g)
    Z=T(h)[:,None,:,None]*T(g-2*h)[None,None,:,:]*T(h)[None,:,None,:]
    joint=T(r-g)[:,:,None,None]*Z/K(r)
    assert abs(joint.sum()-1)<1.e-11
    vals=T(g-2*h)[None,None,:,:]/T(g)[:,:,None,None]
    ans=np.sum(joint*np.log(vals))
    assert abs(e-ans)<1.e-11 and ans>-1.e-11
    b=g//4
    assert e <= (2*h)/(g-2*h-b)*log(K(b)/K(r))+1.e-11


def risk(T,K,s,L,w):
    t=s-w
    n=len(T(s))
    p=T(w)*T(t)/K(s)
    q=T(w)*T(L-w)/K(L)
    ratio=p/q
    assert abs(p.sum()-1)<1e-12 and abs(q.sum()-1)<1e-12
    for a in range(1,t):
        u=(t-a)/(L-s)
        bound=(K(L)/K(s))**u*sqrt(K(2*w)*K(2*a))/K(s)
        assert (p*ratio**u).sum()<=bound+1e-10
        tests=np.arange(n*n).reshape(n,n)+1
        test=1.0/tests
        assert (p*test).sum()<=bound**(1/(u+1))*(q*test).sum()**(u/(1+u))+1e-10
    # Both tips C and full Y are kept. This makes the two conditional
    # center laws exactly equal. The marginal given C alone changes.
    J=T(w//2)[:,None,:]*T(w-w//2)[None,:,:]/T(w)[:,:,None]
    ch=np.column_stack((np.arange(1,n+1),np.arange(n,0,-1)))/(n+1)
    common=J[:,:,:,None]*ch[None,None,:,:]
    cond=common/common.sum(axis=2,keepdims=True)
    P=common*p[:,:,None,None]
    Q=common*q[:,:,None,None]
    def decoder(a):
        v=(a*P+(1-a)*Q).sum(axis=(0,1))
        return v/v.sum(axis=0)
    def costs(a):
        ll=np.log(cond/decoder(a)[None,None,:,:])
        return np.sum(P*ll),np.sum(Q*ll)
    # Use the law of C,Y after integrating out X.
    tv=np.sum(P.sum(axis=2,keepdims=True)*abs(cond-decoder(0)[None,None,:,:]))/2
    tvL=np.sum(Q.sum(axis=2,keepdims=True)*abs(cond-decoder(0)[None,None,:,:]))/2
    assert tvL<=sqrt(max(0,costs(0)[1])/2)+1e-10
    assert tv<=bound**(1/(u+1))*tvL**(u/(1+u))+1e-10
    low,high=0.,1.
    for _ in range(60):
        mid=(low+high)/2
        a,b=costs(mid)
        if a>b:
            low=mid
        else:
            high=mid
    a,b=costs(mid)
    radius=mid*a+(1-mid)*b
    assert max(a,b)<=radius+1e-11
    for x in np.linspace(0,1,21):
        c,d=costs(x)
        assert x*c+(1-x)*d<=radius+1e-10<=max(c,d)+2e-10
    return np.max(abs(decoder(1)-decoder(0)))


def sample():
    cases=0
    for den,p in product((3,8,32,130),(.03,.1,.25,.5,.9)):
        A=np.array([[1,den],[3,2]],dtype=float)/(den+6)
        B=np.array([[1,2],[den,1]],dtype=float)/(den+4)
        def val(Z):
            w=2*np.sqrt(Z*Z.T)/(Z+Z.T)
            score=np.sum(w*Z)
            assert abs(score-np.sum(np.sqrt(Z*Z.T)))<1e-13
            return score
        v=val(p*A+(1-p)*B)
        previous=0
        b=4*max(A.max(),B.max())
        for n in range(1,25):
            cur=sum(comb(n,k)*p**k*(1-p)**(n-k)*val((k*A+(n-k)*B)/n) for k in range(n+1))
            assert previous-1e-12<=cur<=v+1e-12 and v-cur<=2*sqrt((b-1)/n)
            previous=cur
            cases+=1
    return cases


def run():
    cnt,rv,err=0,0,0.
    for n,seed in product((2,3,5),range(7)):
        rng=np.random.default_rng(seed)
        B=rng.uniform(.05,1,(n,n))
        T,K=sheet.kernel(B@B.T+(seed+1)*np.eye(n))
        for s,L,w in product((8,12),(18,32),(2,4,6)):
            err=max(err,risk(T,K,s,L,w))
            cnt+=1
        for r in (18,27,64):
            for g in (5,7,9,11,13,16):
                for h in range(1,(g+3)//4):
                    row(T,K,g,r,h)
                    rv+=1
    assert err>.001
    return dict(rows=integer(),moments=cnt,extensions=rv,
                largest_prior_effect=round(err,7),averages=sample())


if __name__=='__main__':
    print(run())
