#!/usr/bin/env python3
"""Haar-randomized shifted Hopf tables. Only integer and rational operations."""
from fractions import Fraction as F
from math import comb,factorial,isqrt
from functools import lru_cache


S=10**75


def up(x):
    return F(-((-x.numerator*S)//x.denominator),S)


def down(x):
    return F((x.numerator*S)//x.denominator,S)


def upper(x,n=21):
    m=10**n
    k=-((-m*x.numerator)//x.denominator)
    return str(k//m)+"."+str(k%m).zfill(n)


def sqrt_up(x):
    return F(isqrt(x.numerator*S*S//x.denominator)+1,S)


@lru_cache(maxsize=None)
def In(z,n):
    t=(z/2)**n/factorial(n)
    s=t
    for k in range(1,108):
        t=t*z*z/(4*k*(n+k))
        s+=t
    r=z*z/(4*108*(n+108))
    assert r<1
    return down(s),up(s+t*r/(1-r))


def exp_hi(x):
    t=s=F(1)
    for i in range(1,95):
        t=t*x/i
        s+=t
    r=x/95
    assert r<1
    return up(s+t*r/(1-r))


def ratio(z,n):
    return up(In(z,n)[1]/In(z,1)[0])


@lru_cache(maxsize=None)
def legendre(deg,k):
    if k<deg:return F(1,k+1)
    r=sum((-1)**(deg-j)*comb(deg,j)*comb(deg+j,j)*legendre(deg,k-deg+j)
          for j in range(deg))
    return -r/comb(2*deg,deg)


@lru_cache(maxsize=None)
def angle(q,r,parity):
    return sum(comb(r,i) for i in range(r+1) if
               (2*i-r)%q==0 and (2*i-r)//q%2==parity)


@lru_cache(maxsize=None)
def moment(q,l):
    assert q%2==0
    # E (2 <Z,Z'>)^l with independent nodes. The difference grid is the same grid.
    v=F(0)
    for j in range(0,l+1,2):
        a,b=j//2,(l-j)//2
        e=sum((-1)**k*comb(b,k)*legendre(q//2,a+k) for k in range(b+1))
        v+=comb(l,j)*e*e*sum(angle(q,j,r)*angle(q,l-j,r) for r in range(2))
    return v


@lru_cache(maxsize=None)
def b2(q,k):
    if k%2==0:return F(0)
    ell=k-1
    v=sum((-1)**i*comb(ell-i,i)*moment(q,ell-2*i) for i in range(ell//2+1))/k
    assert 0<=v<=1
    if 1<k<=2*q:assert v==0
    return v


def series(beta,q):
    assert q%2==0
    K=36
    # n and m <= K. A single omitted index uses an l1 majorant over all k.
    f=[F(0)]+[up(n*sqrt_up(ratio(beta,n))*ratio(5*beta,n)) for n in range(1,K+1)]
    n=K+1
    r=F(n+1,n)**2*sqrt_up(beta/(2*(n+1)))*(5*beta/(2*(n+1)))
    tail=up(n*n*sqrt_up(ratio(beta,n))*ratio(5*beta,n)/(1-r))
    total=sum(j*z for j,z in enumerate(f))
    stop=2*tail*total+tail**2
    var,rough=F(0),F(0)
    for k in range(2*q+1,2*K,2):
        term=up(sum((f[i]*f[j] for i in range(1,K+1)
            for j in range(max(1,k+1-i,i+1-k),min(K,i+k-1)+1) if (i+j)%2==0),F(0)))
        var+=term**2*b2(q,k)
        rough+=term**2
    inv=up(2*In(beta,1)[1]*exp_hi(beta)/beta)
    s=up(((sqrt_up(var)+stop)*inv)**2)
    u=up(((sqrt_up(rough)+stop)*inv)**2)
    assert s<=u
    # Separate direct six-staple estimate at the same angular rule.
    t=sum((k*ratio(6*beta,k))**2*b2(q,k) for k in range(2*q+1,2*K,2))
    n=2*K+1
    r=F(n+1,n)*6*beta/(2*(n+1))
    t+=((n*ratio(6*beta,n))**2)/(1-r*r)
    return s,u,up(t)


def bound(v):
    z=2*3457*v
    if z>=1:return "n/a"
    return upper(z/(1-z),23)


def main():
    for q in (4,6,8,10,12):
        assert b2(q,1)==1
        for k in range(2,2*q+1):assert b2(q,k)==0
        print("q",q,"points",q**3,"first 3 squared harmonic means",
              " ".join(upper(b2(q,k),10) for k in range(2*q+1,2*q+6,2)))
    for beta in (F(2299188,10**6),F(2510363,10**6)):
        for q in (6,8,10,12):
            s,u,t=series(beta,q)
            print("beta",str(beta),"q",q,"half",bound(s),"coarse half",bound(u),"direct",bound(t))
    print("OK exact angular variance and pressure checks")


if __name__=="__main__":
    main()
