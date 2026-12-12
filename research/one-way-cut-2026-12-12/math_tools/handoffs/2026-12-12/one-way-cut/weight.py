#!/usr/bin/env python3
"""Integrated importance moments for conditional spherical marks. Rational bounds."""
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


def conditional(beta,q):
    assert q%2==0
    K=36
    # n and m <= K. A single omitted index uses an l1 majorant over all k.
    f=[F(0)]+[up(n*sqrt_up(ratio(beta,n))*ratio(5*beta,n)) for n in range(1,K+1)]
    n=K+1
    r=F(n+1,n)**2*sqrt_up(beta/(2*(n+1)))*(5*beta/(2*(n+1)))
    tail=up(n*n*sqrt_up(ratio(beta,n))*ratio(5*beta,n)/(1-r))
    total=sum(j*z for j,z in enumerate(f))
    stop=2*tail*total+tail**2
    var,peak=F(0),F(0)
    for k in range(2*q+1,2*K,2):
        term=up(sum((f[i]*f[j] for i in range(1,K+1)
            for j in range(max(1,k+1-i,i+1-k),min(K,i+k-1)+1) if (i+j)%2==0),F(0)))
        var+=term**2*b2(q,k)
        peak+=term*k*sqrt_up(b2(q,k))
    inv=up(2*In(beta,1)[1]*exp_hi(beta)/beta)
    s=up(((sqrt_up(var)+stop)*inv)**2)
    return s, up((peak+stop)*inv)


def weights(beta,q):
    K=40
    # Here no staple integration. The signed Wilson comparison pays the actual fields.
    f=[F(0)]+[up(n*sqrt_up(ratio(beta,n))) for n in range(1,K+1)]
    n=K+1
    r=F(n+1,n)**2*sqrt_up(beta/(2*(n+1)))
    tail=up(n*n*sqrt_up(ratio(beta,n))/(1-r))
    full=2*tail*sum(j*z for j,z in enumerate(f))+tail**2
    var,peak=F(0),F(0)
    for k in range(2*q+1,2*K,2):
        term=up(sum((f[i]*f[j] for i in range(1,K+1)
              for j in range(max(1,k+1-i,i+1-k),min(K,i+k-1)+1) if (i+j)%2==0),F(0)))
        var+=term**2*b2(q,k)
        peak+=term*k*sqrt_up(b2(q,k))
    scale=up(2*In(beta,1)[1]/beta)
    v=up(((sqrt_up(var)+full)*scale)**2)
    b=up((peak+full)*scale*exp_hi(beta))
    return v,b


def power_bound(x):
    # exp(x)-1 by first 48 terms, for moderate x only
    if x>=15:return "over 15 in exponent"
    t=F(1)
    y=F(0)
    for i in range(1,49):
        t=up(t*x/i)
        y=up(y+t)
    y+=t*x/(49-x)
    return y


def main():
    for beta in (F(2299188,10**6),F(2510363,10**6)):
        for q in (8,10,12):
            v,b=weights(beta,q)
            print("beta",str(beta),"q",q,"v",upper(v,21),"b",upper(b,10))
            vpost,delta=conditional(beta,q)
            assert 0<delta<=b<1
            print("public conditional variance",upper(vpost,23),"peak",upper(delta,15))
            mom={}
            for l in (2,4,6):
                c=sum(comb(l,i)*b**(i-2) for i in range(2,l+1))
                mom[l]=power_bound(2*3457*v*c)
                print("moment",l,"minus one <=",upper(mom[l],15))
            iz2=power_bound(2*3457*3*vpost/(1-delta)**4)
            cost=mom[2]+sqrt_up(mom[4]*iz2)
            print("posterior mean relative excess <=",upper(cost,15))
            print("single-root public Hellinger <=",upper(3457*vpost/(2*(1+F(isqrt((1-delta).numerator*S*S//(1-delta).denominator),S))**2),23))
    print("OK rational mixed-weight moment bounds with common rotations")


if __name__=="__main__":
    main()
