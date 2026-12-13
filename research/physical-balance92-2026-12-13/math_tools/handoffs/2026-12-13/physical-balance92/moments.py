"""Rational checks of the Gaussian readouts and the scalar Hellinger bound."""
from math import factorial as fac, comb
from fractions import Fraction as F
from itertools import permutations
from functools import reduce
from operator import mul
import json


def product(xs):
    return reduce(mul,xs,1)


def convolve(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[i+j]+=u*v
    return c


def even(n):
    # Start at k=n. At each step verify positivity of coefficients
    # in the basis u^(n-k) (1-u)^j, in addition to (46).
    poly=[1]
    for k in range(n,0,-1):
        a=[0]*(len(poly)+1)
        for j,v in enumerate(poly):
            a[j]+=(2*k-2-j)*v
            a[j+1]+=(n-k+j+1)*v
        assert min(a)>=0
        poly=a
    p=product(range(1,2*n,2))
    assert poly==[0]+[p*comb(n-1,j) for j in range(n)]
    # independent monomial integration at rational shape
    for aa in [F(1,2),F(1),F(17,9)]:
        for M in [1,3,16]:
            x=aa*M
            integral=sum(F(w*(-1)**j*comb(n-1,j), 2*x+i+j)
                for i,w in enumerate(poly) for j in range(n))
            assert integral/(2**(n-1)*fac(n-1))==product(
                (2*j-1)/(2*x+2*j-1) for j in range(1,n+1))


def rising(x,n):
    return product(x+j for j in range(n))


def phase_checks():
    # Verify the cycle expansion independently by enumeration.
    rows=0
    for n in range(2,9):
        for r in (n,2*n):
            flat=F(9,4)
            bt=product(1+F(j,r*flat) for j in range(n))
            assert bt==rising(r*flat,n)/(r*flat)**n
            flatavg=product(F(r,r*flat+j) for j in range(1,n))
            assert flatavg==flat**(1-n)/bt
            x=[F(1,7),F(1,2),F(5,14)]
            pw=[sum(f**k for f in x)*F(1,r**max(0,k-1)) for k in range(n+1)]
            z=F(0)
            for perm in permutations(range(n)):
                seen=set()
                v=1
                for j in range(n):
                    if j in seen:
                        continue
                    t=0
                    while j not in seen:
                        seen.add(j)
                        j=perm[j]
                        t+=1
                    v*=pw[t]
                z+=v
            a=[1]
            for f in x:
                a=convolve(a,[comb(k+r-1,k)*f**k for k in range(n+1)])[:n+1]
            assert z==a[n]*F(fac(n),r**n) and z>=1
            rows+=1
    return rows


def exp_bounds(x,n=64):
    assert 0<=x<=2
    y=sum(F(x**j,fac(j)) for j in range(n))
    return y,y+F(x**n,fac(n))/(1-x/(n+1))


def angle():
    l,r=F('1.25643'),F('1.25644')
    for _ in range(24):
        assert exp_bounds(l)[1]<1+2*l and exp_bounds(r)[0]>1+2*r
        m=(l+r)/2
        if exp_bounds(m)[1]<1+2*m:
            l=m
        else:
            r=m
    L=2*l/(1+2*r)**2
    R=2*r/(1+2*l)**2
    assert F(45125,100000)**2<L<R<F(45127,100000)**2
    return [units(L,R),units(l,r)]


def I0(z,depth=512):
    def end(h):
        for j in range(depth,0,-1):
            h=F(j,2*j+1+z-(j+1)*h)
            assert 0<h<1
        return 1/(1+z-h)
    a,b=end(F(0)),end(F(1))
    assert a<b and b-a<F(1,10**7)
    return a,b


def units(a,b):
    assert 0<=a<=b
    scale=10**10
    return [(a.numerator*scale)//a.denominator,-((-b.numerator*scale)//b.denominator)]


def two_beta(lower,upper):
    # complex contrast. Input rigorous bounds in SITE from the prior package.
    K=F(upper)
    z=2*(K-1)
    a,b=I0(z)
    lo=(1-2*z-z*z+(3*z*z+z**3)*a)/3
    hi=1/(2*F(lower)+1)
    assert 0<lo<hi
    return units(lo,hi)


def run():
    for n in range(1,97):
        even(n)
    return {'scale':10**10,'recurrences':96,'cycles':phase_checks(),
            'angle':angle(),
            'ED2':{'2299188':two_beta('1.008717','1.052003'),
                   '2510363':two_beta('1.009470','1.196031')}}


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
