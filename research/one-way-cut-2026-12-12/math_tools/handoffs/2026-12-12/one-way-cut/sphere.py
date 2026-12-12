#!/usr/bin/env python3
"""Rational SU(2) certificates for half-kernels, angular rules, and cut pressure."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt


S=10**56


def up(x):
    return F(-((-x.numerator*S)//x.denominator),S)


def down(x):
    return F((x.numerator*S)//x.denominator,S)


def sqrt_bounds(l,h):
    return (F(isqrt(l.numerator*S*S//l.denominator),S),
            F(isqrt(h.numerator*S*S//h.denominator)+1,S))


@lru_cache(maxsize=None)
def In(z,n):
    # Sum through k=110. The first omitted ratio bounds all following ratios.
    t=(z/2)**n/factorial(n)
    s=t
    for k in range(1,111):
        t=t*z*z/(4*k*(n+k))
        s+=t
    r=z*z/(4*111*(n+111))
    assert 0<=r<1
    return down(s),up(s+t*r/(1-r))


def exp_hi(x):
    t=s=F(1)
    for i in range(1,95):
        t=t*x/i
        s+=t
    r=x/95
    assert r<1
    return up(s+t*r/(1-r))


def upper_decimal(x,n=18):
    a=10**n
    k=-((-a*x.numerator)//x.denominator)
    return str(k//a)+"."+str(k%a).zfill(n)


def lower_decimal(x,n=9):
    a=10**n
    k=(a*x.numerator)//x.denominator
    return str(k//a)+"."+str(k%a).zfill(n)


def ratio(z,n):
    a,b=In(z,n)
    c,d=In(z,1)
    return down(a/d),up(b/c)


def coeff(j,k,J):
    # U_j(2t-1), degree-elevated from j to J, coefficient of B_{J,k}.
    return sum(F((-1)**(j-i)*comb(2*j+2,2*i+1)*comb(J-j,k-i),2*comb(J,k))
               for i in range(max(0,k-(J-j)),min(k,j)+1))


def positive(beta,J):
    intervals=[sqrt_bounds(*ratio(beta,n)) for n in range(1,J+2)]
    # The rectangular interval box gives simultaneous lower coefficients.
    lows=[]
    for k in range(J+1):
        nums=[(j+1)*coeff(j,k,J) for j in range(J+1)]
        lows.append(sum(x*intervals[j][int(x<0)] for j,x in enumerate(nums)))
    # De Casteljau at t=1/2 when a single cell is too crude.
    def certify(c,depth=0):
        if min(c)>0 or depth==5:return min(c)
        rows=[c]
        for _ in range(J):
            p=rows[-1]
            rows.append([(x+y)/2 for x,y in zip(p,p[1:])])
        return min(certify([w[0] for w in rows],depth+1),
                   certify([w[-1] for w in reversed(rows)],depth+1))
    lower=certify(lows)
    assert lower>0
    n=J+2
    r=(F(n+1,n)**2)*sqrt_bounds(*([beta/(2*(n+1))]*2))[1]
    tail=n*n*sqrt_bounds(*ratio(beta,n))[1]/(1-r)
    assert r<1
    if J==19:assert lower>tail
    return lower,lower-tail


def errors(beta,J):
    n=J+2
    e=exp_hi(beta)
    u=In(beta,n)[1]
    r=F(n+1,n)**2*beta/(2*(n+1))
    s=r*(5*beta/(2*(n+1)))**2
    assert r<1 and s<1
    raw=2*e*n*n*u/(beta*(1-r))
    heat=2*e*n*n*u*ratio(5*beta,n)[1]**2/(beta*(1-s))
    return up(raw),up(heat)


def hopf(J):
    # Angular phases theta=2pi*i/q + l*pi/q, phi=2pi*j/q + l*pi/q.
    q=J+1
    count=0
    for r in range(-2*J,2*J+1):
        for s in range(-2*J+abs(r),2*J+1-abs(r)):
            if r==s==0:continue
            assert r%q or s%q or (r//q+s//q)%2
            count+=1
    p=(J+2)//2
    assert 2*p-1>=J
    return p*2*q*q,count


def poisson(beta):
    # Use exp(-mu)<=1 / Taylor_40(mu).
    mu=2*beta
    t=z=F(1)
    for k in range(1,41):
        t=t*mu/k
        z+=t
    k=32
    return 4*8*5184*mu**k/(factorial(k)*(1-mu/(k+1))*z)


def main():
    for beta in [F(2299188,10**6),F(2510363,10**6)]:
        print("beta",str(beta),"M=5184, non-tree=3457")
        print("four Poisson rows, any count >=32 <=",upper_decimal(poisson(beta),18))
        if beta<F(23,10):assert poisson(beta)<F(118,10**13)
        for j in (11,12,13,14,15,19):
            l,_=positive(beta,j)
            g=positive(beta,19)[1]
            s,t=errors(beta,j)
            assert s<1
            n,c=hopf(j)
            print("J=%d labels=%d angular=%d F_J>=%s F_inf>=%s"%(
                j,n,c,lower_decimal(l),lower_decimal(g)))
            print(" max relative",upper_decimal(s,19),"4*3457*single thermal",upper_decimal(4*3457*t,23))
            if j==15:
                assert n==4096 and l>F(9,1000) and g>F(9,1000)
                assert 4*3457*t < (F(16,10**17) if beta<F(23,10) else F(405,10**17))
            if j==19:
                assert n==8000 and s < (F(158,10**17) if beta<F(23,10) else F(115,10**16))
    print("OK all rational, no field data")


if __name__=="__main__":
    main()
