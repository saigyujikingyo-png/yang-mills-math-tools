#!/usr/bin/env python3
"""Independent integer certificate for the cost formula OPTIMAL (49)-(52)."""
from math import factorial as fac, comb, isqrt
from fractions import Fraction as F
from runpy import run_path
from pathlib import Path

api=run_path(str(Path(__file__).resolve().with_name("verify.py")))
A=api["A"]
rupper=api["rupper"]
fmt=api["fmt"]
mul=api["mul"]
shift=api["shift"]


def add(*terms):
    p=[0]*max(map(len,terms))
    for t in terms:
        for j,x in enumerate(t):p[j]+=x
    return p


def scale(k,p):return [k*x for x in p]


def verify50():
    # u=t^2/4. Work with a common denominator, including a uniform tail.
    n=34
    a=[fac(j)*fac(j+1) for j in range(n+2)]
    tail=F(64**(n+1),a[n+1])/(1-F(64,(n+2)*(n+3)))
    D=a[n]*tail.denominator
    g=[D//v for v in a[:-1]]
    high=g[:]
    high[0]+=int(D*tail)
    assert D*tail==high[0]-g[0]
    gp=[j*g[j] for j in range(1,n+1)]
    p=add([0]+scale(50,mul(mul(gp,gp),add(g,scale(3,gp)))),
          scale(75*D,mul(g,g)),scale(-54,mul(high,mul(high,high))))
    m=len(p)-1
    for v,w in [(0,8),(8,16),(16,24),(24,32),(32,48),(48,64)]:
        h=shift(p,v)
        # multiply each degree-m Bernstein coefficient by m!
        h=[x*(w-v)**j*fac(j)*fac(m-j) for j,x in enumerate(h)]
        for i in range(m+1):
            assert sum(comb(i,j)*h[j] for j in range(i+1))>0
    print("OPTIMAL (50) degree",m,"positive Bernstein coefficients",6*(m+1))


def rate(t):
    D=10**30
    val=1-t*t
    s=F(isqrt(val.numerator*D**2//val.denominator),D)
    assert s*s<=val
    y=(1-s)/2
    # C = 1-sqrt(1-t^2) + log((1+sqrt(1-t^2))/2)
    return y,2*y-sum(y**k/k for k in range(1,12))


def check():
    verify50()
    for beta,a,steps,cut in [(F("2.299188"),F(".65845"),5,F(".04037")),
                            (F("2.510363"),F(".69418"),6,F(".03451"))]:
        t=F(".28")
        cost,sharp=rate(t)
        assert (steps+1)*t*a**steps>F("1.5")*cost
        mc=F(3,2)*a-F(".54")+F(3,4)*A(beta)[0]**-6
        assert mc>0 and 3*(t*a**(steps+1)-cost*mc)>cut
        print("beta",beta,"(51) >",fmt(3*(t*a**(steps+1)-cost*mc)),"sharper >",fmt(3*(t*a**(steps+1)-sharp*mc)))
        for count,p,m,cut in ([(18,48,8,F(".05785")),(24,60,9,F(".03390"))] if steps==5
                              else [(18,48,10,F(".03318")),(24,60,10,F(".04447"))]):
            c=(1+3*rupper(3,6*beta)**p)/4
            e=rupper(2,6*beta)**p
            t=F(int(2*a**m/c*10**12),10**12)
            assert 0<t<F(1,2)
            cost,sharp=rate(t)
            assert (m+1)*t*a**m>c*cost
            lower=count*(t*(a**(m+1)-e**2)-cost*c*a)
            new=count*(t*(a**(m+1)-e**2)-sharp*c*a)
            assert new>lower>cut
            print(count,"loops (52) >",fmt(lower),"sharper >",fmt(new))


if __name__=="__main__":
    check()
