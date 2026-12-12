#!/usr/bin/env python3
"""Certified Taylor and rational first-hit comparisons. Last angle test is numeric."""
from fractions import Fraction as F
from math import factorial
import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss


def atan_pair(r):
    p=sum((-1)**j*r**(2*j+1)/(2*j+1) for j in range(24))
    return p,p+r**49/49


l,h=atan_pair(F(1,5))
a,b=atan_pair(F(1,239))
PL,PH=16*l-4*b,16*h-4*a
assert F("3.141592653589793238462643383279") < PL < PH < F("3.141592653589793238462643383280")


def exp_pair(u):
    assert u>=0
    h=max(48,4*int(u+1))
    p=sum(u**k/factorial(k) for k in range(h))
    return p,p+(u**h/factorial(h))/(1-u/(h+1))


def cap(t):
    if not t>0: raise ValueError
    x,z=t/3,F(1)
    sx=sz=F(0)
    for k in range(24):
        sx+=x
        sz+=z
        x*=t*t/((2*k+3)*(2*k+5))
        z*=t*t/(4*(k+1)*(k+2))
    r=t*t/(4*25*25)
    assert r<1
    return 4*sx/(PH*(sz+z/(1-r))),4*(sx+x/(1-r))/(PL*sz)


def cut(c):
    assert 0<c<F(1,18)
    return (1-18*c+48*c*c)/(2*c*(1+6*c))


def smaller_than_alpha(A,z):
    _,e=exp_pair(z)
    assert A>(e+1/e)/2


def cheb(j,x):
    u,v=F(1),x
    for _ in range(j):
        u,v=v,2*x*v-u
    return u


def dec(x):
    return str(int(x))+"."+str((10**13*x//1)%10**13).zfill(13)


def constants():
    t=F(31,400)
    lower,upper=cap(t)
    print("directional variation, directed decimal lower and upper")
    for x in (t,F(1,8),F("0.13103"),F("0.13104"),F("2.299188"),F("2.510363")):
        a,b=cap(x)
        assert b-a<F(1,10**20)
        print(str(x),dec(a),dec(b+F(1,10**13)))
    assert 18*cap(F("0.13103"))[1]<1<18*cap(F("0.13104"))[0]
    assert 18*cap(F("2.299188"))[0]>1 and 18*cap(F("2.510363"))[0]>1
    A=cut(upper)
    smaller_than_alpha(A,F("2.45098536"))
    smaller_than_alpha(cut(cap(F(1,8))[1]),F("0.74910312"))
    J=3457*2*t*exp_pair(12*t)[1]/lower/cheb(6,A)**2
    assert J<F("2.7840e-8")
    print("SU2 beta 31/400, alpha > 2.45098536, I12 <=",dec(J+F(1,10**13)))
    # For any group, c<=tanh beta. B/b<=exp(18 beta).
    t=F(1,20)
    lo,hi=exp_pair(2*t)
    lower,upper=(lo-1)/(lo+1),(hi-1)/(hi+1)
    A=cut(upper)
    smaller_than_alpha(A,F("1.12197502"))
    J=3457*2*t*exp_pair(18*t)[1]/lower/cheb(6,A)**2
    assert J<F(".09679")
    print("all groups beta 1/20, alpha > 1.12197502, I12 <=",dec(J+F(1,10**13)))


def recurrences():
    count=0
    for c0 in (F(1,50),F(1,20),F(1,30),F(1,19),F(1,100),F(12,217)):
        A=cut(c0)
        for m in range(2,25):
            h=[cheb(abs(j-m),A)/cheb(m,A) for j in range(2*m+1)]
            v=[6*c0*(a+b)/(1-6*c0) for a,b in zip(h,h[1:])]
            assert h[0]==h[-1]==1 and min(h)==1/cheb(m,A)
            for j in range(1,2*m):
                assert h[j]==c0*(12*h[j]+h[j-1]+h[j+1]+2*v[j-1]+2*v[j])
                count+=1
            for j in range(2*m):
                assert v[j]==c0*(6*v[j]+6*h[j]+6*h[j+1])
                count+=1
    print("rational mixed temporal/spatial equations",count)


def angle():
    # 1d integral restricted at the moving likelihood threshold.
    grid,weights=leggauss(112)
    def logc(H):
        return H+np.log(2*ive(1,H)/H) if H>1e-10 else 0.
    def test(s,l,r):
        zp=logc(np.hypot(l,r+s))
        zm=logc(np.hypot(l,r-s))
        x=(zp-zm)/(2*s)
        assert abs(x)<1
        w=np.arccos(x)*.5
        t=w*(1+grid)
        a=l*np.sin(t)
        y=np.cos(t)
        fac=np.sinh(a)/a if l else 1.
        return 2/np.pi*w*np.dot(weights,np.sin(t)**2*fac*(
            np.exp((r+s)*y-zp)-np.exp((r-s)*y-zm)))
    count=0
    for s in (.03,.12,1.,2.3,2.51,5.):
        vals=[]
        for l in (0.,.01,.2,1.,2.,4.,6.,10.):
            a=np.array([test(s,l,r) for r in (0.,.01,.1,.5,1.,2.,4.,6.,10.)])
            vals.append(a[0])
            assert np.max(np.diff(a))<1e-11
            count+=len(a)
        assert max(np.diff(vals))<1e-11
        assert abs(vals[0]-float(cap(F(str(s)))[0]))<1e-11
    print("numerical tilted S3 cap comparisons",count)


if __name__=="__main__":
    constants()
    recurrences()
    angle()
    print("all first-hit diagnostics passed")
