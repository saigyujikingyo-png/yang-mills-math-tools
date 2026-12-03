"""Rational lower bounds, prefix bookkeeping and finite square-well validation."""
from fractions import Fraction as F
from math import factorial as fac,sqrt,exp,cos,sin,pi,log,isqrt,erf
import json
import numpy as np
from scipy.integrate import quad
def atan(x,n):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n+1))
# Machin's identity, lower alternating truncation for pi.
pi_lo=16*atan(F(1,5),15)-4*atan(F(1,239),4)
assert pi_lo>F(314159265358979,10**14)
def sqrt_up(x):
    s=10**15
    return F(1+isqrt(x.numerator*s*s//x.denominator),s)
def envelope(x):
    e=pi_lo**2/(2*x)
    # Taylor remainder of exp(-t) has sign of next term, integrate on [0,1].
    y=sqrt_up(2*x/pi_lo)*sum((-x/2)**i/(fac(i)*(2*i+1)) for i in range(19))
    return y+4*x*x/pi_lo**4/sum(e**i/fac(i) for i in range(41))
def square(v,eta):
    s=sum((-1)**i*v**(2*i+1)/fac(2*i+1) for i in range(11))
    c=sum((-1)**i*v**(2*i)/fac(2*i) for i in range(10))
    assert c>0
    return 4*v*v*(eta-(1-eta)*(s/c)**2)
def prefix():
    trials=0
    for n in range(1,9):
        for k in range(1,20):
            d=(k+n-1)//n
            M=n+2;L=2*M*d+1
            seen={}
            for j in range(-M,M+1):
                for a in range(j*d-L,j*d+1):
                    assert seen.get(a,j*d)<=j*d
                    seen[a]=(j+1)*d
            assert len(seen)==L+1+2*M*d
            assert sum(len(set(range(-L,1))-set(range(j*d-L,j*d+1)))
                      for j in range(n))==n*(n-1)*d//2
            trials+=1
    return trials
def check():
    bounds=[];wells=0
    for eta,u,l,x in [(F(1,6),30182,3129,44280),(F(1,3),44947,14399,185526),
                       (F(1,2),58580,38419,454936),(F(3,4),81749,124497,1310000),
                       (F(9,10),102548,264292,0)]:
        v=F(u,10**5);c=F(l,10**5)
        assert square(v,eta)>c
        if x:
            h=envelope(F(x,10**6))
            assert h<eta
        bounds.append(dict(fraction=str(eta),well=float(c),fourier=x/10**6 if x else None,
                          margin=float(eta-h) if x else None))
        for n in range(4,44):
            a=float(v)/n;b=float(v)
            r=cos(b+a)/cos(b-a)
            assert 0<r<1
            j=np.arange(-8,n+8)
            psi=np.cos(2*a*(j.clip(0,n-1)-(n-1)/2))*r**np.maximum(0,np.maximum(-j,j+1-n))
            pot=np.where((j>=0)&(j<n),4*sin(a)**2,-4*sin(b)**2*sin(a)**2/(cos(b)**2-sin(a)**2))
            assert np.max(abs(2-(psi[:-2]+psi[2:])/psi[1:-1]-pot[1:-1]))<1.e-12
            g=np.cos(2.3*j);g[0]=g[-1]=0
            rhs=np.sum(psi[:-1]*psi[1:]*np.diff(g/psi)**2)
            assert abs(np.sum(np.diff(g)**2)-g@(g*pot)-rhs)<2.e-12
            wells+=1
    # Direct Fourier inversion tests. No numerical integration is used in the bounds.
    for a in [.15,.4,.75,1.2,1.8]:
        for sign in [True,False]:
            f=lambda t:2/pi*exp(-t*t/(2*a*a))*(abs(sin(t)) if sign else sin(t))/t
            q=quad(f,0,30,points=[i*pi for i in range(1,10)],epsabs=1e-12)[0]
            if sign:assert q<=float(envelope(F(str(a))**2))+1e-10
            else:assert abs(q-erf(a/sqrt(2)))<1e-11
    print(json.dumps(dict(rows=bounds,prefix_layouts=prefix(),wells=wells,
          signed_integrals=10,physical_bound=False),indent=2))
if __name__=='__main__':check()
