"""Independent checks of the K0 stencil, using positive convolutions.
Numerical diagnostics only. All exact small pencils are in radial.py."""
import json
from math import exp,sqrt
from scipy.special import k0
from scipy.integrate import quad
import numpy as np
from fractions import Fraction as Q
from radial import stencil
def coeffs(q,m):
    c=[Q(1)]
    for i in range(m):
        t=q**(-i)
        c=[b-t*a for a,b in zip([Q(0)]+c,c+[Q(0)])]
    return c
def hypo(q,m):
    c=coeffs(q,m)
    for j in range(m+1):
        p=Q(1)
        for r in range(1,m+1):p*=q**r-1
        for i in range(m+1):
            if i!=j:p/=q**i-q**j
        assert c[j]==p
    return c
def main():
    count=0; signs=0
    for q in [Q(2),Q(3),Q(4),Q(9,4)]:
        a=sqrt(float(q))
        for m in (1,2,3,4):
            h=hypo(q,m)
            v=stencil(q,m)
            assert [sum(h[i]*h[j] for i in range(m+1) for j in range(m+1) if i+j==n)
                    for n in range(2*m+1)]==v
            def F(z):
                return sum(float(c)*exp(-float(q**i)*z) for i,c in enumerate(h))
            old=-1
            for x in (.05,.2,.5,1.,2.,4.,8.):
                def f(u):return F(x*exp(u)/2)*F(x*exp(-u)/2)
                ans=quad(f,0.,18.,epsabs=1.e-14,epsrel=1.e-12,limit=150)[0]/k0(x)
                direct=sum(float(y)*k0(x*a**j) for j,y in enumerate(v))/k0(x)
                assert -2e-11<direct<1+2e-11 and direct>old-2e-11
                assert abs(direct-ans)<2e-10
                old=direct;count+=1
    # q=3 gives the two integer multiples R and 2R. No raw Fourier positivity.
    for N in [6,12,18,24]:
        t=2*np.pi*np.arange(N)/N
        row=1-2*np.cos(t)+np.cos(2*t)
        assert abs(row[N//6]+.5)<1e-12
        signs+=1
    return dict(numerical_kernel_pairs=count,absolute_tolerance='2e-10',
        signed_shift_negative_controls=signs,raw_symbol_at_pi_over_three='-1/2')
if __name__=='__main__':print(json.dumps(main(),indent=2))
