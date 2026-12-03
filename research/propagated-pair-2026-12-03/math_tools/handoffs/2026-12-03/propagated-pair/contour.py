"""Independent branch, two-tail and nested Cauchy controls for MONIC.md.
Finite numerical diagnostics are separated from exact algebraic checks.
"""
from math import pi,cos,sin,exp
from cmath import exp as ce,cos as cc,sin as cs
from fractions import Fraction as Q
from itertools import product
import json

def exact():
    cnt=0
    # Rational z,u in place of unit complex Fourier multipliers.
    for z,u,a in product([Q(2,3),Q(5,4),Q(7,3),Q(4,5)],
                         [Q(2,5),Q(7,4),Q(4,7)],[Q(7),Q(8),Q(11)]):
        t=z+1/z+u+1/u
        if a==abs(t):continue
        f=1/(a-t)
        h=1/(a+t)
        D0=a/(a*a-t*t)
        D1=z*t/(a*a-t*t)
        assert D0==(f+h)/2 and D1==z*(f-h)/2
        assert D0+D1/z==f and D0-D1/z==h
        if f!=h:assert f!=D0
        cnt+=1
    rows=0
    for x,y,z in product((Q(1,7),Q(3,5),Q(4,5)),(Q(1,6),Q(1,2),Q(3,4)),(Q(1,3),Q(2,3),Q(4,3))):
        # Two tails are distinct. The negative-time law need not equal the positive-time law.
        if z==x or z*y==1:continue
        for h in range(1,7):
            left=z**(-h)/(z-x)+z**(h-1)/(1-y*z)
            partial=sum(x**j*z**(-h-j-1)+y**j*z**(h+j-1) for j in range(10))
            tail=x**10*z**(-h-10)/(z-x)+y**10*z**(h+9)/(1-y*z)
            assert left==partial+tail
            rows+=1
    # Polynomial difference quotient, including A(0) and nontrivial negative powers.
    tests=0
    for x,z,s in product((Q(0),Q(1,3),Q(2,3),Q(9,10)),
                          (Q(2,7),Q(4,9),Q(11,10)),range(1,12)):
        if x==z or z*x==1:continue
        A=[Q((-1)**k,k+1) for k in range(s)]+[Q(1)]
        f=lambda t:sum(a*t**i for i,a in enumerate(A))
        S=sum(A[j]*sum(z**(j-l)*x**l for l in range(j)) for j in range(1,s+1))
        den=(1-x*x)/((1-x*z)*(1-x/z))
        assert f(z)*(den-x*z/(1-x*z))-S==z*f(x)/(z-x)
        tests+=1
    return dict(cosets=cnt,independent_tails=rows,quotients=tests)

def grid():
    # Coefficients of 1/(a-2 cos(tau)-2 cos(p)); a>4.
    count=0
    for a,k,j in product((4.01,4.8,6.,8.),(.2,.9,1.1,2.2,3.08),range(1,9)):
        t=.017*j
        p=t-k
        z=ce(1j*t)
        r=a-2*cos(p)
        rt=(r*r-4)**.5
        x=2/(r+rt)
        f=(z/(z-x)+z*x/(1-z*x))/rt
        h=4*cos(t-k/2)*cos(k/2)
        d0=a/(a*a-h*h)
        d1=z*h/(a*a-h*h)
        assert abs(f-d0-d1/z)<5e-11
        count+=1
    return count

def nested():
    # Poles of a deliberately non-diagonal-positive product model test the converse.
    # The inner and outer variables are different. Their dependence cancels only after the second integral.
    n=128
    units=[ce(2j*pi*j/n) for j in range(n)]
    centre=1.15j
    tr=[centre+.54*z for z in units]
    kr=[centre+.97*z for z in units]
    rates=[exp(-x) for x in (1.15,.3,2.0)]
    weights=[.4,.35,.25]
    def packet(j,p):
        return weights[j]*(1+(.27-.08*j)*cc(p)+.2*cc(2*p))
    samples=0
    for p0 in (-2.90,-2.42,-1.93,-1.4,-.88):
        def integrand(t,k):
            z=ce(1j*t)
            p=t+p0-k
            return sum(packet(j,p)*z/(z-x) for j,x in enumerate(rates))
        def J(k):
            return 1j*sum((t-centre)*integrand(t,k)/(k-t) for t in tr)/n
        actual=sum((k-centre)*J(k) for k in kr)/n
        direct=1j*sum((t-centre)*integrand(t,t) for t in tr)/n
        wrong=1j*sum((t-centre)*integrand(t,0) for t in tr)/n
        target=packet(0,p0)
        for ans in (actual,direct):
            assert abs(ans-target)<1e-10
        assert abs(wrong-target)>.02
        assert abs(J(0))>.02
        samples+=1
    return dict(panels=n,pairs=samples,agreement="1e-10",one_contour_mismatch=">0.02")

def run():
    return dict(exact=exact(),free_modes=grid(),nested=nested())

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
