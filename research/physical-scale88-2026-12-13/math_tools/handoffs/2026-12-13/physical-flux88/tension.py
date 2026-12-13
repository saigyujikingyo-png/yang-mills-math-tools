"""Finite controls for axis recurrence, coverage and the area model."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import comb, exp, cosh, pi, hypot, log1p


def truncation():
    # Repeat, zero and clustered nodes and signed data. Do not use nodal inversion.
    rng=Random(88071)
    total=0
    for d in range(1,11):
        for run in range(16):
            den=17
            a=[rng.randrange(den+1) for _ in range(d)]
            if run%2==0:
                a[0]=17
                a[-1]=17
            b=[rng.randrange(-20,21) for _ in range(d)]
            c=[1]
            for z in a:
                c=[r-z*s for r,s in zip(c+[0],[0]+c)]
            assert sum(abs(z)*den**(d-i) for i,z in enumerate(c))<=2**d*den**d
            powers=[sum(v*x**j for x,v in zip(a,b)) for j in range(d)]
            bound=max(abs(t)*den**(d-1-i) for i,t in enumerate(powers))
            for j in range(d,81):
                y=-sum(c[k]*powers[j-k] for k in range(1,d+1))
                assert y==sum(v*x**j for x,v in zip(a,b))
                assert comb(j+d-1,d-1)<=(1+j)**(d-1)
                assert abs(y)*den**(d-1)<=d*2**d*(1+j)**(d-1)*bound*den**j
                powers.append(y)
                total+=1
    print("exact signed recurrences", total)


def scales():
    # Discrete instance of (70), using log base 2 and an exact rational descent.
    count=0
    for c in (1,3,8,16,32):
        for alpha in (F(1),F(1,2),F(1,8)):
            for k in range(28,201):
                u=F(3*k)/alpha
                s=2**k
                assert 2*s*s<=2**(3*k)
                assert 2*u<=s
                assert F(2*c,s)<=F(1,8*u)
                assert F(2*c,s)+F(4*c,s*s)<=F(1,4*u)
                count+=1
    for n in (10,11,30,100,1000,10**5):
        for k in (1,2,4,8):
            # sorted-root log stability and the factor 16 after the three switches
            assert 8*(2*k)==16*k
            assert 1/2**(16*n)+1/2**(2*n+1)<=1/2**(2*n)
    print("dyadic logarithm and threshold arithmetic",count)


def heat_model():
    # Independent oscillator evaluations in the two orientations of (81).
    # The integral sigma/(pi*k) * K_1(sigma*B*k) is computed by a smooth
    # trapezoidal rule. It is a numerical check, not a rigorous quadrature.
    sigma=1.1
    def b(B,v):
        r=0.0
        for k in range(1,46):
            s=sum(exp(-sigma*B*k*cosh(j/64))*cosh(j/64) for j in range(1,522))
            r+=(-1)**(v*k)*(s+exp(-sigma*B*k)/2)/k
        return r*sigma/(pi*64)
    def logpart(A,u,B,v):
        return A*b(B,v)-sum(log1p(-(-1)**u*exp(-A*hypot(sigma,2*pi*(n+v/2)/B)))
                       for n in range(-80,81))
    count=0
    for A,B,u,v in product([.81,1,1.65,2.25,4],[.9,1.2,2.1,5.0],range(2),range(2)):
        f1=logpart(A,u,B,v)
        f2=logpart(B,v,A,u)
        assert abs(f1-f2)<2e-12
        count+=1
    for l in [2,3,4]:
        A=l**2
        u0=logpart(A,0,A,0)
        u1=logpart(A,1,A,0)
        odds=exp(u0)*(-__import__("math").expm1(u1-u0))/2
        assert odds>=exp(-sigma*A)*(1-1e-8)
        assert odds < (1+A)*exp(-sigma*A)
    print("pair-area oscillator orientations (floating diagnostic)",count)


def cutoff():
    # Coefficient and truncation estimates for the two filters in (76).
    # Check the two algebraic polynomial bounds exactly, no unreliable high-power solve.
    rows=0
    for d in range(1,90):
        u,v=[1],[-1,2]
        for k in range(2,d+1):
            t=[0]*(len(v)+1)
            for j,x in enumerate(v):
                t[j]-=2*x
                t[j+1]+=4*x
            for j,x in enumerate(u):
                t[j]-=x
            u,v=v,t
        assert sum(abs(x) for x in v)<=7**d
        rows+=1
    for l in range(1,12):
        for M in (2*l,3*l,5*l):
            b=F(1,3)
            for x in (F(0),F(1,7),b,F(2,3),F(1)):
                H=sum(comb(M,j)*x**j*(1-x)**(M-j) for j in range(l,M+1))
                assert 0<=H<=1 and H<=2**M*x**l
                if x>=b:
                    assert 1-H<=2**l*(1-b/2)**M
                rows+=1
    print("cutoff coefficient checks",rows)


if __name__=="__main__":
    truncation()
    scales()
    heat_model()
    cutoff()
