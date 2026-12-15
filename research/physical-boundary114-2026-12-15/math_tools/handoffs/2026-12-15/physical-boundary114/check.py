"""Finite regression for B1--B35. No simulation or analytic limits."""
from cmath import exp as cexp
from fractions import Fraction as F
from itertools import product
from math import cos, cosh, exp, fsum, gcd, isclose, pi, sin, sqrt, tanh
from pathlib import Path
import re


def reciprocal():
    hits = 0
    for R,t,x,p,u in product([10, 25, 100, 125], [1.01,1.2,1.99],
                             [0.5,1,2], [0.2,1,10], [0,1,88,301]):
        a=x+1j*R*t
        z=u/R**2
        e=x/R
        left=cexp(1j*p*R*t-u/a)/a**2
        right=cexp(-x*z/(e*e+t*t)+1j*R*(p*t+z*t/(e*e+t*t)))/(R*(e+1j*t))**2
        assert abs(left-right)*abs(a)**2 < 2e-12
        hits+=1
    assert F(32*200000*2*2,2**28)<F(1,2) # B15 H=2^112
    return hits


def primitive():
    # Scale t/x and theta by the same common denominator, keep integer squared lengths.
    hits=0
    for x in range(2,64):
        for t in range(1, x+2):
            for h in range(x):
                B=t*x
                cand=[(x*x,0,1)]
                d=1
                while 3*d*d*t*t<=4*B:
                    k=d*h//x
                    for a in [k,k+1]:
                        if gcd(d,a)==1:
                            cand.append((d*d*t*t+(d*h-x*a)**2,d,a))
                    d+=1
                r,d,a=min(cand)
                assert 3*r*r <= 4*B**2
                assert sum(c[0]<B for c in cand)<=1
                hits+=1
    return hits


def angular():
    # A radial polynomial with compact support and an elementary cosine integral.
    hits=0
    err=0.
    for x in [4.25, 9.4, 13.5]:
        n=1<<14
        data=[]
        for j in range(n):
            u=(j+0.5)/n
            g=0.
            for d in range(1, int(sqrt(x))+1):
                a=round(d*u)
                if gcd(a,d)==1:
                    g+=max(0.,x-d*d-x*x*(d*u-a)**2)**2
            data.append(g)
        for m in range(-10,11):
            actual=fsum(w*cos(2*pi*m*(i+0.5)/n) for i,w in enumerate(data))/n
            expect=0.
            for d in range(1,int(sqrt(x))+1):
                c=fsum(cos(2*pi*m*a/d) for a in range(d) if gcd(d,a)==1)
                assert abs(c-round(c))<2e-12
                # integral_{-b}^b (b^2-y^2)^2 cos(w y) dy
                b=sqrt(x-d*d)
                z=2*pi*m*b/(x*d)
                term=(16/15 if not z else
                      16*((3-z*z)*sin(z)-3*z*cos(z))/z**5)
                expect+=c*b**5*term/(d*x)
            err=max(err,abs(actual-expect)/(1+abs(expect)))
            hits+=1
    assert err<2e-8,err
    return hits,format(err,'.3g')


def saddle():
    hits=0
    for j in range(141):
        b=j/1000
        lo,hi=0,1/6
        for _ in range(50):
            z=(lo+hi)/2
            if tanh(z)<b*cosh(2*z):
                lo=z
            else:
                hi=z
        assert abs(tanh(z)-b*cosh(2*z))<1e-14
        assert cosh(z)**(-2)-2*b*(exp(2*z)-exp(-2*z))/2>0.8
        hits+=1
    for j in range(101):
        h=j/2000
        y=1/(1+2*h*h)
        u=y*sqrt(1+h*h)
        k=h/u
        assert abs(k*y*y-h*y/sqrt(1+h*h))<2e-15
        assert 2.25*k<0.14
        assert isclose(u*(1+2*k*k*u*u)/sqrt(1+k*k*u*u),1,abs_tol=1e-14)
        hits+=1
    return hits


def bessel():
    # Directly integrate the two half arcs, compare to the analytic series.
    N=800
    theta=[pi*j/N-pi/2 for j in range(N+1)]
    nodes=[(cos(t),sin(t),(4 if j%2 else (1 if j in (0,N) else 2)))
           for j,t in enumerate(theta)]
    hits=0
    err=0.
    for a,b,k in product([.25,.75,1.,2.],[0,.1,.5,1.,2.,3.],[0,.1,.5,1.,2.,3.,3.8]):
        def integrate(func):
            return pi*a*fsum(w*c*cos(a*k*s)*func(a*b*c) for c,s,w in nodes)/(3*N)
        actual=integrate(cosh)
        tail=integrate(lambda z:exp(-z))
        assert abs(tail)<=2*a+1e-11
        r=a*a*(b*b-k*k)/4
        t=1.
        terms=[t]
        for j in range(1,60):
            t*=r/(j*(j+1))
            terms.append(t)
        principal=pi*a*a*b*fsum(terms)/2
        if k>=b:
            assert abs(principal)<=pi*a*a*b/2+1e-12
        else:
            assert principal>0
        err=max(err,abs(actual-tail-principal)/(1+abs(actual)))
        hits+=1
    assert err<1e-9,err
    return hits,format(err,'.3g')


def boost():
    hits=0
    for g,j,T,d in product([.37,1,2.8],range(-100,101),[3.5,8.5,14.5],[1,2,3]):
        p=j/20
        e=sqrt(d*d*g*g+p*p)
        z=sqrt(T*T-d*d)*e/(d*d)
        q=sqrt(z*z+p*p/(d*d))
        w=sqrt(g*g+q*q)
        assert isclose(T*w-sqrt(T*T-d*d)*z,e,rel_tol=2e-12)
        if d==1:
            assert isclose(w,T*e,rel_tol=1e-13)
            s=g/e
            assert isclose(T*w-sqrt(T*T-s*s)*q,g*s,abs_tol=2e-11)
            assert isclose(sqrt(T*T-1)*p/z,p/e,abs_tol=1e-13)
        hits+=1
    return hits


def sources():
    parent=Path(__file__).resolve().parent
    formulas=[]
    links=0
    for p in parent.glob('*.md'):
        text=p.read_text()
        formulas += [int(k) for k in re.findall(r'\\tag\{B(\d+)\}',text)]
        for link in re.findall(r'\]\(([^)]+\.md)\)', text):
            if '://' not in link:
                assert (parent/link).is_file(),(p,link)
                links+=1
    assert sorted(formulas)==list(range(1,max(formulas)+1)) and max(formulas)>=35
    return len(formulas),links


if __name__=='__main__':
    for fun in [reciprocal, primitive, angular, saddle, bessel, boost, sources]:
        print(fun.__name__,fun())
