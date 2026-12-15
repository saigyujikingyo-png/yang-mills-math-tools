"""Offline algebraic checks. These are not a proof of analytic continuation."""
from fractions import Fraction as F
from itertools import product
from math import pi, isclose, exp, gcd, factorial
from cmath import exp as cexp
from pathlib import Path
import re


def coverage():
    # M8 after integration, one atom of unit mass in nu.
    records = 0
    for E0, m, b in product(range(1, 10), range(1, 17), range(1, 31)):
        E, y, r = E0/3, m/4, 1+b/11
        u = E/r**2
        chord = ((1+u*y)*exp(-y*u)-(1+E*y)*exp(-y*E))/y**2
        derivative = (exp(-y*u)*(u+1/y)-exp(-y*E)*(E+1/y))/y
        assert isclose(chord, derivative, abs_tol=1e-13)
        assert chord > 0
        records += 1
    return records


def continuous_tail():
    # Rectangular rho is enough for this finite check of M11.
    values = []
    for x in [32,64,128,256]:
        c = F(1,8)
        num = 0.
        old = 1e100
        for j in range(1, 4*x*x+2):
            s = x*x/j
            f = lambda z: min(1,max(0,2-z))
            upper = s*(1+float(c)/j*f(s))
            lower = s*(1+float(c)/j*f(4*s))
            assert lower <= upper < old and 4*lower >= upper
            old = upper
            num += upper-lower
        expected = float(c*(1-F(1,4))*F(3,2))
        values.append(abs(num-expected))
    assert values[-1]<5e-8 and max(values)<.00001
    return values


def two_temperatures():
    cases = 0
    for m,b,k,s in product(range(-8,9), range(9), [1,3,5], (1,2,3,4)):
        p = 2*pi*m
        e = abs(p)+b/4
        u,v = (e+p)/2,(e-p)/2
        l = 1/k-1j*s/9
        r = 1/k+1j*s/9
        a = cexp(-l*u-r*v)
        assert abs(a - exp(-e/k)*cexp(1j*p*s/9))<1e-12
        assert abs(cexp(-(l+1j)*u-(r-1j)*v)-a)<1e-12
        assert abs(u*v-(e*e-p*p)/4)<1e-11
        assert abs((l**-2)*(r**-2)-1/(k**-2+(s/9)**2)**2)<1e-10
        cases+=1
    return cases


def thermal():
    records = 0
    for S,R,u,v in product([100,1000],[1,2,3],range(1,20),range(1,12)):
        t=F(1,S)
        X = F(u,S)
        Y = F(v*R)
        assert (R*t)**2*u*v == R*t*X*Y
        assert u*v * exp(-u/R-v*S) <= t*R*exp(-(u+v)/(2*R))+1e-15
        records+=1
    for q in range(1, 24):
        for j in range(q):
            direct = sum(cexp(-2j*pi*j*k/q)/(q//gcd(k,q))**4 for k in range(q))/q
            rhs = sum(sum(cexp(2j*pi*j*k/d) for k in range(d) if gcd(k,d)==1)/d**4
                      for d in range(1,q+1) if q%d==0)/q
            assert abs(direct-rhs)<1e-12 and direct.real>0
    return records


def integer_moment():
    hits=0
    for m,b in product(range(1,19),range(1,17)):
        # commensurate model, full period, columns with several degeneracies
        coeff = {k: (k*k-m*m)*((k+b)%7)/4 for k in range(m,m+19)}
        N = m+22
        actual = sum(abs(sum(w*cexp(2j*pi*i*k/N) for k,w in coeff.items()))**2
                     for i in range(N))/N
        expected = sum(v**2 for v in coeff.values())
        assert isclose(actual,expected,rel_tol=1e-13)
        assert expected >= sum(v*(k*k-m*m)/4 for k,v in coeff.items())
        hits+=1
    assert F(factorial(4),2**5*16)==F(3,64)
    return hits


def sources():
    parent=Path(__file__).resolve().parent
    formulas=[]
    links=0
    for p in parent.glob('*.md'):
        text=p.read_text()
        formulas += [int(k) for k in re.findall(r'\\tag\{M(\d+)\}',text)]
        for link in re.findall(r'\]\(([^)]+\.md)\)', text):
            if '://' not in link:
                assert (parent/link).is_file(), (p,link)
                links+=1
    assert sorted(formulas)==list(range(1,max(formulas)+1)) and max(formulas)>=19
    return len(formulas),links


if __name__=='__main__':
    print('atom contributions',coverage())
    print('continuous residual errors',continuous_tail())
    print('time pairs',two_temperatures(),'scaled weights',thermal())
    print('integer mean square',integer_moment())
    print('numbered formulas and links',sources())
