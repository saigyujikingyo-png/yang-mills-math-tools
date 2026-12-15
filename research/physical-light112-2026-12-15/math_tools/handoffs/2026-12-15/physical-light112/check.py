"""Finite checks of the light cone formulas. No input data or network calls."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isclose, sqrt, exp, hypot, pi, atan
from cmath import exp as cexp
from pathlib import Path
import re


def light_coordinates():
    count = 0
    for n, d, a, x, s in product(range(1, 10), range(1, 6), range(7), (1, 3, 5), (5, 11, 18)):
        u = F(n, d)
        b = a / (4*u)
        p, energy = u-b, u+b
        assert energy**2-p**2 == a
        assert energy**2+p**2 == 2*(u**2+b**2)
        assert 1+a/(4*u*u) == energy/u
        v = u/7
        P = u*s/x
        E = P+2*x*v/s
        assert E**2-P**2 == 4*u*v+4*x*x*v*v/(s*s)
        assert F(s, 2*x)*(E-P) == v
        k = F(s, x)
        assert (k+1/k)/2*(E-P)+P/k == u+(1+1/k**2)*v
        count += 1
    return count


def arithmetic():
    # The masses are attached to thresholds 0 and h^2+1 before dilating.
    def primitive(i, b):
        return F(int(1+i*i <= b), i+1) + int(i == 0 and b >= 0)
    count = 0
    for d, b in product(range(1, 81), (0, 1, 2, 9, 51, 311, 3001)):
        divs = [r for r in range(1, d+1) if d % r == 0]
        rows = [sum(primitive(d//r, F(b, r*r))/r**3 for r in divs if m % r == 0)
                for m in range(d)]
        assert sum(rows)/d == sum(primitive(d//r, F(b, r*r))/r**4 for r in divs)
        assert all(w >= primitive(d, b) for w in rows)
        count += d
    return count


def rays():
    count = 0
    for s, y, rho in product((8, 64, 256, 4096, 65536),
                             (-127, -18, -3, -.1, 0, .3, 7, 84), (.125, .75, 1, 2.5, 32)):
        x, ell = sqrt(s), hypot(1, y)
        z = s**(1/3)
        r = 2/s+rho*cexp(1j*atan(y))
        t = sqrt(ell*(rho+ell/s))
        K = sqrt(1+rho*s/ell)
        eta = K*cexp(1j*atan(y))
        gamma, shift = (eta+1/eta)/2, (eta-1/eta)/2
        tau = s*r/(2*x)
        W = gamma*x
        A = 1-1j*y
        for a, b in ((t*t, A*(r-A/s)), (gamma*t, tau), (shift*t, tau-A*x/s),
                     (W*t/z, tau*x/z), (W.real, x*(K+1/K)/(2*ell))):
            assert abs(a-b) <= 3e-12*max(1,abs(a),abs(b)), (a,b)
        assert tau.real > abs((tau-A*x/s).real)
        for m in (1, 8, 135):
            p = 2*pi*m/x
            e = p+2*x*.53/s
            assert abs(tau*e-(tau-A*x/s)*p - (A*2*pi*m/s+r*.53)) < 2e-10
        count += 1
    return count


def counting():
    # Check the contribution of the density and of the threshold atom separately.
    count = missed = 0
    for m, j, b in product(range(1, 19), range(8), range(13)):
        p, r = F(m, 5), F(j+1, 4)
        base = [(0, 1), (1, 3), (3, 2), (6, 5)]
        threshold = sqrt((p/r)**2+b)
        atom = density = 0.
        for a, mult in base:
            y = sqrt((p/r)**2+a)
            if a <= b:
                atom += mult*y
                density += mult*(threshold-y)
        target = sqrt(p*p+r*r*b)*sum(n for a, n in base if a <= b)
        assert isclose(r*(atom+density), target, rel_tol=3e-14)
        if b > 0:
            assert r*atom < target and r*density < target
            missed += 1
        count += 1
    return count, missed


def passage():
    count = 0
    for x, X, u, v, V in product((1, 3, 7), (7, 10), range(1, 8), range(8), range(8)):
        if V > v:
            continue
        S = 10
        a = F(4*u*v) + F(4*x*x*v*v,S*S)
        A = F(4*u*V) + F(4*X*X*V*V,S*S)
        assert A <= a+F(X*X, 4*S*S*u*u)*a**2
        if X > x and v == V and v > 0:
            assert A > a  # monotonicity of v alone does not force the same sign in a
        for B in (1, 3, 6):
            error = exp(-B*V)-exp(-B*v)
            assert 0 <= error <= 2*B*(exp(-.5*V)-exp(-.5*v))+1e-13
        count += 1
    return count


if __name__ == '__main__':
    print("coordinates", light_coordinates(), "divisor rows", arithmetic())
    print("complex ray checks", rays(), "cumulative and missing terms", counting())
    print("ordered comparisons", passage())
    here = Path(__file__).resolve().parent
    found = [n for p in here.glob('*.md') for n in re.findall(r'\\tag\{L(\d+)\}',p.read_text())]
    assert sorted(map(int,found)) == list(range(1,34)), found
    print("labels L1-L33 present once each")
