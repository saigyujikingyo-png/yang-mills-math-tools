"""Finite algebra, geometry and quadrature checks for the shape115 handoff."""

from cmath import exp as cexp, phase
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, cos, exp, factorial, gcd, log, pi, sin, sqrt
from pathlib import Path
import re


checks = Counter()
errors = []


def verify(group, ok):
    if not ok:
        raise AssertionError((group, checks[group]))
    checks[group] += 1


def near(group, a, b, tol=2e-11):
    err = abs(a - b) / max(1.0, abs(a), abs(b))
    errors.append(err)
    verify(group, err < tol)


def rising(m, i):
    return comb(m + i - 1, i)


def test_rational_window():
    m = 8
    for k in (32, 48, 64):
        coeff = [F((-1)**j * comb(m - 1, j), k + j) for j in range(m)]
        mass = sum(coeff)
        verify("primitive", mass == F(factorial(k-1) * factorial(m-1), factorial(m+k-1)))
        for b in range(1, 26):
            w = F(b, 5)
            value = mass - sum(c / (1 + w)**(k+j) for j, c in enumerate(coeff))
            derivative = sum((k+j)*c / (1+w)**(k+j+1) for j, c in enumerate(coeff))
            verify("primitive", 0 < value < mass and derivative == w**(m-1)/(1+w)**(m+k))
        for d in (F(1, 100), F(1, 3), F(3, 2), F(5)):
            # Power series at lambda=0, then the Hermite subtraction.
            p = [-sum(c * d**(k+j) * rising(k+j, i) / (1+d)**(k+j+i)
                      for j, c in enumerate(coeff)) for i in range(m)]
            q = [sum(p[j] * rising(m, i-j) for j in range(i+1)) for i in range(m)]
            trunc = [sum(q[i-j] * (-1)**j * comb(m, j)
                         for j in range(m+1) if 0 <= i-j < m) for i in range(2*m)]
            for i in range(m):
                verify("subtraction", trunc[i] == p[i])
                verify("subtraction", not sum(comb(j, i)*trunc[j] for j in range(i, 2*m)))
            for lam in (F(0), F(1, 4), F(1, 2), F(1), F(3, 2)):
                verify("subtraction", sum(c*lam**i for i, c in enumerate(trunc))
                       == (1-lam)**m * sum(c*lam**i for i, c in enumerate(q)))
        theta = pi / (16 * (k + m))
        for j in range(1, 14):
            z = 2.0**(j-7) * cexp(1j * theta * j / 13)
            for a in range(1, 12):
                # Each term of E has argument between -arg(z) and arg(z).
                e = z / a + (a + 1) / z + z / (a + z*z)
                lam = cexp(-e / 10)
                verify("sector", abs(phase(1-lam)) <= phase(z) + 1e-12)
                w = (1-lam)/(z * a)
                verify("sector", -2*theta <= phase(w) <= 1e-14)
                for t in (0, 0.125, 0.5, 0.875, 1):
                    u = complex(w.real, t*w.imag)
                    verify("sector", abs((m-1)*phase(u)-(m+k)*phase(1+u)) < pi/2)


def test_determinant():
    for d in range(1, 16):
        lambdas = [F(0), F(1), F(d+1, d), F(2, 3), F(2, 3), F(1, 2*d+1), F(d, d+1)]
        roots = [(v*(1-v))**2 for v in lambdas]
        h = F(10**20 + d)
        trace = {j: sum(v**j for v in lambdas)-h for j in range(1, 4*len(lambdas)+1)}
        powers = [None]
        det = [F(1)]
        for k in range(1, len(roots)+1):
            u = sum((-1)**j * comb(2*k, j) * trace[2*k+j] for j in range(2*k+1))
            verify("determinant", u == sum(r**k for r in roots))
            powers.append(u)
            det.append(-sum(powers[j]*det[k-j] for j in range(1, k+1))/k)
            coeff = F(0)
            for sel in combinations(roots, k):
                prod = F((-1)**k)
                for entry in sel:
                    prod *= entry
                coeff += prod
            verify("determinant", det[k] == coeff)
            verify("determinant", abs(det[k])*factorial(k) <= powers[1]**k)


def test_poisson():
    for j in range(-16, 17):
        h = F(j, 32)
        for i in range(-16, 17):
            factor = (1-h*h)/(1 - 2*h*F(i, 16) + h*h)**2
            verify("Poisson", F(4, 27) <= factor <= 12)
    for power in (1, 2, 3, 7, 11):
        n = 256
        for h in (-0.5, -0.25, 0, 0.125, 0.5):
            r = 0.2
            val = 0.0
            for j in range(n):
                theta = pi*(j+0.5)/n
                w = 1 + r * cexp(1j*theta)
                val += sin(theta)*(1-h*h)*(w**power).imag/(1-2*h*cos(theta)+h*h)**2
            near("Poisson", 2*val/(n*r), power*(1+r*h)**(power-1))


def test_chords():
    for r in (F(3, 2), F(2), F(3), F(5)):
        for i in range(1, 18):
            x = F(i, 8)
            for b in range(1, 16):
                y = F(b, 3)
                e = x + 1/x + y
                ep = r*x + 1/(r*x) + y
                verify("chords", e/r**2 <= ep/r <= e)
                for s in (x/r, r*x/2, 2*r*x):
                    lo, hi = float(ep/r), float(e)
                    j = lambda v: exp(-float(r*x)*v)/float(r*x)-exp(-float(s)*v)/float(s)
                    integral = j(lo)-j(hi)
                    verify("chords", float(s-r*x)*integral >= -1e-14)
                a, t = x + y, (x + r*y)/(1+y)
                verify("normalization", t*e/(a*x) == e / ((a/t**2)*(t*x)))
                # Simulate Y12 by evaluating the same single chord in physical
                # and dimensionless energy coordinates, including its prefactor.
                s = float(x*(r+1))
                rs = float(r*x)
                end_value = lambda z: exp(-rs*z)/rs-exp(-s*z)/s
                a0 = float(t)
                raw = lambda z: exp(-a0*rs*z)/(a0*rs)-exp(-a0*s*z)/(a0*s)
                near("normalization", end_value(a0*lo)-end_value(a0*hi),
                     a0*(raw(lo)-raw(hi)))
    for n in range(1, 121):
        start = F(1, 2*16**n)
        e = start
        prod = F(1)
        lost = F(0)
        for j in range(n):
            error = F(16**j, 16**n)
            prod *= 1-error
            e *= 16*(1-error)
            lost += error
        verify("level shift", lost <= F(1, 15) and prod >= 1-lost)
        verify("level shift", F(1, 64) < e < 1)


def mobius(n):
    result = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            result = -result
            n //= p
            if n % p == 0:
                return 0
        p += 1
    return -result if n > 1 else result


def simpson(f, end, n=8192):
    step = end/n
    return (f(0)+f(end)+sum((2+2*(j % 2))*f(j*step) for j in range(1,n))) * step/3


def test_inversion():
    for d in range(1, 80):
        for k in range(-22, 23):
            analytic = sum(j*mobius(d//j) for j in range(1, d+1) if d % j == k % j == 0)
            direct = sum(cexp(2j*pi*k*b/d) for b in range(d) if gcd(b, d) == 1)
            near("Ramanujan", direct, analytic)
    for t in (0.125, 0.5, 1.0, 4.0):
        for pt in (0, 0.5, 1.0, 2.0, 3.0, 6.0, 12.0):
            # Y24 in radial coordinates u=t*q and Gaussian coordinates v=t^2*z.
            left = 2/t * simpson(lambda u: exp(-sqrt(u*u+pt*pt)), 40)
            def kernel(v):
                if not v:
                    return 1.0 if not pt else 0.0
                return exp(-v-pt*pt/(4*v))
            right = 2/t * simpson(kernel, 40, 65536)
            near("inversion", left, right, 2e-9)
    for i in range(1, 11):
        for n in range(1, 12):
            t, y = F(i, 4), F(n, 5)
            b = F((i+n) % 8, 8)
            den = (1+n*b)**2 + (n*t/y)**2
            v_new = (t/y)/den
            verify("modular geometry", 0 < v_new <= y/(n*n*t))
            for s in (F(1, 3), F(2), F(9)):
                q, a = F(3, i), F(1, n)
                verify("kernel scaling", (t*s)**2*((q/s)**2 + a/(s*y)**2)
                       == t*t*(q*q+a/y**2))


def test_directional_minimum():
    for p in (F(0), F(1, 12), F(1, 6), F(1, 4), F(3, 8), F(9, 20), F(1, 2)):
        eta = (1-p)/2
        chi = (1-2*p)/(2*(1-p))
        for j in range(-6, 7):
            w = F(j, 3)
            threshold = (p*p+4*eta**2*w*w)/(4*eta*(1+w*w))
            verify("directions", threshold == eta-chi/(1+w*w))
            for a in (threshold, threshold/2, threshold+1):
                if a == 0:
                    continue
                x0, y0 = -2*(a-eta)*w/a, -p/a
                val = 2*eta+2*(a-eta)*w*(w+x0)+a*(x0*x0+y0*y0)/2+p*y0
                verify("directions", x0*x0-4*(y0-1) > 0)
                verify("directions", val == 2*eta*(1+w*w)*(a-threshold)/a)
                for i in range(-3, 4):
                    b, c = F(2*i+1, 3), F(3*i-1, 5)
                    u, v = b+c, 1+b*c
                    original = (w*w+1-w*(2*w+b+c)+(p+2*a)*(w+b)*(w+c)
                                + a*(1+b*b)*(1+c*c)/2)
                    reduced = 2*eta+2*(a-eta)*w*(w+u)+a*(u*u+v*v)/2+p*v
                    verify("directions", original == reduced)
                    verify("directions", reduced-val == a*((u-x0)**2+(v-y0)**2)/2)
        t = 2*eta
        verify("Gamma coefficient", t*(t+1)+3*t+3 == (t+1)*(t+3))


def test_prior_comparisons():
    s, h = F(121, 100), F(11, 10)
    ratios = [8*s**(1-j) for j in range(12)]
    verify("X23", all(r >= s for r in ratios[:-1]) and 1 <= ratios[-1] < s)
    cost = 4 + 2/(s*(s-h))*sum(r*(r-h) for r in ratios[:-1])
    verify("X23", cost < 3600 and float(8*s/3)*log(3600) < 27)
    for t in (F(3, 8), F(1), F(9, 4)):
        for u in (F(-7, 5), F(0), F(2, 3)):
            xi = complex(t, u)
            y = 2*xi/(1+xi**2)
            shift = (xi**2-1)/(1+xi**2)
            for sign in (-1, 1):
                near("T1", (y+sign*1j*shift).real, 2*t/abs(xi+sign*1j)**2)
    for a in range(-6, 7):
        v = complex(1-a*a, 2*a)/(1+a*a)
        for b in range(-6, 7):
            n = complex(1-b*b, 2*b)/(1+b*b)
            for momentum in (complex(3, 4), complex(0, 2), complex(5, -2)):
                energy = 2 + abs(momentum)
                dp = n*(v.conjugate()*momentum).real
                de = -energy+((v+n).conjugate()*momentum).real
                near("V3", 2*(energy*de - (dp.conjugate()*momentum).real),
                     -2*(energy-(v.conjugate()*momentum).real)
                     * (energy-(n.conjugate()*momentum).real))


def test_tensor_sample():
    for q in (F(1, 7), F(1), F(4), F(10)):
        energy = q + F(1, 5)
        delta = energy**2 - q**2
        for j in range(-9, 10):
            n = (F(1-j*j, 1+j*j), F(2*j, 1+j*j))
            u = energy - q*n[0]
            h = delta/(2*u)
            verify("tensor", h <= energy and (q-h*n[0])**2+(h*n[1])**2 == (energy-h)**2)
            for k in range(-3, 4):
                v = (F(1-k*k, 1+k*k), F(2*k, 1+k*k))
                p = v[0]*n[0]+v[1]*n[1]
                for b in (F(0), F(1, 5), F(1)):
                    d = [b*x + (1-b)*p*y for x, y in zip(n, v)]
                    verify("tensor", (q-2*h*d[0])**2+(2*h*d[1])**2 <= energy**2)


def test_document():
    p = Path(__file__).with_name("README.md")
    doc = p.read_text(encoding="utf-8")
    for link in re.findall(r"\]\(([^)#]+\.md)(?:#[^)]*)?\)", doc):
        verify("document", (p.parent/link).is_file())
    tags = [int(n) for n in re.findall(r"\\tag\{Y(\d+)\}", doc)]
    verify("document", tags == list(range(1, 39)))
    for pair in (("(", ")"), ("[", "]")):
        counts = [len(re.findall(r"(?<!\\)\\"+re.escape(s), doc)) for s in pair]
        verify("document", counts[0] == counts[1])


if __name__ == "__main__":
    test_rational_window()
    test_determinant()
    test_poisson()
    test_chords()
    test_inversion()
    test_directional_minimum()
    test_prior_comparisons()
    test_tensor_sample()
    test_document()
    print(dict(checks))
    print(f"Passed {sum(checks.values())} finite tests. Max scaled quadrature/algebra error {max(errors):.3g}.")

