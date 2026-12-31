"""Finite checks for TwoSlope, Fourier and Model. Standard library only."""
from cmath import exp as cexp
from collections import Counter
from fractions import Fraction as F
from math import comb, exp, factorial, gcd, isclose, lcm, pi
from pathlib import Path
import re

counts = Counter()


def check(key, value):
    if not value:
        raise AssertionError(key)
    counts[key] += 1


def polynomial_product(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def interpolation():
    for k in range(1, 9):
        nodes = [F(a, k) for a in range(k, 2*k)]
        roots = [F(5, 4), F(2, 3), F(-1), F(-1)]
        a = [0] + [sum(r**j for r in roots)/factorial(j)
                   for j in range(1, k+1)]
        for scale in [1, 73]:
            recovered = [F(0)] * (k+1)
            for x in nodes:
                y = sum(c*(x*scale)**j for j, c in enumerate(a))
                basis = [F(0), y/x]
                for u in nodes:
                    if x != u:
                        basis = polynomial_product(basis, [-u/(x-u), 1/(x-u)])
                recovered = [r+b for r, b in zip(recovered, basis)]
            for j, c in enumerate(a):
                check('coefficients', recovered[j] == c*scale**j)
    for n in [1, 2, 4, 8]:
        for h in [1, 3, 11]:
            for p in range(13):
                z = F(p, 12)
                d = z**n * sum(comb(n+j-1, j)*(1-z)**j for j in range(h*n+1))
                m = (h+1)*n
                tail = sum(comb(m, j)*z**j*(1-z)**(m-j) for j in range(n))
                check('inverse', 0 <= d <= 1 and d+tail == 1)


def angles():
    for q in range(1, 11):
        for r in range(1, 11):
            orders = Counter()
            for a in range(q):
                for b in range(r):
                    u, v = F(a, q), F(b, r)
                    d1 = u.denominator
                    d2 = (d1*v).denominator
                    d = d1*d2
                    orders[d] += 1
                    check('order', d == lcm(u.denominator, v.denominator))
                    for z in [u, d1*v % 1]:
                        e, p = z.denominator, z.numerator
                        j = next(t for t in range(e) if (1-t*p) % e == 0)
                        m = (1-j*p)//e
                        check('basis', m*e+j*p == 1 and m+j*z == F(1, e))
                    check('seam', (d*(7*u-11*v)).denominator == 1)
            for d in orders:
                check('bound', orders[d] <= d*d)
                check('factors', sum(c for t, c in orders.items() if d % t == 0)
                      == gcd(q, d)*gcd(r, d))
            for i, j in [(0, 0), (1, 2), (-3, 5)]:
                sums = Counter()
                for a in range(q):
                    for b in range(r):
                        u, v = F(a, q), F(b, r)
                        d = lcm(u.denominator, v.denominator)
                        sums[d] += cexp(-2j*pi*float(i*u+j*v))
                for d in orders:
                    m, n = gcd(q, d), gcd(r, d)
                    test = sum(z for t, z in sums.items() if d % t == 0)
                    check('projection', abs(test-m*n*(i % m == j % n == 0)) < 1e-10)


def window_polynomial():
    for z in [F(1, 5), F(2, 5), F(3, 4)]:
        for n in [16, 32, 64]:
            m = int(n*z)
            denominator = z**m * (1-z)**(n-m)
            coeff = [F(0)]*m + [F((-1)**j*comb(n-m, j), denominator)
                                for j in range(n-m+1)]
            for degree in [0, 2]:
                poly = coeff if degree == 0 else polynomial_product(coeff, [z*z, -2*z, 1])
                measures = [(F(j, 12), F(j+1, 13)) for j in range(13)]
                moments = [sum(w*x**j for x, w in measures) for j in range(len(poly))]
                integral = sum(c*v for c, v in zip(poly, moments))
                direct = sum(w*(x-z)**degree*x**m*(1-x)**(n-m) for x, w in measures)
                check('localization', integral == direct/denominator and integral >= 0)
                check('lowest_degree', not any(poly[:m]) and bool(poly[m]))


def model():
    for m in [F(1), F(3, 2), F(2)]:
        for k in range(1, 9):
            threshold = min(2*j+l*m for j in range(k+2)
                            for l in range(0, k+2, 2) if j+l >= k)
            check('threshold', threshold == k*m + (k % 2)*(2-m))
    for a in [0.75, 1.5, 3.0]:
        for s in [1, 2, 4]:
            for j in [1, 2, 3]:
                r = s*j
                step = 0.01
                u = [exp(step*k) for k in range(-1600, 1601)]
                integral = step*sum(t**(-1.5)*exp(-a*a*t-r*r/(4*t)) for t in u)
                target = (a+1/r)*exp(-a*r)/(4*pi*s*j*j)
                check('integral', isclose(s*integral/(16*pi**1.5), target, rel_tol=1e-11))
    folder = Path(__file__).resolve().parent
    for page in folder.glob('*.md'):
        for name in re.findall(r'\]\(([^)]+\.md)\)', page.read_text()):
            check('local_links', (folder/name).is_file())


if __name__ == '__main__':
    interpolation()
    angles()
    window_polynomial()
    model()
    print(dict(counts))
    print('Total', sum(counts.values()))
