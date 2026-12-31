"""Finite exact checks accompanying Hard.md. No data access or writes."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import re

counts = Counter()


def verify(key, predicate):
    if not predicate:
        raise ArithmeticError(key)
    counts[key] += 1


# Pairs of rationals model Gaussian rationals.
def add(*xs):
    return (sum(x[0] for x in xs), sum(x[1] for x in xs))


def times(k, x):
    return k*x[0], k*x[1]


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)


def power(x, n):
    y = (F(1), F(0))
    for _ in range(n):
        y = mul(y, x)
    return y


def interpolation():
    # Set rho=1. Interpolate every monomial through degree p, including
    # the first nonzero remainder, at exact complex evaluation points.
    for p in range(2, 13):
        nodes = [F(j, 4*(p-1))-F(1, 8) for j in range(p)]
        for m, n in product(range(-4, 5), repeat=2):
            if m*m+n*n > 16:
                continue
            z = F(m, 32), F(n, 32)
            factors = [(z[0]-x, z[1]) for x in nodes]
            all_factors = (F(1), F(0))
            coeff = []
            for j, x in enumerate(nodes):
                all_factors = mul(all_factors, factors[j])
                value = (F(1), F(0))
                for k, y in enumerate(nodes):
                    if k != j:
                        value = times(1/(x-y), mul(value, factors[k]))
                bound = F((p-1)**(p-1), factorial(j)*factorial(p-1-j))
                verify("H3 Lagrange", sum(t*t for t in value) <= bound*bound)
                coeff.append(value)
            for k in range(p+1):
                approx = add(*(times(x**k, a) for x, a in zip(nodes, coeff)))
                if k == p:
                    approx = add(approx, all_factors)
                verify("H3 remainder", approx == power(z, k))


def schur():
    # G = [[a(z),b(z)],[b(z),d(z)]], y=(1,g(z)), g=-b/d.
    # Compute g via its equations and test the independent E6 identities.
    for h, j, k, ell in product(range(-2, 3), repeat=4):
        a = [F(1, 128), F(ell, 7), F(1, 23)] + [F(0)]*14
        b = [F(0), F(h, 10), F(j, 17)] + [F(0)]*14
        d = [F(3, 2), F(k, 5), F(ell, 11)] + [F(0)]*14
        g = [F(0)]
        for i in range(1, 17):
            g.append(-(b[i]+sum(d[t]*g[i-t] for t in range(1, i+1)))/d[0])
        for s in range(1, 9):
            L = a[2*s]+sum(b[t]*g[2*s-t] for t in range(2*s+1))
            # [z^(2s)] <y_{<s},G y_{<s}> - L_{2s}.
            rhs = a[2*s]+2*sum(b[2*s-t]*g[t] for t in range(s))
            rhs += sum(g[t]*g[q]*d[2*s-t-q] for t in range(s) for q in range(s))
            verify("E6 Schur", rhs-L == d[0]*g[s]**2)


def projections():
    # U=(1,w)^t for real w. D has eigenvalue D0 in the perpendicular line.
    # Choose a perturbation with rational eigenvalues via a rational rotation.
    for wnum, m, n, k in product(range(-6, 7), range(1, 9), range(1, 10), range(2, 8)):
        w, t, r, eps = F(wnum, 10), F(m, 128), F(n, 4), F(1, 2**k)
        a, b = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        verify("H5 projection", (1+w*w)**(-2)*(1+2*w*w+w**4) == 1)
        d0 = (1+eps)*b*b+r*a*a
        b11 = (1+eps)*a*a+r*b*b
        b12 = (1+eps-r)*a*b
        residual = (b11-1)**2+b12*b12
        # H6 plus Weyl for the two ranks (order can change).
        x = sorted((1+eps, r))
        y = sorted((1, d0))
        verify("H6 pairing", max((u-v)**2 for u, v in zip(x, y)) <= 4*residual)


def binomial(a, n):
    c = [(F(1), F(0))]
    for j in range(1, n+1):
        c.append(times(F(-1, j), mul(c[-1], (a[0]-j+1, a[1]))))
    return c


def heat_powers():
    # At t=R(1-w), expand p_u(t)/R^(N(1+iu)) and compare to the
    # Taylor expansion of (1-w)^(N(1+iu)).
    for n, k in product(range(1, 21), range(1, 9)):
        u = F(k, 17)
        part = binomial((F(0), n*u), n)
        full = binomial((F(n), n*u), n)
        for j in range(n+1):
            val = add(*(times((-1)**(j-i)*comb(n, j-i), part[i]) for i in range(j+1)))
            verify("H10 coefficients", val == full[j])
    for u, d, b, q in product(range(1, 12), range(1, 6), range(-4, 5), range(-2, 3)):
        u = F(u, 17)
        # log(d+bw+qw^2)=log d+A w+B w^2+O(w^3).
        A, B = F(b, d), F(q, d)-F(b*b, 2*d*d)
        X = (F(1), u)
        verify("H11 linear", mul(X, (0, A))[0] == -u*A)
        verify("H11 quadratic", mul(X, (-B, 0))[0]-u*u*B == -(1+u*u)*B)


def recover():
    # H13 checked by cross multiplication. Use both signs of M1,
    # positive M2, and huge multiplicities without float conversions.
    for u, j, k in product(range(1, 11), range(-6, 7), range(1, 14)):
        x, y = (F(1), F(u, 31)), (F(1), F(2*u, 31))
        h = 10**(40*k)
        delta = F(1, 10**(20*k))
        m1, m2 = j*delta, (2*h+abs(j))*delta**2
        X, Y = times(F(1, 2), mul(x, x)), times(F(1, 2), mul(y, y))
        f, g = add(times(m1, x), times(m2, X)), add(times(m1, y), times(m2, Y))
        det = add(mul(x, Y), times(-1, mul(y, X)))
        verify("H13 nonsingular", det != (0, 0))
        verify("H13 first", add(mul(f, Y), times(-1, mul(g, X))) == times(m1, det))
        verify("H13 second", add(mul(x, g), times(-1, mul(y, f))) == times(m2, det))
    for r, C, c in product(range(2, 17), range(1, 7), range(1, 11)):
        r, c = F(1, r), F(c, 11)
        K = (2*C+3)/r**2
        v = min(r/4, c/(4*K))
        verify("H13 horizontal", -c*v+K*v*v <= -c*v/2)
        verify("H13 vertical", C-K*(r*r-v*v) <= -1)


def selection():
    # Only pad the closest-to-zero selection from the same zero character.
    # Tied copies are represented by distinct positions.
    e = F(1, 64)
    mu = [e, -e, -e, 0, e/2, -e/2, 2*e, F(-1), F(1), 0, -e/4, F(-2)]
    mark = [0]*9+[1, 2, 0]
    C = sorted((i for i in range(len(mu)) if not mark[i] and abs(mu[i]) <= 1),
               key=lambda i: (abs(mu[i]), mu[i], i))
    choices = [i for i in C if abs(mu[i]) <= e]
    for r in range(len(choices)+1):
        for sub in combinations(choices, r):
            I0, I1 = set(sub), set(C[:r])
            verify("rank exchange", len(I0 ^ I1) <= 2*(len(C)-r))
            for whole in range(r, 13):
                h = whole+F(2, 7)
                I = set(C[:whole])
                verify("padding", len(I-I1) <= h-r and all(mark[i] == 0 for i in I))
                for j in (1, 2):
                    diff = sum(mu[i]**j for i in I)-sum(mu[i]**j for i in I0)
                    verify("padded moments", abs(diff) <= 2*(len(C)-r)*e**j+h-r)


def documents():
    doc = Path(__file__).resolve().with_name('Hard.md')
    s = doc.read_text(encoding='utf-8')
    for link in re.findall(r'\]\(([^()]+\.md)\)', s):
        verify("local links", (doc.parent / link).is_file())
    for k in range(1, 14):
        verify("labels", s.count(r'\tag{H'+str(k)+'}') == 1)
    for left, right in [(r'\(', r'\)'), (r'\[', r'\]')]:
        verify("math delimiters", s.count(left) == s.count(right))


if __name__ == '__main__':
    interpolation()
    schur()
    projections()
    heat_powers()
    recover()
    selection()
    documents()
    for key, val in counts.items():
        print(key, val)
    print("TOTAL", sum(counts.values()))
