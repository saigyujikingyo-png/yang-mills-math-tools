"""Exact arithmetic checks for the audit. Standard library only. No writes."""
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm
from pathlib import Path
import re


def add(*v):
    return tuple(map(sum, zip(*v)))


def mul(c, v):
    return tuple(c*x for x in v)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def cross(v, w):
    return tuple(v[i-2]*w[i-1]-v[i-1]*w[i-2] for i in range(3))


def det(v, w, z):
    return dot(cross(v, w), z)


def apply(cols, v):
    return add(*(mul(k, x) for k, x in zip(v, cols)))


def bezout(a, b):
    r, s, u, v = 1, 0, 0, 1
    while b:
        q, m = divmod(a, b)
        a, b = b, m
        r, s, u, v = u, v, r-q*u, s-q*v
    if a < 0:
        return -a, -r, -s
    return a, r, s


def check_negative_chart():
    negative = different = positive = 0
    for p, q, j in product(range(-10, 11), range(1, 10), range(-20, 21)):
        if gcd(p, q) != 1:
            continue
        _, r, s = bezout(q, p)
        u, v = F(j, 6), F(p, q)
        d = 1-u*v
        if not d or abs(d) > 2:
            continue
        sign = 1 if d > 0 else -1
        x = sign*(q-p*u)
        actual = sign*(u*r+s)/x
        printed = sign*(u*r+s)/(q*d)
        assert x == q*abs(d) and actual == (u*r+s)/(q*d)
        assert (r*d+(u*r+s)*v)/(q*d*d) == 1/(q*q*d*d)
        if d < 0:
            negative += 1
            different += int((actual-printed).denominator > 1)
            assert 1-1/(u*v) > 0
        else:
            positive += 1
            assert actual == printed
    u, v = F(5, 2), F(1)
    d = 1-u*v
    assert (d, u/d, -u/d) == (F(-3, 2), F(-5, 3), F(5, 3))
    assert different > 0 and negative > 0 and positive > 0
    return positive, negative, different


def check_cayley():
    n = wrong = 0
    for i, j in product(range(-24, 25), range(1, 25)):
        if i == 0:
            continue
        x, y = F(i, 13), F(-j, 17)
        b = 1 if x > 0 else -1
        a, c = x*x-y*y, 2*x*y
        den = (1+a)**2+c*c
        assert b*(x*(1+a)+y*c)/den == b*x*(1+x*x+y*y)/den > 0
        assert b*(c*(1+a)-a*c)/den == b*2*x*y/den < 0
        wrong += int(2*x*y/den > 0)
        cayley = ((1-y)**2+x*x)/((1+y)**2+x*x)
        assert cayley-1 == -4*y/((1+y)**2+x*x) > 0
        n += 1
    assert wrong*2 == n
    return n, wrong


def check_gram():
    # Write C=[[p,q],[q,p]]. Only p², q² and p*q enter the products.
    n = 0
    for i, j in product(range(-18, 19), range(-13, 14)):
        t, y = F(i, 20), F(j, 14)
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        pp, pq, qq = c/(1+y*y), c*y/(1+y*y), c*y*y/(1+y*y)
        d, ab = 2*pq, pp-qq
        assert c > abs(d) and ab > 0 and ab*ab == c*c-d*d
        assert pp*qq == pq*pq
        plus = (c-s*s/ab, s+c*s/ab)
        minus = (c+s*s/ab, s-c*s/ab)
        assert add(mul(pp, plus), mul(qq, minus)) == (c*c-s*s, 2*c*s)
        assert add(mul(pq, plus), mul(pq, minus)) == (d*c, d*s)
        assert add(mul(qq, plus), mul(pp, minus)) == (1, 0)
        n += 1
    return n


def check_contact():
    # Tangent cluster 1/3 +/- 1, each twice. Crossing swaps the ordered gradients.
    count = 0
    for j in range(8, 104):
        h = F(1, j)
        ordered = []
        for r in (-h, h):
            fan = sorted((10+(F(1, 3)+a)*r+b*r*r, F(1, 3)+a+2*b*r)
                         for a, b in product((-1, 1), repeat=2))
            grad = sorted(d for _, d in fan)
            center = [F(-2, 3)]*2+[F(4, 3)]*2
            assert all(abs(x-y) == 2*h for x, y in zip(grad, center))
            assert sum(abs(d) for d in grad) == 4
            ordered.append(fan[0][1])
        assert ordered[0]*ordered[1] < 0
        count += 1
    return count


def check_phase_lifts():
    good = collapsed = 0
    for d in range(2, 15):
        for a, b, c in product(range(d), repeat=3):
            if gcd(a, b, c, d) != 1:
                continue
            order = d//gcd(a, b, d)
            k = next(k for k in range(1, d+1) if k*a % d == k*b % d == 0)
            assert k == order
            if order == d:
                assert k*c % d == 0
                good += 1
            else:
                assert k*c % d != 0
                collapsed += 1
    assert collapsed
    return good, collapsed


def check_frames():
    count = mixed = 0
    mark = (1, -3, 2)
    for row in product(range(-2, 3), repeat=3):
        # Physical rational basis in columns and a unimodular test frame.
        i, j, k = row
        B = ((2, i, k), (1, 3, j), (0, 1, 5))
        assert det(*B)
        cov = mul(F(1, det(*B)), add(*(mul(mark[l], cross(B[l-2], B[l-1]))
                                        for l in range(3))))
        assert tuple(dot(cov, b) for b in B) == mark
        for shift in (-1, 0, 1):
            v, u, w = (1, shift, i), (0, 1, k), (0, 0, 1)
            bv = apply(B, v)
            g0 = [dot(bv, apply(B, c)) for c in (v, u, w)]
            a, b, c = (x//gcd(*g0) for x in g0)
            g, p, q = bezout(b, c)
            if g:
                u, w = add(mul(p, u), mul(q, w)), add(mul(-c//g, u), mul(b//g, w))
            assert det(v, u, w) == 1
            assert gcd(a, g) == 1
            for e, C in product((-3, -1, 1, 2, 4), (5, 7, 11)):
                if gcd(a*e, C) != 1:
                    continue
                _, r, s = bezout(a*e, C)
                v2 = add(mul(-g*e, v), mul(a*e, u), mul(C, w))
                v3 = add(mul(-s, u), mul(r, w))
                assert det(v, v2, v3) == 1
                v2b, v3b = apply(B, v2), apply(B, v3)
                assert dot(bv, v2b) == 0
                ell = cross(bv, v2b)
                cy = F(dot(bv, v3b), dot(bv, bv))
                cl = F(dot(v2b, v3b), dot(v2b, v2b))
                d = lcm(cy.denominator, cl.denominator)
                sig = add(mul(d, v3), mul(-d*cy, v), mul(-d*cl, v2))
                assert all(z.denominator == 1 for z in sig)
                bs = apply(B, sig)
                assert not any(cross(bs, ell))
                assert dot(sig, mark)**2/dot(bs, bs) == dot(ell, cov)**2/dot(ell, ell)
                mixed += int((cl.denominator*cy).denominator > 1)
                count += 1
    assert mixed
    return count, mixed


def check_product_seams():
    n = 0
    for ell, k in product((F(1, 3), F(7, 5)), range(4, 121)):
        h = ell/(k+1)
        xp, xm = ell+h, ell-h
        assert h/xp == F(1, k+2) and h/xm == F(1, k)
        for x, shift in ((xp, h), (xm, -h)):
            # Normalized diagonal units have a common factor 1/sqrt(2).
            assert ell+shift == x
            assert x-(shift-ell) == 2*ell
        assert xp/(2*ell)+xm/(2*ell) == 1
        n += 1
    return n


def check_scalings():
    n = 0
    for j, k, l in product(range(1, 35), range(1, 16), range(1, 8)):
        s, t, x = F(j+2, 3), F(k, 30), F(l+2, 3)
        sp = max(F(1), s*t/x)
        gamma = lambda z: (z+1/z)/2
        assert x/s >= t/sp and x*gamma(s) >= t*gamma(sp)
        assert sp*sp <= 1+s*s*t*t/(x*x)
        n += 1
    return n


def check_thin_laplace():
    n = 0
    for i, j, k, l in product(range(1, 8), range(1, 9), range(-5, 6), (2, 7, 25)):
        A, r = F(i, 4), F(j, 3)
        B = r*r/(2*A)
        M, T = F(11), F(33*l)
        s, t = r*T/(A*M), r/M
        if s < 1:
            continue
        P, D = F(5*T, 7), F(3*M*M, 8*T)
        u, v = P/T, T*D/(M*M)
        assert t*((s+1/s)*D/2+P/s) == A*u+(B+A*M*M/(2*T*T))*v
        assert ((P+D)**2-P**2)/(M*M) == 2*u*v+(M/T)**2*v*v
        # Check a strictly positive mass z with rational radial energy.
        p, E = F(k, 5), F(8+abs(k), 5)
        z = E*E-p*p
        u = r*(E+p)/(2*A)
        assert A*u+B*z/(2*u) == r*E
        du = r*(1+p/E)/(2*A)
        assert u*du == r*r/(4*A*A)*(E+2*p+p*p/E)
        n += 1
    return n


def check_divisors():
    # Averaging exact lattice weights l^-3 over one longitudinal period gives l^-4.
    n = 0
    for d in range(1, 65):
        a = [l for l in range(1, d+1) if d % l == 0]
        direct = sum(F(1, l**3) for m in range(d) for l in a if m % l == 0)/d
        assert direct == sum(F(1, l**4) for l in a)
        empirical = sum(F(1, l**5) for m in range(d) for l in a if m % l == 0)/d
        # Both sides in units of pi*x²*Y*Z (B8 and model (73)).
        assert F(1, 24*2)*empirical == F(2*4, 384)*sum(F(1, l**6) for l in a)
        n += 1
    return n


def check_local_links():
    here = Path(__file__).resolve().parent
    count = 0
    for doc in here.glob("*.md"):
        src = doc.read_text(encoding="utf-8")
        for link in re.findall(r"\]\(([^) ]+\.md)\)", src):
            assert (here/link).is_file(), link
            count += 1
    return count


if __name__ == "__main__":
    for test in (check_negative_chart, check_cayley, check_gram, check_contact,
                 check_phase_lifts, check_frames, check_product_seams,
                 check_scalings, check_thin_laplace, check_divisors, check_local_links):
        print(test.__name__, test())
