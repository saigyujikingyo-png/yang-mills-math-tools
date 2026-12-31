"""Finite rational identities for Audit.md.  Standard library, no writes."""
from fractions import Fraction as F
from itertools import product
from math import comb, lcm, prod
from pathlib import Path
import re


def mul(left, right):
    out = [F()] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] += a * b
    return out


def value(poly, x):
    t = F()
    for a in reversed(poly):
        t = t*x + a
    return t


def newton(points, exponent):
    nodes = sorted(set(points))
    vals = [s ** exponent for s in nodes]
    coeffs = [F()] * len(nodes)
    factor = [F(1)]
    for i, x in enumerate(nodes):
        for j, a in enumerate(factor):
            coeffs[j] += vals[0] * a
        factor = mul(factor, [-x, F(1)])
        vals = [(b-a)/(nodes[k+i+1]-nodes[k])
                for k, (a, b) in enumerate(zip(vals, vals[1:]))]
    return coeffs


def test_geometry():
    tested = 0
    for d in range(2, 32):
        for power in range(d):
            frac = F(power, d)
            p, q = frac.numerator, frac.denominator
            inv = pow(p, -1, q) if p else 0
            bez = (1-inv*p)//q
            assert inv*p+bez*q == 1
            for x, y in [(F(13, 7), F(127, 2)), (F(5, 9), F(333))]:
                for h_1, h_2 in [(0, 0), (1, 0), (0, 1)]:
                    for psi in [(F(-3, 8), F(2, 9)), (F(4, 5), F(-1, 11))]:
                        g = (h_1, h_2)
                        e = (x, frac*y, *(frac*(s+t) for s, t in zip(psi, g)))
                        f = (F(0), y, *psi)
                        time = tuple(inv*a+bez*b for a, b in zip(e, f))
                        space = tuple(q*a-p*b for a, b in zip(e, f))
                        assert space == (q*x, F(0), p*h_1, p*h_2)
                        assert time == (inv*x, y/q,
                                        *((s+inv*p*t)/q for s, t in zip(psi, g)))
                        assert (y/q) * (q*x) == y*x
                        tested += 1
    return tested


def test_primes():
    primes = []
    length = 1
    for n in range(2, 1025):
        if all(n % p for p in primes if p*p <= n):
            primes.append(n)
        length = lcm(length, n)
        m = n//2
        assert length % comb(2*m, m) == 0
        assert prod(p for p in primes if m < p <= 2*m) <= 4**m
        if n >= 64:
            assert prod(p for p in primes if 8*p > n) >= 2**(n//4)
    chosen = [p for p in primes if 8*p > 128 and p <= 128]
    tested = 0
    for k, a, b in product(range(-8, 9), repeat=3):
        if k or a or b:
            assert any(v % q for q in chosen for v in (k, k+a, k+b))
            tested += 1
    return n - 1, tested


def test_square():
    count = 0
    for n in range(8, 17):
        for h in range(5):
            if (h-n) % 2:
                continue
            for width in (4, 15, 35):
                z = F(9)+F(1, 10**width)
                points = [F(5), F(9), F(9), z, F(12), F(100)]
                poly = newton(points, (h-n)//2)
                square = mul(poly, poly)
                assert all(x**n * value(square, x) == x**h for x in points)
                total = sum(a * sum(x**(n+i) for x in points)
                            for i, a in enumerate(square))
                assert total == sum(x**h for x in points)
                if h == 0:
                    assert total == len(points) > len(set(points))
                count += 1
    # Distinct positions alone miss a duplicate.
    p = mul([-3, 1], [-5, 1])
    assert all(value(p, x) == 0 for x in [3, 3, 5, 5])
    assert 3**7 + 3**7 + 5**7 != 3**7 + 5**7 + 5**7
    return count


def test_reverse():
    count = 0
    for n, k, scale in product(range(6, 14), range(1, 6), (5, 23, 45)):
        t = F(1) + F(1, 10**scale)
        p = [t**4] + [F(i, i+1) for i in range(k-1)]
        q = [t] + [F(i, i+2) for i in range(k-1)]
        poly = [F(1)]
        for r in q:
            poly = mul(poly, [r*r, -2*r, F(1)])
        delta = sum(a*(sum(x**(n+j) for x in p) - sum(x**(n+j) for x in q))
                    for j, a in enumerate(poly))
        assert delta == sum(x**n * prod((x-y)**2 for y in q) for x in p)
        assert delta >= (t**4-t)**(2*k) >= (3*(t-1))**(2*k)
        count += 1
    return count


def test_links():
    path = Path(__file__).with_name('Audit.md')
    links = re.findall(r'\]\((\.\./[^)]+)\)', path.read_text())
    assert all((path.parent / s).is_file() for s in links)
    return len(links)


if __name__ == '__main__':
    print(dict(geometry=test_geometry(), primes_and_marks=test_primes(),
               square=test_square(), reverse=test_reverse(), links=test_links()))
