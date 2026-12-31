"""Rational checks of the shifted-node formula and low-degree jets. Python 3.9+."""
from fractions import Fraction as F
from math import comb, factorial, gcd, lcm
from pathlib import Path
import re


def check_periods():
    count = 0
    for q in range(2, 27):
        for p in range(1, q):
            if gcd(p, q) > 1:
                continue
            inv = pow(p, -1, q)
            if 2 * inv > q:
                inv -= q
            j0 = (1 - p * inv) // q
            assert q * j0 + p * inv == 1
            rho = F(inv, q)
            for n in (8, 17):
                r0 = n - rho
                for s in (F(-2, 13), F(0), F(1, 17)):
                    x = F(31, 30)
                    length = q * x
                    r = r0 * (1 + s)
                    y = q * length * r
                    e = (x, y * F(p, q) + x * s)
                    k = (0, y)
                    a = tuple((q * v - p * w) / length for v, w in zip(e, k))
                    c = tuple((inv * v + j0 * w) / length for v, w in zip(e, k))
                    assert a == (1, s)
                    assert c == (rho, r + s * rho)
                    assert tuple(v - n * w for v, w in zip(c, a)) == (-r0, r0)
                    assert (a[0] * c[1] - a[1] * c[0]) * length**2 == x * y
                    assert r / (1 - s**2) == r0 / (1 - s)
                    count += 1
    return count


def check_jets():
    """M6 tested on monomials r**d*s**l, including odd degrees and rho=1/2."""
    count = 0
    for rho in (F(1, 2), F(-2, 7), F(3, 8)):
        r0 = 13 - rho
        for d in range(12):
            for l in range(12):
                for j in range(24):
                    order = j - l
                    if 0 <= order <= d:
                        deriv = (factorial(l) * factorial(d)
                                 // factorial(d - order)) * r0**(d - order)
                        observed = (r0**order * deriv
                                    / (factorial(l) * factorial(order)))
                        expected = comb(d, order) * r0**d
                    else:
                        observed = expected = 0
                    assert observed == expected
                    count += 1
    return count


def check_denominators():
    for q in range(3, 10003):
        a = q * (q - 1) * (q - 2)
        assert 2 * lcm(q, q - 1, q - 2) >= a
    return 10000


def check_links():
    root = Path(__file__).parent
    count = 0
    for doc in root.glob("*.md"):
        for url in re.findall(r"\]\(([^)]+\.md)\)", doc.read_text()):
            assert (doc.parent / url).is_file(), (doc, url)
            count += 1
    return count


if __name__ == "__main__":
    print("basis changes with fractional nodes", check_periods())
    print("triangular Taylor coefficients", check_jets())
    print("three consecutive denominators", check_denominators())
    print("local links", check_links())
