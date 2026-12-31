"""Run with python3 -IB actualcheck.py. No external packages."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, log1p, sin
from pathlib import Path
import re


def kernel():
    count = 0
    for i, j in product(range(1, 45), range(1, 19)):
        R = 1 + F(i, j)  # R = (v/u)^2
        q = 1 / R
        # Integral of 12(1-z/R) z dz/(2 z) on 1 <= z <= R.
        assert 6 * (R - 1 - (R * R - 1) / (2 * R)) == 3 * R * (1 - q)**2
        d = i / 45
        W = j / 24
        w = min(W, -0.5 * log(1 - d))
        deficit = w - (1 - d) * (exp(2 * w) - 1) / 2
        assert deficit + 1e-13 >= d * w / 2 >= min(W, 0.5) * d**2 / 2 - 1e-13
        count += 1
    return count


def N(t):
    return 100 + max(t, 0) + log1p(exp(-abs(t)))


def g(t):
    return 10 / N(t)


def h(t):
    return (1 + sin(log(N(t)))) / 2 + g(t)


def m(t, s):
    return min(t, s) if abs(t - s) >= 1 else (t + s) / 2 - (1 + (t - s)**2) / 4


def scalar(t, sides):
    # x = exp(t) times a common reference length. Each spectator log ratio is s.
    # The actual reference log scale is kept separately to avoid overflow.
    offset, x = t
    return (g(offset + log(x)) / x**4
            + sum(h(m(offset + log(x), offset + s)) * exp(-2 * s) / x**2
                  for s in sides))


def axis():
    count = 0
    for offset in (-200, -1, 0, 2, 30, 100, 4000, 50000):
        for sides in ((), (-2,), (0.4, -1), (-1, 0, 1), (0, 0, 0), (1, 1, 1)):
            for j in range(-60, 61):
                x = exp(j / 20)
                l, r = x * .98, x * 1.02
                a, b, c = (scalar((offset, v), sides) for v in (l, x, r))
                # Remove the constant P(infty,...) before measuring P3.
                assert l*l*a >= x*x*b >= r*r*c
                assert l*a + r*c >= 2*x*b
                count += 1
    return count


def plateau():
    count = 0
    for offset in (0, 100, 2000, 1000000):
        logR = .4
        low, high = offset - logR, offset + logR
        eps = g(low)
        def b(t):
            return 2 * g(t) + h(t - .25)
        for i, j in product(range(-8, 9), repeat=2):
            t, s = i / 20, j / 20
            Fyz = (exp(2*(s-t))*g(offset+t) + exp(2*(t-s))*g(offset+s)
                   + h(m(offset+t, offset+s)))
            error = 2 * (exp(4*logR) - 1) * eps
            assert b(high) - error <= Fyz <= b(low) + error
            a = 3 * (g(offset+t) + h(offset+t-.25))
            assert 1 / 3 <= b(offset+t) / a <= 2 / 3
            count += 1
    return count


def chords():
    count = 0
    for i, j, k in product(range(1, 12), repeat=3):
        u, t, p = F(i, 12), F(j, 12), F(k, 12)
        s, r = 1 - u, 1 + t
        # Here H(1,1)=1. Both coefficients in the P3 lower bound are nonnegative.
        def H(y, z):
            return (1-p)/(y*z) + p*(y/z + z/y)/2
        middle = ((u+t)**2 - t*t*H(s, s) - u*u*H(r, r))/(2*u*t)
        assert H(s, r) >= middle == 1 + t*(1-H(s, s))/(2*u) + u*(1-H(r,r))/(2*t)
        assert (1-p)/s + s*p >= 1 + (1-2*p)*u
        assert 1/r**2 <= 1-2*t+3*t*t and 1/r**3 <= 1-3*t+6*t*t
        count += 1
    return count


def links(name):
    file = Path(__file__).with_name(name)
    doc = file.read_text(encoding="utf-8")
    for left, right in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}")):
        assert doc.count(left) == doc.count(right), left
    paths = re.findall(r"\]\(([^)]+\.md)\)", doc)
    assert paths and all((file.parent / p).is_file() for p in paths)
    return len(paths)


if __name__ == "__main__":
    print("kernel", kernel(), "axis", axis(), "plateau", plateau(),
          "chords", chords(), "links", links("Actual.md") + links("Sharp.md"))

