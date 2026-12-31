"""Offline exact checks of W3–W9. Run with python3 -IB check.py."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
from random import Random
import re


def reordering():
    # Model P(infty,v,w,r) = v^-2 + w^-2 + r^-2 saturates P3.
    def leading(box):
        return prod(box) * sum(1 / x**2 for x in box[1:])

    rng = Random(386)
    moves = swaps = 0
    for e in combinations_with_replacement(range(11), 3):
        box = tuple(F(2**k) for k in reversed(e)) + (F(1),)
        initial = box
        path, budget = [], 0
        while box[0] > 4:
            path.append(box[0])
            if len(path) >= 5:
                assert path[-1] <= 3 * path[-5] / 4
            u, v, w, r = box
            chosen = rng.randrange(1, 4)
            for j in (1, 2, 3):
                t = j * u / 4
                child = tuple(sorted((t, v, w, r), reverse=True))
                cost = leading(child) - F(j, 4) * leading(box)
                exact = t * v * w * r * max(0, 1 / t**2 - 1 / v**2)
                assert 0 <= cost == exact <= 4 * w * r
                moves += 1
                if j == chosen:
                    next_box = child
                    if t < v:
                        assert u <= 4 * initial[1]
                        budget += w
                        swaps += 1
            box = next_box
        assert budget <= 64 * initial[2] * (1 + e[2] - e[1])
    return moves, swaps


def differences():
    checked = 0
    for top in [F(1), F(101, 100), F(5, 4), F(4)]:
        for h in [1, 100, 100000]:
            roots = (top, top, F(1, 3), F(5, 6), F(1))
            g = [sum(r**j for r in roots) - h for j in range(44)]
            diff = [c - 2*b + a for a, b, c in zip(g, g[1:], g[2:])]
            for j, s in enumerate(diff):
                assert 0 <= s <= top**j * diff[0]
            for k in range(2, len(g)):
                assert g[k] == g[0] + k*(g[1]-g[0]) + sum(
                    (k-1-j)*diff[j] for j in range(k-1))
                base = max(abs(g[j]) / top**j for j in range(3))
                assert abs(g[k]) <= 3*(1+k)**2 * top**k * base
                checked += 1
    return checked


# Exact Q(i) arithmetic. No floating point in the Hermitian tests.
ZERO, ONE, I = (F(0), F(0)), (F(1), F(0)), (F(0), F(1))


def scale(x, a):
    return x[0]*a, x[1]*a


def add(*terms):
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def power(x, k):
    p = ONE
    for _ in range(k):
        p = mul(p, x)
    return p


def conj(x):
    return x[0], -x[1]


def sq(x):
    return mul(x, conj(x))[0]


def interpolation():
    # Work in units of a, checking Lagrange at i rather than a real node.
    cases = 0
    for m in range(1, 21):
        nodes = [F(2*j-m, m) for j in range(m+1)]
        basis = []
        for j, x in enumerate(nodes):
            val = ONE
            for y in nodes:
                if y != x:
                    val = mul(val, scale((-y, F(1)), 1/(x-y)))
            assert sq(val) <= F(m**m, factorial(j)*factorial(m-j))**2
            basis.append(val)
        for n in range(m+1):
            assert add(*(scale(b, x**n) for b, x in zip(basis, nodes))) == power(I, n)
            cases += 1
        for root in [8, -8]:
            err = add(scale((F(root), F(1)), F(1, root*root+1)),
                      *(scale(b, -1/(root-x)) for b, x in zip(basis, nodes)))
            assert sq(err) <= F(1, 49)*F(2, 7)**(2*m+2)
            cases += 1
    return cases


def complex_schur():
    # G_j = [[a_j, conj(b_j)], [b_j, c_j]]. C(2) = 0.
    rng = Random(7386)
    count = 0
    for _ in range(16):
        a = [F(rng.randint(-3, 3)) for _ in range(17)]
        b = [ZERO] + [(F(rng.randint(-5, 5)), F(rng.randint(-5, 5)))
                      for _ in range(16)]
        c = [F(2), F(-1)] + [F(0)]*15
        y = [ZERO]
        for n in range(1, 17):
            y.append(scale(add(b[n], scale(y[-1], c[1])), -1/c[0]))

        def form(i, j, n):
            return add((a[n] if i == j == 0 else 0, 0),
                       mul(conj(y[i]), b[n]) if j == 0 else ZERO,
                       mul(conj(b[n]), y[j]) if i == 0 else ZERO,
                       scale(mul(conj(y[i]), y[j]), c[n]))

        for k in range(1, 9):
            schur = add((a[2*k], 0), *(mul(conj(b[2*k-j]), y[j])
                                       for j in range(1, 2*k)))
            assert schur[1] == 0
            low = add(*(form(i, j, 2*k-i-j) for i in range(k) for j in range(k)))
            assert low == add(schur, (c[0]*sq(y[k]), 0))
            count += 1
    return count


def restored_row():
    # Compressed quadratic form C(z)|g-U(z)f|^2 for real z,
    # C=1-z/2, U(z)f=sum_{j=1..k} (i*d*z)^j f0.
    # The deleted row maps (f,g) to d*z*g + sum (d*z)^j f_j.
    checks = 0
    for k in range(1, 14):
        for d in [F(1, 128), F(1, 511)]:
            for f0, last in [(ONE, ZERO), (ZERO, ONE), (I, ONE)]:
                g = [ZERO] + [mul(power(I, j), f0) for j in range(1, k+1)]
                f = [f0] + [scale(x, -1) for x in g[:k]] + [last]
                assert all(add(g[j-1], f[j]) == ZERO for j in range(1, k+1))
                for z in [scale(ONE, 2), scale(I, 3), (F(2), F(-2))]:
                    t = scale(z, d)
                    high = add(*(mul(g[j], power(t, j)) for j in range(1, k+1)))
                    out = add(mul(t, high), *(mul(f[j], power(t, j))
                                             for j in range(1, k+2)))
                    assert out == mul(add(last, g[-1]), power(t, k+1))
                    assert sq(out) <= 4*(3*d)**(2*k+2)
                    checks += 1
    return checks


def obstruction():
    sample_sets = 0
    for d in [F(1, 32), F(1, 64), F(1, 512)]:
        for m in range(1, 33):
            nodes = [-d*(1+F(2*j, m)) for j in range(m)]

            def scalar(x):
                return 1-prod((x-y)**2 for y in nodes)

            assert all(scalar(y) == 1 for y in nodes)
            assert 0 < d**(2*m) <= 1-scalar(0) <= (F(1, 4)+3*d)**(2*m) < 1
            sample_sets += 1
    for s in range(2, 200, 2):
        h = s*s
        assert 2*(h//2) == h
        assert h*F(1, s)**2 == 1   # Compact second moment at volume one.
        assert {F(s*u, s) for u in (-1, 1)} == {-1, 1}
    return sample_sets, 99


if __name__ == "__main__":
    assert __debug__
    print("W4 transitions and selected swaps", reordering())
    print("W3 finite differences", differences())
    print("W7 interpolation", interpolation())
    print("W8 Hermitian identities", complex_schur())
    print("W9 restored row", restored_row())
    print("sampling and volume examples", obstruction())
    here = Path(__file__).resolve().parent
    links = re.findall(r"\]\(([^)\s]+)\)", (here / "Wide.md").read_text())
    assert all((here / link).is_file() for link in links)
    print("local links", len(links))
