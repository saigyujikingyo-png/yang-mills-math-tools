"""Finite checks for D1–D10 and selected identities in F, E, G and Z.

All arithmetic uses integers or fractions. No data files are read or written.
"""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


def elementary(powers):
    """Return the elementary coefficient of order len(powers) via Newton."""
    coeff = [Q(1)]
    for k in range(1, len(powers) + 1):
        coeff.append(sum((-1) ** (j - 1) * powers[j - 1] * coeff[k - j]
                         for j in range(1, k + 1)) / k)
    return coeff[-1]


def symmetric_checks():
    count = 0
    weights = (Q(1), Q(3, 4), Q(1, 2), Q(1, 4))
    for d in range(1, 7):
        for p in combinations_with_replacement(weights, d):
            for k in range(1, 5):
                r = k + 1
                a = [v ** k for v in p]
                terms = [prod(z) for z in combinations(a, r)]
                e1 = sum(terms, Q(0))
                assert e1 <= sum(a[k:]) * sum(a) ** (r - 1)
                if sum(p) <= k + Q(1, 2):
                    for j in range(1, k + 1):
                        diff = sum(t ** j * (1 - t) for t in p)
                        assert sum(a[k:]) <= 2 * (k + 1) * diff
                for n in (1, 2, 5):
                    en = sum((u ** n for u in terms), Q(0))
                    assert en <= e1 ** n
                    assert (en == 0) == (d < r)
                    if d >= r:
                        assert en >= a[r - 1] ** (r * n)
                    # The common factor must be retained to weighted degree r.
                    factor = Q(13, 11) ** (n * k)
                    powers = [factor ** j * sum(v ** (n * j) for v in a)
                              for j in range(1, r + 1)]
                    assert elementary(powers) == factor ** r * en
                    count += 1
    return count


def menu_checks():
    count = 0
    for k in range(1, 25):
        r = k + 1
        m = (2 * k) ** r
        epsilon = Q(1, 8 * (k * r + 1))
        n = 2 * m / epsilon
        assert n.denominator == 1
        assert 2 * k * r * epsilon < Q(1, 2)
        assert m - 1 - n * epsilon < -n * epsilon / 2
        # Number of terms before coalescing equal exponential rates.
        dp = [1] + [0] * r
        for j in range(1, r + 1):
            for i in range(j, r + 1):
                dp[i] += k * dp[i - j]
        assert dp[r] <= m
        count += 1
    for k in range(1, 8):
        for ks in combinations_with_replacement(range(1, k + 1), k + 1):
            assert any(ks[j] == ks[j + 1] for j in range(k))
            count += 1
    return count


def polynomial_remainder(nodes, power):
    """Independent monomial reduction modulo the product of the linear factors."""
    poly = [Q(1)]
    for z in nodes:
        out = [Q(0)] * (len(poly) + 1)
        for j, val in enumerate(poly):
            out[j] -= z * val
            out[j + 1] += val
        poly = out
    size = len(nodes)
    rem = [Q(1)] + [Q(0)] * (size - 1)
    for _ in range(power):
        rem = [Q(0)] + rem
        high = rem.pop()
        rem = [rem[j] - high * poly[j] for j in range(size)]
    return rem


def extrapolation():
    count = 0
    # Repeated nodes, a near collision and a very small node.
    grid = (Q(1), Q(1) - Q(1, 10**14), Q(2, 3), Q(1, 5), Q(1, 10**9))
    for m in range(1, 6):
        for nodes in combinations_with_replacement(grid, m):
            weights = [Q((-1) ** j * (j + 1), 3) for j in range(m)]
            def read(j):
                return sum(c * z ** j for c, z in zip(weights, nodes))
            samples = [read(j) for j in range(1, m + 1)]
            for ell in (m, m + 3, 2 * m + 9):
                # Keeping repeated nodes here tests even the Hermite remainder.
                rem = polynomial_remainder(nodes, ell - 1)
                bound = sum(2 ** k * comb(ell - 1, k) for k in range(m))
                assert sum(map(abs, rem)) <= bound
                assert sum(a * b for a, b in zip(rem, samples)) == read(ell)
                assert abs(read(ell)) <= bound * max(map(abs, samples))
                count += 1
    return count


def integer_platform():
    count = 0
    h0 = 2 ** 1200
    h = h0 + Q(3, 7)
    for s, y in product(range(2, 12), range(1, 10)):
        sy = s * y
        top = Q(2) ** (6 * sy)
        assert h > 2 ** 500 * top
        rates = (6, 6, 5, 2, -1)
        z = h0 + sum(Q(2) ** (s * c * y) for c in rates)
        assert z == h0 + sum(Q(2) ** (y * c * s) for c in rates)
        main = sum(Q(2) ** ((c - 6) * sy) for c in rates if c >= 3)
        assert abs((z - h) / top - main) <= 3 * Q(2) ** (-4 * sy)
        for extra in range(-3, 4):
            total = h0 + extra
            for deficit in range(max(0, -extra), 6):
                core = h0 - deficit
                supplement = min(total - core, int(h) - core)
                assert 0 <= supplement <= deficit
                assert total - core - supplement == max(total - int(h), 0)
                count += 1
    return count


def schur_coefficient():
    count = 0
    # Real symmetric two-by-two blocks [[A(z), B(z)], [B(z), C(z)]].
    # For f=1, solve C(z)g(z)=-B(z) as a formal series.
    for b1, b2, c0, c1 in product(range(-2, 3), range(-2, 3), (1, 3, 5), (-1, 1)):
        a = (Q(1, 7), Q(2, 3), Q(-3, 5), Q(1, 11))
        b = (Q(0), Q(b1, 3), Q(b2, 5))
        c = (Q(c0), Q(c1, 7), Q(2, 11))
        def at(seq, j):
            return seq[j] if 0 <= j < len(seq) else Q(0)
        g = [Q(0)]
        for i in range(1, 17):
            g.append((-at(b, i) - sum(c[j] * at(g, i-j)
                                         for j in range(1, len(c)))) / c[0])
        for k in range(1, 9):
            ell = at(a, 2*k) + sum(v * at(g, 2*k-j) for j, v in enumerate(b))
            total = Q(0)
            for i, j in product(range(k), repeat=2):
                h = 2*k - i - j
                assert h >= 2
                total += (int(i == j == 0) * at(a, h)
                          + (int(i == 0) * g[j] + int(j == 0) * g[i]) * at(b, h)
                          + g[i] * g[j] * at(c, h))
            assert c[0] * g[k] ** 2 == total - ell
            count += 1
    return count


def center_and_tilt():
    count = 0
    for j in range(-32, 33):
        cosine = Q(j, 32)
        previous, current = Q(1), cosine
        for n in range(1, 22):
            assert 0 <= 1 - current <= n * n * (1 - cosine)
            previous, current = current, 2 * cosine * current - previous
            count += 1
    for j in range(-100, 101):
        ratio = Q(1, 2) / (1 + Q(j, 800)) ** 2
        assert Q(1, 4) <= Q(32, 81) <= ratio <= Q(32, 49) <= 1
        count += 1
    for j in range(1, 40):
        # Conditional positivity fails for the suggested continuous surrogate.
        z = Q(1) + Q(1, 100 + j)
        assert (z**4 - z) / 2 > ((z**8 - z**2) / 2) ** 2
        count += 1
    for j, v in product(range(1, 33), range(0, 25)):
        root = Q(j, 32)
        x = Q(1) + Q(v, 4)
        assert (x - 1) * root ** 2 - 1 + 1/x + (1-root) ** 2 == (x*root-1)**2/x
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    total = 0
    for test in (symmetric_checks, menu_checks, extrapolation, integer_platform,
                 schur_coefficient, center_and_tilt):
        cases = test()
        total += cases
        print(test.__name__, cases, "passed")
    print("total", total, "passed")
