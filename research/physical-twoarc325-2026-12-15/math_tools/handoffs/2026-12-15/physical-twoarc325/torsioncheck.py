"""Exact finite checks for Torsion.md. No spectral or Wilson input is tested."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import gcd, prod


OMEGAS = (F(0), F(1, 2), F(1, 3), F(-2, 5), F(11, 7), F(31, 83))
Z = (0, 0, 0, 1)
X = F(1000, 1001)
Y = F(2003, 2)


def lin(*terms):
    return tuple(sum(a * v[i] for a, v in terms) for i in range(4))


def det(*cols):
    # The last column is Z in every call.
    assert len(cols) == 4 and cols[3] == Z
    total = 0
    for p in permutations(range(3)):
        inversions = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
        total += (-1) ** inversions * prod(cols[i][p[i]] for i in range(3))
    return total


def deform(v, t):
    x, w, y, z = v
    return x + t * w, w + t * x, y, z


def nodes():
    total = skew = 0
    for q in range(2, 15):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            j = pow(p, -1, q)
            n = (1 - j * p) // q
            for omega in OMEGAS:
                e, f, g = (X, Y * p / q, 0, omega), (0, Y, 0, 0), (0, 0, 1, 0)
                a = lin((j, e), (n, f))
                c = lin((q, e), (-p, f))
                assert c == (q * X, 0, 0, q * omega)
                assert lin((1, a), (-F(j, q), c)) == (0, Y / q, 0, 0)
                assert det(a, c, g, Z) == -X * Y
                skew += (q * omega).denominator > 1
                total += 1
    assert 0 < skew < total
    return total, skew


def endpoints():
    total = skew = below = 0
    examples = (
        (1, 0, F(1, 2)), (1, 0, F(1, 19)), (-1, 1, F(1, 2)),
        (-3, 2, F(49, 100)), (-3, 1, F(2, 9)), (3, -1, F(4, 9)),
        (-5, 2, F(1, 3)), (-9, 4, F(2, 5)), (-11, 1, F(1, 18)),
    )
    for f, n, eta in examples:
        r = f * eta + n
        assert r > 0 and f % 2 == 1 and gcd(f, n) == 1
        t = -f * X / (Y * r)
        u, length = X / r, Y * r * (1 - t * t)
        for omega in OMEGAS:
            e = deform((X, Y * eta, 0, omega), t)
            f_col = deform((0, Y, 0, 0), t)
            c_col = lin((f, e), (n, f_col))
            assert c_col == (0, length, 0, f * omega)
            for shift in (-2, 0, 1):
                c = pow(n, -1, abs(f)) + shift * f
                d = (n * c - 1) // f
                assert c * n - d * f == 1
                a = lin((c, e), (d, f_col))
                gamma = a[1] / length
                assert c - f * gamma == Y / length
                assert lin((-f, a), (c, c_col)) == f_col
                for y in (F(3, 4), F(7, 8), F(1)):
                    g = (0, 0, y, 0)
                    w = lin((1, g), (F(1, 2), f_col))
                    b = lin((1, w), ((f + 1) // 2, a))
                    gg = lin((2, w), (f, a), (-c, c_col))
                    assert gg == (0, 0, 2 * y, 0)
                    vol = X * Y * y * (1 - t * t)
                    assert det(e, f_col, w, Z) == det(a, c_col, g, Z) == vol
                    assert det(b, c_col, gg, Z) == u * length * y == vol
                    for m in (0, f * omega // 1):
                        reduced = lin((1, c_col), (-m, Z))
                        z = Y * omega / length
                        assert lin((1, a), (-gamma, reduced),
                                   (-z - m * gamma, Z)) == (u, 0, 0, 0)
                        h = (gamma + c) / 2
                        assert lin((1, b), (-h, reduced), (-F(1, 2), gg),
                                   (-z / 2 - m * h, Z)) == (u / 2, 0, 0, 0)
                    total += 1
                    skew += (f * omega).denominator > 1
                    below += u / 2 < 1
    assert 0 < skew < total and 0 < below < total
    return total, skew, below


def diagonal():
    total = 0
    for l, j in ((131, 11033), (449, 12275), (6713, 14417)):
        a = pow(l, -1, j)
        b = (1 - a * l) // j
        eta = F(l, j) - X / Y
        for omega in OMEGAS:
            for t in (F(-1, 103), F(0), F(2, 211)):
                e, f = deform((X, Y * eta, 0, omega), t), deform((0, Y, 0, 0), t)
                c1 = lin((a, e), (b, f))
                c2 = lin((-j, e), (l, f))
                assert c1[0] + c1[1] == (1 + t) * Y / j
                assert c1[1] - c1[0] == (1 - t) * (a * (Y * eta - X) + b * Y)
                assert c2[0] + c2[1] == 0 and c2[1] - c2[0] == 2 * j * X * (1 - t)
                assert (c1[3], c2[3]) == (a * omega, -j * omega)
                assert lin((F(j, 2), c1), (F(a, 2), c2)) == lin((F(1, 2), f))
                total += 1
    return total


def differences():
    # A = exp(a d P), B = exp(d U nu), s = n d.
    total = 0
    roots = ((F(1), 10**300), (F(1, 3), 7), (F(5, 4), 2), (F(2), 3))
    for platform in (0, 10**300, 10**300 + 11):
        for a in (F(9, 8), F(3, 2), F(2)):
            def scaled(k):
                return (sum(count * b**k for b, count in roots) - platform) / a**k

            for n in range(1, 19):
                q = scaled(n) - 2 * a * scaled(n + 1) + a**2 * scaled(n + 2)
                assert q == sum(count * (b / a)**n * (b - 1)**2 for b, count in roots)
                assert q >= 0
                total += 1
    return total


def counting():
    # T5. For J atoms use s0/h0 = 2J. Every J+1 atom candidate
    # violates an inequality of degree at most 2J, including collisions.
    grid = (F(1, 3), F(2, 3), F(1), F(3, 2))
    total = collisions = 0
    for j in range(1, 5):
        for right in combinations_with_replacement(grid, j):
            for left in combinations_with_replacement(grid, j + 1):
                zeros = set(right)
                if set(left) <= zeros:
                    extra = next(z for z in grid if left.count(z) > right.count(z))
                    zeros.remove(extra)
                    collisions += 1
                coeff = [F(1)]
                for z in sorted(zeros):
                    for _ in range(2):
                        coeff = [b - z * a for a, b in zip(coeff + [0], [0] + coeff)]
                assert len(coeff) <= 2 * j + 1

                def test(z):
                    return sum(v * z**n for n, v in enumerate(coeff))

                for z in grid:
                    assert test(z) == prod((z - r)**2 for r in zeros)
                assert sum(z**(2*j) * test(z) for z in left) > sum(
                    z**(2*j) * test(z) for z in right)
                total += 1
    return total, collisions


if __name__ == "__main__":
    print("T6 (nodes, skew)", nodes())
    print("T7 (endpoints, skew, X/2 < 1)", endpoints())
    print("diagonal", diagonal())
    print("T4", differences())
    print("T5 (all, same-support subset)", counting())
