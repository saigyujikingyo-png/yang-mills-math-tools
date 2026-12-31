"""Exact finite arithmetic checks for Subarc.md. No outside data or writes."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd
from pathlib import Path
import re


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def coeff(k, a):
    return tuple(k * x for x in a)


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(r, c, strict=True))
                       for c in zip(*b, strict=True)) for r in a)


def diag(a, b):
    return ((a, 0), (0, b))


def hyper(a):
    return ((1, a), (a, 1))


def mark_transport(count):
    # G4 transposed, in the two physical rows.  The third row stays fixed.
    lower = mm(hyper(-F(1, 4)), mm(diag(F(1, 2), 1),
               mm(hyper(F(1, 2)), diag(F(8, 3), F(16, 15)))))
    assert lower == ((1, 0), (1, 1))
    for d, a, c in product((1, 2), range(1, 18), range(1, 7)):
        S = F(a, c)
        B = mm(diag(S, 1), mm(lower if d == 2 else diag(1, 1), diag(1, d)))
        assert B == ((S, 0), (d - 1, d))
        assert mm(B, ((d,), (1 - d,))) == ((d * S,), (0,))
        for m, n in product(range(-2, 3), repeat=2):
            k = d * m - (d - 1) * n
            for Q in (7, 11, 77):
                assert (d * (m % Q) + (1 - d) * (n % Q)) % Q == k % Q
            count["mark"] += 1


def data(j, delta, r, Y):
    q, w = j + 2 * delta, r + delta
    U, V = Y / (q - 2 * w), 2 * Y * q / (q + 2 * w)
    t, s = Y / q, Y * q / (q**2 - 4 * w**2)
    A = ((U + V / (2 * q)) / 2, (U - V / (2 * q)) / 2)
    base = (-V / 2, V / 2)
    C = coeff(F(1, 2), add(base, coeff(j, A)))
    theta = A[1] / Y
    assert A == (s, 2 * s * w / q)
    assert 2 * det(A, base) == U * V == 2 * Y * s
    assert det(A, C) == Y * s / 2
    assert add(base, coeff(j - 2 * r, A)) == (0, Y)
    assert add(C, coeff(-r, A)) == (0, Y / 2)
    assert theta == 2 * w / (q**2 - 4 * w**2)
    assert s - t == t * 4 * w**2 / (q**2 - 4 * w**2)
    assert theta == F(2, 1) / q**2 * (w + 4 * w**3 / (q**2 - 4 * w**2))
    # w=0 uses the same q and j, not the actual sample r+delta.
    warm = coeff(F(1, 2), add((-Y, Y), (j * t, 0)))
    assert warm == (-delta * t, Y / 2)
    # Change from the x-time spatial periods to (Y/2,1),(0,2).
    old = ((Y, Y / 2), (0, 1))
    new = mm(old, ((0, -1), (1, 2)))
    assert new == ((Y / 2, 0), (1, 2))
    assert det(*new) == det(*old)
    return q - 2 * w, q + 2 * w, theta, s


def sample(count):
    for j in range(10, 60):
        Y = F(j) - F(1, 3)
        assert ceil(Y) == j
        for r in range(-(j // 6), j // 6 + 1):
            for h in range(7):
                delta, extra = F(h, 7), F(1, 7)
                lo, hi, theta, s = data(j, delta, r, Y)
                lp, hp, theta_p, sp = data(j, delta + extra, r, Y)
                assert lo == lp and hp - hi == 4 * extra
                assert (theta_p - theta) / extra == 2 / (hp * hi)
                assert (sp - s) / extra == -2 * Y / (hp * hi)
                count["geometry"] += 1


def odd_trace(count):
    # Formal positive weights at y=1, with one insertion even at power l.
    h = 10**500
    for j, power, sign in product(range(1, 13), range(1, 9), (-1, 1)):
        total, shifted, projected = F(h), F(h), F(0)
        for m, n in product(range(-5, 6), range(-2, 3)):
            weight = F((m + 7) * (n + 4), 64) ** power
            odd = (m * j + n) % 2
            total += weight
            shifted += (1 - 2 * odd) * weight
            projected += odd * weight
        assert total - shifted == 2 * projected >= 0
        # Check the subtraction in (9) for signed zero-frequency residues.
        B = F(sign * j, 83)
        A0 = h + B
        nonzero = total - A0
        assert 2 * projected - B == nonzero - (shifted - h)
        count["projection"] += 1


def scales(count):
    for p, slope, mult, denom in product(range(1, 6), range(1, 6), range(2, 21),
                                         (5, 17, 89)):
        lam = F(1, 16**p)
        N = F(mult * 16**p) + F(1, denom)
        Y = slope**2 * N
        n = int(lam * N)
        H = F(1, 8**p * slope)
        assert H**2 == F(1, 64**p) * N / Y
        assert lam * N / 2 <= n <= lam * N
        assert n / (H * Y) <= F(1, 2**p)
        zeta = F(1, 32)
        L = zeta * n * Y / H
        assert min(L**2 / Y**3, N) >= zeta**2 * N / (4 * 4**p)
        count["tail"] += 1


def farey(count):
    alpha = F(4, 5)
    for Y in (64, 80, 121, 180, 259, 370):
        Q = int(alpha * Y)
        grid = sorted(F(p, q) for q in range(1, Q + 1) for p in range(q + 1)
                      if gcd(p, q) == 1)
        for left, right in zip(grid, grid[1:]):
            q, other = sorted((left.denominator, right.denominator))
            gap = Y * (right - left)
            assert q + other > Q
            assert gap == F(Y, q * other) >= F(Y, Q**2)
            assert gap <= 2 / (alpha * q)
            if q <= Q // 3:
                assert gap <= F(Y, q * (Q - q)) <= 1 / (alpha * q) + F(6, Y)
            count["farey"] += 1


def links(count):
    folder = Path(__file__).resolve().parent
    md = (folder / "Subarc.md").read_text(encoding="utf-8")
    for ref in re.findall(r"\]\(([^)]*)\)", md):
        assert "://" not in ref
        assert (folder / ref.split("#", 1)[0]).is_file(), ref
        count["links"] += 1


def main():
    counts = Counter()
    for check in (mark_transport, sample, odd_trace, scales, farey, links):
        check(counts)
    print("PASS", dict(counts), "total", sum(counts.values()))


if __name__ == "__main__":
    main()
