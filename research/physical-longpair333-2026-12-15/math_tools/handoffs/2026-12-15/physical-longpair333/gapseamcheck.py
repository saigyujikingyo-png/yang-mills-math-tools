"""Exact algebra and adverse tests for Gapseam.md. No field simulation."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path
import re

checks = Counter()
LAM = 2**18
beta = (F(3, 8), F(1, 2), F(5, 8), F(1), F(7, 4), F(2), F(9, 4), F(3), F(4))


def upper_root(value):
    low = isqrt(value.numerator // value.denominator)
    result = low + int(low**2 < value)
    assert (result - 1)**2 < value <= result**2
    return result


def det(first, second):
    return first[0] * second[1] - first[1] * second[0]


def add(first, n, second):
    return tuple(a + n * b for a, b in zip(first, second))


def ordinary(column):
    u, v = column
    return (u - v) / 2, (u + v) / 2


def bases(X, R):
    r, d = 2 * R, F(1, R)
    y = X * (1 - d * d)
    q = R * X - X // R
    assert X % R == 0 and X * d == X // R and q * d == y
    for shift in (-d, F(0), d):
        a, b = 1 + shift, 1 - shift
        E, G = (a, -b), (X * a, X * b)
        assert det(E, G) == 2 * X * (1 - shift**2)
        U = add(G, -X, E)
        V = add(G, X, E)
        assert U == (0, 2 * b * X) and V == (2 * a * X, 0)
        assert E[1] / U[1] == -E[0] / V[0] == F(-1, 2 * X)
        p, t = ordinary(E), ordinary(G)
        assert det(p, t) == X * (1 - shift * shift)
        assert p == (1, shift) and t == (X * shift, X)
        assert add(t, -X * shift, p) == (0, X * (1 - shift**2))
        checks["slant_cuts"] += 2
    W, Y = (F(1, r), d), (0, y)
    P = add(tuple(-w for w in Y), q, W)
    assert det(P, W) == det(W, Y) == y / r
    assert P == (y / 2, 0) and W[0] / P[0] == F(1, q)
    checks["reread_with_seam"] += 1


def pressure_menu(lam, X, R):
    d, r = F(1, R), 2 * R
    y = X * (1 - d**2)
    M = lam * X * y
    permitted = {F(1, 8), d, 3 * d / 2, 2 * d}
    permitted.update(min(w, 1) for w in beta)
    permitted.update(w / r for w in beta)
    assert min(permitted) >= F(1, 8 * r) and max(permitted) == 1

    def shape(t, h, j, z, expected):
        u = min(t, z)
        H, J, K = h / u, j / u, max(t, z) / u
        assert u in permitted
        assert F(X, 10 * r) <= min(H, J) <= max(H, J) <= 10 * r * X
        assert 1 <= K <= 2 * R**2
        assert lam * H * J / K == expected
        assert K * K / (4000 * R**4) <= F(1, 1000)
        assert lam * (K + K * H + 4 * K * J / H) < F(1, 1000)
        checks["ordinary_shapes"] += 1

    for t, h, j, z in ((F(1), F(X), y, F(1)),
                       (F(1, r), F(X, r), y, F(1)),
                       (F(1, r), F(X, r), y / r, F(1, r))):
        for w in beta:
            shape(t * w, h, j, z, M / w)
            shape(t, h, j, z * w, M / w)
    for w in (F(1), F(3, 2), F(2)):
        shape(w * d, F(X, r), y / 2, F(1), M / (4 * w))


def constants_and_transport(lam, X, R, m):
    d, r = F(1, R), 2 * R
    y = X * (1 - d**2)
    M, M0 = lam * X * y, 2**20 * m
    N, J = ceil(M), ceil(LAM * M)
    assert F(999, 1000) < M / M0 < F(1001, 1000)
    assert 100 * X.bit_length() < M / 1000
    assert 2**17 * lam * X**2 < LAM * M
    assert 12 * lam * X**2 * d**2 < F(1, 1000)
    assert (32 * d)**2 / (1 - (32 * d)**2) <= 2**11 * d**2
    assert 3 * 2**11 * J * d**2 < F(4, 1000)
    assert (M / 5) / (1 + M / (5 * J)) > 1
    eps = lam / (4000 * R**4)
    assert eps >= lam / (2**136 * m**2)
    assert F(101, 100) * 4 * lam / (2**140 * m**2) < eps
    # Example C0=1, using log(2)<1 and log(r)<bit_length(r).
    upper_W = 4 + m + (N + 1) * r.bit_length()
    assert 4 * eps * upper_W < lam / 100
    assert F(99, 100) * M + F(N, 3) - 1 > F(1021, 1000) * M
    checks["parameter_sets"] += 1
    for s, b, c in ((F(X), y, F(1)), (y, F(X, r), F(1, r))):
        K, H = R / c, b / c
        assert 1 <= K <= 2 * R**2 and H > 1 and s > r * R
        upper = s * b * c * (F(102, 100) * lam / K**2 + 4 * lam / H**2) / c**4
        assert upper == F(102, 100) * M / R**2 + 4 * lam * s / (b * c)
        assert upper < F(1, 2**30)
        rho = (s - R) / (s / r - R)
        assert 1 <= rho / r <= 1 + F(4 * r * R, X)
        for P in (F(0), upper / 3, upper):
            for fraction in (F(1, 8), F(1, 2), F(1), F(7, 2), F(10)):
                ell = -fraction * M
                lo = P / r**2 - rho * (P - ell) / r
                hi = P / r**2 - (P - ell) / (rho * r)
                assert -11 * M <= ell - F(1, 1000) <= lo <= hi <= -M / (32 * r**2)
                checks["transport_windows"] += 1


def character_checks():
    for q in range(2, 35):
        for k in range(-2 * q, 2 * q + 1):
            for lift in (-2, 0, 3):
                target = k + lift * q
                assert F(target, q) - F(k, q) == lift
                checks["frequency_residues"] += 1
            for power in range(2, 7):
                if (power * k - k) % q:
                    checks["wrong_power_changes_row"] += 1
    # With q=2 and k=1, the correct second moment stays entirely in the odd row.
    for z in (F(2, 3), F(3, 4), F(11, 8)):
        no_seam = z**2
        once, twice = -z**2, z**2
        assert (no_seam - once) / 2 == z**2 and (no_seam - twice) / 2 == 0
        checks["odd_alias_counterexamples"] += 1


def tangent_checks():
    for J in (8, 16, 24, 32):
        for a in (F(3, 4), F(4, 5), F(7, 8)):
            cutoff = F(1, 2)
            assert J * (1 - cutoff / a) > 1

            def clipped(z):
                return z**J if z >= cutoff else F(0)

            def tangent(z):
                return a**J * (1 + J * (z - a) / a)

            for j in range(81):
                v = F(j, 80)
                assert clipped(v) >= tangent(v)
                checks["cut_tangents"] += 1
            # Rotate one high and one low direction by a rational orthogonal matrix.
            for n in range(16, 65):
                d = F(1, n)
                c, s = (1 - d**2) / (1 + d**2), 2 * d / (1 + d**2)
                assert c**2 + s**2 == 1
                targets = []
                projected, linear = [], []
                for sign in (-1, 1):
                    u, v = a + sign * d / 2 - d**2, F(1, 4)
                    targets.append(clipped(u) + clipped(v))
                    projected.append(c**2 * clipped(u) + s**2 * clipped(v))
                    linear.append(c**2 * tangent(u) + s**2 * tangent(v))
                assert sum(targets) >= sum(projected) >= sum(linear)
                assert sum(linear) / 2 >= a**J * (1 - 5 * J * d**2 / a)
                assert 10**80 * clipped(F(1, 3)) == 0
                assert 10**80 * F(1, 3)**J > 10**55
                checks["rotated_target_pair"] += 1


def document():
    path = Path(__file__).with_name("Gapseam.md")
    doc = path.read_text(encoding="utf-8")
    assert [int(i) for i in re.findall(r"\\tag\{(\d+)\}", doc)] == list(range(1, 15))
    for left, right in ((r"\(", r"\)"), (r"\[", r"\]")):
        assert doc.count(left) == doc.count(right)
    for link in re.findall(r"\]\(([^)]+)\)", doc):
        assert (path.parent / link.split("#")[0]).is_file(), link
        checks["local_links"] += 1


def main():
    assert (F(4, 3) - F(3, 4)) / 8 == F(7, 96) > F(1, 16)
    assert F(4, 3)**2 < 2 and 6 * 2**14 < 2**17
    for X in range(6, 40):
        for R in range(2, 10):
            bases(X * R, R)
    for m in (256, 288, 320, 384, 448, 512, 640, 768):
        for n in range(8, 16):
            lam = F(n, 8 * 2**m)
            M0 = 2**20 * m
            R = upper_root(F(2**40 * M0))
            X = R * upper_root(M0 / (lam * R**2))
            bases(X, R)
            pressure_menu(lam, X, R)
            constants_and_transport(lam, X, R, m)
    character_checks()
    tangent_checks()
    document()
    print("OK", dict(checks))


if __name__ == "__main__":
    main()
