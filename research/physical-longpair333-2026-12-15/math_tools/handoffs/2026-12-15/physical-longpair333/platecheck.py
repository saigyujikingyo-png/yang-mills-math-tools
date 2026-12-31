"""Exact finite checks for Rebound.md. No lattice or infinite-spectrum simulation."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path
import re

checks = Counter()


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def diagonal(a):
    return (a[0] + a[1], a[1] - a[0])


def ordinary(a):
    return (F(a[0] - a[1], 2), F(a[0] + a[1], 2))


def shear(a, d):
    u, v = diagonal(a)
    return ordinary(((1 + d) * u, (1 - d) * v))


def subtract(a, n, b):
    return tuple(x - n * y for x, y in zip(a, b))


def lattice_test(x, R):
    assert x % R == 0
    d = F(1, R)
    r = R * R
    y, q = x * (1 - d * d), R * x - x // R
    assert 0 < q and q * d == y
    a, b = diagonal((1, 0)), diagonal((0, x))
    assert subtract(b, x, a) == (0, 2 * x)
    assert subtract(((1 + d) * b[0], b[1]), -x,
                    ((1 + d) * a[0], a[1])) == (2 * (1 + d) * x, 0)
    A, B = shear((1, 0), d), shear((0, x), d)
    assert A == (1, d) and B == (x * d, x)
    assert subtract(B, x // R, A) == (0, y)
    assert determinant(A, B) == y
    diagonal_periods = diagonal(A), diagonal(B)
    assert determinant(*diagonal_periods) == 2 * y
    W, Fcol = (F(1, r), d), (0, y)
    spatial = tuple(q * u - v for u, v in zip(W, Fcol))
    assert spatial == (F(q, r), 0)
    assert determinant(spatial, W) == determinant(W, Fcol) == y / r
    assert W[0] / spatial[0] == F(1, q)
    checks["integer_bases"] += 1


beta = {F(3, 8), F(1, 2), F(5, 8), F(1), F(7, 4), F(2), F(9, 4), F(3), F(4)}


def menu_test(lam, x, R):
    r, d = R * R, F(1, R)
    y = x * (1 - d * d)
    M = lam * x * y
    menu = {F(1, 8), d, 3 * d / 2, 2 * d}
    menu.update(min(b, 1) for b in beta)
    menu.update(b / r for b in beta)
    assert min(menu) >= F(1, 8 * r) and max(menu) == 1
    assert y / r > R

    def verify_shape(t, a, b, z, target):
        u = min(t, z)
        K, H, J = max(t, z) / u, a / u, b / u
        assert u in menu
        assert 1 <= K <= R ** 3
        assert F(x, 10 * r) <= min(H, J) <= max(H, J) <= 10 * r * x
        assert lam * H * J / K == target
        assert F(101, 100) + (K * K - 1) / (1000 * R ** 6) <= F(102, 100)
        # These terms are o(1) in (7), with constants apart.
        assert lam * (K + K * H + 4 * K * J / H) < F(1, 100)
        checks["shapes"] += 1

    A = (F(1), F(x), y, F(1))
    C = tuple(s / r for s in A)
    B = (F(1, r), F(x, r), y, F(1))
    assert (B[0], B[1], B[2] / r, B[3] / r) == C
    for t, a, b, z in (A, B, C):
        for w in sorted(beta):
            verify_shape(t * w, a, b, z, M / w)
            verify_shape(t, a, b, z * w, M / w)
    for w in (F(1), F(3, 2), F(2)):
        verify_shape(d * w, F(x, r), y / R, F(1), M / (w * r))
    return B


def transport_test(lam, x, R, B):
    r, y = R ** 2, B[2]
    M = lam * x * y
    for s, b, c in ((F(x), y, F(1)), (y, B[1], B[0])):
        K, H = R / c, b / c
        assert 1 <= K <= R ** 3 and H > 1
        upper = s * b * c * (F(102, 100) * lam / K ** 2 + 4 * lam / H ** 2) / c ** 4
        assert upper == F(102, 100) * M / R ** 2 + 4 * lam * s / (b * c)
        assert upper < F(1, 1000)
        rho = (s - R) / (s / r - R)
        assert 1 <= rho / r <= 1 + F(4 * r * R, x)
        for f in (F(0), F(1, 3), F(1)):
            P = f * upper
            for j in (F(1, 8), F(1, 2), F(1), F(7, 2), F(10)):
                ell = -j * M
                lo = P / r ** 2 - rho * (P - ell) / r
                hi = P / r ** 2 - (P - ell) / (rho * r)
                assert lo <= hi <= -M / (32 * r ** 2)
                assert lo >= ell - 2 * P - 4 * (-ell) * r * R / x
                if R >= 256 ** 4:
                    assert lo >= ell - F(1, 1000)
                    checks["small_loss_examples"] += 1
                elif ell - lo >= F(1, 1000):
                    checks["pre_asymptotic_losses"] += 1
                assert lo >= -11 * M
                checks["root_windows"] += 1
    N = ceil(M)
    # log(3/2) >= 1/3 by integrating 1/x on [1,3/2], log(2)<1.
    assert F(99, 100) * M + F(N, 3) - 1 > F(103, 100) * M
    assert M / R < F(1, 1000)
    checks["iteration"] += 1


def finite_parameters(m, n):
    R = m ** 4
    lam = F(n, 8 * (1 << m))
    assert F(1, 1 << m) <= lam < F(2, 1 << m)
    target = F(m * m, R * R) / lam
    units = isqrt(target.numerator // target.denominator)
    if units * units < target:
        units += 1
    assert (units - 1) ** 2 < target <= units ** 2
    return lam, units * R, R


def constants_test():
    a = F(102, 100)
    # Includes fixed slack for o(M) once M is large.
    assert a / F(7, 4) < F(59, 100)
    assert a / F(3, 8) < F(29, 10)
    assert a / 2 < F(55, 100)
    assert F(60, 100) + F(1, 8) < F(75, 100)
    assert F(55, 100) + F(1, 8) < F(8, 10)
    assert F(29, 10) - 5 < 0
    assert F(1, 4) + F(303, 100) < 4
    assert F(2, 100) * 400 / 4 >= 2
    assert F(101, 100) + F(1, 1000) < a
    checks["constant_checks"] += 9


def document_test():
    path = Path(__file__).with_name("Rebound.md")
    doc = path.read_text(encoding="utf-8")
    assert [int(i) for i in re.findall(r"\\tag\{(\d+)\}", doc)] == list(range(1, 23))
    for left, right in (("\\(", "\\)"), ("\\[", "\\]")):
        assert doc.count(left) == doc.count(right)
    for link in re.findall(r"\]\(([^)]+)\)", doc):
        assert (path.parent / link.split("#")[0]).is_file(), link
        checks["local_links"] += 1


def main():
    for R in range(2, 35):
        for k in range(1, 60):
            lattice_test(R * k, R)
    for m in (192, 224, 256, 288, 320, 384, 448, 512, 640):
        for n in range(8, 16):
            lam, x, R = finite_parameters(m, n)
            lattice_test(x, R)
            B = menu_test(lam, x, R)
            transport_test(lam, x, R, B)
    constants_test()
    document_test()
    print("OK", dict(checks))


if __name__ == "__main__":
    main()

