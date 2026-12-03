"""Finite checks accompanying seed5-proof.md. Python standard library only."""

from fractions import Fraction
from itertools import product
from math import exp, fsum, log, log2, pi, sqrt


def times(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def twist_trace(a, perm=None):
    if perm is None:
        return sum(row[i] for i, row in enumerate(a))
    return sum(row[perm[i]] for i, row in enumerate(a))


def rot(s, j, n):
    return ((s << j) | (s >> (n - j))) & ((1 << n) - 1)


def equal(u, v, n):
    return n - (u ^ v).bit_count()


def row_transfer(n):
    states = range(1 << n)
    return [[1 << (equal(u, rot(u, 1, n), n) + equal(u, v, n))
             for v in states] for u in states]


def bits_for_transfer():
    # Two-dimensional test. Transverse row weights disappear in this dimension.
    n = 4
    states = range(1 << n)
    k = [[1 << (equal(u, v, n) + equal(rot(u, 1, n), v, n))
          for v in states] for u in states]
    j = [rot(u, n // 2, n) for u in states]
    assert all(j[j[i]] == i for i in states)
    a = times(k, list(zip(*k)))
    assert all(a[j[i]][j[l]] == a[i][l] for i in states for l in states)
    h = times(a, a)
    z_diamond = twist_trace(h)
    z_cube = twist_trace(h, j)
    z_cover = twist_trace(times(h, h))
    t = row_transfer(n)
    p = t
    z = {1: twist_trace(p)}
    for m in range(2, 2 * n + 1):
        p = times(p, t)
        z[m] = twist_trace(p)
    assert z_cube == z[n] < z_diamond
    assert z_cover <= z_cube**2 < z_diamond**2
    # Independent ordinary-axis computation on a 2 x 8 torus with spatial shifts.
    u = row_transfer(2 * n)
    shifts = []
    for step in (0, n // 2, n):
        b = [rot(s, step, 2 * n) for s in range(1 << (2 * n))]
        shifts.append(sum(x * u[v][b[s]]
                          for s, row in enumerate(u) for v, x in enumerate(row)))
    assert shifts[1] == z_diamond
    assert 2 * z_diamond <= shifts[0] + shifts[2] and shifts[2] <= z_cube
    print("n=4, 2D.  Z, Z_diamond, Z_cover =", z_cube, z_diamond, z_cover)
    print("2 x 8, shifts 0,2,4 =", *shifts)
    print("one-copy log2 fee =", f"{log2(z_diamond / z_cube):.9f}")

    # Integer direct sum. Here b is solely a target exponent for a small test.
    b = 5
    lo, hi = 0, 1
    def qualifies(r):
        return z_diamond**r >= (z_cube**r << (4 * b))
    while not qualifies(hi):
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if qualifies(mid):
            hi = mid
        else:
            lo = mid
    r = hi
    m = z_cube**r << b
    zs = {l: m + v**r for l, v in z.items()}
    j_short = 2
    defect = 1 - Fraction(zs[(n + j_short) // 2]**2, zs[n] * zs[j_short])
    assert 0 <= defect <= Fraction(2, 1 << b)
    fee = Fraction(m + z_diamond**r, zs[n])
    assert fee >= 1 << (3 * b - 1)
    x = Fraction(zs[j_short] * zs[2 * n - j_short], zs[n]**2)
    assert x >= 1 << (r * (n - j_short) * n - b - 2)
    print("b, copies, bits(M) =", b, r, m.bit_length())
    print(f"D={float(defect):.10f}, log2 fee={log2(float(fee)):.8f}, "
          f"log2 X={log2(x.numerator)-log2(x.denominator):.4f}")


def scalar_check():
    # These algebraic values follow by orthogonal decomposition in four dimensions.
    coeff = 3 / sqrt(2) - 2
    def area_sum(*side):
        return fsum(prod(other for j, other in enumerate(side) if i != j)
                    for i in range(len(side)))
    def prod(seq):
        p = 1.0
        for a in seq:
            p *= a
        return p
    cube = area_sum(1, 1, 1, 1)
    diamond = area_sum(1 / sqrt(2), sqrt(2), 1, 1)
    rect = (4 * area_sum(0.25, 2, 1, 1) + area_sum(3, 1, 1, 1)
            - 5 * cube) / 6
    assert abs(diamond - cube - coeff) < 2e-14
    assert abs(rect - 0.5) < 2e-14
    for a in (1 / 1000000, 1 / 100, 0.2, 1):
        assert abs(area_sum(a, 1, 1, 1) + area_sum(2 - a, 1, 1, 1)
                   - 2 * cube) < 2e-14
    print(f"abstract log Z, log(Z_diamond/Z), log W per unit M = "
          f"{cube:g}, {coeff:.10f}, {rect:g}")

    # Gaussian sums only illustrate the proof. The direct-sum checks above use integers.
    def g(a):
        return fsum(exp(-pi * (k / a)**2) for k in range(-18, 19))
    def theta(a, b):
        # H=Z^3, shear b along its first coordinate, reciprocal-lattice formula.
        return g(1)**2 * fsum(exp(-pi * (k*k + ((j - k*b) / a)**2))
                                for k, j in product(range(-18, 19), repeat=2))
    pairs = ((0.01, 0.0), (0.01, 0.5), (0.32, 0.25), (0.48, 0.0))
    diag = [theta(2 * a, 0) for a, _ in pairs]
    margins = [(diag[i] + diag[j]) / 2 - theta(s + t, u - v)
               for i, (s, u) in enumerate(pairs) for j, (t, v) in enumerate(pairs) if j < i]
    delta = min(margins)
    assert delta > 0
    alpha = log(2 * len(pairs)) / delta
    assert (len(pairs) - 1) * exp(-alpha * delta) < 1
    print(f"fixed shifted Gram, min theta margin={delta:.10f}, A={alpha:.8f}")
    for a in (0.1, 0.01, 0.001):
        x = alpha * (g(a) + g(2 - a) - 2*g(1)) * g(1)**3
        print(f"t/N={a:g}, log X contribution of A*Theta={x:.6f}")


if __name__ == "__main__":
    bits_for_transfer()
    scalar_check()
