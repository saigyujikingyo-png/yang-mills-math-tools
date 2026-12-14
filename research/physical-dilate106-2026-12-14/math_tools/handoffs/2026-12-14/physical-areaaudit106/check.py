"""Finite arithmetic controls for the independent area audit. Standard library."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, prod


def pressure_and_slopes():
    zeta = sum(Q(1, x * x) for x in (4, 8, 32))
    assert zeta == Q(81, 1024)
    assert zeta / (1 - zeta) == Q(81, 943)
    assert 1 - Q(4, 8) ** 2 - Q(4, 32) ** 2 == Q(47, 64)
    assert 16 * 3 * Q(1, 4) == 12 < 16
    # u=exp(8 gamma_n), v=exp(8 gamma_{n+1}/16).
    for u, v, h, k in product((Q(3, 7), Q(1), Q(11, 8)), repeat=4):
        d24 = h * u**3 - k * v**3
        d32 = h * u**4 - k * v**4
        assert d32 - v * d24 == h * u**3 * (u - v)
    for j in range(21):
        r = Q(1, 16)
        # Infinite sum of (1+k) r**k has the indicated exact remainder.
        tail = r ** (j + 1) * ((j + 2) - (j + 1) * r) / (1 - r) ** 2
        assert sum((k + 1) * r**k for k in range(j + 1)) + tail == Q(256, 225)
    print("pressure and slope factors", zeta, zeta / (1 - zeta), Q(256, 225))


def divided_differences():
    count = 0
    for times in combinations([Q(j, 7) for j in range(1, 13)], 4):
        weights = [1 / prod(t - s for s in times if s != t) for t in times]
        for k in range(4):
            assert sum(c * t**k for c, t in zip(weights, times)) == int(k == 3)
        count += 1
    # Fixed compact windows can agree after a shift of every positive index.
    for width in range(1, 20):
        raw = {Q(2) ** j for j in range(-width, width + 1)}
        shifted = {2 * Q(2) ** j for j in range(-width - 1, width)}
        assert raw == shifted
        assert all(2 * x != x for x in raw)
    for k in range(1, 13):
        assert Q(2**k, 2) * (2**k) ** 3 == Q(16**k, 2)
    print("four-node tests", count, "window shifts and dyadic time factors OK")


def seam():
    changes = 0
    for r in range(2, 97):
        for a in range(1, r):
            if gcd(r, a) != 1:
                continue
            b = pow(a, -1, r)
            assert pow(b, -1, r) == a
            # In units of x and t, old columns are (1,a/r),(0,1).
            # New columns (b,1/r),(r,0) exchange the two axes.
            n = (1 - a * b) // r
            assert (b, b * Q(a, r) + n) == (b, Q(1, r))
            assert (r, r * Q(a, r) - a) == (r, 0)
            assert b * (-a) - r * n == -1
            changes += 1
    for r in range(3, 500, 2):
        b = (r + 1) // 2
        assert pow(2, -1, r) == b
        assert Q(b, r) == Q(1, 2) + Q(1, 2 * r)
        for m in range(-24, 25):
            # Complete turns drop out before the angular second-moment bound.
            assert (Q(m * b, r) - Q(m, 2) - Q(m, 2 * r)).denominator == 1
            assert Q(m * b, r) - Q(m, 2) == Q(m, 2 * r)
            cos_quarter = (1, 0, -1, 0)[m % 4]
            assert 1 - cos_quarter >= m % 2
    print("primitive seam basis changes", changes, "odd denominator and quarter shifts OK")


def long_axis():
    # In (I), m/2^22 is exactly twice the initial trace bound.
    for h in (1, 3, 11, 157):
        assert 2**23 * h == 2 * 2**22 * h
        assert 2**17 * h**3 == 2 * 65536 * h**3
    # (J) with arbitrary finite strings of failed steps followed by success.
    for factors in product((Q(17, 8), Q(3), Q(6)), repeat=6):
        s, p = Q(2), Q(1)
        for gain in (*factors, Q(2)):
            eta = 1 / (4 * p)
            assert eta * p == Q(1, 4)
            assert s - eta >= Q(3, 2)
            if gain <= 2:
                break
            p *= gain
            s -= eta
    # Every term in the three half-period moves has the same four-volume.
    for s, T in product((Q(3, 2), Q(13, 8), Q(2)), (16, 32, 128)):
        for j in range(3):
            U = Q(T, 2**j)
            y, z = (2 * s if j else s), (2 * s if j == 2 else s)
            assert U * s * y * z == T * s**3 == U / 2 * (2 * s) * y * z
            assert U >= s and 2 * U - 1 <= 2 * T
            assert U * y * z <= 16 * T and s * y * z <= 32
        assert Q(T, 8) * (2 * s) ** 3 * Q(3, 4) == Q(3, 4) * T * s**3
    print("linear threshold, 729 pressure paths and long-axis geometry OK")


def positive_polynomial():
    # A near-top cluster of h roots and h roots below the cutoff 1/(2h).
    # Use rational bases; the interval alpha-beta >= h^-9/4 is explicit.
    for h in (2, 4, 6, 8):
        alpha = 1 + Q(1, h**9)
        beta = [alpha - Q(1 + j % 3, 4 * h**9) for j in range(h)]
        beta += [Q(1, 2 * h), Q(1, 2 * h + 1)] + [Q(1, 4 * h)] * (h - 1)
        retained = [x for x in beta if x >= Q(1, 2 * h)]
        assert min(alpha - x for x in retained) >= Q(1, 4 * h**9)
        coefficients = [Q(1)]
        bound = Q(1)
        for x in retained:
            for _ in range(2):
                tmp = [Q(0)] * (len(coefficients) + 1)
                for j, c in enumerate(coefficients):
                    tmp[j] -= x * c / (alpha - x)
                    tmp[j + 1] += c / (alpha - x)
                coefficients = tmp
            bound *= ((1 + x) / (alpha - x)) ** 2
        R = 16 + 32 * h
        coefficients = [c / alpha**R for c in coefficients]
        assert sum(abs(c) for c in coefficients) <= bound
        assert bound * Q(1, 2 * h) ** (R - 1) * sum(beta) < Q(1, 2)

        def evaluate(z):
            return z**R * sum(c * z**j for j, c in enumerate(coefficients))

        assert evaluate(alpha) == 1
        assert all(evaluate(x) == 0 for x in retained)
        assert all(evaluate(x) >= 0 for x in beta)
        left = [alpha, Q(1), Q(1, 3)]
        raw = sum(map(evaluate, left)) - sum(map(evaluate, beta))
        differences = [sum(x**t for x in left) - sum(x**t for x in beta)
                       for t in range(R, R + len(coefficients))]
        assert raw == sum(c * v for c, v in zip(coefficients, differences))
        assert raw >= Q(1, 2) and max(map(abs, differences)) * bound >= raw
    print("rational clustered spectra: exact zeros, coefficient and tail bounds OK")


def photon_contrast():
    # Drop the common positive xYZ/pi**2. These sums are only finite controls.
    pairs = 0
    for x, y, z, q in product((1, 2), (2, 3), (1, 5), (2, 3, 8)):
        total = Q(0)
        for i, j, k in product(range(-3, 4), repeat=3):
            if not (i or j or k):
                continue
            p = (x * i) ** 2 + (y * j) ** 2 + (z * k) ** 2
            v = (q * x * i) ** 2 + (y * j) ** 2 + (z * k) ** 2
            term = Q(1, p**2) - Q(1, v**2)
            assert term >= 0 and (term > 0) == (i != 0)
            total += term
            pairs += 1
        assert total >= 2 * (Q(1, x**4) - Q(1, (q * x) ** 4)) > 0
    # d^2 (exp(a*t)/t) = exp(a*t)/t^3 * [(a*t-1)^2+1].
    for s in range(-20, 21):
        assert s * s - 2 * s + 2 == (s - 1) ** 2 + 1 > 0
    print("photon reciprocal-length terms", pairs, "large-time sign factor OK")


if __name__ == "__main__":
    pressure_and_slopes()
    divided_differences()
    seam()
    long_axis()
    positive_polynomial()
    photon_contrast()
