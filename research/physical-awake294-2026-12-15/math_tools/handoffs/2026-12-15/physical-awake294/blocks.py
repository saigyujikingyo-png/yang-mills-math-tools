"""Exact finite checks for the block interpolation. No dependencies or file writes."""

from fractions import Fraction as F
from itertools import product
from math import factorial, prod


def green():
    partial = sum(
        F(factorial(2 * k), 6 ** (2 * k) *
          (factorial(a) * factorial(b) * factorial(k - a - b)) ** 2)
        for k in range(17) for a in range(k + 1) for b in range(k - a + 1)
    )
    assert partial < F(141, 100)
    # For k >= 17 the integral of exp(-2k(1-cos)/3), times sqrt(k),
    # is bounded by sqrt(3*pi/32) + sqrt(k)/2 * exp(-2k/3).
    assert 3 * F(22, 7) / 32 < F(11, 20) ** 2
    assert 12 * 5 * F(3, 34) ** 4 < F(1, 100)
    assert F(11, 20) + F(1, 100) < F(9, 16)
    upper = (partial + F(9, 16) ** 3) / 6
    assert upper < F(4, 15)
    assert 6 * F(5, 6) ** 2 + 30 * F(1, 6) ** 2 == 5
    print("6g through k=16 =", partial, "g upper =", upper, "< 4/15")


def theta():
    axes = tuple(tuple(2 * s * (i == j) for i in range(4))
                 for j in range(4) for s in (-1, 1))
    nodes = axes + tuple(product((-1, 1), repeat=4))
    n = len(nodes)
    # Doubled quaternion nodes, uniform cubature on S^3 through degree 5.
    for powers in product(range(6), repeat=4):
        degree = sum(powers)
        if degree > 5:
            continue
        empirical = F(sum(prod(x ** p for x, p in zip(row, powers))
                          for row in nodes), n * 2 ** degree)
        haar = 0 if any(p % 2 for p in powers) else F(
            prod(prod(range(1, p, 2)) for p in powers),
            prod(range(4, 4 + degree, 2)))
        assert empirical == haar

    # Each entry equals 2 Z_i for the pair of paths, 4 Re(X Y^-1).
    values = [[sum(a * b for a, b in zip(x, y)) for x in nodes] for y in nodes]
    gram = [[0] * 3 for _ in range(3)]
    triple = third = square = 0
    for j, k in product(range(n), repeat=2):
        conditional = 0
        for i in range(n):
            a, b, c = values[i][j], values[i][k], values[j][k]
            conditional += a * b
            triple += a * b * c
            third += (a + b) ** 3
            square += (a + b) ** 2 * c
            for r, u in enumerate((a, b, c)):
                for s, v in enumerate((a, b, c)):
                    gram[r][s] += u * v
        assert conditional == n * values[j][k]
    assert gram == [[4 * n ** 3 * (i == j) for j in range(3)] for i in range(3)]
    assert third == 0 and F(triple, 8 * n ** 3) == F(1, 2)
    assert F(square, 8 * n ** 3) == 1
    # At z^14, -log(1 + z^4 (a+b) + z^6 c) has coefficient -(a+b)^2 c.
    assert F(-square, n ** 3) == -8
    print("Haar triples =", n ** 3, "E Z1 Z2 Z6 = 1/2, reverse z^14 = -8")


def odds():
    # Two records. Only the first edge density varies with s. Derivatives
    # use the exact rational conditional laws and the marginal odds transform.
    for d, h in product((F(1, 10**40), F(1), F(10**40)),
                        (F(1, 4), F(1, 64), F(1, 2**20))):
        mean = derivative = removed = 0
        for x in (-1, 1):
            likelihood = (1 + h * x / 2) / 3 + (1 - h * x) * F(2, 3)
            slope = h * x / 3
            mean += d * likelihood / (1 + d * likelihood)
            derivative += d * slope / (1 + d * likelihood) ** 2
            removed += d * slope / (1 + d) ** 2
        assert removed == 0 and 0 < derivative / mean <= h ** 2
    print("Exact odds derivative checks = 9")


if __name__ == "__main__":
    green()
    theta()
    odds()
