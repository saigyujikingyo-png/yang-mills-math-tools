"""Exact polynomial certificates and independent late-time/ray checks."""

from fractions import Fraction
from math import atan, comb, exp, expm1, factorial, ldexp, pi, sin, sqrt


def add(left, right, weight=1):
    result = [0] * max(len(left), len(right))
    for j, value in enumerate(left):
        result[j] += value
    for j, value in enumerate(right):
        result[j] += weight * value
    while result and result[-1] == 0:
        result.pop()
    return result


def mul(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for j, x in enumerate(left):
        for k, y in enumerate(right):
            result[j + k] += x * y
    return result


def certificate(degree, shift, lower):
    factors = [
        [comb(degree, j) * s ** (degree - j) for j in range(degree + 1)]
        for s in range(6)
    ]
    quotients = []
    for excluded in range(6):
        product = [1]
        for j, factor in enumerate(factors):
            if j != excluded:
                product = mul(product, factor)
        quotients.append(product)

    def difference(offset, order):
        result = []
        for j in range(order + 1):
            result = add(result, quotients[offset + j], (-1) ** j * comb(order, j))
        return result

    entries = []
    for s in range(3):
        loss = mul([shift * lower.denominator, lower.denominator], difference(s, 3))
        entries.append(add(loss, difference(s, 2), -lower.numerator))
    determinant = add(mul(entries[0], entries[2]), mul(entries[1], entries[1]), -1)
    for polynomial in (entries[0], determinant):
        assert polynomial and all(coefficient >= 0 for coefficient in polynomial)
        assert any(coefficient > 0 for coefficient in polynomial)
    return [(len(p) - 1, sum(x > 0 for x in p)) for p in (entries[0], determinant)]


def minimum_matrix(entries_d, entries_n):
    a, b, c = entries_d
    x, y, z = entries_n
    leading = a * c - b * b
    linear = a * z + c * x - 2 * b * y
    constant = x * z - y * y
    assert leading > 0 and constant > 0 and linear > 0
    # Use the stable root and convert only dimensionless ratios to float.
    return 2 * float(constant / linear) / (
        1 + sqrt(float(1 - 4 * leading * constant / linear**2))
    )


def baseline(degree, T):
    def entry(offset, order):
        return sum(
            Fraction((-1) ** j * comb(order, j), (T + offset + j) ** degree)
            for j in range(order + 1)
        )

    return minimum_matrix([entry(j, 2) for j in range(3)], [entry(j, 3) for j in range(3)])


def laguerre_moments(alpha):
    d = [Fraction(factorial(alpha + 2 + j)) for j in range(3)]
    n = [Fraction(factorial(alpha + 3 + j)) for j in range(3)]
    return minimum_matrix(d, n)


def dyadic_remaining(degree, T):
    def entries(total):
        return [
            sum(Fraction((-1)**j * comb(2, j), (total + s + j)**degree) for j in range(3))
            for s in range(3)
        ]

    d, far = entries(T), entries(2 * T)
    # Reconstruct the largest root from the product and the smaller root.
    return float((far[0] * far[2] - far[1]**2) / (d[0] * d[2] - d[1]**2)) / minimum_matrix(d, far)


def lacunary_point(level):
    mass = ldexp(1.0, -(4**level))
    T = 1 / sqrt(mass)
    eigen_root = 5 + sqrt(5)
    denominator = numerator = 0.0
    # Common quadrature width cancels in the quotient. All heavier shells
    # and the UV continuum lie beyond y=80 at levels three and four.
    for cell in range(16000):
        y = (cell + 0.5) / 200
        gram = 0
        for d in range(level, level + 2):
            shell_y = T * ldexp(1.0, -(4**d))
            if y > shell_y:
                weight = ldexp(1.0, -6 * (4**d - 4**level))
                gram += weight * sqrt(1 - (shell_y / y)**2)
        temporal = -T * expm1(-y / T)
        near = exp(-y) * y * gram * temporal**2 * (temporal - eigen_root)**2
        denominator += near
        numerator += near * temporal
    return numerator / denominator


if __name__ == "__main__":
    lower_root = Fraction(199, 125)
    assert sum(lower_root**j / factorial(j) for j in range(9)) > 2 / (2 - lower_root)
    assert lower_root * (2 - lower_root) < Fraction(13, 20)
    assert 1 / (1 + Fraction(13, 120 * 4)) == Fraction(480, 493)
    assert 1 / (1 + Fraction(13, 120)) == Fraction(120, 133)
    for degree, shift, lower in ((2, 4, Fraction(11, 4)), (6, 7, Fraction(6))):
        print("polynomial degree and positive coefficients", degree, certificate(degree, shift, lower))
        predicted = {2: 5 - sqrt(5), 6: 6}[degree]
        assert abs(laguerre_moments(degree - 1) - predicted) < 1e-14
        for T in (1, 2, 5, 8, 16, 64, 1024, 10**6):
            value = baseline(degree, T)
            assert value >= float(lower / (T + shift))
        print("T=10^6 scaled loss and Laguerre limit", degree, T * value, predicted)
        assert abs(T * value - predicted) < 8e-5
        a = degree + 2
        dyadic = (a + 5 + sqrt((a + 5)**2 - 16)) / (8 * 2**a)
        observed = dyadic_remaining(degree, T)
        assert abs(dyadic - observed) < 2e-6
        print("T=10^6 dyadic remainder and endpoint", observed, dyadic)
    for E in (0, 0.01, 0.7, 1.8, 9, 30):
        for p in (0, 0.1 * E, 0.8 * E, E):
            for v in (0.4, 1.0, 2.1):
                rate = 0.7 + E
                b = rate / (rate - 1j * v * p)
                assert abs(b.real - abs(b)**2) < 1e-14
                assert abs(b)**2 + 1e-14 >= 1 / (1 + v**2)
                if p > 0:
                    angle = atan(v * p / rate) / (v * p / rate)
                    assert angle >= atan(v) / v
    assert abs(atan(1.0) - pi / 4) < 1e-15
    print("72 ray multipliers and angular bounds passed")
    for z_h, row, cross in ((0.5, .91770, .95885), (1, .68294, .84147)):
        factor = sin(z_h) / z_h
        assert factor >= cross and 2 * factor - 1 >= row
    for level in (3, 4):
        numerical = lacunary_point(level)
        assert abs(numerical - (5 - sqrt(5))) < 5e-8
        print("lacunary trace scaled two-row quotient", level, numerical)
