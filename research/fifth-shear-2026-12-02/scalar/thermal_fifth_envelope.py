"""Exact fifth-lag bound for the twelve-step circle and its calibrated optimum."""

import argparse
from fractions import Fraction as F
from math import gcd, lcm


def denominator(u):
    return u**4 - 4*u**2 + 2


def third(u):
    return u**3 - 3*u


def tangent(u):
    """Coefficients of the supporting line for W5/W2 as a function of W3/W2."""
    row = integer_time_row(u)
    return F(-row[3], row[5]), F(-row[2], row[5])


def integer_time_row(center):
    """Primitive coefficients of the nonnegative W2, W3, W5 thermal row."""
    v = F(center)
    if v < 2:
        raise ValueError("the thermal center must be at least 2")
    coefficients = [2*v**3, -(3*v**4 - 4*v**2 - 2), v**6 - 5*v**4 + 6*v**2 + 6]
    common = lcm(*(c.denominator for c in coefficients))
    integers = [int(common * c) for c in coefficients]
    divisor = gcd(*integers)
    return {k: value // divisor for k, value in zip((2, 3, 5), integers)}


def decimal_endpoint(value, digits, upper=False):
    power = 10**digits
    scaled = value * power
    integer = -(-scaled.numerator // scaled.denominator) if upper else scaled.numerator // scaled.denominator
    return f"{integer // power}.{integer % power:0{digits}d}"


def certificate():
    # The two sides have degrees at most four in u and six in v.
    for u in map(F, range(2, 7)):
        for v in map(F, range(2, 9)):
            a = v**6 - 5*v**4 + 6*v**2 + 6
            b = 3*v**4 - 4*v**2 - 2
            positive = 2*u**2*v**3 + u*(v**4 + 4*v**2 + 2) + 4*v
            assert a*u - b*third(u) + 2*v**3*denominator(u) == (u-v)**2 * positive
    # Equality at five distinct points verifies the quartic identity exactly.
    for u in map(F, range(2, 7)):
        lhs = 15787961*u - 18582720*third(u) + 7023616*denominator(u)
        rhs = (8*u - 19)**2 * (109744*u**2 + 230929*u + 38912)
        assert lhs == rhs
    slope, intercept = tangent(F(19, 8))
    assert (slope, intercept) == (F(18582720, 15787961), F(-7023616, 15787961))
    rational_lower = slope/72 + intercept/40
    assert rational_lower == F(176792, 33831345)

    # Same transfer matrix and probe, different circumference, fixed insertion lags.
    x = F(3, 5)
    row = integer_time_row(F(19, 8))
    def normalized_row(period, spacing):
        return sum(c * (x**(k*spacing) + x**(period-k*spacing))
                   for k, c in row.items()) / (row[5] * (x**spacing + x**(period-spacing)))
    assert normalized_row(12, 1) == F(321175695945, 77555784974857)
    assert normalized_row(14, 1) == F(-71144579145, 4481291224823)
    assert normalized_row(24, 1) < 0 < normalized_row(24, 2)
    assert normalized_row(48, 1) < 0 < normalized_row(48, 4)

    # third(u)/denominator(u) strictly decreases from 1 to 0 on [2, infinity).
    lo, hi = F(2), F(5, 2)
    def residual(u):
        return 5*denominator(u) - 9*third(u)
    assert residual(lo) < 0 < residual(hi)
    for _ in range(180):
        mid = (lo + hi)/2
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
    # u/D decreases there, so substituting the two rational endpoints encloses the optimum.
    low = hi / (40*denominator(hi))
    high = lo / (40*denominator(lo))
    assert 0 < high - low < F(1, 10**51)
    assert rational_lower < low and low > F(504758, 10**8)
    print("rational lower", rational_lower)
    print("u in", decimal_endpoint(lo, 38), decimal_endpoint(hi, 38, upper=True))
    print("optimal W5/W1 in", decimal_endpoint(low, 38), decimal_endpoint(high, 38, upper=True))
    return rational_lower, (lo, hi), (low, high)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--center", type=F, default=F(19, 8),
                        help="rational center of a supporting line, at least two")
    args = parser.parse_args()
    print("primitive time row", integer_time_row(args.center))
    certificate()
