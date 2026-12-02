"""Rest-momentum pencils and independent checks for scalar Wilson-limit words."""
from fractions import Fraction
from math import factorial, isqrt

import numpy as np
from scipy.linalg import eigh

from scalar.trace_short_time_gram import strictly_positive


def uv_moment(family, order, far):
    if family == "time":
        return Fraction(1, (1 + order + far)**5)
    power = 2 * order + 5
    return Fraction(factorial(power - 1), 24 * (1 + far)**power)


def bracket(family, rank):
    near, far = [
        [[uv_moment(family, i+j, shift) for j in range(rank)] for i in range(rank)]
        for shift in (0, 1)
    ]
    lower, upper = 0, 10**9 + 1
    while upper - lower > 1:
        middle = (upper + lower)//2
        q = Fraction(middle, 10**9)
        if strictly_positive([[q*a - b for a, b in zip(row, other)]
                              for row, other in zip(near, far)]):
            upper = middle
        else:
            lower = middle
    return lower, upper


def time_shift_ratio(masses, weights, k, rank, difference=False):
    energy = np.hypot(masses, k)
    z = np.exp(-energy)
    measure = weights*z/(2*energy)
    if difference:
        measure *= (1-z)**2
    basis = np.polynomial.polynomial.polyvander(z, rank-1)
    near = basis.T @ (measure[:, None]*basis)
    far = basis.T @ ((measure*z)[:, None]*basis)
    return eigh(far, near, eigvals_only=True)[-1]


def lacunary_bounds():
    # Distinct positive degrees have ratio at least 4, and sum at least 640.
    tilt = Fraction(100, 99)**2
    soft, hard = Fraction(52, 100), Fraction(85, 100)
    assert tilt/2 < soft
    assert (tilt*5/2)**5 < hard**5 * 4**4
    assert Fraction(10000, 19701) < Fraction(51, 100)
    prefactor = 2 * 10**15
    zero_row = prefactor*soft**128/(1-soft)
    pos_row = prefactor*hard**640/(1-hard)
    error = Fraction(1, 10**7)
    assert zero_row + pos_row < error
    assert prefactor*Fraction(51, 100)**256 < error
    assert (Fraction(315, 10000) + error)/(1-error) < Fraction(1, 31)
    return zero_row, pos_row


def two_shell_interval(momentum):
    """Rational enclosure of the rank-one counterexample, including exp and sqrt."""
    def exp_neg_bounds(x):
        partial = sum((-x)**n / factorial(n) for n in range(21))
        return partial - x**21 / factorial(21), partial

    norm_lo = norm_hi = far_lo = far_hi = 0
    for mass in (Fraction(1, 10000), Fraction(1)):
        s = mass**2 + momentum**2
        scale = 10**12
        n = isqrt(s.numerator * scale**2 // s.denominator)
        lower, upper = Fraction(n, scale), Fraction(n+1, scale)
        zlo, zhi = exp_neg_bounds(upper)[0], exp_neg_bounds(lower)[1]
        lo, hi = zlo*(1-zhi)**2/(2*upper), zhi*(1-zlo)**2/(2*lower)
        norm_lo += lo
        norm_hi += hi
        far_lo += zlo*lo
        far_hi += zhi*hi
    return far_lo / norm_hi, far_hi / norm_lo


def main():
    for rank in range(1, 7):
        print(rank, *[bracket(family, rank) for family in ("time", "mass_squared")])
    masses = np.array([.0001, 1.])
    weights = np.ones(2)
    rest, moving = [time_shift_ratio(masses, weights, k, 1, True) for k in (0., .1)]
    assert rest < .37 and moving > .5
    for k, value in ((Fraction(0), rest), (Fraction(1, 10), moving)):
        lo, hi = two_shell_interval(k)
        assert float(lo) <= value <= float(hi) and hi-lo < Fraction(1, 10**7)
    print("time-differenced two-shell ratios", rest, moving)
    rng = np.random.default_rng(301)
    for _ in range(100):
        masses = np.sort(rng.uniform(.1, 4., 12))
        weights = rng.uniform(.1, 2., len(masses))
        previous = [1.] * 3
        for k in (0., .2, .7, 1.3):
            ratios = [time_shift_ratio(masses, weights, k, r) for r in (1, 2, 3)]
            assert all(a <= b + 1e-10 for a, b in zip(ratios, previous))
            previous = ratios
    print("lacunary Gram off-diagonal row majorants", *map(float, lacunary_bounds()))


if __name__ == "__main__":
    main()
