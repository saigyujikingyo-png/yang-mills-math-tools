"""Check the finite-distance shear rows using exact rational arithmetic."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt


def maxwell(t, z_squared):
    return F(1, (t * t + z_squared) ** 4)


def arm(t, z_squared=0, slice_time=None):
    base = t if slice_time is None else slice_time
    return sum(
        (-1) ** j * comb(2, j) * maxwell(base, (t + j) ** 2 + z_squared - base**2)
        for j in range(3)
    )


def difference(t, order, distance=1, slice_time=None):
    return sum(
        (-1) ** abs(k) * comb(2 * order, order + k)
        * arm(t, (k * distance) ** 2, slice_time)
        for k in range(-order, order + 1)
    )


def show_interval(value, upper=None, digits=8):
    scale = 10**digits
    lower = value * scale // 1
    upper = value if upper is None else upper
    return f"[{lower}/{scale}, {-((-upper * scale) // 1)}/{scale}]"


def maxwell_rows():
    d5, d6 = arm(5), arm(6)
    single = 5 * d6 / d5
    spatial = (5 * d6 + difference(6, 1)) / d5
    assert F(99838, 100000) < single < F(99839, 100000)
    assert F(104823, 100000) < spatial < F(104824, 100000)

    def layout(slice_time, cost):
        return [
            (F(2, 5) * arm(6 + j, slice_time=slice_time)
             - arm(7 + j, slice_time=slice_time)
             - cost * difference(7 + j, 1, slice_time=slice_time)) / d6
            for j in range(3)
        ]

    time_only = layout(None, F(0))
    joint = layout(None, F(1, 5))
    assert joint == layout(6, F(1, 5))
    assert all(value > 0 for value in joint)
    def det(h):
        return h[0] * h[2] - h[1] ** 2

    assert time_only[0] > 0 and det(time_only) > 0 and det(joint) < 0
    raw_witness = joint[0] / 36 - joint[1] / 3 + joint[2]
    assert F(-90, 10**6) < raw_witness < F(-89, 10**6)
    print("Maxwell, five times the forward ratio:", show_interval(single))
    print("Maxwell, including the spatial difference:", show_interval(spatial))
    print("Two-source temporal / joint determinants:", show_interval(det(time_only)),
          show_interval(det(joint)))
    print("Two-source signed witness / D(6):", show_interval(raw_witness))

    for t in (1, 5, 9):
        for order in range(5):
            assert difference(t, order) > 0
            assert difference(t, order) == difference(t, order, slice_time=1)
            assert sum(comb(2 * order, k) for k in range(2 * order + 1)) == 4**order
            assert difference(t, order + 1) < 4 * difference(t, order)

    # Moments of the fixed-time two-dimensional Laplacian for w(r) = r^-8.
    moments = []
    for n in range(4):
        power = 8 + 2 * n
        coefficient = 4**n * (factorial(3 + n) // factorial(3)) ** 2
        moments.append(coefficient * sum(
            (-1) ** j * comb(2, j) * F(1, (5 + j) ** power)
            for j in range(3)
        ) / d5)
    shifted = [moments[i + 1] - F(9, 4) * moments[i] for i in range(3)]
    derivative_witness = 81 * shifted[0] - 18 * shifted[1] + shifted[2]
    assert shifted[0] > 0 and derivative_witness < -4
    print("Maxwell derivative witness, (x - 9)^2, divided by D(5):",
          show_interval(derivative_witness))


def check_spin_two():
    def angular(moment, j):
        return sum(F((-1) ** k * comb(j, k), 2 * k + moment + 1)
                   for k in range(j + 1))

    for j in range(3):
        assert angular(2, j) / angular(0, j) == F(1, 2 * j + 3)

    def numerator(x):
        return x * (105 + x * (42 + 4 * x))

    def denominator(x):
        return 7 * (1 + x) * (45 + x * (30 + 4 * x))

    def derivative_polynomial(x):
        return 4725 + x * (3780 + x * (120 + x * (-240 - 32 * x)))

    for x in map(F, range(10)):
        weights = [2, 2 * x, x**2 / 3]
        denom = sum(weight * angular(0, j) for j, weight in enumerate(weights))
        num = sum(weight * angular(2, j) for j, weight in enumerate(weights))
        assert x / (1 + x) * num / denom == numerator(x) / denominator(x)
        nprime = 105 + 84 * x + 12 * x**2
        dprime = 7 * (75 + 68 * x + 12 * x**2)
        assert nprime * denominator(x) - dprime * numerator(x) == 7 * derivative_polynomial(x)

    left, right = F(3), F(4)
    assert derivative_polynomial(left) > 0 > derivative_polynomial(right)
    for _ in range(56):
        mid = (left + right) / 2
        if derivative_polynomial(mid) > 0:
            left = mid
        else:
            right = mid
    lo = denominator(left) / numerator(right)
    hi = denominator(right) / numerator(left)
    assert F(59454042, 10**7) < lo <= hi < F(59454043, 10**7)
    print("Sharp zero-candidate angular factor:", show_interval(lo, hi))

    # Rational on-shell transverse traceless polarization at p=(5,3,0,0), m=4.
    p = [5, 3, 0, 0]
    metric = [1, -1, -1, -1]
    e = [F(3, 4), F(-5, 4), 0, 0]
    f = [0, 0, -1, 0]
    spin = [[e[i] * e[j] - f[i] * f[j] for j in range(4)] for i in range(4)]
    assert all(sum(p[i] * spin[i][j] for i in range(4)) == 0 for j in range(4))
    assert sum(metric[i] * spin[i][i] for i in range(4)) == 0

    def g(i, j):
        return metric[i] if i == j else 0

    def improvement(i, r, j, s):
        return (g(i, j) * spin[r][s] - g(r, j) * spin[i][s]
                - g(i, s) * spin[r][j] + g(r, s) * spin[i][j])

    for i in range(4):
        for j in range(4):
            for r in range(4):
                for s in range(4):
                    value = improvement(i, r, j, s)
                    assert value == -improvement(r, i, j, s) == -improvement(i, r, s, j)
                    assert value == improvement(j, s, i, r)
            assert sum(p[r] * p[s] * improvement(i, r, j, s)
                       for r in range(4) for s in range(4)) == 16 * spin[i][j]


GRID = 2**100


def outward(lo, hi):
    return F(lo * GRID // 1, GRID), F(-((-hi * GRID) // 1), GRID)


def sqrt_interval(integer):
    left = isqrt(integer * GRID**2)
    right = left if left**2 == integer * GRID**2 else left + 1
    return F(left, GRID), F(right, GRID)


def negative_exp(x):
    """Positive-series reciprocal enclosure. All callers use 0 <= x < 6."""
    assert 0 <= x < 6
    term = partial = F(1)
    for n in range(1, 47):
        term *= x / n
        partial += term
    tail = term * x / 47 / (1 - x / 48)
    return outward(1 / (partial + tail), 1 / partial)


def scaled_bessel(x):
    """Strip exp(-x) sqrt(pi/(2x)) from K_2(x), then bracket its integral."""
    term = partial = F(1)
    for n in range(1, 9):
        term *= (F(5, 2) - n) * (F(3, 2) + n) / (2 * n * x)
        if n == 8:
            return outward(partial, partial + term)
        partial += term


@lru_cache(None)
def massive_point(base, v, z):
    """Mass one. Common exp(-2*base) base^-5 and constant are omitted."""
    def value(radius):
        e_lo, e_hi = negative_exp(2 * (radius - base))
        b_lo, b_hi = scaled_bessel(radius)
        power = (base / radius) ** 5
        return outward(e_lo * power * b_lo**2, e_hi * power * b_hi**2)

    r_lo, r_hi = sqrt_interval(v * v + z * z)
    return value(r_hi)[0], value(r_lo)[1]


def massive_q(base, distance, order):
    lo = hi = F(0)
    for offset in range(-order, order + 1):
        for j in range(3):
            weight = ((-1) ** (abs(offset) + j) * comb(2 * order, order + offset)
                      * comb(2, j))
            left, right = massive_point(base, base + j, offset * distance)
            if weight < 0:
                left, right = right, left
            lo += weight * left
            hi += weight * right
    assert 0 < lo <= hi
    return lo, hi


def massive_rows():
    # Q2 <= 4 Q1, so t=R=1 already gives a strict universal cap below 2.
    assert F(4, 3) < 2
    # exp(2) > sum of its first five terms = 7.
    assert sum(F(2**k, factorial(k)) for k in range(5)) == 7
    # The common correction is 6 + 4/(exp(2)-1). These bounds have opposite signs.
    assert 6 - F(7, 12) * 2**2 == F(11, 3)
    assert 6 + F(4, 6) - F(7, 12) * 4**2 == F(-8, 3)
    for base in (32, 64, 128):
        for distance in (1, 2):
            q1_lo, q1_hi = massive_q(base, distance, 1)
            q2_lo, q2_hi = massive_q(base, distance, 2)
            scale = F(base, 3 * distance**2)
            lo, hi = scale * q2_lo / q1_hi, scale * q2_hi / q1_lo
            assert hi - lo < F(1, 10**6)
            if distance == 1:
                assert lo > 2
            else:
                assert hi < 2
            print(f"Massive true shear, t={base}, R={distance}, tQ2/(3R²Q1):",
                  show_interval(lo, hi, digits=6))


if __name__ == "__main__":
    maxwell_rows()
    check_spin_two()
    massive_rows()
