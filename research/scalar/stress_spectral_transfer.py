"""Deterministic checks for a local stress insertion and compact-time gap tests."""

from fractions import Fraction
from math import comb, factorial, prod

import mpmath as mp
import sympy as sp


def free_window_moments(degree, anchor=Fraction(1), length=Fraction(1)):
    """Raw C(t)=1/t² belongs to a four-dimensional massless scalar at x=0."""
    step = length / (2 * degree + 3)
    order = 2 * degree + 3
    nodes = [anchor + j * step for j in range(order + 1)]
    correlations = [1 / t**2 for t in nodes]
    moments = []
    for p in range(order + 1):
        beta_integral = Fraction(factorial(p), 1) / prod(nodes[:p + 1])
        beta_integral *= sum(1 / t for t in nodes[:p + 1])
        direct = sum((-1)**j * comb(p, j) * correlations[j]
                     for j in range(p + 1)) / step**p
        assert beta_integral == direct
        moments.append(direct)
    return step, moments


def lowest_window_energy(degree):
    step, exact = free_window_moments(degree)

    def convert(value):
        return mp.mpf(value.numerator) / value.denominator

    with mp.workdps(8 * degree + 70):
        moments = [convert(value) for value in exact]
        h = convert(step)
        size = degree + 1
        scales = [mp.sqrt(moments[2*i + 2]) for i in range(size)]
        gram = mp.matrix(size, size)
        energy = mp.matrix(size, size)
        for i in range(size):
            for j in range(size):
                scale = scales[i] * scales[j]
                gram[i, j] = moments[i+j+2] / scale
                energy[i, j] = moments[i+j+3] / scale
        change = mp.cholesky(gram)**-1
        transformed = change * energy * change.T
        smallest = mp.eigsy(transformed, eigvals_only=True)[0]
        assert 0 < h * smallest < 1
        return float(-mp.log1p(-h * smallest) / h)


def check_scalar_stress():
    """Wick contractions for T12 of a free conformally improved massless scalar."""
    x, y, t = sp.symbols("x y t", real=True, positive=True)
    prop = 1 / (4 * sp.pi**2 * (t**2 + x**2 + y**2))
    origin = {x: 0, y: 0}
    diagonal_gradient = -sp.diff(prop, x, 2).subs(origin)
    far_mixed = sp.diff(prop, x, 2, y, 2).subs(origin)
    assert sp.diff(prop, x).subs(origin) == sp.diff(prop, x, y).subs(origin) == 0
    shear = (sp.Rational(2, 3) * diagonal_gradient)**2
    shear += sp.Rational(1, 9) * prop.subs(origin) * far_mixed
    assert sp.simplify(t**8 * shear - 1 / (6 * sp.pi**4)) == 0
    print("Conformal-scalar shear: t^8 C_12,12 = 1/(6 pi^4)")


def check_thermal_diagonal():
    """At a true vacuum threshold, the shrinking-window finite circle can be negative."""
    with mp.workdps(85):
        candidate = mp.mpf(1)
        gaps = [candidate, mp.mpf(1) / 4]
        previous_error = 1
        for degree in (1, 5, 13):
            period = 10 + 2 * degree
            h = 1 / mp.mpf(2 * degree + 3)
            partition = 1 + mp.exp(-period) + mp.exp(-5 * mp.mpf(period) / 4)
            # Levels 0, 1, 5/4; F_01=F_12=1 and F_02=0.
            forward = [1 / partition, mp.exp(-period) / partition]
            circle = [(gap, weight) for gap, weight in zip(gaps, forward)]
            circle += [(-gap, weight * mp.exp(-period * gap)) for gap, weight in zip(gaps, forward)]
            def corr(t):
                return sum(mp.exp(-t * gap) * weight for gap, weight in circle)

            def w(gap):
                return -mp.expm1(-h * gap) / h

            values = [corr(1 + j*h) for j in range(4)]
            first = values[0] - 2*values[1] + values[2]
            second = values[1] - 2*values[2] + values[3]
            direct = (mp.exp(-h*candidate)*first - second) / h**3
            formula = sum(weight * mp.exp(-gap) * w(gap)**2 * (w(gap)-w(candidate))
                          for gap, weight in circle)
            assert abs(direct - formula) < mp.mpf('1e-65')
            assert direct < 0 and abs(direct) < previous_error
            previous_error = abs(direct)
            print(f"period {period:>2}, scaled first localizing entry {float(direct):.8g}")


if __name__ == "__main__":
    check_scalar_stress()
    print("degree    largest tested gap from the massless time window [1,2]")
    values = []
    for degree in (0, 1, 3, 7, 15, 31):
        value = lowest_window_energy(degree)
        values.append(value)
        print(f"{degree:>4}      {value:.9f}")
    # Only this particular example is checked for monotonicity across changing steps.
    assert all(b < a for a, b in zip(values, values[1:]))
    check_thermal_diagonal()
