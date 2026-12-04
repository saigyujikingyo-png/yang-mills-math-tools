"""Recompute the exact algebra and the separate single-shell numerical checks."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, cos, exp, expm1, fsum, hypot, isqrt, sin, sqrt


def truncated_product(left, right):
    degree = len(left) - 1
    return [
        sum(left[j] * right[k - j] for j in range(k + 1))
        for k in range(degree + 1)
    ]


def conformal_series(offset_order):
    # x = 1/t. Removing t^-8 leaves ((1+jx)^2 + z^2/t^2)^-4.
    degree = 4
    result = [0] * (degree + 1)
    for j, coefficient in enumerate([1, -2, 1]):
        increment = [0, 2 * j, j * j, 0, 0]
        if offset_order:
            increment[offset_order] += 1
        power = [1, 0, 0, 0, 0]
        for k in range(degree + 1):
            weight = coefficient * (-1) ** k * comb(3 + k, 3)
            for i, term in enumerate(power):
                result[i] += weight * term
            power = truncated_product(power, increment)
    return result


def conformal_reading(t, z_squared):
    return sum(
        coefficient * Fraction(1, ((t + j) ** 2 + z_squared) ** 4)
        for j, coefficient in enumerate([1, -2, 1])
    )


def check_conformal():
    center = conformal_series(None)
    moving = conformal_series(1)
    fixed = conformal_series(2)
    assert center[:3] == [0, 0, 72]
    assert [a - b for a, b in zip(center, moving)][:4] == [0, 0, 0, 440]
    assert [a - b for a, b in zip(center, fixed)] == [0, 0, 0, 0, 440]
    assert Fraction(440, 72) == Fraction(55, 9)
    t = 1024**2
    norm = conformal_reading(t, 0)
    moving_cost = t * (1 - conformal_reading(t, t) / norm)
    fixed_cost = 2 * t**2 * (1 - conformal_reading(t, 1) / norm)
    assert abs(moving_cost - Fraction(55, 9)) < Fraction(1, 10000)
    assert abs(fixed_cost - Fraction(110, 9)) < Fraction(1, 10000)
    print("Exact conformal coefficients: D 72, moving and fixed loss 440, ratio 55/9.")


def check_tensor():
    boost_cosh = Fraction(5, 4)
    boost_sinh = Fraction(3, 4)
    for energy, k1, k2, p in [(5, 1, 2, 1), (5, 3, 4, 0), (7, 0, 0, 2)]:
        s = energy**2 - k1**2 - k2**2 - p**2
        coef_a = s + 2 * (k1**2 + k2**2)
        coef_b = k1**2 - k2**2
        tensor = [-coef_b, coef_a - coef_b, -coef_a - coef_b, coef_b]
        assert tensor[0] - sum(tensor[1:]) == 0
        assert sum(c * k**2 for c, k in zip(tensor, (energy, k1, k2, p))) == 0
        new_energy = boost_cosh * energy + boost_sinh * p
        new_p = boost_sinh * energy + boost_cosh * p
        assert new_energy**2 - new_p**2 + k1**2 + k2**2 == coef_a
        if k1 == k2 == 0:
            assert tensor == [0, s, -s, 0]
    print("Exact diagonal tensor: scalar, null, longitudinal boost and rest identities passed.")


def check_translation_gram():
    cosine = [1, 0, -1, 0]
    weights = [Fraction(1, 7), Fraction(2, 5), Fraction(4, 9)]
    norm = sum(weights)

    def reading(r):
        return sum(weight * cosine[(index * r) % 4] for index, weight in enumerate(weights))

    for r in range(4):
        for delta in range(4):
            assert (reading(r + delta) - reading(r)) ** 2 <= 2 * norm * (norm - reading(delta))
    print("Exact common-translation error budget: all 16 positions and displacements passed.")


def exp_bounds(x):
    term = Fraction(1)
    total = term
    order = 10
    for k in range(1, order + 1):
        term *= x / k
        total += term
    first_omitted = term * x / (order + 1)
    upper = total + first_omitted / (1 - x / (order + 2))
    return total, upper


def check_shell_turn():
    p1, p2 = Fraction(1, 4), Fraction(1, 2)
    _, upper1 = exp_bounds(p1)
    lower2, _ = exp_bounds(p2)
    h1_lower = -1 / p1 - 1 / p1**2 + 2 / (p1 * (upper1 - 1))
    h2_upper = -1 / p2 - 1 / p2**2 + 2 / (p2 * (lower2 - 1))
    assert h1_lower > 8 and h2_upper < 1
    print("Exact short-time shell test: h(1/4)>8, h(1/2)<1.")


def check_circle_bounds():
    # At j=2 the displayed bounds avoid forming 2^(-2^32) or any tiny float.
    j = 2
    length_parameter = 2 ** 32
    tau = length_parameter // 4
    heavy_exponent = length_parameter * isqrt(length_parameter) // 32
    bounds = [
        (32 * tau, length_parameter - 2 * tau),
        (128 * tau, tau),
        (32 * tau, heavy_exponent - j * length_parameter - 2 * tau),
    ]
    # Every entry bounds discarded modes / a retained |k|=1 mode by n 2^-a.
    # Here 2<e<4, t_j m_j<1, w_{j+1}+...<w_j and tau>=4.
    for numerator, exponent in bounds:
        assert numerator.bit_length() + 100 < exponent
    print("Exact finite-circle test: each of the three discarded/retained bounds <2^-100 at j=2.")


def check_free_leakage():
    # Exact elementary enclosures after factoring exp(-t*p). For the lower
    # integral use 0<=E-p<=1/t, exp(-1)>1/3 and 1-exp(-p)>=p/(1+p).
    t_exact = 80**2

    def lower(p):
        return 4 * p**4 / (9 * (1 + p) ** 2 * t_exact**3)

    def upper(p):
        return sum(
            coefficient * p**power / t_exact ** (7 - power)
            for power, coefficient in enumerate([720, 720, 312, 72, 8])
        )

    low, center, high = (Fraction(k, 160) for k in (1, 2, 4))
    assert upper(high) / (2**80 * lower(center)) < Fraction(1, 10**18)
    assert 2**20 * lower(low) / upper(center) > 1000
    print("Exact free Ward shear bounds: ideal ratio <10^-18, contaminated ratio >1000.")
    with localcontext() as context:
        context.prec = 60
        n = Decimal(80)
        t = n**2

        def integral(time, p):
            polynomial = 8 * p**2 / time**3 + 24 * p / time**4 + 24 / time**5
            return (-time * p).exp() * polynomial

        def filtered(root_u):
            p = Decimal(root_u) / n
            return integral(t, p) - 2 * integral(t + 1, p) + integral(t + 2, p)

        fraction = (-n / 4).exp()
        first, second = filtered(1), filtered(2)
        contaminated = (1 - fraction) * second + fraction * filtered("0.5")
        assert second / first < Decimal("1e-30")
        assert fraction < Decimal("3e-9") and contaminated / first > Decimal("1e7")
        print(f"Free Ward shear, t=6400: ideal ratio {second / first:.4E}, window leakage {fraction:.4E}, contaminated ratio {contaminated / first:.4E}.")


def single_shell(t, mass, alpha=1.25, b=1.0, r=0.75):
    # Trapezoid quadrature in y=sqrt(t)*p, with exp(-t*m) divided out exactly.
    # Factor y^2/(E+m) avoids cancellation when t is large.
    steps = 6000
    y_max = 60.0
    rows = []
    for j in range(steps + 1):
        y = y_max * j / steps
        p = y / sqrt(t)
        energy = hypot(mass, p)
        weight = exp(-y**2 / (energy + mass)) * (-expm1(-b * energy)) ** 2 / energy
        if j in (0, steps):
            weight /= 2
        correction = 2 * b * p**2 / expm1(b * energy)
        # This form avoids cancellation in 2*(1-cos(r*p)) near the origin.
        discrete = 4 * t * sin(r * p / 2) ** 2 / r**2
        displacement = 0.3
        shifted_difference = cos(alpha * y + displacement * p) - cos(alpha * y)
        earlier_increase = expm1(0.5 * energy)
        rows.append((weight, y**2, energy + correction, energy, cos(alpha * y), discrete,
                     shifted_difference, earlier_increase))
    norm = fsum(row[0] for row in rows)
    moment, by_parts, mean_energy, characteristic, discrete, shift, earlier_increase = (
        fsum(row[0] * row[k] for row in rows) / norm for k in range(1, 8)
    )
    assert abs(moment - by_parts) < 2e-11
    assert shift**2 <= 3 * displacement**2 * earlier_increase / (0.5 * t)
    target = exp(-mass * alpha**2 / 2)
    assert abs(characteristic - target) <= alpha**2 * (mean_energy - mass) / 2 + 2 * alpha / sqrt(t)
    return characteristic, target, discrete


def check_integrals():
    for mass in (0.5, 2.0):
        for t in (2, 32, 4096):
            observed, limit, discrete = single_shell(t, mass)
        assert abs(observed - limit) < 5e-4
        assert abs(discrete - mass) < 1e-3
        print(f"Numerical shell m={mass:g}, t=4096: characteristic {observed:.8f} (limit {limit:.8f}), fixed shift {discrete:.8f}.")


def check_overlapping_windows():
    support = [(1, 2), (2, 1), (4, 4)]
    shells = [(0.75, 0.1), (2, 1)]
    t = 4096
    d = 1
    mass = min(m for m, _ in shells)

    def reading(u):
        terms = []
        for m, w in shells:
            energy = sqrt(m**2 + u / t)
            kernel = exp(-t * (m - mass) - u / (energy + m))
            terms.append(w * kernel * (-expm1(-energy)) ** 2 / energy)
        return fsum(terms)

    first = fsum(w * reading(u) for u, w in support)
    second = fsum(w * reading(u + d) for u, w in support)
    target = exp(-d / (2 * mass))
    assert abs(second / first - target) < 5e-4
    print(f"Numerical overlapping windows: {second / first:.8f} (limit {target:.8f}).")


if __name__ == "__main__":
    check_tensor()
    check_translation_gram()
    check_conformal()
    check_shell_turn()
    check_circle_bounds()
    check_free_leakage()
    check_integrals()
    check_overlapping_windows()
