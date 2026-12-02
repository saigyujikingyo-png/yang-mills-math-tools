"""Four-dimensional massive free sphere. Run from the repository root with python3 -B."""

import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive, kv, kve


def centered_log_q(order, mass, radius, width):
    """Log of exp(2Mh) times the exact rho squared, stable even for very thick shells."""
    inner, outer = mass * radius, mass * (radius + width)
    value = (np.log(ive(order, inner)) - np.log(ive(order, outer))
             + np.log(kve(order, outer)) - np.log(kve(order, inner)))
    if not np.all(np.isfinite(value)):
        raise ArithmeticError("Bessel ratio is outside the scaled floating-point range")
    return value


def log_rho_squared(order, mass, radius, width):
    value = centered_log_q(order, mass, radius, width) - 2 * mass * width
    if not np.all(value < 0):
        raise ArithmeticError("correlation squared is at least one")
    return value


def riccati_action(order, mass, radius, width):
    inv_d = (width / (radius + width)) / radius

    def integrand(t):
        inv_s = (1 - t) / radius + t / (radius + width)
        return 1 / (1 + math.hypot(1, order * inv_s / mass))

    correction = order**2 * inv_d / mass * quad(integrand, 0, 1, epsabs=2e-14)[0]
    return mass * width + correction, inv_d / (2 * mass)


def riccati_check():
    checks, largest = 0, 0.0
    for radius in (0.5, 2, 8, 32, 128):
        for relative_width in (0.02, 0.3, 2.0):
            width = radius * relative_width
            for order in (1, 2, 5, 12, 32, 64):
                actual = -float(log_rho_squared(order, 1, radius, width)) / 2
                expected, allowed = riccati_action(order, 1, radius, width)
                largest = max(largest, abs(actual - expected) / allowed)
                checks += 1
    if largest > 1:
        raise ArithmeticError("uniform Riccati enclosure violated")
    return {"checks": checks, "largest_actual_error_over_allowed": largest}


def geometric_square_tail(last_order, log_s):
    s, gap = math.exp(log_s), -math.expm1(log_s)
    first = last_order + 1
    return math.exp(first * log_s) * (first**2 / gap + 2 * first * s / gap**2 + s * (1 + s) / gap**3)


def sphere_cost(mass, radius, width, last_order, power=1.0):
    orders = np.arange(1, last_order + 1, dtype=float)
    log_q = power * log_rho_squared(orders, mass, radius, width)
    partial = -float(np.dot(orders**2, np.log1p(-np.exp(log_q)))) / 2
    tail = (geometric_square_tail(last_order, -2 * power * math.log1p(width / radius))
            / (-2 * math.expm1(-2 * power * mass * width)))
    return partial, partial + tail


def planar_check():
    mass, width = 1, 1

    def integrand(z):
        return -z**2 * math.log1p(-math.exp(-2 * width * math.hypot(mass, z)))

    integral = quad(integrand, 0, np.inf, epsabs=2e-14)[0] / (4 * math.pi**2)
    ns = np.arange(1, 41)
    series = mass**2 * sum(kv(2, 2 * ns * mass * width) / ns**2) / (8 * math.pi**2 * width)
    if not math.isclose(integral, series, rel_tol=2e-13):
        raise ArithmeticError("independent planar density evaluations disagree")
    measured = []
    for radius in (4, 8, 16, 32):
        last_order = 8 * radius
        lower, upper = sphere_cost(mass, radius, width, last_order)
        area = 2 * math.pi**2 * radius**3
        measured.append({"r": radius, "last_order": last_order,
                         "cost_per_area": [lower / area, upper / area]})
    return {"integral": integral, "bessel_series_first_40": series, "finite_r": measured}


def thick_scaling(mass, radius, width):
    eps2 = 1 / (mass * radius) + 1 / (mass * width)
    outer_eps2 = (radius / (radius + width)) / (mass * width)
    if eps2 > 1:
        raise ValueError("the displayed elementary tail bound assumes epsilon <= 1")
    # Formula for log(kappa) avoids overflowing r times (r+h).
    log_kappa = math.log(radius) + (math.log(mass / width) + math.log1p(width / radius)) / 2
    mesh = math.exp(-log_kappa)
    lower_ratio = math.exp(-mesh**2) * max(0, 1 - 8 * mesh / (math.e * math.sqrt(math.pi)),
                                          1 + 15 * outer_eps2 / 16 - 32 * mesh / math.sqrt(math.pi))
    upper_ratio = (math.exp(mesh**2) / (-math.expm1(-2 * mass * width))
                   * (1 + 15 * eps2 / 16 + 105 * eps2**2 / 512 + 32 * mesh / math.sqrt(math.pi)))
    return log_kappa, lower_ratio, upper_ratio


def thick_cost_bounds(mass, radius, width):
    log_kappa, lower_ratio, upper_ratio = thick_scaling(mass, radius, width)
    leading = math.exp(math.log(math.sqrt(math.pi) / 8) + 3 * log_kappa - 2 * mass * width)
    return leading * lower_ratio, leading * upper_ratio


def thick_shape_check():
    rows = []
    for radius in (24, 96, 384):
        for shape in (2, 8):
            mass, width = 1, shape * radius
            log_kappa, lo, hi = thick_scaling(mass, radius, width)
            kappa = math.exp(log_kappa)
            last_order = math.ceil(26 * kappa)
            orders = np.arange(1, last_order + 1, dtype=float)
            centered = centered_log_q(orders, mass, radius, width)
            q = np.exp(centered - 2 * mass * width)
            factor = np.ones_like(q)
            positive = q > 0
            factor[positive] = -np.log1p(-q[positive]) / q[positive]
            normalizer = 4 / (math.sqrt(math.pi) * kappa**3)
            partial = normalizer * float(np.dot(orders**2, np.exp(centered) * factor))
            # In z=nu/kappa >= 2, w_epsilon(z) >= z for epsilon <= 1.
            tail = (normalizer * math.exp(1 / kappa**2) / (-math.expm1(-2 * mass * width))
                    * geometric_square_tail(last_order, -1 / kappa))
            if not (lo <= partial and partial + tail <= hi):
                raise ArithmeticError("macroscopically thick shell outside finite-radius bounds")
            rows.append({"r": radius, "h_over_r": shape, "last_order": last_order,
                         "cost_over_leading_from_bessel": [partial, partial + tail]})
    return rows


def window_check():
    mass, reference = 1, 1
    constant = (math.sqrt(math.pi) / 8) * (2 / 3)**1.5 * (mass * reference)**3
    moderate = []
    for radius in (8, 24, 64, 128):
        ell = math.log(radius / reference)
        width = (1.5 * ell - 0.75 * math.log(ell)) / mass
        last_order = math.ceil(19 * radius / width)
        actual = sphere_cost(mass, radius, width, last_order)
        estimate = thick_cost_bounds(mass, radius, width)
        if not (estimate[0] <= actual[0] and actual[1] <= estimate[1]):
            raise ArithmeticError("full-mode Bessel product and finite-radius bounds disagree")
        moderate.append({"r": radius, "h": width, "last_order": last_order,
                         "affinity_from_bessel": [math.exp(-actual[1]), math.exp(-actual[0])]})
    extended = []
    for ell in (10, 40, 100, 300):
        radius = reference * math.exp(ell)
        width = (1.5 * ell - 0.75 * math.log(ell)) / mass
        lo, hi = thick_cost_bounds(mass, radius, width)
        extended.append({"log_r_over_r0": ell, "affinity_from_bounds": [math.exp(-hi), math.exp(-lo)]})
    return {"limiting_A_at_d0": math.exp(-constant), "moderate": moderate, "extended": extended}


def variable_power_check():
    rows = []
    for radius in (8, 24, 64, 128):
        ell = math.log(radius)
        power = 1.5 * ell - 0.75 * math.log(ell)
        last_order = math.ceil(19 / (power * math.log1p(1 / radius)))
        lower, upper = sphere_cost(1, radius, 1, last_order, power)
        rows.append({"r": radius, "h": 1, "power": power, "last_order": last_order,
                     "sum_minus_log_one_minus_q_power": [2 * lower, 2 * upper]})
    return {"limiting_sum": (math.sqrt(math.pi) / 4) * (2 / 3)**1.5, "finite_r": rows}


def level_check():
    target = 0.9
    target_cost = -math.log(target)
    limiting_cost = (math.sqrt(math.pi) / 8) * (2 / 3)**1.5
    offset = math.log(limiting_cost / target_cost) / 2
    rows = []
    for ell in (10, 40, 100, 300):
        radius = math.exp(ell)
        first = 1.5 * ell - 0.75 * math.log(ell) + offset
        second = first + (0.375 * math.log(ell) - offset / 2 + 5 / 16) / ell
        width_range = []
        for side in (0, 1):
            root = brentq(lambda h: thick_cost_bounds(1, radius, h)[side] - target_cost,
                          first - 1, first + 1)
            width_range.append(root)
        rows.append({"log_r_over_r0": ell, "first_asymptotic_width": first,
                     "refined_asymptotic_width": second, "width_from_bounds": width_range})
    return {"target": target, "offset": offset, "levels": rows}


if __name__ == "__main__":
    print(json.dumps({"M": 1, "riccati": riccati_check(), "fixed_h_1": planar_check(),
                      "centered_threshold_window": window_check(), "fixed_affinity": level_check(),
                      "thick_shell_shapes": thick_shape_check(), "variable_real_power": variable_power_check()},
                     indent=2, allow_nan=False))
