"""Deterministic checks of a signed Wilson-circle comparison and its benchmarks."""

from math import cos, exp, log, pi, sin, sqrt

import numpy as np
from scipy.special import roots_laguerre


def two_coordinate_controls(states, prob, sigma):
    """Fit the full finite set of single-coordinate controls at fixed endpoints."""
    projections = []
    for fixed in (1, 0):
        kernel = np.zeros((len(states), len(states)))
        for i, state in enumerate(states):
            matches = np.array([candidate[fixed] == state[fixed] for candidate in states])
            kernel[i, matches] = prob[matches] / prob[matches].sum()
        projections.append(kernel)
        np.testing.assert_allclose(prob @ kernel, prob, atol=2e-15)
    label, site = projections
    ident = np.eye(len(states))
    np.testing.assert_allclose(sigma @ np.diag(prob) @ (ident - site), 0, atol=2e-15)
    operator = 2 * ident - label - site
    const = np.tile(prob, (len(states), 1))
    potential = np.linalg.solve(operator + const, sigma)
    corrected = sigma - operator @ potential
    np.testing.assert_allclose(corrected, np.full(len(states), prob @ sigma), atol=2e-12)
    return corrected, label @ sigma


def cyclic_increment(rho, delta):
    """Normalized heat kernel of the three-state complete-graph walk."""
    return (1 + (2 if delta % 3 == 0 else -1) * rho) / 3


def active_probability(r, s):
    """Two active axes have independent endpoint differences in {0,1}."""
    return ((2 + r) * (2 + s) / (3 * (2 + r * s))) ** 2


def active_moment(r, s):
    return (3 * r / (2 + r)) ** 4 * active_probability(r, s)


def raw_conditional_test(lam=0.72):
    """Enumerate a two-step arm, its label update, and every one-site control."""
    b, k = 2, 1
    states = [(d, y) for d in range(2) for y in range(3)]
    sigma = np.array([1 - 2 * d for d, _ in states], dtype=float)
    fourth = second = label_only = weight_total = 0.0
    for delta in range(3):
        weights = np.array([cyclic_increment(lam, y - d) *
                            cyclic_increment(lam, delta - y) for d, y in states])
        prob = weights / weights.sum()
        corrected, label_only_score = two_coordinate_controls(states, prob, sigma)
        long_arm = sum(cyclic_increment(lam ** (b + 2 * k), delta - d) for d in range(2)) / 2
        weight = weights.sum() * long_arm / 2
        weight_total += weight
        second += weight * (prob @ corrected ** 2)
        fourth += weight * (prob @ corrected ** 4)
        label_only += weight * (prob @ label_only_score ** 2)
    q = (second / weight_total) ** 2
    fourth_moment = (fourth / weight_total) ** 2
    barrier = (label_only / weight_total) ** 2
    np.testing.assert_allclose(q, active_moment(lam ** b, lam ** (b + 2 * k)), rtol=1e-13)
    np.testing.assert_allclose(fourth_moment / q ** 2,
                               1 / active_probability(lam ** b, lam ** (b + 2 * k)), rtol=1e-13)
    np.testing.assert_allclose(barrier, active_moment(lam, lam ** (2 * b + 2 * k - 1)),
                               rtol=1e-13)
    assert barrier > q
    print(f"Raw conditional Poisson check, two axes: exact {q:.9f}, untouched sheet {barrier:.9f}")


def wilson_orbit_circles():
    """Condition genuine Wilson fields on translation orbits and enumerate both circles."""
    try:
        from .mixed_slice_observation import CORNERS, wilson_log_displacement
    except ImportError:
        from mixed_slice_observation import CORNERS, wilson_log_displacement
    from itertools import product

    rng = np.random.default_rng(592071)
    side, beta = 3, 0.63

    def haar(shape):
        raw = rng.normal(size=shape + (4,))
        return raw / np.linalg.norm(raw, axis=-1, keepdims=True)

    def space():
        return haar((side, side, side, 3))

    def temporal():
        return haar((side, side, side))

    start, internal, endpoint = space(), space(), space()
    p0 = np.exp(wilson_log_displacement([start, internal], [temporal()], 1, beta))
    p1 = np.exp(wilson_log_displacement([internal, endpoint], [temporal()], 1, beta))
    other = [start, space(), space(), space(), endpoint]
    p_long = np.exp(wilson_log_displacement(other, [temporal() for _ in range(4)], 1, beta))
    group = list(product(range(side), repeat=2))
    states = list(product(CORNERS, group))
    sigma = np.array([(-1.) ** sum(d) for d, _ in states])
    early_weights, short_weights, signed, fixed_sheet, gram_upper = [], [], [], [], []
    for e0, e1 in group:
        w = np.array([p0[j[0] - d[0], j[1] - d[1]] * p1[e0 - j[0], e1 - j[1]]
                      for d, j in states])
        prob = w / w.sum()
        short_arm = w.sum() / 4
        long_arm = sum(p_long[e0 - d[0], e1 - d[1]] for d in CORNERS) / 4
        corrected, label_only_score = two_coordinate_controls(states, prob, sigma)
        early_weights.append(short_arm * long_arm)
        short_weights.append(short_arm ** 2)
        signed.append(prob @ sigma)
        fixed_sheet.append(prob @ label_only_score ** 2)
        gram_upper.append(prob @ corrected ** 2)
    early = np.array(early_weights) / sum(early_weights)
    short = np.array(short_weights) / sum(short_weights)
    signed = np.array(signed)
    u, q = short @ signed ** 2, early @ signed ** 2
    # Endpoint indicators as the short Gram, independently of the path-side fit.
    gram_lower = (short * signed) @ np.linalg.solve(np.diag(short), short * signed)
    np.testing.assert_allclose(gram_lower, u, rtol=1e-12)
    np.testing.assert_allclose(early @ gram_upper, q, rtol=2e-12)
    assert early @ fixed_sheet > q
    print(f"SU(2) fixed translation orbits: short {u:.9f}, long {q:.9f}, B {q/u:.9f}, "
          f"label-only upper {early @ fixed_sheet:.9f}")


def spectator_curvature(period, time, thick, frequency=1.2):
    """Exact log curvature for period^3 independent, neutral two-state chains."""
    # (1+x)(1+xy^2)/(1+xy)^2 = 1+x(1-y)^2/(1+xy)^2.
    x = exp(-frequency * time / period)
    y = exp(-2 * frequency * thick / period)
    return period ** 3 * np.log1p(x * (-np.expm1(-2 * frequency * thick / period)) ** 2 /
                                  (1 + x * y) ** 2)


def discrete_circles():
    print("Z3 x Z3   m(P)   P       B       active kurtosis   spectator c    net rate")
    for mass in (0.0, 0.4):
        for period in (24, 96, 384):
            time, thick = 0.75 * period, 0.5
            mass_here = mass or 3.0 / period
            r = exp(-mass_here * time / 4)
            s = r * exp(-mass_here * thick)
            middle = sqrt(r * s)
            short, early, center = active_moment(r, r), active_moment(r, s), active_moment(middle, middle)
            factor = active_probability(r, s) / active_probability(r, r)
            np.testing.assert_allclose(early / short, factor, rtol=2e-14)
            assert center <= early
            curvature = spectator_curvature(period, time, thick)
            rate = -log(center / short) / (2 * thick)
            branch = f"{mass:.1f}" if mass else "3/P"
            print(f"          {branch} {period:5d}  {factor:9.6f}    "
                  f"{1/active_probability(r, r):10.6f}    {curvature:10.5f}  {rate:9.6f}")


def oscillator_shape(period, mass, extra, nodes=36, angles=72):
    """Mehler polar quadrature for one real Fourier pair (1,1,0) and its proxy.

    The angular variable is centered on the two middle corners before Taylor expansion.
    """
    b = 0.375 * period
    omega = sqrt(mass ** 2 + 2 * (2 * pi / period) ** 2)
    b_omega, c_omega = b * omega, (b + 2 * extra) * omega
    electric_b, electric_c = 1 / np.sinh(b_omega), 1 / np.sinh(c_omega)
    diagonal = 1 / np.tanh(b_omega) + 1 / np.tanh(c_omega)
    nodes_r, weights_r = roots_laguerre(nodes)
    rho = 2 * np.sqrt(np.outer(nodes_r, nodes_r)) / diagonal
    radial = np.outer(weights_r, weights_r)
    t_b, t_c = rho * electric_b, rho * electric_c
    angle_step = 2 * pi / period

    def signed_numerator(t, cosine, sine):
        shift = -2 * t * cosine * sin(angle_step / 2) ** 2
        tilt = t * sine * sin(angle_step)
        return np.expm1(shift) + 2 * np.exp(shift) * np.sinh(tilt / 2) ** 2

    masses = np.zeros(4)
    for angle in (np.arange(angles) + .5) * 2 * pi / angles:
        cosine, sine = cos(angle), sin(angle)
        d_b = signed_numerator(t_b, cosine, sine)
        d_c = signed_numerator(t_c, cosine, sine)
        score = d_b / (2 + d_b)
        proxy = angle_step ** 2 * (t_b ** 2 * sine ** 2 - t_b * cosine) / 4
        weights = radial * np.exp((t_b + t_c) * cosine) * (2 + d_b) * (2 + d_c)
        masses += [weights.sum(), np.sum(weights * score ** 2), np.sum(weights * proxy ** 2),
                   np.sum(weights * (score - proxy) ** 2)]
    return masses[1:] / masses[0]


def oscillator_test():
    try:
        from .mixed_center_free import diagonal_pair_heat
    except ImportError:
        from mixed_center_free import diagonal_pair_heat
    print("Mehler    m      P      exact B       shape B       upper B       rel. error, long")
    for mass in (0.0, 0.4):
        for period in (24, 96, 192):
            short = oscillator_shape(period, mass, 0)
            early = oscillator_shape(period, mass, .5)
            for extra, base in ((0, short), (.5, early)):
                refined = oscillator_shape(period, mass, extra, 50, 100)
                np.testing.assert_allclose(base, refined, rtol=7e-10, atol=0)
            np.testing.assert_allclose(short[0], diagonal_pair_heat(period, .75 * period, 1, mass),
                                       rtol=4e-13, atol=0)
            eta_s, eta_l = sqrt(short[2] / short[1]), sqrt(early[2] / early[1])
            factor, shape = early[0] / short[0], early[1] / short[1]
            lower = shape * ((1 - eta_l) / (1 + eta_s)) ** 2
            upper = shape * ((1 + eta_l) / (1 - eta_s)) ** 2
            assert lower <= factor <= upper
            print(f"          {mass:3.1f}  {period:4d}   {factor:11.8f}   {shape:11.8f}   "
                  f"{upper:11.8f}     {eta_l:.7g}")


if __name__ == "__main__":
    raw_conditional_test()
    wilson_orbit_circles()
    discrete_circles()
    oscillator_test()
