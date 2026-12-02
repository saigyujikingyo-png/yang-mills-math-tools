"""Finite thermal checks for the fixed positive transfer-energy window."""

from itertools import product
from math import comb, exp, log

import numpy as np


def three_times():
    energies = np.array([0., .72, 2.6, 4.2])
    omega = energies[:, None] - energies[None, :]
    rng = np.random.default_rng(20261129)
    band = .07 * (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
    band[1, 0] = .9 + .7j
    band[0, 1] = -.5 + .8j
    period, first, middle, last = 50., .3, 2., 13.
    lower, upper = .25, 2.1
    thermal = np.exp(-period * energies)
    thermal /= thermal.sum()

    def weights(s):
        return np.abs(band)**2 * thermal[None, :] * np.exp(-s * omega)

    u, v = middle - first, last - middle
    interpolation = np.array([[exp(u*x), exp(-v*x)] for x in (lower, upper)])
    a, b = np.linalg.solve(interpolation, np.ones(2))
    peak = log(b*v/(a*u)) / (u+v)
    height = 1. - a*exp(u*peak) - b*exp(-v*peak)
    h = (1. - a*np.exp(u*omega) - b*np.exp(-v*omega)) / height
    active = (omega > lower) & (omega < upper)
    assert np.all(h <= active.astype(float) + 1.e-12)

    early, reference, late = (weights(s).sum() for s in (first, middle, last))
    crude = reference - exp(-u*upper)*early - exp(v*lower)*late
    sharper = (reference - a*early - b*late) / height
    exact = weights(middle)[active].sum()
    np.testing.assert_allclose(sharper, (h*weights(middle)).sum(), rtol=1.e-13)
    assert 0. < crude < sharper < exact
    assert weights(middle)[omega < 0.].sum() > 0.
    print(f"Complex band: rectangular bound={crude:.9f}, "
          f"interpolating bound={sharper:.9f}, true positive-window weight={exact:.9f}")


def outer_four_point():
    # Exact periodic four-dimensional massive Gaussian. Sum p1 analytically
    # and keep the other three lattice momenta finite.
    length, mass, time = 64, .35, 4
    momenta = 2*np.pi*np.fft.fftfreq(length)
    laplace = 4*np.sin(momenta/2)**2
    transverse = (mass**2 + laplace[:, None, None] + laplace[None, :, None]
                  + laplace[None, None, :])
    theta = 2*np.arcsinh(np.sqrt(transverse)/2)
    normalization = 2*np.sinh(theta)*(-np.expm1(-length*theta))

    def cov(t, r):
        propagator = (np.exp(-r*theta) + np.exp(-(length-r)*theta)) / normalization
        return np.mean(np.cos(t*momenta)[:, None, None] * laplace[None, :, None] * propagator)

    expected = cov(time, 0)**2
    ratios = []
    for distance in (3, 8, 20):
        four_point = expected + cov(0, distance)**2 + cov(time, distance)**2
        ratios.append(four_point / expected)
    assert ratios[0] > ratios[1] > ratios[2] >= 1.
    assert ratios[2] - 1. < 1.e-9
    print("64^4 Gaussian, single spatially reflected four-point / squared time two-point "
          f"at r=3,8,20: {ratios[0]:.8g}, {ratios[1]:.9g}, {ratios[2]:.12g}")


def thermal_spin_rank():
    # Two disjoint position boxes, two independent sites per box. A word flips
    # one spin in each box. Distinct chosen sets of flips have disjoint matrix support.
    sites_per_box, boxes = 2, 2
    mass, period, time = .63, 7., 1.2
    sites = sites_per_box*boxes
    indices = np.arange(2**sites)
    energies = mass*np.array([int(i).bit_count() for i in indices])
    thermal = np.exp(-period*energies)
    thermal /= thermal.sum()
    vectors = []
    for positions in product(range(sites_per_box), repeat=boxes):
        flip = sum(1 << (sites_per_box*box+site) for box, site in enumerate(positions))
        target = indices ^ flip
        omega = energies[target] - energies
        active = ((boxes-1)*mass < omega) & (omega < (boxes+1)*mass)
        matrix = np.zeros((len(indices), len(indices)))
        matrix[target[active], indices[active]] = np.sqrt(thermal[active]*np.exp(-time*omega[active]))
        vectors.append(matrix.ravel())
    eigenvalues = np.linalg.eigvalsh(np.array(vectors) @ np.array(vectors).T / len(vectors))
    total = eigenvalues.sum()
    eigenvalues /= total
    p = 1./(1.+exp(period*mass))
    reference = sum(comb(boxes, r)*(1-p)**(boxes-r)*p**r*exp(-time*(boxes-2*r)*mass)
                    for r in range(boxes+1) if (boxes-1)*mass < (boxes-2*r)*mass < (boxes+1)*mass)
    np.testing.assert_allclose(total, reference, rtol=1.e-13)
    np.testing.assert_allclose(eigenvalues, np.full(sites_per_box**boxes, 1./sites_per_box**boxes))
    print(f"Thermal flip ensemble: positive-window weight={total:.9f}, "
          f"purity={(eigenvalues**2).sum():.6g}, effective rank={sites_per_box**boxes}")


def original_circle_quantile():
    energies = np.array([0., .8, 1.1, 1.9, 3.])
    log_deg = np.log([1., 100000., 70000., 50000., 100000.])
    period = 10.

    def thermal(t):
        log_weights = log_deg - t*energies
        top = log_weights.max()
        weights = np.exp(log_weights-top)
        return top + log(weights.sum()), weights / weights.sum()

    log_z, weights = thermal(period)
    log_xi = thermal(period/2)[0] + thermal(3*period/2)[0] - 2*log_z
    direct = np.sum(np.outer(weights, weights)
                    * np.exp(period*(energies[:, None] - energies[None, :])/2))
    np.testing.assert_allclose(log_xi, log(direct), rtol=1.e-13)
    nodes, coefficients = np.polynomial.legendre.leggauss(28)
    integral = 0.
    for left in (-period/2, 0.):
        for node, coefficient in zip(nodes, coefficients):
            u = left + (node+1)*period/4
            probs = thermal(period+u)[1]
            variance = probs @ ((energies - probs @ energies)**2)
            integral += coefficient*(period/4)*(period/2-abs(u))*variance
    np.testing.assert_allclose(integral, log_xi, rtol=1.e-12)
    median = energies[np.searchsorted(weights.cumsum(), .5)]
    assert median > 0.
    radius = .9
    tail = weights[np.abs(energies-median) > radius].sum()
    bound = 4*direct*exp(-period*radius/2)
    assert 0. < tail < bound < 1.
    print(f"Three long circles: log Xi={log_xi:.9f}, variance integral={integral:.9f}, "
          f"median={median:g}, observed tail={tail:.7g}, bound={bound:.7g}")


def hidden_hot_band():
    # log(D)=P^(3/2) to exponential accuracy; rounding up has no effect on the bounds.
    for period in (400., 1600., 6400.):
        log_mult = period**1.5
        short = 2*log(1.+period)
        short_log_trace = np.logaddexp(0., log_mult-short*period)
        log_long_excited_to_ground = log_mult - period**2
        assert short_log_trace > log(1.+period)**2
        assert log_long_excited_to_ground < -period**2/2
        print(f"P={period:.0f}, short log trace/log(1+P)={short_log_trace/log(1.+period):.4f}, "
              f"long log excited-to-ground odds={log_long_excited_to_ground:.0f}")


if __name__ == "__main__":
    three_times()
    outer_four_point()
    thermal_spin_rank()
    original_circle_quantile()
    hidden_hot_band()
