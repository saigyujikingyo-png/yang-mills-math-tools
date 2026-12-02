"""Free-field control with flat mass-squared density on a compact interval."""

from fractions import Fraction as Q
from math import asinh, cosh, factorial, gamma, log, pi, sqrt, tanh

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import beta as beta_fn, betainc


def quad_grid(n, end):
    nodes, weights = leggauss(n)
    return (nodes + 1) * end / 2, weights * end / 2


def projection(t, mass, upper_s, ell=0.5, n=100):
    """Return static overlap², bridge-relative overlap² and physical B/U.

    The source has Fourier profile exp(-|p|²/2), h=1. Change mass variable
    to z=t(E-sqrt(m²+p²)); exp tails beyond 48 are discarded for quadrature.
    """
    q, dq = quad_grid(n, 12 if mass else 48)
    p = q * (np.sqrt(mass / t) if mass else 1 / t)
    lower = np.hypot(mass, p)
    upper = np.sqrt(upper_s + p*p)
    z, dz = quad_grid(n, 1)
    zmax = np.minimum(48, t*(upper-lower))
    e = lower[:, None] + zmax[:, None]*z/t
    de = zmax[:, None]*dz/t
    # Factor out a common exp(-mt) to keep the ratios in floating range.
    y = np.exp(-t*p[:, None]**2/(lower[:, None]+mass) - zmax[:, None]*z)
    y *= -np.expm1(-e)
    chi = np.tanh(ell*e)
    a = upper-lower
    a_chi = (np.log(np.cosh(ell*upper)) - np.log(np.cosh(ell*lower))) / ell
    weights = dq * q*q * np.exp(-p*p)
    d1 = np.sum(de*y, axis=1)
    d2 = np.sum(de*y*y, axis=1)
    d1_chi = np.sum(de*y*chi, axis=1)
    d2_chi = np.sum(de*y*y*chi, axis=1)
    norm = weights @ d2
    bridge = weights @ d2_chi
    return weights @ (d1*d1/a) / norm, weights @ (d1_chi*d1_chi/a_chi) / bridge, bridge / norm


def moment(poly):
    """Integral of e^-2q times an ascending polynomial over the half-line."""
    return sum(c * Q(factorial(j), 2**(j+1)) for j, c in enumerate(poly))


def singular_mass_projection(t, beta, n=110):
    """Independent static test for s^(beta-1)ds, 0<s<1, beta<=1/2."""
    q, dq = quad_grid(n, 40)
    z, dz = quad_grid(n, 45**(2*beta))
    # Set s=z^(1/beta)/t² and E=epsilon/t. The common ds scale cancels.
    epsilon = np.sqrt(q[:, None]**2 + z[None, :]**(1/beta))
    y = np.exp(-epsilon) * (-np.expm1(-epsilon/t)*t)
    d1 = (y / epsilon) @ dz
    d2 = (y*y / epsilon) @ dz
    p = q/t
    if beta == 0.5:
        total = np.array([asinh(1/k) for k in p])
    else:
        # The complementary beta argument stays accurate at very small p.
        cut = p*p/(1+p*p)
        total = (p**(2*beta-1) * beta_fn(beta, 0.5-beta) / 2
                 * (1-betainc(0.5-beta, beta, cut)))
    weight = dq*q*q*np.exp(-p*p)
    return t**(1-2*beta)/(2*beta) * (weight @ (d1*d1/total))/(weight @ d2)


def gaussian_checks():
    frequencies = np.array([0.2, 2.0])
    ell = 0.7
    r = np.exp(-frequencies*ell)
    center = np.array([0.9, 0.1])
    endpoints = np.block([[np.eye(2), np.diag(r*r)],
                          [np.diag(r*r), np.eye(2)]])
    cov = np.tile(center*r, 2)
    full = center @ center - cov @ np.linalg.solve(endpoints, cov)
    assert np.isclose(full, (center*center) @ np.tanh(ell*frequencies))
    observed = np.array([[1, 1, 0, 0], [0, 0, 1, 1]])
    coarse_cov = observed @ cov
    coarse = center @ center - coarse_cov @ np.linalg.solve(
        observed @ endpoints @ observed.T, coarse_cov)
    assert coarse > full
    # Independent modes: the conditional means multiply for their Wick pair.
    captured = 2 * r*r/(1+r*r)
    pair_bridge = 1 - np.prod(captured)
    assert np.isclose(pair_bridge, 1-np.prod(1-np.tanh(ell*frequencies)))
    assert pair_bridge < tanh(ell*sum(frequencies))
    print(f"two-mass full/coarse variance {full:.7f}/{coarse:.7f}, Wick pair {pair_bridge:.7f}")


def main():
    # Radial q² measures, from one- and two-time Laplace integrals for beta=1.
    static_ratio = moment([0, 0, 4, 8, 4]) / moment([0, 0, Q(1,2), 1, 1])
    bridge_ratio = moment([0, 0, 16, 32, 32, 16, 4]) / moment([0, 0, Q(3,4), Q(3,2), Q(3,2), 1])
    assert static_ratio == Q(28, 5) and bridge_ratio == Q(74, 3)
    ell = 0.5
    for m, s1 in [(1, 4), (0, 1)]:
        c0 = (log(cosh(ell*np.sqrt(s1)))-log(cosh(ell*m)))/ell
        limits = ((2.0, 2*tanh(ell*m)/c0, tanh(ell*m)) if m else
                  (float(static_ratio)/2, float(bridge_ratio)*ell/(2*c0), 3*ell))
        print(f"m={m}, expected scaled limits {tuple(round(x,7) for x in limits)}")
        for t in (100, 1000, 10000):
            r, rb, bu = projection(t, m, s1, ell)
            scaled = (t*r, t*rb if m else t*t*rb, bu if m else t*bu)
            print(f"  t={t:5}: {tuple(round(x,7) for x in scaled)}")
        assert np.allclose(scaled, limits, rtol=0.001)
    beta = 0.25
    plateau = (0.75 * 2**(2*beta) * sqrt(pi) * (beta+2) * gamma(2-beta)
               / ((beta+1.5) * gamma(0.5-beta)))
    value = singular_mass_projection(10**7, beta)
    assert abs(value - plateau) < 0.001
    print(f"beta=1/4, R1 at t=10^7 {value:.7f}, limiting integral {plateau:.7f}")
    gaussian_checks()


if __name__ == "__main__":
    main()
