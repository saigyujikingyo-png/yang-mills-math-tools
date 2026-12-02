"""Free real scalar on a three-torus: positive heat sums and a direct Mehler check."""

from itertools import product
from math import cos, exp, expm1, pi, sin, sqrt, tanh

import mpmath as mp
import numpy as np
from scipy.special import roots_laguerre


def heat(period, tau, mass, shift, cutoff=34, cycles=16):
    real = np.longdouble
    pi_ld = np.arccos(real(-1))
    axis = np.arange(cutoff + 1, dtype=real)
    h1, h2, h3 = np.meshgrid(axis, axis, axis, indexing="ij", sparse=True)
    weight = (1 + (h1 > 0).astype(int)) * (1 + (h2 > 0).astype(int))
    weight = weight * (1 + (h3 > 0).astype(int))
    omega = np.sqrt(mass**2 + (2 * pi_ld / period)**2 * (h1**2 + h2**2 + h3**2))
    if mass == 0:
        weight[0, 0, 0] = 0
    step = np.exp(-tau * omega)
    power = step.copy()
    log_z = a = mixed = variance = cumulant = real(0)
    for j in range(1, cycles + 1):
        base = weight * power / j
        one = 2 * np.sin(j * pi_ld * shift * h1 / period)**2
        two = 2 * np.sin(j * pi_ld * shift * h2 / period)**2
        log_z += base.sum()
        a += (base * one).sum()
        mixed += (base * one * two).sum()
        variance += j**2 * (base * h1**2).sum()
        cumulant += j**4 * (base * h1**2 * h2**2).sum()
        power *= step
    correction = np.exp(-2 * a) * np.expm1(mixed)
    num = np.expm1(-a)**2 + correction
    den = (1 + np.exp(-a))**2 + correction
    log_w = log_z + np.log1p((2 * np.expm1(-a) + np.expm1(-2 * a + mixed)) / 4)
    return num / den, log_w, cumulant + variance**2


def log_trace_tail(period, tau, mass, cutoff, cycles):
    """Absolute omitted scalar logZ, bounding e^{-tau omega} shell by shell."""
    j = cutoff + 1
    p = 2 * pi / period
    w = sqrt(mass**2 + (p * j)**2)
    smallest = mass if mass > 0 else p
    ratio = exp(-tau * p**2 * j / w)
    inv = 1 / (1 - ratio)
    shell_sum = (24 * j**2 + 2) * inv + 48 * j * ratio * inv**2
    shell_sum += 24 * ratio * (1 + ratio) * inv**3
    tail_h = exp(-tau * w) * shell_sum / (-expm1(-tau * w))
    tail_j = (2 * cutoff + 1)**3 * exp(-(cycles + 1) * tau * smallest)
    tail_j /= (cycles + 1) * (-expm1(-tau * smallest))
    return tail_h + tail_j


def precise_ratio(period, tau, mass, shift, cutoff, cycles):
    """Independent 65-digit mode/cycle sum on exactly the specified finite cube."""
    with mp.workdps(65):
        mass = mp.mpf(str(mass))
        tau = mp.mpf(str(tau))
        p = 2 * mp.pi / period
        trig = [[2 * mp.sin(j * p * shift * n / 2)**2 for n in range(cutoff + 1)]
                for j in range(1, cycles + 1)]
        radial = {}
        a = mixed = mp.mpf(0)
        for i, j, k in product(range(cutoff + 1), repeat=3):
            n = i*i + j*j + k*k
            if n == 0 and mass == 0:
                continue
            if n not in radial:
                z = mp.exp(-tau * mp.sqrt(mass**2 + p**2 * n))
                radial[n] = [z**l / l for l in range(1, cycles + 1)]
            copies = 2**sum(h > 0 for h in (i, j, k))
            for v, angles in zip(radial[n], trig):
                a += copies * v * angles[i]
                mixed += copies * v * angles[i] * angles[j]
        correction = mp.exp(-2 * a) * mp.expm1(mixed)
        return float((mp.expm1(-a)**2 + correction) /
                     ((1 + mp.exp(-a))**2 + correction))


def leading_massive(period, tau, mass, shift):
    return (shift**4 / 16 * (period / (2 * pi))**3 * (2 * pi * mass / tau)**1.5
            * (mass / tau)**2 * exp(-mass * tau))


def massless_score_variance(x, y, cutoff):
    """Wick variance of the leading small-shift score in unequal physical arcs."""
    axis = 2 * pi * np.arange(cutoff + 1)
    p1, p2, p3 = np.meshgrid(axis, axis, axis, indexing="ij", sparse=True)
    k = np.sqrt(p1**2 + p2**2 + p3**2)
    k[0, 0, 0] = 1.0  # The omitted zero mode has zero coefficients below.
    copies = (1 + (p1 > 0).astype(int)) * (1 + (p2 > 0).astype(int))
    copies = copies * (1 + (p3 > 0).astype(int)) / 2
    b, c = 1 / np.sinh(k*x), 1 / np.sinh(k*y)
    diagonal = 1 / np.tanh(k*x) + 1 / np.tanh(k*y)
    off = b + c
    det_inverse = 1 / (diagonal**2 - off**2)
    cross = off * det_inverse
    connected = (b**2 * (2*det_inverse + 4*cross**2)
                 - 8*b**3 * cross * det_inverse + 12*b**4 * det_inverse**2)
    second = np.sum(copies * p1**2 * b**2 * det_inverse)
    return np.sum(copies * p1**2 * p2**2 * connected) + 4*second**2


def massless_loss_coefficient(rho, cutoff, step=1e-16):
    x = rho / 2
    value = massless_score_variance(x - 1j*step, x + 1j*step, cutoff)
    return value.imag / (step * value.real)


def diagonal_pair_score(period, tau, extra, shift, order, angles, mass=0.0):
    """Single real h=(1,1,0), -h pair, exact endpoint mixtures via polar quadrature."""
    omega = sqrt(mass**2 + 2*(2*pi/period)**2)
    b = tau / 2
    c = b + 2 * extra
    beta_b, beta_c = 1 / np.sinh(b * omega), 1 / np.sinh(c * omega)
    diagonal = 1 / tanh(b * omega) + 1 / tanh(c * omega)
    nodes, weights = roots_laguerre(order)
    product_radii = (2 / diagonal) * np.sqrt(nodes[:, None] * nodes[None, :])
    radial = weights[:, None] * weights[None, :]
    spatial = 2 * pi * shift / period
    normalizer = variance = fourth = 0.0
    for phi in 2 * pi * (np.arange(angles) + 0.5) / angles:
        cosines = [cos(phi + j * spatial) for j in (0, 1, 2)]
        bvals = [np.exp(beta_b * product_radii * value) for value in cosines]
        cvals = [np.exp(beta_c * product_radii * value) for value in cosines]
        bsum = bvals[0] + 2 * bvals[1] + bvals[2]
        csum = cvals[0] + 2 * cvals[1] + cvals[2]
        # Factor out the zeroth exponential before taking the signed second difference.
        # delta is the exact trigonometric second difference of the log weights.
        first = -2 * beta_b * product_radii * sin(phi + spatial/2) * sin(spatial/2)
        delta = -4 * beta_b * product_radii * cos(phi + spatial) * sin(spatial/2)**2
        scaled_num = np.expm1(first)**2 + np.exp(2*first) * np.expm1(delta)
        score = scaled_num * bvals[0] / bsum
        density = radial * bsum * csum
        normalizer += density.sum()
        variance += (density * score**2).sum()
        fourth += (density * score**4).sum()
    return variance / normalizer, fourth / normalizer


def diagonal_pair_heat(period, tau, shift, mass=0.0):
    # Direct occupation-number generating transform, independent of polar sampling.
    with mp.workdps(50):
        omega = mp.sqrt(mp.mpf(str(mass))**2 + 2*(2*mp.pi/period)**2)
        z = mp.exp(-tau * omega)
        s = 2 * mp.pi * shift / period
        # Just this diagonal pair has no spatial reflection in one axis: average
        # both diagonal twists, 0 and 2*s. Writing their common denominator
        # explicitly also avoids subtracting terms that equal one to high precision.
        a = 4 * z * mp.sin(s/2)**2 / (1-z)**2
        b = 4 * a * mp.cos(s/2)**2
        return float((4*a*mp.sin(s/2)**2 + 3*a*b) / (8 + 4*a + 7*b + 3*a*b))


def main():
    theta, shift, extra, cutoff, cycles = 0.75, 1.0, 0.5, 34, 16
    print("m  P   u / leading    -log(u_next/u)/(2t)   c          rel-tail bound")
    for mass in (0.0, 0.4):
        for period in (24, 48, 96, 192, 288):
            tau = theta * period
            entries = [heat(period, tau + 2 * j * extra, mass, shift, cutoff, cycles)
                       for j in range(3)]
            u, logw, m22 = entries[0]
            un, logwn, _ = entries[1]
            curvature = logw - 2 * logwn + entries[2][1]
            leading = ((2*pi*shift/period)**4 * m22 / 16 if mass == 0 else
                       leading_massive(period, tau, mass, shift))
            omitted = log_trace_tail(period, tau, mass, cutoff, cycles)
            # Character transforms of omitted independent oscillators: at most a
            # constant times the omitted Poisson cycle intensity for small tail.
            assert omitted < 1e-5
            relative_tail = 24 * omitted / u
            assert relative_tail < 1e-5 and curvature > 0
            print(f"{mass:g} {period:3}  {u/leading:11.8f}   "
                  f"{-np.log(un/u)/(2*extra):16.9f}   {curvature:.3e}   {relative_tail:.2e}")
    for mass, period, radius, ncycles in ((0.0, 48, 9, 9), (0.4, 192, 13, 3)):
        numeric = float(heat(period, theta*period, mass, shift, radius, ncycles)[0])
        reference = precise_ratio(period, theta*period, mass, shift, radius, ncycles)
        difference = abs(numeric / reference - 1)
        assert difference < 4e-14
        print(f"65-digit cross-check m={mass:g}, P={period}, relative {difference:.2e}")

    for rho in (0.6, 0.75, 1.0):
        rate = massless_loss_coefficient(rho, 20)
        change = abs(rate - massless_loss_coefficient(rho, 17))
        _, _, moment = heat(48, 48 * rho, 0.0, shift)
        wick = massless_score_variance(rho/2, rho/2, 20)
        assert abs(wick / ((2*pi)**4*moment) - 1) < 2e-12
        assert change < 2e-10 and rate > 0
        print(f"all-mode true massless limit rho={rho:.2f}: P*loss/t = "
              f"{rate:.9f}, cutoff variation {change:.1e}")

    print("h=(1,1,0) real pair: m  P  true loss  -log(1-loss)/(2t)  kappa   nodes check")
    for mass in (0.0, 0.4):
        for period in (16, 32, 64, 128):
            tau = theta * period
            center, fourth = diagonal_pair_score(period, tau, 0, shift, 38, 128, mass)
            early, _ = diagonal_pair_score(period, tau, extra, shift, 38, 128, mass)
            late = diagonal_pair_heat(period, tau + 2 * extra, shift, mass)
            checked = diagonal_pair_score(period, tau, extra, shift, 26, 80, mass)[0]
            loss = 1 - late / early
            difference = max(abs(checked / early - 1),
                             abs(center / diagonal_pair_heat(period, tau, shift, mass) - 1))
            assert difference < 1e-9 and 0 < loss < 1
            print(f" {mass:g} {period:3}    {loss:.9f}   {-np.log1p(-loss)/(2*extra):10.7f}   "
                  f"{fourth/center**2:9.5f}     {difference:.2e}")


if __name__ == "__main__":
    main()
