"""Deterministic checks of opposite-slice maximal correlation and the vacuum block.

Run from the project root with python3 scalar/mixed_paired_maximal_correlation.py.
The counterexample uses exact Walsh identities; the numbers printed are float64.
"""
from fractions import Fraction
from math import acosh, cos, cosh, exp, log, log1p, pi, sqrt, tanh

import numpy as np
from scipy.special import ive

from mixed_paired_conditional import check_links, transfer
from one_loop_pinned import bessel_interval


def hgr(pair):
    """Second singular value for a symmetric, positive semidefinite joint law."""
    row = pair.sum(axis=1)
    operator = pair / np.sqrt(np.outer(row, row))
    values = np.linalg.eigvalsh(operator)
    assert abs(values[-1] - 1) < 3e-12 and values[0] >= -3e-12
    return values[-2]


def interpolation(c, theta):
    return c*cosh(theta*acosh(1/c))


def same_circle(kernel, k):
    powers = [np.eye(len(kernel))]
    for _ in range(2*k):
        powers.append(powers[-1] @ kernel)
    opposite = hgr(powers[k]**2)
    checks = []
    for j in range(1, k):
        near = hgr(powers[j]*powers[2*k-j])
        upper = interpolation(opposite, 1-j/k)
        assert near <= upper+2e-12
        checks.append((near, upper))
    return checks


def physical_numbers():
    for electric, magnetic in [(Fraction(2), Fraction(2)), (Fraction(3), Fraction(5, 4))]:
        check_links(electric, magnetic)
        kernel, _, _ = transfer(electric, magnetic)
        kernel = np.asarray(kernel, dtype=float)
        eig, vec = np.linalg.eigh(kernel)
        kernel /= eig[-1]
        vacuum = eig[-2] / eig[-1]
        ground = np.abs(vec[:, -1])
        assert abs(hgr(kernel * np.outer(ground, ground)) - vacuum) < 1e-12
        print("Z2 Wilson, exp(beta_t), exp(beta_s)", str(electric), str(magnetic))
        print("vacuum, opposite, doubled opposite, squared conditional",
              *(f"{x:.9f}" for x in
                (vacuum, hgr(kernel**2), hgr((kernel @ kernel)**2), hgr(kernel**2)**2)))
        print("circumference 8, j=1,2,3: [actual, upper]",
              [tuple(round(v, 9) for v in row) for row in same_circle(kernel, 4)])
        h = np.ones(kernel.shape[0])
        for j in range(7):
            slope = (kernel @ h) / h
            rate = np.dot(h, kernel @ h) / np.dot(h, h)
            tilted = hgr(kernel * np.outer(h, h))
            upper = tilted * max(slope) / rate
            assert vacuum <= upper + 2e-12
            if j in (0, 1, 2, 4, 6):
                print("tilted", j, f"{tilted:.9f}", f"{upper:.9f}")
            h = (kernel @ h) / max(kernel @ h)


def su2_square(beta, nodes):
    """Chebyshev class-Haar quadrature for the actual single spatial square."""
    angle = np.arange(1, nodes+1)*pi/(nodes+1)
    sqrt_haar = np.sqrt(2/(nodes+1))*np.sin(angle)
    labels = np.arange(25)
    characters = np.sin(np.outer(angle, labels+1))/np.sin(angle)[:, None]
    d = (ive(labels+1, beta)/ive(1, beta))**4
    dressed = (sqrt_haar*np.exp(beta*np.cos(angle)/2))[:, None]*characters
    s = (dressed*d) @ dressed.T
    eig = np.linalg.eigvalsh(s)
    vacuum = eig[-2]/eig[-1]
    h = s @ sqrt_haar
    rate = np.dot(h, s @ h)/np.dot(h, h)
    tilted = hgr(s*np.outer(h, h))
    endpoints = np.array([(-1)**labels*(labels+1), labels+1])
    term_h = d*(dressed.T@sqrt_haar)
    term_kh = d*(dressed.T@h)
    slopes = np.r_[(s@h)/h, (endpoints@term_kh)/(endpoints@term_h)]
    upper = tilted*np.max(slopes)/rate
    # Keep a separate, analytic bound on the continuum-in-angle operator.
    rank_bound = beta*d[1]/(2*ive(1, beta))
    assert vacuum < upper <= rank_bound
    return np.array([vacuum, hgr(s**2), upper, rank_bound])


def check_rank_certificate(beta_string, upper_millionths):
    beta = Fraction(beta_string)
    term, total = Fraction(1), Fraction(1)
    for k in range(1, 38):
        term *= beta/k
        total += term
    exp_upper = total + term*beta/38/(1-beta/39)
    i1_lo, _ = bessel_interval(beta, 1)
    _, i2_hi = bessel_interval(beta, 2)
    assert beta*exp_upper*i2_hi**4/(2*i1_lo**5) < Fraction(upper_millionths, 10**6)


def mixture_rates(d, k):
    """All eigenvalues of each kind decrease with the other d-1 character bits."""
    s = 1 / log(d + 2)
    epsilon = 1 / d
    r = 1 - epsilon * (1 - s)
    z = s**k
    c = epsilon**k
    a, b = 1 - c, r**k - c*z
    log_w = 2*k*log(epsilon) + d*log1p(z*z)
    scale = max(0., log_w)
    small, w = exp(-scale), exp(log_w-scale)

    def fourier(n, first):
        base = (a*a + b*b) * (n == 0) + 2*a*b * (n == 1 and first)
        cross = 2*c*(a*z**n + b*z**(n+1-2*int(first)))
        return small*(base+cross) + w*(2*z/(1+z*z))**n

    norm = fourier(0, False)
    return r**k, max(fourier(1, True), fourier(1, False)) / norm


def explicit_mixture(d, k):
    indices = np.arange(1 << d)
    dist = np.array([int(i).bit_count() for i in indices])
    s, epsilon = 1/log(d+2), 1/d
    rare = ((1+s)/2)**(d-dist) * ((1-s)/2)**dist
    ordinary = 2.0**(1-d)*(indices % 2 == 0)
    prob = (1-epsilon)*ordinary + epsilon*rare
    kernel = prob[np.bitwise_xor.outer(indices, indices)]
    step = np.linalg.matrix_power(kernel, k)
    pred_vac, pred_ring = mixture_rates(d, k)
    assert abs(hgr(step)-pred_vac) < 1e-12
    assert abs(hgr(step**2)-pred_ring) < 1e-12


def gaussian_numbers():
    for mass in (0., 0.7):
        for period in (8, 32, 128):
            # Remove the spatial zero mode in the massless case only.
            low = sqrt(mass**2 + ((2*pi/period) if mass == 0 else 0)**2)
            physical, opposite = exp(-low), 1/cosh(low)
            assert -log(opposite) <= low*tanh(low) <= low
            assert abs(acosh(1/opposite)*sqrt(1-opposite**2)-low*tanh(low)) < 1e-14
            for j in (0.25, 0.5, 0.75):
                assert abs(interpolation(opposite, 1-j) - cosh((1-j)*low)/cosh(low)) < 1e-14
            # Eigenvalues of the one-mode two-end Gaussian precision matrix.
            precision = low*np.array([[cosh(low), -1], [-1, cosh(low)]])
            covariance = np.linalg.inv(precision)
            assert abs(covariance[0, 1]/covariance[0, 0] - opposite) < 1e-13
            print("Gaussian mass, period, vacuum, opposite",
                  mass, period, f"{physical:.9f}", f"{opposite:.9f}")


def jump_semigroup():
    size = 19
    energies = np.array([sum(rate*(1-cos(2*pi*q*step/size))
                             for step, rate in ((1, 0.53), (3, 1.2), (6, 0.11)))
                         for q in range(size)])
    for t in (0.2, 1., 4.):
        spec = np.exp(-t*energies)
        norm = np.dot(spec, spec)
        chars = []
        for p in range(1, size):
            inc = (np.roll(energies, p)+np.roll(energies, -p))/2-energies
            assert np.max(inc) <= energies[p] + 1e-13
            r = np.dot(spec, np.roll(spec, p))/norm
            assert r + 1e-14 >= spec[p]
            chars.append(r)
        print("jump time, vacuum, opposite", t,
              f"{max(spec[1:]):.9f}", f"{max(chars):.9f}")


if __name__ == "__main__":
    physical_numbers()
    for beta_string, upper_int in (("2.299188", 288108), ("2.510363", 406885)):
        check_rank_certificate(beta_string, upper_int)
        beta = float(beta_string)
        lo, hi = su2_square(beta, 36), su2_square(beta, 72)
        assert max(abs(lo-hi)) < 2e-11
        print("SU2 square beta, vacuum, opposite, one-buffer upper, rank bound",
              beta, *(f"{v:.9f}" for v in hi))
    for dim in (3, 5, 7):
        for steps in (1, 2, 3):
            explicit_mixture(dim, steps)
    print("Walsh model: d, vacuum(k=1), opposite(k=1,2,3)")
    for dim in (10**3, 10**6, 10**9, 10**12, 10**18):
        print(dim, f"{mixture_rates(dim, 1)[0]:.12f}",
              *(f"{mixture_rates(dim, k)[1]:.9f}" for k in (1, 2, 3)))
    gaussian_numbers()
    jump_semigroup()
