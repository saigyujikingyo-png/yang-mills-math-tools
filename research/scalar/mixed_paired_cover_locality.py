"""Deterministic checks of the Wilson common-bridge plaquette estimate."""

from fractions import Fraction
from itertools import combinations, product
from math import expm1, log, pi, sin, sqrt

import numpy as np

try:
    from .mixed_paired_seed_pressure import log_interval
    from .shell_variance import two_plaquette_projection
except ImportError:
    from mixed_paired_seed_pressure import log_interval
    from shell_variance import two_plaquette_projection


def z2_transfer(beta, shape=(2, 1, 1)):
    """Sum temporal links exactly, retaining all six Wilson face orientations."""
    sites = list(product(*(range(n) for n in shape)))
    count = len(sites)
    forward = np.empty((count, 3), dtype=int)
    for k, x in enumerate(sites):
        for d in range(3):
            y = list(x)
            y[d] = (y[d] + 1) % shape[d]
            forward[k, d] = sites.index(tuple(y))
    states = np.array(list(product((-1, 1), repeat=3*count))).reshape(-1, count, 3)
    magnetic = np.zeros(len(states), dtype=int)
    for i, j in combinations(range(3), 2):
        face = (states[:, :, i] * states[:, forward[:, i], j]
                * states[:, forward[:, j], i] * states[:, :, j])
        magnetic += face.sum(axis=1)
    weight = np.zeros((len(states), len(states)))
    weighted_electric = np.zeros_like(weight)
    for gauge in product((-1, 1), repeat=count):
        g = np.asarray(gauge)
        transported = states * (g[:, None] * g[forward])
        electric = np.einsum("kvi,lvi->kl", states, transported)
        term = np.exp(beta*electric)
        weight += term
        weighted_electric += term*electric
    magnetic_end = (magnetic[:, None] + magnetic[None, :])/2
    transfer = weight*np.exp(beta*magnetic_end)/(2**count*len(states))
    face_insertion = transfer*(magnetic_end + weighted_electric/weight)/(6*count)
    return transfer, face_insertion


def compare_true_circles(beta, m):
    transfer, face = z2_transfer(beta)
    h = m//2
    eigenvalues = np.linalg.eigvalsh(transfer)
    top = eigenvalues[-1]
    assert eigenvalues[0] > -1e-12*top
    transfer, face = transfer/top, face/top
    powers = [np.eye(len(face)), transfer]
    for _ in range(2, 3*m+1):
        powers.append(powers[-1] @ transfer)
    z = lambda n: np.trace(powers[n])
    short = powers[h]**2/z(m)
    long = powers[h]*powers[3*h]/z(2*m)
    np.testing.assert_allclose([short.sum(), long.sum()], [1, 1], atol=4e-14)
    chi = np.sum((long-short)**2/short)
    np.testing.assert_allclose(1+chi, z(m)*z(3*m)/z(2*m)**2, rtol=4e-14)
    purity = z(2*m)/z(m)**2
    coarse = expm1(-log(purity)/2)
    assert chi <= coarse + 4e-14
    mean_short = np.trace(face @ powers[m-1])/z(m)
    mean_long = np.trace(face @ powers[2*m-1])/z(2*m)
    actual = abs(mean_short-mean_long)
    sigmas = []
    for j in range((h-1)//2+1):
        width = 2*j+1
        local = (powers[j] @ face @ powers[j])/powers[width]
        marginal = powers[width]*powers[m-width]/z(m)
        np.testing.assert_allclose(np.sum(local*marginal), mean_short, atol=5e-14)
        sigma = sqrt(np.sum(marginal*(local-mean_short)**2))
        assert actual <= sqrt(chi)*sigma + 2e-14
        sigmas.append(sigma)
    assert all(a >= b-1e-14 for a, b in zip(sigmas, sigmas[1:]))
    left = (h-1)//2
    right = h-1-left
    insertion = powers[left] @ face @ powers[right]
    insertion = (insertion + insertion.T)/2
    conditioned = insertion/powers[h]
    reflected = np.trace(insertion @ insertion.T)/z(m)-mean_short**2
    variance = np.sum(short*(conditioned-mean_short)**2)
    np.testing.assert_allclose(variance, reflected, atol=3e-15)
    assert actual <= sqrt(chi*variance)+2e-14
    # Independent coupling derivative of two positive integrals.
    def seed(v):
        mat, _ = z2_transfer(v)
        vals = np.maximum(np.linalg.eigvalsh(mat), 0.)
        vals /= vals[-1]
        return 2*log(sum(vals**m))-log(sum(vals**(2*m)))
    step = 1e-5
    derivative = (seed(beta+step)-seed(beta-step))/(2*step)
    np.testing.assert_allclose(derivative, 24*m*(mean_short-mean_long), atol=2e-8)
    print(f"Z2 m={m} v={beta:.5f} purity={purity:.9g} chi2={chi:.8g} "
          f"single-circle bound={coarse:.8g} diff={actual:.8g} "
          f"conditional sds={[float(f'{s:.8g}') for s in sigmas]} "
          f"bound={sqrt(chi)*sigmas[-1]:.8g} reflected_cov={variance:.8g}")


def torus_face_trace(shape):
    """Diagonal of the periodic 2-form projection onto exact curls."""
    symbols = []
    for axis, size in enumerate(shape):
        dims = [1]*4
        dims[axis] = size
        symbols.append((4*np.sin(pi*np.arange(size)/size)**2).reshape(dims))
    laplace = sum(symbols)
    laplace[(0,)*4] = np.inf
    diagonal = np.array([np.mean((symbols[i]+symbols[j])/laplace)
                         for i, j in combinations(range(4), 2)])
    np.testing.assert_allclose(diagonal.sum(), 3*(1-1/np.prod(shape)), atol=1e-14)
    return diagonal


def maxwell_check():
    for radius, m in ((1, 8), (2, 12), (3, 16)):
        local = two_plaquette_projection(radius)[0, 0]
        diagonal = torus_face_trace((m, 2*m, 2*m, 2*m))
        leftover = diagonal-local
        assert min(leftover) >= 0
        charge = 6*(.5-local)-3/(8*m**4)
        np.testing.assert_allclose(leftover.sum(), charge, atol=2e-14)
        sd_upper = sqrt(1.5)*charge/6
        print(f"Maxwell R={radius} m={m} P_R={local:.10f} "
              f"tr Q={charge:.9g} beta*sd <= {sd_upper:.9g}")


def frozen_flux(m):
    """Two-dimensional Cartan background lifted to four periodic directions."""
    lx = 2*m
    theta = pi/m**2
    time, space = np.indices((m, lx))
    link_t = np.exp(-1j*m*theta*space*(time == m-1))
    link_x = np.exp(1j*theta*time)
    plaquette = (link_t*np.roll(link_x, -1, axis=0)
                 *np.conj(np.roll(link_t, -1, axis=1)*link_x))
    np.testing.assert_allclose(plaquette, np.exp(1j*theta), atol=2e-14)
    for direction in (0, 1):
        force = (plaquette-np.roll(plaquette, 1, axis=direction)).imag
        assert np.max(np.abs(force)) < 2e-14
    difference = 2*sin(theta/2)**2/6
    print(f"stationary SU2 Cartan flux m={m}: 96*m^4*whole-face difference "
          f"= {96*m**4*difference:.9f}")


def strong_window():
    q = Fraction(18, 100)
    estimate = 96*128**4*4*q**27/(1-q)
    assert estimate < Fraction(1, 10**9)
    print(f"true SU2, m=128, beta<=0.01: 96*m^4*conditional sd < {float(estimate):.8g}")


def certified_threshold(den, budget, mass):
    """Control all logarithms by rational series; square the final inequalities."""
    q = Fraction
    r = q(1, den)
    power = den.bit_length()-1
    a, b = log_interval(q(2))
    low, hi = log_interval(q(den, 2**power))
    logden_low, logden_hi = power*a+low, power*b+hi
    _, log1pr = log_interval(1+r)
    kup = (1+r)*((1+r*r)*log1pr+r*r*logden_hi)/(r*(1-r))
    rate = logden_low-3*kup
    kappa = 2*r*(1-r)*rate/((1+r)*(1+r*r))
    # c(U)^2 <= r, since (1+r)/sqrt(1+r*r) <= 1+r.
    assert rate > q(mass) and kappa**2 > q(budget)**2*r
    c = sqrt((1+float(r))/sqrt(1+float(r)**2)-1)
    print(f"r=1/{den}: certified budget>{budget}, mass*ell>{mass}; "
          f"evaluated budget={float(kappa)/c:.9f}, rate={float(rate):.9f}")


if __name__ == "__main__":
    compare_true_circles(log(2)/2, 8)
    compare_true_circles(log(3)/2, 12)
    maxwell_check()
    for length in (8, 32):
        frozen_flux(length)
    strong_window()
    certified_threshold(84, "0.258", "1.21418")
    certified_threshold(256, "0.305", "2.45")
