"""Transverse differences, translation rank, and the critical logarithmic circle."""

from math import comb, log, pi

import numpy as np
from scipy.special import kve


def transverse_circle_check():
    rng = np.random.default_rng(13701)
    energies = np.array([0., .0003, .017, .071, .28, .63, 1.1])
    first = rng.normal(size=(7, 7)) + 1j*rng.normal(size=(7, 7))
    second = rng.normal(size=(7, 7)) + 1j*rng.normal(size=(7, 7))
    width, step = 3, 2
    checked = 0
    for period in (160, 240, 384):
        whole = period - 2*width
        z = np.exp(-period*energies).sum()

        def contraction(r, matrix):
            weight = np.exp(-energies[:, None]*(whole-r) - energies[None, :]*r)
            return np.sum(weight*matrix)/z

        for gap in (40, whole//2, whole-43):
            other = whole-gap
            radius = min(gap, other)
            mixed = sum((-1)**(i+j)*comb(2, i)*comb(2, j)
                        * contraction(gap + (i-j)*step, first*second.T)
                        for i in range(3) for j in range(3))
            differences = energies[:, None]-energies[None, :]
            multiplier = (2*np.sinh(step*differences/2))**4
            exact = contraction(gap, multiplier*first*second.T)
            np.testing.assert_allclose(mixed, exact, rtol=4e-9, atol=2e-13)
            short = 4
            norm_a = max(contraction(r, np.abs(first)**2) for r in (short, whole-short))
            norm_b = max(contraction(r, np.abs(second.T)**2) for r in (short, whole-short))
            # R/2 - floor error - 2b >= R/4 under the condition in the note.
            upper = 2*(16/np.e)**4*(step/radius)**4*np.sqrt(norm_a*norm_b)
            assert abs(exact) <= upper
            checked += 1
    print(f"Transverse periodic trace and fourth-order bound: {checked} separations")


def lattice_frame(size):
    k = 2*pi*np.fft.fftfreq(size)
    d = 4*np.sin(k/2)**2
    ksq = d[:, None, None]+d[None, :, None]+d[None, None, :]
    omega = 2*np.arcsinh(np.sqrt(ksq+size**-2)/2)
    sigma = 2.
    spectrum = ((np.exp(-sigma*omega)+np.exp(-(size-sigma)*omega))
                / (2*np.sinh(omega)*(-np.expm1(-size*omega))))
    symbol = spectrum*(d[:, None, None]*d[None, :, None]*d[None, None, :])**2
    gram = np.fft.ifftn(symbol).real
    norm = np.max(symbol)
    row_sum = np.abs(gram).sum()
    assert norm <= row_sum + 1e-12
    low = omega < .95
    rank = np.count_nonzero(low)
    weight = symbol[low].sum()/size**3
    assert weight <= rank*norm/size**3
    print(f"4D Gaussian, P={size:2d}, mass=1/P: Gram norm={norm:.7f}, "
          f"absolute row sum={row_sum:.7f}, low rank={rank}, local low weight={weight:.6g}")


def bulk_log_z(size, inverse_temperature):
    """Free gas with m=1. Integrate momentum and keep nine Bose images."""
    ell = np.arange(1, 10)
    t = inverse_temperature
    terms = kve(2, ell*t)*np.exp(-(ell-1)*t)/ell**2
    return np.exp(3*log(size)-t)*np.sum(terms)/(2*pi**2*t)


def critical_bose_gas():
    # m=1, inverse temperature t=3 log(P), in physical units.
    for size in (12., 24., 48.):
        t = 3*log(size)
        modes = np.arange(-50, 51)
        square = (2*pi*modes/size)**2
        energy = np.sqrt(1+square[:, None, None]+square[None, :, None]+square[None, None, :])
        log_z = -np.log1p(-np.exp(-t*energy)).sum()
        log_z_double = -np.log1p(-np.exp(-2*t*energy)).sum()
        scalar_u = np.exp(log_z_double-2*log_z)
        soft_weight = np.exp(-t/size)
        spectator_u = (1+soft_weight**2)/(1+soft_weight)**2
        bulk = bulk_log_z(size, t)
        assert abs(log_z-bulk) < .02*bulk
        print(f"Massive free gas, P={size:g}, critical circle: log Z={log_z:.8f}, "
              f"purity={scalar_u:.8f}, with soft spectator={scalar_u*spectator_u:.8f}")
    for t in (30., 100., 300.):
        bulk = kve(2, t)/(2*pi**2*t)
        ratio = bulk*(2*pi*t)**1.5
        assert 1 < ratio < 1+2/t
        print(f"Critical bulk log Z / Laplace leading term, t={t:g}: {ratio:.7f}")


if __name__ == "__main__":
    transverse_circle_check()
    for spatial_size in (24, 48, 80):
        lattice_frame(spatial_size)
    critical_bose_gas()
