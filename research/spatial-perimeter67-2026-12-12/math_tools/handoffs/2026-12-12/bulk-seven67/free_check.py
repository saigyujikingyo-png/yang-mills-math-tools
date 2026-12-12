"""Free-field checks with full mode multiplicity and the even time sublattice."""
from itertools import product
from math import pi

import numpy as np

from active_check import close


def even_modes(length, spacing, mass):
    all_t = np.arange(-length//4, length//4)
    all_x = np.arange(-length//2, length//2)
    k = np.asarray(list(product(all_x, all_x, all_x, all_t)))
    norm = 1. + .5*(spacing*mass)**2
    rho = np.cos(2*np.pi*k[:, 3]/length)
    rho /= norm + 2*(np.sin(np.pi*k[:, :3]/length)**2).sum(axis=1)
    return k, np.maximum(rho, 0.)


def precision():
    length = 4
    sites = np.arange(length**4).reshape((length,)*4)
    ids = [sites[:, :, :, i::2].ravel() for i in (0, 1)]
    even, odd = ids
    spacing, mass = .7, 1.35
    d = np.eye(sites.size)*(8 + (spacing*mass)**2)
    for axis in range(4):
        for step in (+1, -1):
            d[sites.ravel(), np.roll(sites, step, axis=axis).ravel()] -= 1
    precision_even = d[np.ix_(even, even)]
    cross = d[np.ix_(even, odd)]
    covariance = np.linalg.inv(d)[np.ix_(even, even)]
    # Same diagonal precision on both time parities.
    conditional = -np.linalg.solve(precision_even, cross)
    evolution = conditional @ np.linalg.solve(precision_even, -cross.T)
    k, rho = even_modes(length, spacing, mass)
    close(np.linalg.eigvalsh(evolution), np.sort(rho**2))
    count = 0
    err = 0.
    for steps in (1, 2, 3):
        power = np.linalg.matrix_power(evolution, steps)
        crosscov = power @ covariance
        joint = np.block([[covariance, crosscov.T], [crosscov, covariance]])
        logdet = 2*np.linalg.slogdet(covariance)[1] - np.linalg.slogdet(joint)[1]
        q = rho**(4*steps)
        z = -np.log1p(-q).sum()
        close(logdet, z)
        base = np.arange(len(even)).reshape(length, length, length, length//2)
        eye = np.eye(len(even))
        for displacement in ((0, 0, 0, 0), (0, 1, 0, 2),
                             (1, 1, 1, 0), (2, 1, 0, 2)):
            t = list(displacement)
            t[-1] //= 2
            idx = np.roll(base, tuple(-i for i in t), axis=tuple(range(4))).ravel()
            sign, ld = np.linalg.slogdet(eye - (power @ power)[idx])
            assert sign > 0
            predicted = np.prod((1-q)/(1-q*np.exp(2j*pi*(k @ displacement)/length)))
            assert predicted.real > 0
            close(predicted.imag, 0.)
            err = max(err, abs(predicted.real - np.exp(-ld-z)))
            count += 1
    print("Full Gaussian precision / shifts / worst Fourier trace error", len(even), count, err)


def continuum():
    # Two independent evaluations of the theta sum at fixed R.
    r, mass, clock = 5., .45, 1.375
    ix = np.arange(-15, 16, dtype=float)
    levels = (2*pi/r)**2 * ix**2
    fixed = np.zeros((len(ix),)*4)
    for i in range(4):
        shape = [1]*4
        shape[i] = len(ix)
        fixed += levels.reshape(shape)
    first = -np.log1p(-np.exp(-clock*(mass**2 + fixed)/2)).sum()
    power = np.arange(1, 400)[:, None]
    second = ((np.exp(-clock*power*levels/2).sum(axis=1, keepdims=True)**4) *
              np.exp(-clock*power*mass**2/2) / power).sum()
    close(first, second)
    err, lattice_err = [], []
    for length in (8, 16, 32, 64, 128, 256):
        spacing = r/length
        n = round(clock/(2*spacing**2))
        # Compare against the continuum at both the exact and rounded clocks.
        actual_clock = 2*n*spacing**2
        aligned = -np.log1p(-np.exp(-actual_clock*(mass**2 + fixed)/2)).sum()
        us = np.arange(-length//2, length//2)
        den = 2*np.sin(np.pi*us/length)**2
        den2 = 1+.5*(spacing*mass)**2 + den[:, None] + den[None, :]
        t = np.maximum(0., np.cos(2*pi*np.arange(-length//4, length//4)/length))**(2*n)
        # Chunk the 3D array and skip individually negligible terms.
        approx = 0.
        for d in den:
            dx = (den2+d).ravel() ** (-2*n)
            density = dx[dx > 1.e-27]
            approx -= np.log1p(-density[:, None]*t).sum()
        err.append(abs(approx-first))
        lattice_err.append(abs(approx-aligned))
        assert err[-1] <= lattice_err[-1] + abs(aligned-first) + 1e-10
    assert err[-1] < err[0]/500
    assert np.all(np.array(lattice_err[1:]) < .4*np.array(lattice_err[:-1]))
    print("Fixed-box continuum trace / total and same-clock errors", first, err, lattice_err)


def scale():
    # Exact positive theta-series evaluation at logarithmic time.
    ratio = []
    for r in (8, 16, 32, 64, 128):
        mass, t = 1./r, 2*np.log(r)
        a = t*mass**2/2
        k = np.arange(-r, r+1, dtype=float)
        b = np.arange(1, 8*r+1, dtype=float)
        theta = np.exp(-2*pi**2*t/(r*r)*np.outer(b, k**2)).sum(axis=1)
        # Sum the spatial zero contribution analytically.
        free = -np.log1p(-np.exp(-a)) + (np.exp(-a*b)*(theta**4-1)/b).sum()
        leading = (r**4/(2*pi*t)**2) * (np.exp(-a*b)/b**3).sum()
        ratio.append(free/leading)
    assert abs(ratio[-1]-1.) < .0005
    print("m=1/R, T=2log R, ratios to four-dimensional leading term", ratio)


def run():
    precision()
    continuum()
    scale()


if __name__ == "__main__":
    run()
