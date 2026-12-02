"""Schur, transfer and transverse curvature checks for the Wilson Hessian."""

from itertools import product
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss


def hat(k):
    return 2*np.sin(k/2)


def wall_precision(R, omega, kappa, q_sq=0):
    lam = 2*np.arcsinh(np.sqrt(hat(omega)**2+q_sq)/2)
    kappa = np.asarray(kappa)
    if lam == 0:
        return hat(kappa)**2/R
    # cosh(x)-cos(k) written without cancellation at small frequencies.
    return 4*np.sinh(lam)*(np.sinh(R*lam/2)**2+np.sin(kappa/2)**2)/np.sinh(R*lam)


def schur_checks():
    for R in (1, 2, 3, 5):
        n = 4*R
        c = np.eye(n)-np.roll(np.eye(n), 1, axis=0)
        wall = np.arange(0, n, R)
        inside = np.setdiff1d(np.arange(n), wall)
        kappa = 2*pi*np.arange(4)/4
        fourier = np.exp(1j*np.outer(np.arange(4), kappa))/2
        for omega, q_sq in [(0, 0), (pi/3, 0), (0.28, 0.17)]:
            mat = c.T @ c + (hat(omega)**2+q_sq)*np.eye(n)
            coarse = mat[np.ix_(wall, wall)].copy()
            if len(inside):
                wi = mat[np.ix_(wall, inside)]
                coarse -= wi @ np.linalg.solve(mat[np.ix_(inside, inside)], wi.T)
            eigen = wall_precision(R, omega, kappa, q_sq)
            assert np.allclose(coarse, (fourier*eigen) @ fourier.conj().T)
            if R == 2 and omega == pi/3:
                assert np.allclose(eigen, (7-2*np.cos(kappa))/3)
            if omega == q_sq == 0:
                removed = np.linalg.pinv(mat)[np.ix_(wall, wall)]
                assert np.isclose(np.sum(removed)/4, (R*R-1)/(12*R))
            for k, ev in zip(kappa, eigen):
                if ev > 1e-14:
                    p = (k+2*pi*np.arange(R))/R
                    aliases = np.mean(1/(hat(omega)**2+q_sq+hat(p)**2))
                    assert np.isclose(1/ev, aliases)
    print("Schur complements, fine-grid zero-mode constraint and aliases checked")


def time_check(R=3, nt=24):
    k, q = 2*pi/5, 2*pi/11
    q_sq = hat(q)**2
    om = 2*pi*np.arange(nt)/nt
    cov = np.fft.ifft([q_sq/wall_precision(R, w, k, q_sq) for w in om]).real
    p = (k+2*pi*np.arange(R))/R
    en = 2*np.arcsinh(np.sqrt(q_sq+hat(p)**2)/2)
    for t, observed in enumerate(cov):
        images = (np.exp(-en*t)+np.exp(-en*(nt-t)))/(1-np.exp(-en*nt))
        expected = q_sq*np.mean(images/(2*np.sinh(en)))
        assert np.isclose(observed, expected, rtol=1e-10)
    print(f"finite-time curvature DFT and transfer sum checked at {nt} separations")


def mask_check():
    rng = np.random.default_rng(1041)
    for length, R in ((6, 2), (6, 3), (8, 4)):
        fields = rng.normal(size=(2, 3, length, length, length))
        means = fields.mean(axis=(2, 3, 4))
        modes = np.fft.fftn(fields, axes=(2, 3, 4))/length**3
        aliases = []
        for normal in range(3):
            for ell in range(1, R):
                k = [0]*3
                k[normal] = ell*(length//R)
                aliases.append((normal, ell, modes[(slice(None), normal, *k)]))
        wall_products = []
        for offset in product(range(R), repeat=3):
            walls = np.zeros(2)
            for normal in range(3):
                selected = range(offset[normal], length, R)
                block = np.take(fields[:, normal], selected, axis=1+normal)
                walls += block.mean(axis=(1, 2, 3))/3
            reconstructed = means.mean(axis=1).astype(complex)
            for normal, ell, mode in aliases:
                phase = np.exp(2j*pi*ell*offset[normal]/R)
                reconstructed += phase*mode/3
            assert np.allclose(walls, reconstructed)
            wall_products.append(walls[0]*walls[1])
        predicted = np.prod(means.mean(axis=1))
        for _, _, (first, second) in aliases:
            predicted += (first.conjugate()*second).real/9
        assert np.isclose(np.mean(wall_products), predicted)
    print("exact translated-mask identity checked on arbitrary pairs of fields")


def scaled_quadrature(R, n, colours=3, order=44):
    """Compute R n^5 times the infinite-space covariance, in scaled octants."""
    nodes, weights = leggauss(order)

    def grid(cap):
        end = min(24.0, cap)
        return (nodes+1)*end/2, weights*end/2

    u, wu = grid(pi*n/R)
    v, wv = grid(pi*n)
    x, y, z = u[:, None, None]/n, v[None, :, None]/n, v[None, None, :]/n
    q_sq = hat(y)**2+hat(z)**2
    kernel = np.zeros((order, order, order))
    for l in range(R):
        en = 2*np.arcsinh(np.sqrt(hat(x+2*pi*l/R)**2+q_sq)/2)
        kernel += n*q_sq*np.exp(-n*en)/(2*np.sinh(en))
    norm = 2*colours*8/(2*pi)**3
    single = norm*np.einsum("i,j,k,ijk->", wu, wv, wv, kernel**2)
    # Distinct normal masks share only total momentum zero.
    x = v[:, None, None]/n
    en = 2*np.arcsinh(np.sqrt(hat(x)**2+q_sq)/2)
    cross = n*hat(x)*hat(y)*np.exp(-n*en)/(2*np.sinh(en))
    other = norm*np.einsum("i,j,k,ijk->", wv, wv, wv, cross**2)
    return single, single+2*other


if __name__ == "__main__":
    schur_checks()
    time_check()
    mask_check()
    limits = (3/(10*pi*pi), 3/(8*pi*pi))
    print("scaled asymptotic coefficients", limits)
    for step in (8, 32, 128):
        values = scaled_quadrature(4, step)
        print(f"R=4, n={step}, single and cubic scalar", values)
    assert np.allclose(values, limits, rtol=0.001)
