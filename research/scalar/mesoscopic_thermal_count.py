"""Check translated-plaquette Gram bounds in the discrete Maxwell comparison."""

from itertools import product
import math

import numpy as np


def maxwell_grams(side=64, n=2):
    momenta = 2 * np.pi * np.fft.fftfreq(side)
    s = 4 * np.sin(momenta / 2)**2
    s1, s2, s3 = np.meshgrid(s, s, s, indexing="ij", sparse=True)
    omega = np.arccosh(1 + (s1+s2+s3)/2)
    transverse = np.zeros_like(omega)
    np.divide(s1+s2, 2*np.sinh(omega), out=transverse, where=omega>0)
    shape = (side,)*3
    packet = np.zeros(shape)
    for indices in product((-1, 0, 1), repeat=3):
        packet[indices] = np.prod([2 if v == 0 else 1 for v in indices]) / 64
    packet = packet - np.roll(packet, n, axis=0)
    spatial = transverse * np.abs(np.fft.fftn(packet))**2
    weights = np.array([math.comb(2*n, i) / 4**n for i in range(2*n + 1)])
    autocorrelation = np.convolve(weights, weights[::-1])

    def covariance(h):
        time = np.zeros_like(omega)
        for shift, weight in enumerate(autocorrelation, start=-2*n):
            time += weight*np.exp(-omega*abs(h+shift))
        return np.fft.ifftn(spatial*time).real

    variance = covariance(0)[0, 0, 0]

    def nonlinear(h):
        # Normalize the single-color variance to 1.
        cross = covariance(h) / variance
        return np.expm1(-1.5 * np.log1p(-(cross/2)**2)) / 8

    reflected, delayed = nonlinear(2*n), nonlinear(3*n)
    base, signal = reflected[0, 0, 0], delayed[0, 0, 0]
    threshold = -math.log(signal / (2*base))
    for width in (1, 2, 3, 4):
        centers = 4*n*np.array(list(product(range(width), repeat=3)))
        differences = centers[:, None, :] - centers[None, :, :]
        gram = reflected[tuple(differences.transpose(2, 0, 1))]
        delay = delayed[tuple(differences.transpose(2, 0, 1))]
        largest = np.linalg.eigvalsh(gram)[-1]
        row_bound = np.abs(gram).sum(axis=1).max()
        assert largest <= row_bound + 1e-12
        assert np.linalg.eigvalsh(delay).min() >= -1e-14
        assert np.linalg.eigvalsh(gram-delay).min() >= -1e-14
        shifted = delay - math.exp(-threshold)*gram
        trace_bound = np.trace(shifted) / largest
        assert trace_bound > 0.
        # Every positive direction here requires a distinct state below threshold/n.
        rank_bound = np.count_nonzero(np.linalg.eigvalsh(shifted) > 1e-12)
        assert rank_bound >= math.ceil(trace_bound - 1e-12)
        print(f"centers={len(centers):2d}  Gram norm={largest:.8g}  row bound={row_bound:.8g}"
              f"  rank below threshold >= {rank_bound}")


def exponents():
    for alpha in (.005, .02, .04, .049):
        gamma = (.5+3*alpha)/13
        d_split = 3*(gamma-alpha)
        np.testing.assert_allclose(d_split, (3/26)*(1-20*alpha))
        d = .95*d_split
        order = math.floor((2*alpha+d)/(gamma-alpha)) + 1
        rates = [.5-10*gamma, 1-16*gamma, .5-3*alpha-6*gamma,
                 order*(gamma-alpha)-2*alpha, 4*(gamma-alpha)]
        assert d < min(rates) and d < d_split
        print(f"alpha={alpha:.3f}  rank exponent={d:.6f}  cancellation order={order}")


if __name__ == "__main__":
    maxwell_grams()
    exponents()
