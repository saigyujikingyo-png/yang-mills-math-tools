"""Finite tests for the nonzero shifted zone in (305), and the exponents.

The response is evaluated twice: by shifted spatial finite differences of
separable plaquette tables and independently by trigonometric multipliers.
The lower comparison uses explicit elementary cosine estimates on the
shifted period cell. This tests normalizations and parity at finite sizes.
"""
from fractions import Fraction as Fr
from itertools import product
from math import ceil, log, pi, sqrt

import numpy as np


def powers(v, k):
    q = np.ones(1)
    for _ in range(k):
        q = np.convolve(q, v)
    return q


def physical_corr(f, b, h, diff):
    if diff:
        f = np.diff(np.pad(f, 1))
        b = np.diff(np.pad(b, 1))
    offsets = np.arange(-2, 3)*h
    # The two intervals have the same center modulo one. Always represent
    # coefficients by their centered, possibly translated, integer arrays.
    values = np.correlate(f, b, "full")
    assert len(values) % 2 == 1
    values = np.pad(values, 2*h)
    return values[len(values)//2+offsets]


def fourier_corr(length, order, h, bump, square, diff):
    # This grid is larger than the total support diameter including all
    # shifts. Thus each periodic trapezoid integral is the exact Fourier
    # coefficient of the trigonometric polynomial, up to floating point.
    n = 2**ceil(log(8*(order*length+length+len(bump)+5*h), 2))
    x = np.fft.fftfreq(n)
    phi = np.sinc(length*x)/np.sinc(x)
    u = np.fft.fft(bump, n)
    multiplier = phi**(order+order % 2)*abs(u)**2/h
    if square:
        multiplier *= length*phi**2
    if diff:
        multiplier *= 4*np.sin(pi*x)**2
    coeff = np.fft.ifft(multiplier)
    assert max(abs(coeff.imag)) < 1.e-12
    return coeff.real[np.arange(-2, 3)*h]


def test_order(length, order, spacing):
    h = length*ceil(spacing*sqrt(order/log(order)))
    radius = max(1, int(h/128))
    points = np.arange(-radius, radius+1)
    # Discrete tent with strict interior support +/- h/64.
    bump = (1-abs(points)/(radius+1))
    assert 2*radius+2*length < h/8
    kernel = np.ones(length)/length
    user = powers(kernel, order)
    direction = np.convolve(np.correlate(bump, bump, "full")/h,
                            powers(kernel, order % 2))
    via_space, via_fourier = [], []
    for square, diff in ((False, False), (True, False), (True, True)):
        p, q = user, direction
        if square:
            p, q = np.convolve(p, np.ones(length)), np.convolve(q, kernel)
        via_space.append(physical_corr(p, q, h, diff))
        via_fourier.append(fourier_corr(length, order, h, bump, square, diff))
    sites = np.array(list(product(range(3), repeat=4)))
    offset = (sites[:, None, :]-sites[None, :, :]+2).transpose(2, 0, 1)

    def response(tables):
        perp, square, edge = (v[offset] for v in tables)
        return (order*(edge[0]*square[1]+square[0]*edge[1])*perp[2]*perp[3])

    first, second = response(via_space), response(via_fourier)
    gap = float(np.linalg.eigvalsh(first)[0])
    residual = float(np.max(abs(first-second)))
    assert residual < 1.e-10*gap
    # Lower bound on theta in (2 pi/h)e1 + [-pi/h,pi/h]^4.
    small = np.cos(3*pi*(length-1)/(2*h))
    bump_low = bump.sum()*np.cos(3*pi*radius/h)
    lower = (order*4*np.sin(pi/(2*h))**2 *
             length**2*small**4 *
             small**(4*(order+order % 2)) *
             bump_low**8/h**8)
    assert 0 < lower <= gap
    return h, gap, float(lower), residual


def check_exponents():
    w = Fr(17, 48)
    t = 3*w-1
    kl = 8*w-3
    eps0 = Fr(1, 256)
    score = -Fr(1, 32)+2*eps0
    assert t == Fr(1, 16)
    assert kl == -Fr(1, 6)
    assert score == -Fr(3, 128)
    # Upper number of coefficients per volume gives J^-2 log^3 J.
    entropy = (-4*Fr(1, 2), 5-4*Fr(1, 2))
    # Independent walls, m centers per cell, log J information per center.
    assert entropy == (-2, -2+4+1)
    return str(t), str(kl), str(score), tuple(map(str, entropy))


if __name__ == "__main__":
    for length, order, spacing in ((3, 31, 9), (3, 32, 9), (5, 127, 9),
                                   (5, 128, 9), (7, 511, 9), (3, 4095, 1.5)):
        print("L J, h, spectral bottom, zone lower and space-frequency residual",
              length, order, test_order(length, order, spacing))
    print("SNR, KL, annulus and density exponents", check_exponents())
