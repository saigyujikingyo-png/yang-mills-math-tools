#!/usr/bin/env python3
"""Numerical controls for seed14-sources. Uses only NumPy, writes no files."""
from math import erf, exp, log, pi, sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss


def nodes(n, a, b):
    z, w = leggauss(n)
    return a + (b - a) * (z + 1) / 2, w * (b - a) / 2


def continuum(t, n):
    """3 spatial dimensions, uniform mass on [1,2], fixed transverse step 1."""
    # Scale out e^{-t} in the response and e^{-2t} in the denominator.
    y, wy = nodes(n, 0, 16)
    x, wx = nodes(n, 0, min(t, 56))
    p = y / sqrt(t)
    w = np.sqrt((1 + x[None, :] / t)**2 + p[:, None]**2)
    r = np.sqrt(4 + p**2)
    delta = (2*x[None, :] + x[None, :]**2/t + y[:, None]**2)/(w + 1)
    m = wx[None, :] / (2 * t * w)
    radial = wy * p**2 * (1 - np.sinc(p / pi)) * np.sinc(.1 * p / pi)**12
    u = m * np.exp(-delta)
    denom = radial @ np.sum(m * np.exp(-2 * delta), axis=1)
    h = u * (w + r[:, None])
    up = np.sum(h[:, :, None] * h[:, None, :]
                / (w[:, :, None] + w[:, None, :]), axis=(1, 2))
    # Past covariance has no large-t cutoff. Integrate the full [1,2].
    a, wa = nodes(n, 1, 2)
    wa0 = np.sqrt(p[:, None]**2 + a[None, :]**2)
    ans = []
    for count in (1, 5, 17):
        tau = np.linspace(0, 1, count)
        arg = tau[None, :, None]
        rhs = np.sum(u[:, None, :] * np.exp(-arg * w[:, None, :]), axis=2)
        kernel = np.sum((wa / (2 * wa0))[:, None, :]
                        * np.exp(-arg * wa0[:, None, :]), axis=2)
        idx = np.abs(np.subtract.outer(np.arange(count), np.arange(count)))
        cov = kernel[:, idx]
        sol = np.linalg.solve(cov, rhs[..., None])[..., 0]
        gain = (rhs * sol).sum(axis=1)
        assert np.min(up - gain) > -2e-14
        ans.append(t * (radial @ gain) / denom)
    ans.append(t * (radial @ up) / denom)
    assert np.min(np.diff(ans)) > -1e-11
    return np.asarray(ans)


def smooth_limit(order, w=.25, b=1.0, m=1.0):
    """Radial spacetime bump (1-|x|^2/w^2)_+^6 in 3+1 dimensions."""
    s, ds = nodes(order, -1, 1)
    a, da = nodes(order, 0, 1)
    f = lambda u: (1-u*u)**7.5
    # For the absolute value at s=r use two copies of the lower triangle.
    r = -1 + (s[:, None] + 1) * a[None, :]
    r1 = np.sum(f(s) * ds * np.exp(m*w*s))
    r2 = 2 * np.sum((ds * f(s) * (s+1))[:, None] * da[None, :]
                    * f(r) * np.exp(-m*w*(s[:, None]-r)))
    gamma = exp(-2*m*w) * r1**2 / r2
    assert 0 < gamma < 1
    return gamma, (gamma*erf(sqrt(m)*b))**2


def matched_3d():
    """Exact same separated two-point, integrated as a continuum of masses."""
    z, dz = nodes(100, 0, 48)
    err = 0.0
    for r in (.07, .5, 1, 2, 4, 12):
        sq = 2 * (exp(-r) / (4*pi*r))**2
        mix = np.sum(dz * np.exp(-2*r-z)) / (8*pi*pi*r*r)
        err = max(err, abs(mix/sq-1))
    assert err < 3e-13
    return err


def replica():
    """Binary noisy observation of a fair label. Projection keeps no bit."""
    from math import comb
    err = 0.0
    for prob in (.55, .7, .94):
        mi = log(2) + prob*log(prob) + (1-prob)*log(1-prob)
        for n in (1, 2, 5, 12):
            k, iw = 0., 0.
            for j in range(n+1):
                a = prob**j * (1-prob)**(n-j)
                b = prob**(n-j) * (1-prob)**j
                c = (a+b)/2
                k += comb(n,j) * c * log(c * 2**n)
                iw += comb(n,j) * (a*log(a/c)+b*log(b/c))/2
            err = max(err, abs(n*mi-k-iw))
            assert (2*prob-1)**2 <= 2*(log(2)+k)/n + 1e-13
    assert err < 1e-13
    return err


if __name__ == "__main__":
    print("t times ratio, 1 / 5 / 17 time samples / all-past upper")
    for t in (16, 64, 256, 1024, 4096):
        a, b = continuum(t, 64), continuum(t, 96)
        assert np.max(abs(a-b)) < 1e-8
        print(f"{t:4d}", *(f"{x:.9f}" for x in b), "diff=%.2g" % np.max(abs(a-b)))
    print("first and last limits", 2/log(2), 4.5)
    a, b = smooth_limit(40), smooth_limit(80)
    assert max(abs(u-v) for u, v in zip(a, b)) < 2e-13
    print("fixed bump temporal factor and two-packet fraction", *b)
    print("3D equal two-point max relative error", matched_3d())
    print("replica identity max absolute error", replica())
