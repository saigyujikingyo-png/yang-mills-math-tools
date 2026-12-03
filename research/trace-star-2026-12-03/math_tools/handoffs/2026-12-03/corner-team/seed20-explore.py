"""Cross-check the two opposite reflection signs, widths and the sixth power.

Python 3 + NumPy. This script writes no files and uses no Wilson samples.
"""

from fractions import Fraction as Q
from math import pi, factorial

import numpy as np


def thresholds():
    # pi > 3.14, sin(t) >= .99t for 0 <= t <= .1
    p = Q(314, 100)
    assert Q(1, 10) ** 2 / 6 < Q(1, 100)
    assert Q(3, 128) * Q(22, 7) < Q(1, 10)
    assert Q(1, 4) + (64 / (Q(99, 100) * 3 * p)) ** 2 < 7**2
    assert 4 * Q(6, 32) == Q(3, 4)
    B = 8 * 9**3
    assert 8 * B * Q(3, 32) + 9**3 < B
    assert Q(32, 5) * 9**3 * Q(6, 32) + 2 * 9**3 < B
    # derivative bounds for the central Fourier polynomial plus either tail
    low = Q(2, 3) + Q(8, 9) + Q(16, 27)
    assert low + Q(1, 3) < 3
    assert 1 + 16 * (1 + Q(1, 4)) < 3 * 2**3
    assert Q(1, 3) + Q(8, 5) ** 4 * (Q(1, 3) + Q(1, 4 * 4**3)) < 3
    assert Q(6, 9 * 10) == Q(1, 15)
    assert 36 * (8 + Q(3, 2)) + 12 == 354
    assert 354 + 760 * Q(8, 15) < 760
    assert Q(42, 4) < Q(760, 8)
    assert Q(192, 191) < Q(101, 100)
    assert Q(101, 1600) < Q(1, 15)
    assert Q(101, 100) * Q(40, 39) * Q(60, 59) < Q(33, 32) ** 2
    assert Q(33, 32) ** 3 / (6 * p**2) < Q(1, 53)
    S = Q(303, 200) * 760 * B
    assert S < 6714965 < 126700 * 53
    old = Q(126700 * factorial(6), 32**6)
    assert old < Q(85, 1000)
    assert Q(85, 1000) < Q(292, 1000) ** 2
    gain = Q(99, 100) - (Q(1, 10) + Q(292, 1000)) ** 2
    assert gain > Q(836, 1000)
    print("Haar coefficient", S, "low-energy coefficient", S / 53)
    print("old at 16W", old, float(old), "gain above", float(gain))


def tail_and_curvature():
    z = np.exp(1j * np.linspace(0.0, pi, 4097))
    worst = -1e6
    checks = 0
    for w in [1, 2, 3, 4, 6, 8, 16, 32, 64, 128]:
        for lam in [0.0, 0.1, 0.5, 1 - 1/w, 1 - 1/(2*w),
                    0.9, 0.9999, 1 - 1e-10]:
            t = 2 * (z**w / (1 - lam*z)).real
            worst = max(worst, -t.min() / (2*w))
            assert t.min() >= -2*w - 2e-11
            checks += t.size
    y = np.geomspace(8, 1e10, 2001)
    a = 2 / (y*(y+1)*(y+2))
    b = 128 / (y*(y+8)*(y+16))
    assert abs(max(a/b) - 1/15) < 1e-15
    assert np.max(np.abs(1/y - 2/(y+1) + 1/(y+2) - a)) < 6e-17
    print("tail samples", checks, "worst ratio", worst,
          "max second-difference ratio", max(a / b))


def u(p):
    return 4*np.sin(p/2)**2


def test_mirrors():
    rng = np.random.default_rng(20261203)
    x, y, z, t = rng.uniform(-pi, pi, (4, 10001))

    def test(g, sign):
        v = g(x, y)
        assert np.max(np.abs(g(-x, y) - sign*v)) < 1e-14
        assert np.max(np.abs(g(x, -y) - sign*v)) < 1e-14
        assert np.max(np.abs(g(y, x) + sign*v)) < 1e-14
        assert np.max(np.abs(g(-y, -x) + sign*v)) < 1e-14

        def f(X, Y):
            return g(X, Y)**2 / (u(X) + u(Y) + u(z) + u(t))

        qp, qm = x+y, x-y
        assert np.max(np.abs(u(qp) + u(qm) - 2*(u(x) + u(y)) + u(x)*u(y))) < 3e-14
        fbar = (f(x, y) + f(x+pi, y+pi)) / 2
        q1 = (qp + pi) % (2*pi) - pi
        q2 = (qm + pi) % (2*pi) - pi
        X, Y = (q1+q2)/2, (q1-q2)/2
        assert np.max(np.abs(fbar - (f(X, Y)+f(X+pi, Y+pi))/2)) < 3e-14
        return np.max(np.abs(fbar - f(x, y)))

    print("omitting alias, largest errors", test(lambda x, y: u(x)-u(y), 1),
          test(lambda x, y: 4*np.sin(x)*np.sin(y), -1))


def shell():
    # k_i=2 sin(p_i/2), k=R*n.  Use polar coordinates and normalized Haar.
    g, w = np.polynomial.legendre.leggauss(30)
    c = g[None, :, None]
    phi = (2*pi/48) * np.arange(48)[None, None, :]
    X, Y = np.sqrt(1-c*c)*np.cos(phi), np.sqrt(1-c*c)*np.sin(phi)
    target = 1 / (90*pi*pi)
    for r in [0.25, 0.0625, 0.015625, 0.00390625]:
        R = 2*np.sinh(r/2)
        k = R * (g[:, None, None]+1)/2
        jac = 1/np.sqrt((1-(k*X/2)**2)*(1-(k*Y/2)**2)*(1-(k*c/2)**2))
        den = 2*k*np.sqrt(1+k*k/4)
        area = (R/2)*w[:, None, None]*w[None, :, None]*(2*pi/48)
        ans = np.sum(area * jac * k**6 * (X**2-Y**2)**2 / den) / (2*pi)**3
        print("r", r, "sixth-order coefficient", ans/r**6)
    assert abs(ans/r**6/target-1) < 1e-5


def trial():
    # Quadrature of the compact spatial-average witness in the free field.
    # The even Gauss grid avoids the origin. Compress large p with a tangent.
    g, w = np.polynomial.legendre.leggauss(90)
    for bare in [0.0, 1.0]:
        for n in [16, 64, 256]:
            L = n if bare == 0 else int(np.sqrt(n))
            a = np.arctan(pi*L)
            p = np.tan(a*g)/L
            w1 = a*w/(L*np.cos(a*g)**2)/(2*pi)
            y = np.sin((L + .5)*p)/((2*L+1)*np.sin(p/2))
            s = u(p)
            mass = bare*bare + s[:, None, None] + s[None, :, None] + s[None, None, :]
            E = 2*np.arcsinh(np.sqrt(mass)/2)
            V = np.exp(-n*(E - 2*np.arcsinh(bare/2)))
            F = (y[:, None, None]*y[None, :, None]*y[None, None, :])**4
            d = w1[:, None, None]*w1[None, :, None]*w1[None, None, :]
            d = d*(s[:, None, None]-s[None, :, None])**2/(2*np.sinh(E))
            score = np.sum(d*F*V)**2/(np.sum(d*F**2)*np.sum(d*V**2))
            assert 1e-4 < score <= 1+1e-12
            print("free trial, bare", bare, "n", n, "L", L, "score", score)


if __name__ == "__main__":
    thresholds()
    tail_and_curvature()
    test_mirrors()
    shell()
    trial()

