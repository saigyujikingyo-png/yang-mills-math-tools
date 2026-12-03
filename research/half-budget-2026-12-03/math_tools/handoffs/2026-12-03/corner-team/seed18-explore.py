"""Finite checks for the narrow-slab and face bounds. Python 3 + NumPy, no files."""
import math
from fractions import Fraction as F

import numpy as np


def check_constants():
    # Shifted Legendre P_n(4s-3), in increasing powers of s.
    polys = [[1], [-3, 4]]
    for n in range(1, 18):
        a = [0] * (n + 2)
        for i, c in enumerate(polys[-1]):
            a[i] -= 3 * (2*n + 1) * c
            a[i+1] += 4 * (2*n + 1) * c
        for i, c in enumerate(polys[-2]):
            a[i] -= n * c
        assert all(x % (n+1) == 0 for x in a)
        polys.append([x // (n+1) for x in a])

    def monomial(k):
        return (1 - F(1, 2**(k+1))) / (k+1)

    for n, p in enumerate(polys):
        assert sum(map(abs, p)) <= 15**n
        for m, q in enumerate(polys[:n+1]):
            ip = sum(x*y*monomial(i+j) for i, x in enumerate(p)
                     for j, y in enumerate(q))
            assert ip == (F(1, 4*n+2) if m == n else 0)
    for d in range(1, 81):
        assert sum((4*i+2) * 225**i for i in range(d+1)) <= 2700**d
        c = sum(F(16**j * math.factorial(j), d**j) for j in range(1, 4*d+1))
        assert c <= 2*64**(4*d)
        # One face times 2D possible owners of a differentiated edge, two axes.
        upper = 4*d * 3 * 2 * (576**2 * 16 * 64**4)**d
        assert math.log(upper) < 36*d
    print("Legendre degrees 0..18, Cauchy costs D=1..80, "
          f"2-60*11/(32*3*pi^2)={2-60*11/(32*3*math.pi**2):.9f}")


def check_wrap_and_odd():
    # A positive two-state transfer on even circles. C is the site covariance.
    count = 0
    for n in range(4, 42, 2):
        z = F(4, 5)
        c = [(z**j + z**(n-j))/(1+z**n) for j in range(n)]
        for w in range(1, n//2 + 1):
            g = [2*c[j] - c[(j-w) % n] - c[(j+w) % n] for j in range(n)]
            assert all(x <= 0 for x in g[w:n-w+1])
            assert sum(g) == 0
            assert sum(map(abs, g)) <= 2*(2*w-1)*g[0]
            for l in range(1, 45):
                bad = [j for j in range(max(1, l*n//w - 2), l*n//w+3)
                       if abs(j*w - l*n) < w]
                assert len(bad) <= 2
                assert all(2*j*w >= l*n for j in bad)
            count += 1
    print(f"odd and wrap, {count} pairs of periods and widths")


def check_prefix():
    n = 8
    states = ((np.arange(2**n)[:, None] >> np.arange(n)) & 1)
    spin = 2*states - 1
    p = np.exp(.43 * (spin * np.roll(spin, 1, axis=1)).sum(axis=1))
    p /= p.sum()
    # U^{-j} m as functions of all paths.
    f = lambda x: x[:, 0] + .3*x[:, 1]*x[:, 2] - .5*x[:, 4] + .1*x[:, 3]*x[:, 6]
    m = np.stack([f(np.roll(spin, j, axis=1)) for j in range(n)])
    m -= (m@p)[:, None]

    def pred(v, start, size):
        coord = np.arange(start, start+size) % n
        key = states[:, coord] @ (1 << np.arange(size))
        return (np.bincount(key, weights=p*v) / np.bincount(key, weights=p))[key]

    amp = np.array([[pred(v, -r, r+1) - pred(v, -r, r)
                     for r in range(n)] for v in m])
    amp *= np.sqrt(p/n)[None, None, :]
    norm = np.dot(m[0]**2, p)
    gain = (amp**2).sum(axis=(1, 2))/norm
    spec = np.sum(abs(np.fft.fft(amp, axis=0, norm="ortho"))**2, axis=(1, 2))/norm
    gram = m @ (p*m[0])/norm
    err = max(abs(gain.sum()-1), np.max(abs(spec - np.fft.fft(gram)/n)))
    assert err < 3e-14 and max(gain) <= sum(np.sqrt(spec))**2/n + 1e-13
    print(f"cyclic prefix norm/DFT error={err:.3g}, "
          f"max gain={max(gain):.9f}, bound={sum(np.sqrt(spec))**2/n:.9f}")


def check_full_wall():
    # 4 x 4 commuting Ising example, x=0,2 are the two complete walls.
    states = np.arange(1 << 16)
    spin = 2*((states[:, None] >> np.arange(16)) & 1).reshape(-1, 4, 4) - 1
    p = np.exp(.31 * (spin * (np.roll(spin, 1, axis=1)
                               + np.roll(spin, 1, axis=2))).sum(axis=(1, 2)))
    p /= p.sum()
    old = [0, 3, 12, 14]  # not invariant under y translation
    wall = list(range(4)) + list(range(8, 12))
    joined = sorted(set(old + wall))

    def pred(f, pins):
        key = states & sum(1 << int(i) for i in pins)
        return np.bincount(key, weights=f*p)[key] / np.bincount(key, weights=p)[key]

    def dot(v, h):
        return np.dot(v*p, h)

    def gain(v, h):
        return dot(v, h)**2/dot(h, h)

    def g(x, j=0):
        return spin[:, x, j] - spin[:, x, (j+2) % 4]

    err = 0
    a, z = pred(g(1), old), pred(g(1), joined)
    err = max(err, np.max(abs(z - pred(g(1), wall))))
    for j in range(4):
        # Translate the already projected wave by using the full-wall version.
        l = dot(g(1)-z, g(1, j)-pred(g(1, j), wall))
        r = .5*dot(g(1)-g(3), g(1, j)-g(3, j))
        err = max(err, abs(l-r))
    m = g(1) + .25*g(3) + .75*spin[:, 2, 1]
    diff = pred(m, joined)-pred(m, old)
    lhs, rhs = gain(m, g(1)-a), gain(m, g(1)-z) + dot(diff, diff)
    assert err < 1e-12 and lhs < rhs
    print(f"full-wall Gram error={err:.3g}, old gain={lhs:.9f}, upper={rhs:.9f}")


def check_frequency():
    # The time sum is exact on every finite grid. Compare the zero-mode payment
    # as well as the codimension-one and codimension-two spatial costs.
    rows = 0
    for n in (4, 6, 16, 32, 128):
        theta = 2*np.pi*np.arange(n)/n
        ux = 4*np.sin(theta/2)**2
        for nt in (4, 6, 32, 120):
            ut = 4*np.sin(np.pi*np.arange(nt)/nt)**2
            s = np.mean(1/(ux[1:, None] + ut), axis=1)
            assert np.all(s <= 1/(ux[1:]*nt) + np.pi/(4*np.sqrt(ux[1:])))
            for k in (1, 2, n//2, n+1):
                cost = np.max(s*4*np.sin(k*theta[1:]/2)**2)
                assert cost <= k**2/nt + np.pi*k/2
                rows += 1
        for p in (1, 2, 4):
            a = p/n
            z = 1/(1+ux/a**2)
            assert np.mean(z) <= 1/n + np.pi*a/4
            assert np.mean(np.sin(theta)**2*z**2) <= a**2*np.mean(z)
    print(f"magnetic grids={rows}, all inequalities passed")


def gaussian_faces(n):
    # Gaussian nearest-neighbour field of mass 1, circumference 2*pi.
    # x frequency is 1, propagation t=n/8 lattice steps.
    a = 2*np.pi/n
    k = np.arange(n)*a
    u = 4*np.sin(k/2)**2
    h = np.sin(k)**2
    g = np.zeros((3, n))
    for j in range(0, n, 64):
        e = 2*np.arcsinh(.5*np.sqrt(a*a + u[1] + u[j:j+64, None] + u))
        v = h/(2*np.sinh(e))
        s = np.exp(-(n//8)*e)
        g[:, j:j+64] = [np.mean(v, axis=1), np.mean(v*s, axis=1),
                         np.mean(v*s*s, axis=1)]
    g0, g1, g2 = g
    plane = np.sum(g1*g1/g0)/np.sum(g2)
    line = np.sum(g1)**2/(np.sum(g0)*np.sum(g2))
    assert 0 < line < plane < 1
    return plane/a**2, line/a**3


def gaussian_odd(n, w):
    # A periodic one-dimensional massive Gaussian field. The limit is taken
    # with mass below the incoming momentum scale eps, and circumference larger.
    eps = 1/n
    size = 32*n*n
    t = 2*np.pi*np.fft.fftfreq(size)
    g = 4*np.sin(t*w/2)**2 / (w*(eps**4 + 4*np.sin(t/2)**2))
    h = np.exp(-.25*(t/eps)**2)
    return np.mean(g*h)**2/(np.mean(g)*np.mean(g*h*h)*w*eps)


if __name__ == "__main__":
    check_constants()
    check_wrap_and_odd()
    check_prefix()
    check_full_wall()
    check_frequency()
    f_rows = []
    for n in (64, 128, 256, 512, 1024):
        x = gaussian_faces(n)
        print(f"4D N={n:4d}  plane/a^2={x[0]:.9f}  line/a^3={x[1]:.9f}")
        f_rows.append(x)
    assert max(abs(np.array(f_rows[-1])/f_rows[-2]-1)) < .015
    for n in (8, 16, 32, 64, 128):
        one = gaussian_odd(n, 1)
        grow = gaussian_odd(n, math.isqrt(n))
        print(f"odd n={n:3d}  w=1: {one:.9f}  w=floor(sqrt(n)): {grow:.9f}")
    assert max(abs(one-math.sqrt(2/math.pi)), abs(grow-math.sqrt(2/math.pi))) < .01
