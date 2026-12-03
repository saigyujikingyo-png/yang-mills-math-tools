"""Offline checks for uniform strong-coupling time tables.

The finite matrices and the radial example are exact integral formulas.
The last check is a one-dimensional stress test of the change of variables.
"""

from math import exp, lgamma, pi, sqrt

import mpmath as mp
import numpy as np
from scipy.special import gammainc, gammaincc


def gram(q, a):
    n = len(q)
    return mp.matrix([[mp.gamma(a+1)/(x+y)**(a+1) for y in q] for x in q])


def max_quotient(h, g):
    u = mp.cholesky(g)**-1
    a = u * h * u.T
    eig = mp.eigsy((a+a.T)/2, eigvals_only=True)
    return eig[len(eig)-1]


def allpass():
    with mp.workdps(65):
        q = [mp.mpf(v)/100 for v in (50, 57, 76, 88, 100)]
        c = mp.matrix([2, -5, 4, 3, -2])
        d = mp.matrix([2*x * mp.fprod((y+x)/(y-x) for y in q if y != x)
                       * sum(c[j]/(y+x) for j, y in enumerate(q)) for x in q])
        g, g1 = gram(q, 0), gram(q, 1)
        diff = abs((c.T*g*c-d.T*g*d)[0])
        assert diff < mp.mpf("1e-48")

        def delay(w):
            h = sum(c[j]/(x+mp.j*w) for j, x in enumerate(q))
            return abs(h)**2 * sum(2*x/(x*x+w*w) for x in q)
        total = mp.quad(delay, [0, 1, mp.inf])/mp.pi
        err = abs(total - (c.T*g1*c+d.T*g1*d)[0])
        assert err < mp.mpf("1e-48")
        print("all-pass norm and first-moment errors", mp.nstr(diff, 4), mp.nstr(err, 4))


def tables():
    # The last two columns allow arbitrary real coefficients, including
    # cancellation at colliding time nodes. Normal equations are evaluated
    # with considerably more precision than their condition loss.
    with mp.workdps(400):
        a = mp.mpf("1.5")
        for k, step in ((2, "1e-12"), (4, ".12"), (6, "1e-7"), (10, ".04"),
                        (12, ".00001")):
            q = [mp.mpf(".5")+mp.mpf(step)*i for i in range(k)]
            g, h = gram(q, a), gram(q, a+1)
            m = max_quotient(h, g)
            deriv = max_quotient(mp.diag(q)*h*mp.diag(q), g)
            assert m <= 10*k and deriv <= 5*k
            # Orthogonal projection to 3K Laguerre functions, far fewer
            # than needed for the coarse analytic tail estimate.
            rows = []
            for j in range(3*k):
                const = mp.sqrt(mp.gamma(j+a+1)/mp.factorial(j))
                rows.append([const*(v-.5)**j/(v+.5)**(j+a+1) for v in q])
            b = mp.matrix(rows)
            tail = max_quotient(g-b.T*b, g)
            assert -mp.mpf("1e-42") <= tail < mp.mpf(".02")
            print("K, spacing, <x>/K, derivative/K, 3K tail",
                  k, step, *(mp.nstr(v, 8) for v in (m/k, deriv/k, tail)))


def angular_fraction(k, a):
    # u_y |u|^{2(K-1)} exp(-|u|^2/2).  Squared radius has law Gamma(2K+1/2,1).
    b = 2*k+.5

    def upper(j):
        return exp(lgamma(b-j)-lgamma(b))*gammaincc(b-j, a*a)

    return gammainc(b, a*a) + 1.5*a*upper(.5)-.5*a**3*upper(1.5)


def widths():
    for k in (1, 4, 16, 64, 256, 1024):
        small = angular_fraction(k, .5)
        large = angular_fraction(k, .5*sqrt(k))
        assert small >= .5*min(1., .5/sqrt(40*k))
        assert large >= .5*min(1., .5/sqrt(40))
        print("K, fixed slab, sqrt(K) times fixed, broad slab",
              k, *(round(v, 8) for v in (small, sqrt(k)*small, large)))
    assert abs(sqrt(k)*small - 3/(4*sqrt(2))) < .0003
    assert abs(large-(1.5/(2*sqrt(2))-.5/(2*sqrt(2))**3)) < .0003


def window_stress():
    # Gamma(p)=p+p^3. In scaled frequency y=p/sqrt(K/T) the wave can
    # accumulate phase K^2/T while its translated overlap remains stable.
    for k, t in ((24, 400), (100, 1000), (400, 5000), (1800, 45000)):
        r = k/t
        y = np.linspace(-4., 4., 60001)

        def wave(y, warp):
            x = y+warp*r*y**3
            return np.sqrt(1+3*warp*r*y*y)*np.exp(-4*(x-1)**2+1j*k*x)

        def corr(a, b):
            return np.vdot(a, b)/np.linalg.norm(a)/np.linalg.norm(b)

        orig, warped = wave(y, 0), wave(y, 1)
        c = abs(corr(orig, warped))
        u = .5/k
        d = abs(corr(orig, wave(y+u, 0))-corr(warped, wave(y+u, 1)))
        assert d < 2*r
        print("K, T, profile overlap, window error", k, t, round(c, 8), round(d, 8))
    assert c < .01 and d < .08


if __name__ == "__main__":
    allpass()
    tables()
    widths()
    window_stress()
