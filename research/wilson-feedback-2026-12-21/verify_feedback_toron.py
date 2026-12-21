"""Checks for FT1–FT18, finite identities only. No sampling of Wilson fields."""
from itertools import product
import numpy as np


def ranks():
    counts = []
    for shape in [(4, 4, 4), (4, 6, 5), (7, 7, 7)]:
        v = int(np.prod(shape))
        r = 0
        for mode in product(*map(range, shape)):
            p = np.exp(2j*np.pi*np.asarray(mode)/shape)-1
            curl = np.array([[p[1], -p[0], 0],
                             [p[2], 0, -p[0]],
                             [0, p[2], -p[1]]])
            r += 3*np.linalg.matrix_rank(curl, tol=1e-10)
        assert r == 6*(v-1) and 9*v-r == 3*(v-1)+9
        counts.append((shape, r))
    print("FT2 space shapes and positive ranks", counts)


def angles(rng):
    # Im(exp u)^N = sinc(N|u|)*N*u in the constant commuting direction.
    def im(x, n):
        return n*np.sinc(n*np.linalg.norm(x)/np.pi)*x
    n = 0
    worst = 0.
    for s in (1.e-2, 1.e-3, 1.e-4):
        for _ in range(80):
            u, e = np.linalg.qr(rng.normal(size=(3, 3)))[0].T[:2]
            v = rng.normal(size=3)
            v *= s/np.linalg.norm(v)
            def F(d):
                return np.cross(im(s*u, 4), im(v+d*e, 5)) @ np.cross(u, e)
            step = s*1.e-4
            error = abs((F(step)-F(-step))/(2*step)/(20*s)-1)
            assert error < 20*s*s
            worst = max(worst, error/(s*s))
            n += 1
    print("FT5 transverse commutator checks", n, "max O(s^2) ratio",worst)


def oscillator(rng):
    # Ground-state transform of one hard Gaussian factor.
    worst = 0.
    for _ in range(256):
        ell = rng.uniform(.02, 12.)
        b = np.sqrt(ell*(1+ell/4))
        a = 1/(1+ell/2+b)
        rho = np.exp(-np.arcsinh(np.sqrt(ell)/2))
        x, y = rng.normal(size=2)
        logK = -.5*(x-y)**2 - .25*ell*(x*x+y*y)
        got = logK -.5*b*(y*y-x*x)-np.log(rho)
        exact = -.5*np.log(a)-.5*(y-a*x)**2/a
        worst = max(worst, abs(got-exact), abs(a-rho*rho))
    assert worst < 1e-11
    print("FT9 Gaussian transform max error", worst)


def compressed(rng):
    # Jensen for the direct sum of compressions, including overlapping supports.
    for _ in range(128):
        a = rng.uniform(size=(26,10))
        t = a@a.T
        t /= np.linalg.eigvalsh(t)[-1]
        f = rng.normal(size=len(t))
        chi = rng.uniform(size=(6,len(t))) * (rng.random((6,len(t)))<.45)
        chi[0] += .02
        chi /= np.linalg.norm(chi, axis=0)
        m, e, k = 0., 0., 0.
        q = int(rng.integers(2,12))
        for row in chi[1:]:
            ix = row>0
            g = (row*f)[ix]
            block = t[np.ix_(ix,ix)]
            m += g@g
            e += g@block@g
            k += g@np.linalg.matrix_power(block,q)@g
        assert k+1.e-14 >= m*(e/m)**q
    print("FT11 direct-sum Jensen checks", 128)


if __name__ == '__main__':
    rng = np.random.default_rng(830523)
    ranks()
    angles(rng)
    oscillator(rng)
    compressed(rng)
