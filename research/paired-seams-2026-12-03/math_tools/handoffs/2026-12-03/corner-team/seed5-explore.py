"""Independent checks of the real-axis crossing estimates. No files or sampling."""
from fractions import Fraction as F
from math import comb, exp, log, sqrt
import numpy as np


def stencil(m):
    # Coefficients of z*(-log z)^3/z written as a truncated series in 1-z.
    a = [F(0) for _ in range(m + 1)]
    for i in range(1, m + 1):
        for j in range(1, m - i + 1):
            for k in range(1, m - i - j + 1):
                a[i+j+k] += F(1, i*j*k)
    for k in range(1, m + 1):
        a[k] += a[k-1]
    c = [F(0) for _ in range(m + 2)]
    for k in range(3, m + 1):
        for j in range(k + 1):
            c[j+1] += a[k] * (-1)**j * comb(k, j)
    assert a[3] == 1 and min(a[3:]) > 0
    for k in range(m + 1):
        assert sum(c[j] * j**k for j in range(1, m+2)) == (-6 if k == 3 else 0)
    return a, c


def norm(a):
    return np.linalg.norm(a, 'fro')


def finite(rng):
    """Compare the two real trace cuts, the discarded rows and the low blocks."""
    p, r, s, eta = 32., .08, .26, .035
    energies = np.array([-.29, -.025, 0., .014, .27, 1., 3.])
    n = len(energies)
    t = lambda u: np.diag(np.exp(-u * energies))
    z = np.trace(t(p))
    keep = np.diag((abs(energies) <= eta).astype(float))
    bad, low = np.eye(n) - keep, np.diag((energies < -4*eta).astype(float))
    prob = np.trace(t(p) @ bad) / z
    mats = []
    for _ in range(5):
        a = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        mats.append((a + a.conj().T)/8)
    def block(u, x):
        a = t((u - r)/2) @ x @ t((p/2-u-r)/2) @ keep
        return a @ a.conj().T / sqrt(z)
    ratios = []
    for k in (1, 2, 4, 7):
        u = k*s
        h = p/2 - u - r
        short = [block(u, x) for x in mats]
        alt = norm(sum(short)/len(mats))**2
        total = 0.
        for x, z1 in zip(mats, short):
            z2 = block(p/4, x)
            assert norm(low@z1)**2 <= norm(low@z1@low)*norm(z1) + 1e-14
            assert norm(low@z1@low) <= exp(-3*eta*(p/4-u))*norm(low@z2@low) + 1e-13
            for y in mats:
                mid = x @ t(u-r) @ y
                a = t(h/2) @ mid @ t(h/2)
                total += norm(keep @ a @ keep)**2 / z
                b = t(p/8-(u+r)/2) @ mid @ t(p/8-(u+r)/2)
                cost = np.trace(np.linalg.matrix_power(b.conj().T@b, 2)).real/z
                ratio = norm(bad @ a)**2/z/(prob**.25*sqrt(cost))
                assert ratio <= 1+1e-12
                ratios.append(ratio)
        assert np.isclose(total/len(mats)**2, alt, rtol=1e-12, atol=1e-16)
    return max(ratios)


def mixed(rng):
    # Positive matrix summands with signed outer energy coefficients.
    n, m = 9, 8
    d = rng.random(n)
    x = d[:, None] + d[None, :]
    eps = rng.uniform(-1, 1, m)
    b = []
    for _ in range(m):
        v = rng.normal(size=(n, 2)) + 1j*rng.normal(size=(n, 2))
        b.append(v@v.conj().T)
    states = np.array(b)
    y = [np.einsum('i,ijk->jk', eps**u, states) for u in range(3)]
    mu = [np.sum(x**q * abs(y[0])**2) for q in range(4)]
    for z in y[1:]:
        assert np.sum(d[:, None]*abs(z)**2) <= sqrt(mu[0]*mu[2])*(1+1e-13)
    cross = np.sum(x**2 * abs(y[1])*abs(y[0]))
    bound = sqrt(2) * mu[0]**(1/3)*mu[3]**(2/3)
    assert cross <= bound * (1+1e-13)
    for u in range(3):
        y2 = np.sum(x * abs(y[u])*abs(y[2-u]))
        assert y2 <= 2*mu[0]**(2/3)*mu[3]**(1/3)*(1+1e-13)
    return cross/bound


def obstruction():
    # Finite prefix has precisely the odd zeros used in this run.
    for r in (4, 7, 20):
        c = [F(1)]
        for j in range(7):
            a = F(1, r**(2*j+1))
            c = [x - a*y for x, y in zip(c+[F(0)], [F(0)]+c)]
        for m in range(7):
            assert sum(x*r**(j*(2*m+1)) for j, x in enumerate(c)) == 0
        for m in (8, 27, 64):
            for j, x in enumerate(c):
                diag = abs(x) * (m if j % 2 else 1)
                assert diag - x >= 0 and diag + (m-1)*x >= 0
    print("obstruction log P, apparent exponent of energy 1, log of self at s=P^(-1/4)")
    for y in (20., 50., 100., 200., 500.):
        r = y*y
        value = 3*y - sqrt(y) - log(r) - log(1-r**-2) - r*exp(-y/4)
        print(int(y), f"{1/sqrt(y):.7f}", f"{value:.7f}")


if __name__ == "__main__":
    for m in range(3, 20):
        a, c = stencil(m)
        if m in (3, 6):
            print("stencil", m, *(str(x) for x in c[1:]))
    rng = np.random.default_rng(20261203)
    print("20 exact-cut numerical trials, max discarded-Hölder ratio", max(finite(rng) for _ in range(20)))
    print("256 complex positive-matrix trials, max first mixed ratio", max(mixed(rng) for _ in range(256)))
    obstruction()
