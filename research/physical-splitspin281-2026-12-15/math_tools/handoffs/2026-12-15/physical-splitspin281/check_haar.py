"""Finite checks for H2–12, R3–17. No Wilson chain or external data."""
from collections import Counter
from itertools import product

import numpy as np
from numpy import cos, pi, sin
from numpy.linalg import norm

random = np.random.default_rng(279)
counts = Counter()
one = np.array([1., 0., 0., 0.])


def unit(n=4):
    a = random.normal(size=n)
    return a / norm(a)


def expq(theta, axis=None):
    if axis is None:
        axis = unit(3)
    return np.r_[cos(theta), sin(theta) * axis]


def inv(q):
    return q * [1., -1., -1., -1.]


def mul(*qs):
    a = qs[0]
    for b in qs[1:]:
        a = np.r_[a[0] * b[0] - a[1:] @ b[1:],
                  a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]
    return a


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-11, atol=2e-11)


def test_common_shift():
    # Columns of the full matrix-coefficient basis are right weights.
    for n in range(1, 25):
        for t in (1e-5, .12, .57, 1., 1.4, 2.6, pi - .003):
            for phase in (0., -t, 2*t, random.uniform(-pi, pi)):
                z = np.exp(1j * (phase + t*np.arange(-n, n+1, 2)))
                far = np.abs(z - 1.) >= abs(sin(t)) - 3.e-15
                assert 3*np.count_nonzero(far) >= n + 1
                close(abs(np.diff(z)), 2*abs(sin(t)))
                counts['H3 weights'] += 1
    # Explicit Hermitian comparison for the diagonal subspace. Every
    # off-diagonal coefficient is already perpendicular to the character.
    for ds in ((2,), (3,), (7,), (2, 2), (2, 3, 4), (3, 3, 3, 3)):
        for t in (.001, .04, .2, .8, 1.4, 2.8):
            ts = t * random.choice([-1, 1], size=len(ds))
            w = np.array(list(product(*(range(1-d, d, 2) for d in ds))))
            a = np.abs(np.exp(1j*(w @ ts))-1)**2 / sin(t)**2
            d = len(a)
            matrix = 6*np.eye(d) - 7*np.ones((d, d))/d + 6*np.diag(a)
            assert np.linalg.eigvalsh(matrix)[0] > -1.e-10
            counts['H2 operator'] += 1


def test_product():
    # U_n is the SU(2) spin n/2 character as a polynomial of the real part.
    u, w = np.polynomial.legendre.leggauss(30)
    a = pi * np.arange(1, 27)/27
    weight = 2*sin(a)**2/27
    x = cos(a[:, None])*cos(a[None, :])
    y = sin(a[:, None])*sin(a[None, :])
    angles = np.arccos(x[..., None] - y[..., None]*u)
    for d in range(1, 22):
        c = sin(d*a)/sin(a)
        avg = (sin(d*angles)/sin(angles)) @ (w/2)
        close(avg, np.outer(c, c)/d)
        close(weight @ (avg**2) @ weight, 1/d**2)
        counts['H10 product'] += 1


def test_plaquettes():
    for _ in range(350):
        p, q = unit(), unit()
        h = mul(p, q, inv(p), inv(q))
        s = norm(np.cross(p[1:], q[1:]))
        close(norm(one - h), 2*s)
        close(norm(h[1:]), 2*s*np.sqrt(1 - s*s))
        counts['H5 commutator'] += 1
        ai, aj, v, top, g, f, r = (unit() for _ in range(7))
        p = mul(ai, top, inv(aj), inv(v))
        z = mul(g, ai, top, inv(aj), inv(f), inv(v))
        ft = mul(v, f, inv(v))
        close(z, mul(g, p, inv(ft)))
        h = mul(g, inv(ft))
        x = one - mul(inv(g), ft)
        close((h-one) @ z, x @ p)
        close(x[0], norm(h-one)**2/2)
        close(norm(x), norm(h-one))
        # Gauge at the two lower ends that fixes v.
        rj = mul(inv(v), r, v)
        close(mul(r, v, inv(rj)), v)
        close(mul(r, ai, top, inv(aj), inv(rj), inv(v)),
              mul(r, p, inv(r)))
        counts['R3,R7 face'] += 1
        # Reuse the axes in the observer, perturb both actual shifts.
        eps = 1.e-3
        g1, f1 = mul(g, expq(eps)), mul(f, expq(2*eps))
        z1 = mul(g1, ai, top, inv(aj), inv(f1), inv(v))
        mismatch = abs((h-one) @ (z1-z))
        bound = norm(h-one) * np.sqrt(2*(norm(g-g1)**2+norm(f-f1)**2))
        assert mismatch <= bound + 1.e-13
        counts['R17 distortion'] += 1


def test_forest():
    for n in range(2, 11):
        edges = [(i, int(random.integers(0, i))) for i in range(1, n)]
        for spins in range(1, 1 << (n-1)):
            degree = np.zeros(n, dtype=int)
            for i, (u, v) in enumerate(edges):
                if spins & (1 << i):
                    degree[u] += 1
                    degree[v] += 1
            assert np.any(degree == 1)
            counts['H12 forest'] += 1
    for _ in range(80):
        x, y, t, s, h = (unit() for _ in range(5))
        new_h = mul(inv(x), h, t, y, inv(s))
        close(new_h, mul(inv(x), h, x, inv(x), t, y, inv(s)))
        a, b, c, r, u, v = (unit() for _ in range(6))
        new_loop = mul(inv(r), a, u, inv(u), b, v, inv(v), c, r)
        close(mul(a, b, c)[0], new_loop[0])
        counts['H12 loops'] += 1


def test_axis_integral():
    u, w = np.polynomial.legendre.leggauss(90)
    for beta in (.1, 1., 5., 25., 90.):
        for a, b in [(0., pi), (0., 0.), (pi/2, pi/2), (.04, .04)] + [
                tuple(pi * random.random(2)) for _ in range(18)]:
            d2 = 2-2*cos(a-b)
            ab = sin(a)*sin(b)
            z = 4*beta*ab
            actual = np.dot(w/2, np.exp(-2*beta*ab*(1-u)))
            exact = 1. if z == 0 else -np.expm1(-z)/z
            close(actual, exact)
            assert exact <= 1/(1+z/2) + 1.e-14
            close(d2 + 2*ab*(1-u), 2-2*(cos(a)*cos(b)+ab*u))
            counts['R8 integral'] += 1


def test_plane():
    for n in (9, 13, 19):
        for beta in (3., 10., 80.):
            mask = np.zeros((n, n))
            mask[1:-2, 2:-1] = 1
            for _ in range(40):
                theta = random.random((n, n))*pi*mask
                s = np.sqrt(beta)*np.sin(theta)
                r = np.maximum(0., s-1)
                w = 0.
                tv = []
                for axis in (0, 1):
                    st = np.roll(s, 1, axis)
                    d2 = 4*np.sin((theta-np.roll(theta, 1, axis))/2)**2
                    assert np.all((st-s)**2 <= beta*d2 + 1.e-12)
                    w += np.sum(beta*d2 + np.log1p(s*st))
                    tv.append(abs(r-np.roll(r, 1, axis)).sum())
                assert np.minimum(1., s*s).sum() <= 4*w
                assert (r*r).sum() <= tv[0]*tv[1] + 1.e-12
                assert tv[0]*tv[1] <= 2*np.count_nonzero(r)*w + 1.e-10
                counts['R11 plane'] += 1
    # Evaluate the model Haar integral from R2 with fixed exponent 1.
    for beta in (5., 40.):
        for A in (40, 250, 1000, 4000):
            u, w = np.polynomial.legendre.leggauss(150)
            r = 16*(1+u)
            t = r/np.sqrt(A*beta)
            val = 4/pi*(16*w @ (A*beta*sin(t)**2 *
                             np.exp(-A*np.log1p(beta*sin(t)**2))))
            assert .5 < val < .7
            counts['R2 Haar scale'] += 1


def test_costs():
    for beta in (1., 4., 25., 130.):
        for v in np.linspace(0., 2., 30):
            for u in (0., .001, .01, .2, 1., 30.):
                z = np.sqrt(u*beta*v*(2-v))
                assert np.cosh(z)-1 <= 2*u*np.exp(2*u+beta*v/2)+1.e-13
                counts['R5 mgf'] += 1
        for _ in range(42):
            n, m = unit(3), unit(3)
            a = random.uniform(0, pi)
            t = 3./np.sqrt(beta*4096)
            g, b = expq(a, n), expq(t, m)
            h = mul(g, b, inv(g), inv(b))
            close(norm(h-one), 2*sin(a)*sin(t)*norm(np.cross(n, m)))
            counts['R14 vacuum word'] += 1


if __name__ == '__main__':
    test_common_shift()
    test_product()
    test_plaquettes()
    test_forest()
    test_axis_integral()
    test_plane()
    test_costs()
    print(dict(counts), 'total', sum(counts.values()))
