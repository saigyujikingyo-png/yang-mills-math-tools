"""Finite checks for U2–U5. Only Python and NumPy, no Wilson-law sampling."""
from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction
import math
import numpy as np

rng = np.random.default_rng(285021)
totals = Counter()


def unit(*shape):
    x = rng.standard_normal(shape)
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def mul(a, b):
    a, b = np.asarray(a), np.asarray(b)
    av, bv = a[..., 1:], b[..., 1:]
    r = a[..., :1] * b[..., :1] - (av * bv).sum(axis=-1, keepdims=True)
    v = a[..., :1] * bv + b[..., :1] * av + np.cross(av, bv)
    return np.concatenate((r, v), axis=-1)


def conj(a):
    return a * np.array([1, -1, -1, -1])


def close(a, b, tol=3e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def geometry():
    for n in range(6, 44, 2):
        original = {((t-x) % n, (t+x-n*((t-x)//n)) % (2*n))
                    for t in range(n) for x in range(n)}
        diagonal = {(u, v) for u in range(n) for v in range(2*n)
                    if (u - v) % 2 == 0}
        assert len(original) == n*n and original == diagonal
        untwisted = {((t-x) % n, (t+x) % (2*n))
                     for t in range(n//2) for x in range(2*n)}
        assert untwisted == diagonal
        assert all(((-u) % n, v) in diagonal and
                   (u, (-v) % (2*n)) in diagonal for u, v in diagonal)
        for height, width in [(n, 2*n), (2*n, n)]:
            # A plaquette around any diagonal seam has two opposite
            # vertices at the seam, the others at levels +1,-1.
            for cut in [0, height//2]:
                for b in range(cut, cut + width, 2):
                    pts = [(cut, b), (cut+1, b+1),
                           (cut, b+2), (cut-1, b+1)]
                    assert all((u-v) % 2 == 0 for u,v in pts)
                    refl = [(2*cut-u, v) for u,v in pts]
                    assert refl == [pts[0], pts[3], pts[2], pts[1]]
                    totals["diagonal faces"] += 1
        totals["square layouts"] += 1


def reflection_finite():
    # Finite exact Hölder / Cauchy form of U3 in two successive cuts.
    for _ in range(200):
        a, b = [int(x) for x in rng.integers(2, 10, size=2)]
        v = rng.integers(1, 13, size=(a, b)).astype(object)
        f = rng.integers(0, 9, size=(a, b)).astype(object)
        flip = rng.permutation(b)
        z = sum((v*v).ravel())
        twisted = sum((v * v[:, flip]).ravel())
        first = sum((v * f * v[:, flip]).ravel())
        reflected = sum(((v*f)**2).ravel())
        assert twisted <= z
        assert first**2 <= z * reflected
        # The second cut is tested separately, after marginalizing anchors.
        a2 = np.sum(v*v, axis=1)
        b2 = np.sum(v*v*f*f, axis=1)
        squared = sum(Fraction(int(y)**2, int(x)) for x, y in zip(a2, b2))
        assert reflected**2 <= z * squared
        assert first**4 <= z**3 * squared
        totals["exact two-cut tests"] += 1


def jumps():
    nt = 1181
    # Each random tuple has four directions and two adjacent endpoints.
    a, b, w = [unit(nt, 4, 4) for _ in range(3)]
    v, g, k = [unit(nt, 1, 4) for _ in range(3)]
    y = mul(mul(a, w), conj(b))
    yp = mul(mul(mul(g, a), w), conj(mul(k, b)))
    p, pp = mul(y, conj(v)), mul(yp, conj(v))
    delta = mul(mul(conj(g), v), k)-v
    close(pp[...,0]-p[...,0], (y*delta).sum(axis=-1))
    close(pp[...,0]-p[...,0], (w*mul(mul(conj(a),delta),b)).sum(axis=-1))
    # At a corner an x,t plaquette has form a_t X a_x^{-1}.
    sides = unit(nt, 4, 4)
    for step in [-1, 1]:
        x = np.roll(a, step, axis=1)
        old = mul(mul(a, sides), conj(x))
        new = mul(mul(mul(g, a), sides), conj(mul(g, x)))
        close(new[...,0], old[...,0])
        totals["x,t cancellations"] += old[...,0].size
    totals["coefficient changes"] += nt * 4
    # U4 at a selected vertex and its single incident variation.
    phi = rng.uniform(-math.pi, math.pi, size=(nt, 1))
    axis = unit(nt, 3)
    h = np.concatenate((np.cos(phi), np.sin(phi)*axis), axis=-1)
    change = (mul(h[:,None,:],p)[...,0]-p[...,0]).sum(axis=1)
    closed = ((np.cos(phi[:,0])-1)*p[...,0].sum(axis=1)
              -np.sin(phi[:,0])*(p[...,1:].sum(axis=1)*axis).sum(axis=1))
    close(change, closed)
    totals["wall scores"] += nt


if __name__ == "__main__":
    geometry()
    reflection_finite()
    jumps()
    print(dict(totals))
