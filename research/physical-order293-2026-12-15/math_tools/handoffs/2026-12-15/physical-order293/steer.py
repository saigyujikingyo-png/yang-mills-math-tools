"""Finite checks of AS1-4 and directional prices. No Wilson sampling."""
from itertools import product
from math import pi
import numpy as np

rng = np.random.default_rng(29373)

def mult(x, y):
    real = x[..., 0] * y[..., 0] - (x[..., 1:] * y[..., 1:]).sum(-1)
    vec = (x[..., :1] * y[..., 1:] + y[..., :1] * x[..., 1:]
           + np.cross(x[..., 1:], y[..., 1:]))
    return np.concatenate((real[..., None], vec), -1)

def inv(x):
    return x * [1., -1., -1., -1.]

def exp3(x):
    n = np.linalg.norm(x, axis=-1)[..., None]
    return np.concatenate((np.cos(n), np.sinc(n / pi) * x), -1)

def adj(x, y):
    q = np.concatenate((np.zeros_like(y[..., :1]), y), -1)
    return mult(mult(x, q), inv(x))[..., 1:]

def product_test(k, scale):
    s = np.array(list(product((-1., 1.), repeat=k)))
    m = len(s)
    x = exp3(scale * rng.normal(size=(3, k, 3)))
    a, b = mult(x[0], inv(x[1])), mult(x[2], inv(x[1]))
    y, z = mult(mult(a, b), x[1]), mult(mult(b, a), x[1])
    mid = y + z
    mid /= np.linalg.norm(mid, axis=-1)[..., None]
    v = mult((y-z)/2, inv(mid))
    assert abs(v[:, 0]).max() < 1.e-14
    v = v[:, 1:]
    assert np.max(abs((v*v).sum(-1)-(np.cross(a[:, 1:], b[:, 1:])**2).sum(-1))) < 2.e-14
    star = np.array([1., 0., 0., 0.])
    f, g = star, star
    ell = []
    for i in range(k):
        r = np.linalg.norm(v[i])
        w = adj(star, v[i]) * np.arcsin(r)/r
        ell.append(w)
        f = mult(f, np.where(s[:, i:i+1] > 0, y[i], z[i]))
        g = mult(g, exp3(s[:, i:i+1]*w))
        star = mult(star, mid[i])
    p = mult(f, inv(star))
    assert np.max(abs(p-g)) < 3.e-13
    ell = np.array(ell)
    bound = np.linalg.norm(ell, axis=1).sum() ** 2
    assert np.max(np.linalg.norm(g-exp3(s @ ell), axis=1)) <= bound + 1.e-13
    for _ in range(8):
        t = rng.uniform(-1., 1., size=k)
        diff = (s-t) @ ell
        probs = ((1+s*t)/2).prod(axis=1)
        mse = (diff**2).sum(axis=1)
        assert abs((mse @ probs) - ((1-t*t) @ (ell**2).sum(axis=1))) < 1.e-12
        assert min(mse) <= np.sum(ell**2) + 1.e-13
        u = rng.normal(size=3)
        v = ell @ u
        assert abs(max(s@v) - np.abs(v).sum()) < 1.e-12
        assert abs(np.log(np.mean(np.exp(s@v))) - np.log(np.cosh(v)).sum()) < 1.e-11
    return m

tests = sum(product_test(k, a) for k in range(1, 12)
            for a in (.001, .05, .35, .8) for _ in range(3))
assert tests == 49128
print("VO1/AS2/AS4 ordered words", tests)

def laplace():
    # Integrate out one standard Gaussian column of the determinant.
    # The remaining 2D radius squared/2 has density exp(-u).
    x, w = np.polynomial.legendre.leggauss(112)
    u = (1+x)*20
    err = 0.
    for t in np.arange(81)*.025:
        y = 20*(w@np.exp(-(1+t*t)*u))
        err = max(err, abs(y-1/(1+t*t)))
    assert err < 8.e-13
    print("AS3 conditional determinant characteristic function, 81 arguments", err)

laplace()
