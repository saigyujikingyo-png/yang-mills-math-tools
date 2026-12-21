"""FB and FK finite algebra checks. No posterior or asymptotic simulation."""
import numpy as np


def gram(rng, m):
    # Arbitrary nonnegative mass and symmetric mixed derivative data, then
    # choose the diagonal to make the remaining Gram an actual covariance.
    p = np.tri(m, dtype=float)
    n = rng.uniform(0.01, 2, size=m)
    b = p.T @ (n[:, None] * p)
    cuts = np.vstack((np.zeros((1, m)), p))
    h2 = rng.uniform(0, 1, size=(m+1, m+1))
    h2 = (h2+h2.T)/2
    c = np.zeros((m, m))
    for i in range(m):
        for j in range(m):
            c[i, j] = h2[max(i, j)+1:, :min(i, j)+1].sum()
    x = rng.normal(size=m)
    v = cuts @ x
    assert np.isclose(x @ c @ x, (h2*(v[:, None]-v[None, :])**2).sum()/2)
    base = 1+b+c
    a = base.sum(axis=1)+rng.uniform(1, 3, size=m)
    g = np.diag(a)-b
    q = g-1
    assert np.linalg.eigvalsh(q-c).min() > 0
    unit = np.ones(m)
    w = np.linalg.solve(g,unit)
    z = w.sum()
    w /= z
    assert np.all(a*w >= 1-1e-11)
    x = x+(1-x.sum())/m
    assert x@q@x >= 1/z-1+np.abs(x-w).sum()**2-1e-10
    y = x.copy()
    y[::2] = 0.
    tv = np.abs(y).sum()
    assert y@q@y >= tv**2-y.sum()**2+len(y[::2])**2*tv**2/a.sum()-1e-10
    rd = np.linalg.solve(g-c, unit).sum()
    assert rd-z >= z*z*(w@c@w)-1e-9
    rem = a-c.sum(axis=1)
    assert np.all(rem > 0)
    assert np.sum(1/rem-1/a) >= (1/a)@c@(1/a)-1e-10


def maxavg(n, r):
    m = len(n)
    prefix = np.r_[0, np.cumsum(n)]
    out = np.zeros(m)
    for i in range(m):
        for j in range(i+r, m+1):
            out[i:j] = np.maximum(out[i:j], (prefix[j]-prefix[i])/(j-i))
    return out


def maximal(rng):
    m = 54
    n = rng.lognormal(size=m)
    vals = [maxavg(n, r) for r in [1, 3, 9, 27]]
    for v,r in zip(vals,[1, 3, 9, 27]):
        assert np.all(np.maximum(v[1:], v[:-1]) <=
                      (1+1/r)*np.minimum(v[1:], v[:-1])+1e-10)
    k = rng.uniform(0.2, 5)
    assert (vals[0]>k).sum() <= 3*n.sum()/k
    indicators = [(v<=k)&(w>k) for v,w in zip(vals[1:],vals)]
    assert np.max(np.sum(indicators,axis=0)) <= 1


def kato(rng):
    # Periodic t and z for the finite sign check, 4 physical coordinates.
    w = rng.normal(size=(7, 5, 5, 5, 5, 3))
    w[0,...] = 0
    y = np.zeros_like(w)
    a = np.linalg.norm(w,axis=-1).sum(axis=0)
    lap = np.zeros_like(a)
    for axis in range(4):
        for sign in [-1, 1]:
            f = np.roll(w,sign,axis=axis+1)
            g = np.roll(w,-sign,axis=axis+1)
            if axis==3:
                g = np.roll(g,sign,axis=0)
            y += 2*w-f-g
            lap += a-np.roll(a,sign,axis=axis)
    assert np.max(2*lap - np.linalg.norm(y,axis=-1).sum(axis=0)) <= 1e-10


if __name__ == "__main__":
    rng = np.random.default_rng(513822)
    for i in range(96):
        gram(rng, int(rng.integers(3,24)))
    for i in range(32):
        maximal(rng)
        kato(rng)
    print("96 Gram tests, 32 scale-selection and 32 five-variable Kato tests passed.")
