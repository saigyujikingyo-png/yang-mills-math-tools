"""WM 有限恒等式与不等式回归，未模拟 Wilson 测度或验证 RG。"""
from fractions import Fraction as F
from itertools import product
from math import log1p
import numpy as np

rng = np.random.default_rng(5902)
one = np.array([1., 0., 0., 0.])
tol = 2e-12


def mul(a, b):
    w, x, y, z = a
    t, u, v, h = b
    return np.array([w*t-x*u-y*v-z*h, w*u+x*t+y*h-z*v,
                     w*v-x*h+y*t+z*u, w*h+x*v-y*u+z*t])


def path(*links):
    g = one
    for a in links:
        g = mul(g, a)
    return g


def inv(a):
    return a * [1, -1, -1, -1]


def geometry(n, s, scale):
    # 两根空间轴和一根时间轴已经含有所有被用到的面。
    links = rng.normal(size=(n, n, s+1, 3, 4))*scale
    links[..., 0] += 1.
    links /= np.linalg.norm(links, axis=-1, keepdims=True)

    def face(o, i, j):
        def shift(a):
            p = list(o)
            p[a] += 1
            if a < 2:
                p[a] %= n
            return tuple(p)
        g = path(links[o][i], links[shift(i)][j],
                 inv(links[shift(j)][i]), inv(links[o][j]))
        return np.linalg.norm(g-one)

    def loops(t):
        a = path(*links[:, 0, t, 0])
        b = path(*links[0, :, t, 1])
        return a, b, mul(a, b)

    first, last = loops(0), loops(s)
    a, b = first[:2]
    x, y, z = (g[0] for g in first)
    r = np.linalg.norm(mul(a, b)-mul(b, a))
    S = x*x + y*y + z*z
    assert abs(S-(1+2*x*y*z-r*r/4)) < tol and S >= .75-r*r/4-tol
    spatial = [face((i, j, 0), 0, 1) for i in range(n) for j in range(n)]
    assert r <= sum(spatial)+tol
    assert S >= .75 - n*n*np.dot(spatial, spatial)/4-tol
    strips = [[face((i, 0, t) if d == 0 else (0, i, t), d, 2)
               for t in range(s) for i in range(n)] for d in range(2)]
    tot = 0.
    g = path(*links[0, 0, :s, 2])
    for f, h, ribbon in zip(first, last, [*strips, strips[0]+strips[1]]):
        assert np.linalg.norm(f-path(g, h, inv(g))) <= sum(ribbon)+tol
        tot += .5*(f[0]-h[0])**2
    assert tot <= 3*n*n*s*s*max(strips[0]+strips[1])**2 + tol
    # 逐根缝变换，验证三项的特征标。
    for axis in [0, 1]:
        link = (n-1, 0, 0, 0) if axis == 0 else (0, n-1, 0, 1)
        links[link] *= -1
        signs = [-1, 1, -1] if axis == 0 else [1, -1, -1]
        np.testing.assert_allclose(loops(0), np.array(first)*np.array(signs)[:, None])
        links[link] *= -1


def orbit(which, q):
    # 三中心比特上的 Walsh 基。仅检查谱代数，不要求玩具矩阵逐点为正。
    masks = range(8)
    H = np.array([[(-1)**((i & j).bit_count()) for j in masks] for i in masks])/np.sqrt(8)
    rates = np.array([0 if i == 0 else .001 if i.bit_count() == which else .22 for i in masks])
    Q = H @ np.diag(np.exp(-rates)) @ H.T
    Qp = lambda t: np.linalg.matrix_power(Q, t)
    k = max(1, 2*q)
    W = H[:, [1, 2, 3]] * ([1., 1., .02] if which == 1 else [.02, .02, 1.])
    V = Qp(q) @ W
    S = (W*W).sum()
    den = (V*V).sum()
    num = (V*(Qp(k) @ V)).sum()
    assert abs(den-(W*(Qp(2*q) @ W)).sum()) < tol
    ds = S-(W*(Qp(2*q+k) @ W)).sum()
    assert abs(num-(S-ds)) < tol
    r = ds/S
    assert 0 < r < 1 and num/den >= 1-r-tol
    gamma = -log1p(-r)/k
    idx = [i for i in masks if i.bit_count() == which]
    assert len(idx) == 3 and rates[idx].max() <= gamma+tol
    np.testing.assert_allclose(H[:, idx].T@H[:, idx], np.eye(3), atol=tol)
    for t in [1, 2, 20, 1000]:
        p = np.trace(Qp(2*t))/np.trace(Qp(t))**2
        assert p <= phi(np.exp(-t*gamma))+tol


def phi(z):
    return (1+3*z*z)/(1+3*z)**2


def tail():
    # 尾权可高过所选三根，也覆盖 z < 1/2。
    grid = [F(i, 8) for i in range(9)]
    for x, z, u, v in product(grid, repeat=4):
        if x < z:
            continue
        X, Y = 1+3*x, 1+3*x*x
        assert 2*Y-X >= F(5, 8)
        assert (Y+u*u+v*v)/(X+u+v)**2 <= phi(x) <= phi(z)
        assert phi(z) == F(1, 4)+3*(1-z)**2/(4*(1+3*z)**2)


def records(noise):
    # 在计数测度上显式构造左右等距嵌入，连同丢失的条件方差。
    p = rng.lognormal(sigma=2., size=(5, 7))
    p /= p.sum()
    A = np.sqrt(p)

    def lift(px):
        n = len(px)
        c = rng.random((n, n))
        c = (1-noise)*np.eye(n) + noise*c/c.sum(1, keepdims=True)
        joint = px[:, None]*c
        root = np.sqrt(joint)
        left = (np.eye(n)[:, None, :]*root[:, :, None]).reshape(n*n, n)
        right = (np.eye(n)[None, :, :]*root[:, :, None]).reshape(n*n, n)
        return c, left/np.sqrt(px), right/np.sqrt(joint.sum(0))

    c, x, u = lift(p.sum(1))
    d, z, v = lift(p.sum(0))
    R = np.sqrt(c.T @ p @ d)
    AA = x @ A @ z.T
    RR = u @ R @ v.T
    L, J = u @ u.T, v @ v.T
    norm = np.linalg.norm
    tau = norm(AA-L@AA)**2 + norm(AA-AA@J)**2
    assert norm(RR-AA)**2 <= 2*tau+tol
    assert norm(RR-L@AA@J)**2 <= tau+tol
    fourth = lambda a: np.sqrt(norm(a@a.T))
    assert fourth(R) <= fourth(A)+np.sqrt(tau)+tol


if __name__ == "__main__":
    for args in product([4, 8], [1, 3], [1e-4, .1, 2.]):
        geometry(*args)
    for args in product([1, 2], [0, 13, 17]):
        orbit(*args)
    tail()
    for noise in [0., 1e-9, .01, .25, 1.]:
        for _ in range(12):
            records(noise)
    print("WM finite checks OK")
