"""Finite FA3--FA8 checks on a skew torus. No Wilson sampling."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np

rng = np.random.default_rng(285916)
tol = 3e-11
delta = F(1, 200)
h = F(1, 1000)
directions = [(0, 1), (1, 1), (0, -1), (1, -1)]


def constants():
    k = F(1, 3) + F(1, 11) + F(1, 10)
    assert k == F(173, 330)
    m = min(1-r+k*(1-r*r)-h*(F(2, 3)+F(8, 11)+F(1, 5)) for r in (-1, delta))
    assert m > F(3, 2)
    assert 4*m > 6 and F(3, 2)*112 == 168
    u = delta / 96
    assert u*delta/4 - 12*u*u == delta**2/768
    print("FA4 single-direction minimum bound", m, "FA8 gain", delta**2/768)


class Torus:
    # (t,x) lattice periods (n/2,-n/2) and (0,2n).
    def __init__(self, n, ny, nz):
        self.shape = n//2, 2*n, ny, nz
        self.size = np.prod(self.shape)
        self.sites = np.arange(self.size).reshape(self.shape)
        self.origin = self.sites[0, 0].ravel()
        self.plus = np.empty((4, self.size), dtype=int)
        coord = np.indices(self.shape).reshape(4, -1)
        for j in range(4):
            p = coord.copy()
            p[j] += 1
            p[1] += p[0]//(n//2)*(n//2)
            self.plus[j] = np.ravel_multi_index(p, self.shape, mode="wrap")
        self.minus = np.argsort(self.plus, axis=1)
        for a, b in combinations(range(4), 2):
            assert np.array_equal(self.plus[a, self.plus[b]], self.plus[b, self.plus[a]])
        self.next = self.plus[2:, self.origin].T
        # Indices at t=x=0 agree with site numbers 0,...,ny*nz-1.
        assert np.array_equal(self.origin, np.arange(ny*nz))

    def shift(self, i, a, s):
        return (self.plus if s > 0 else self.minus)[a, i]

    def surrounding(self, i, a):
        for b in (2, 3):
            for sign in (1, -1):
                j = self.shift(i, b, sign)
                edge = (i if sign == 1 else j, b)
                if edge != a:
                    yield j, edge

    def verify_edge(self, i, a):
        first = set()
        second = Counter()
        for base in (i, self.plus[a, i]):
            for j, edge in self.surrounding(base, (i, a)):
                first.add(edge)
                second.update(other for _, other in self.surrounding(j, edge))
        assert len(first) == 6 and not first.intersection(second)
        assert Counter(second.values()) == {1: 14, 2: 2}
        assert sum(n*n for n in second.values()) == 22
        assert {(self.shift(i, 5-a, s), a) for s in (-1, 1)} == {b for b, n in second.items() if n == 2}
        lower = first | set(second) | {(i, a)}
        assert len(lower) == 23
        total = set()
        for b, s in directions:
            top = self.shift(i, b, s)
            walls = {(p if s > 0 else self.minus[b, p], b, c) for p, c in lower}
            star = {(p, min(a, c), max(a, c)) for c in range(4) if c != a
                    for p in (top, self.minus[c, top])}
            assert len(star) == 6 and star & walls == {(i if s > 0 else top, b, a)}
            assert len(star | walls) == 28 and not total.intersection(star | walls)
            total.update(star | walls)
        assert len(total) == 112 and all(max(a, b) >= 2 for _, a, b in total)

    def action(self, links):
        # Sum Re plaquette over every face of the skew torus, no beta.
        ans = []
        for a, b in combinations(range(4), 2):
            x = mul(links[:, a], links[self.plus[a], b])
            y = mul(links[:, b], links[self.plus[b], a])
            ans.append(dot(x, y))
        return np.array(ans)


def close(x, y):
    assert np.allclose(x, y, atol=tol, rtol=tol), np.max(np.abs(x-y))


def dot(x, y):
    return np.sum(x*y, axis=-1)


def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def mul(x, y):
    a, b = x[..., 1:], y[..., 1:]
    return np.concatenate((x[..., :1]*y[..., :1]-dot(a,b)[..., None],
                           x[..., :1]*b+y[..., :1]*a+np.cross(a,b)), axis=-1)


def triple(x, y, z):
    return mul(mul(x, y), z)


def rotation(y, d, m, u):
    def gen(z):
        return d*dot(m, z)[..., None]-m*dot(d, z)[..., None]
    r = np.sqrt(dot(d,d)*dot(m,m))[..., None]
    ay = gen(y)
    close(dot(d, m), 0)
    close(dot(d, ay), dot(d,d)*dot(m,y))
    w = y+u*np.sinc(u*r/np.pi)*ay+u*u/2*np.sinc(u*r/(2*np.pi))**2*gen(ay)
    close(dot(w,w), 1)
    return w


def trial(t, width, mode):
    one = np.array([1., 0., 0., 0.])
    links = unit(one+width*rng.normal(size=(t.size,4,4)))
    o, j = t.origin, t.next
    v = links[o, 2:]
    # Covariant lower plaquette at each site, plus arbitrary and central tests.
    g = mul(mul(v[:, 0], v[j[:, 0], 1]), inv(mul(v[:, 1], v[j[:, 1], 0])))
    if mode == 1:
        g = unit(rng.normal(size=g.shape))
    if mode == 2:
        g = one*rng.choice([-1.,1.], size=(len(o),1))
    if mode == 3:
        g[1:] = one
    vp = triple(inv(g[:, None]), v, g[j])
    d, m = vp-v, (vp+v)/2
    dd = dot(d,d)
    total = dd.sum()
    dinv = triple(g[:, None], v, inv(g[j]))-v
    close(dd, dot(dinv,dinv))
    shifted = links.copy()
    wall_sum = 0.
    for b, s in directions:
        p = t.shift(o, b, s)
        a = links[o, b] if s > 0 else inv(links[p,b])
        ga = mul(g,a)
        if s > 0:
            shifted[o,b] = ga
        else:
            shifted[p,b] = inv(ga)
        w = links[p,2:]
        y = triple(a[:, None], w, inv(a[j]))
        yp = triple(ga[:, None], w, inv(ga[j]))
        close(dot(v, yp), dot(vp, y))
        close(dot(dinv, yp), -dot(d, y))
        if total > tol:
            source = (dd*dot(v, y)).sum()/total
            target = (dot(dinv,dinv)*dot(v, yp)).sum()/total
            source_inverse = (dot(dinv,dinv)*dot(v+dinv, yp)).sum()/total
            close(source, source_inverse)
            close(target, (dd*dot(vp, y)).sum()/total)
            cut = float(delta)/2
            good = min(source,target) >= cut
            first = source < cut or (good and dot(d,y).sum() >= -tol)
            second = target < cut or (good and dot(dinv,yp).sum() >= -tol)
            assert first or second
            if source < cut:
                bad_weight = dd[dot(v,y) <= float(delta)].sum()/total
                assert bad_weight >= float(delta/(2*(1+delta)))-tol
        wall_sum += dot(d,y).sum()
        if (b,s) == (0,1):
            upper, aa, yy = p, a, y
    base0, base1 = t.action(links), t.action(shifted)
    close(base0[0], base1[0])  # xt faces cancel.
    close((base1-base0).sum(), wall_sum)
    gain = (dd*dot(m,yy)).sum()/2
    g_ok = total > tol and min((dd*dot(v,yy)).sum(), (dd*dot(vp,yy)).sum()) >= total*float(delta)/2
    if g_ok:
        assert gain >= total*float(delta)/4-tol
    for u in [float(delta)/96, -.04, .31]:
        wplus = rotation(yy,d,m,u)
        wminus = rotation(yy,d,m,-u)
        close(rotation(wplus,d,m,-u), yy)
        left, right = links.copy(), shifted.copy()
        left[upper,2:] = triple(inv(aa[:,None]),wminus,aa[j])
        right[upper,2:] = triple(inv(aa[:,None]),wplus,aa[j])
        dval = ((t.action(left)-base0).sum()+(t.action(right)-base1).sum())/2
        assert abs(dval-u*gain) <= 12*u*u*total+tol
        if g_ok and u == float(delta)/96:
            assert dval >= total*float(delta**2/768)-tol
    return int(g_ok)


if __name__ == "__main__":
    constants()
    edges = 0
    for n in range(10,24,2):
        t = Torus(n,7,8)
        for i, a in product(t.origin, (2,3)):
            t.verify_edge(i,a)
            edges += 1
    print("FA4 edge sets", edges, "face occurrences", edges*112)
    t = Torus(10,7,8)
    ok = trials = 0
    for width, mode, _ in product((.01,.08,.2,.8,10.),range(4),range(3)):
        ok += trial(t,width,mode)
        trials += 1
    assert ok > 0
    print("FA6-8 fields", trials, "G with N>0", ok, "paired rotations", trials*3,
          "base faces", trials*6*t.size)
