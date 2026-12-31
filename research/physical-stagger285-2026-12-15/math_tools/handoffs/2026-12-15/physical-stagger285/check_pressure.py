"""PR2--12. Rational quaternion checks and an independent finite SU(2) subgroup integral."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import math
import runpy
import numpy as np

rng = Random(285013)
one = (1, 0, 0, 0)

def mul(a, b):
    w, x, y, z = a
    r, s, t, u = b
    return (w*r-x*s-y*t-z*u, w*s+x*r+y*u-z*t,
            w*t+y*r+z*s-x*u, w*u+z*r+x*t-y*s)

def inv(a):
    return (a[0], -a[1], -a[2], -a[3])

def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))

def dot(x, y):
    return sum(a*b for a, b in zip(x, y))

def n2(a):
    return dot(a, a)

def quat():
    x = [F(rng.randint(-7, 7), rng.randint(1, 13)) for _ in range(3)]
    m = n2(x)
    return ((1-m)/(1+m), *(2*t/(1+m) for t in x))

def check_local():
    # No branch of log or choice of axis. Include opposite signs and exact centre.
    cases = 0
    for index in range(1800):
        a, b, v, y, u, w = [quat() for _ in range(6)]
        if index % 6 == 0:
            a = (rng.choice((-1, 1)), 0, 0, 0)
        if index % 6 == 1:
            b = mul(mul(inv(v), a), v)
        if index % 6 == 2:
            b = inv(a)
        assert all(n2(g) == 1 for g in (a, b, v, y, u, w))
        T = lambda x: mul(mul(inv(a), x), b)
        d = sub(T(v), v)
        r = sub(T(y), y)
        lhs = dot(d, y)-dot(T(d), y)
        assert lhs == dot(T(d), r)
        assert lhs**2 <= n2(d)*n2(r)
        for centre in (v, T(v)):
            dist = n2(sub(centre, y))
            assert n2(r) <= 18*n2(d)+8*(1-a[0]**2)*dist
            excess = max(0, abs(lhs)-3*n2(d))
            assert excess**2 <= 4*(1-a[0]**2)*dist*n2(d)
        gi = mul(mul(u, inv(a)), inv(u))
        gj = mul(mul(w, inv(b)), inv(w))
        lower = mul(mul(u, y), inv(w))
        raw = sub(mul(mul(inv(gi), lower), gj), lower)
        assert n2(raw) == n2(r)
        cases += 1
    print("PR2,9,10 rational quaternion identities", cases)

def check_face():
    d = runpy.run_path(str(Path(__file__).with_name("check_stagger.py")))
    def get(key):
        return d[key]
    prodq, iq, unit, ahead, tm, dotq, norm, step = map(
        get, ('mul', 'inv', 'unit', 'ahead', 'triple', 'inner', 'norm', 'step'))
    gen = np.random.default_rng(285410)
    count = edges = 0
    for t, n, p, typ in product((4, 6, 8), (3, 4, 7, 9), (0, 1), range(4)):
        shape = (t, n, n+1)
        rand = lambda *s: unit(gen.normal(size=(*s, 4)))
        q, w, l = rand(*shape, 3), rand(*shape, 3), rand(*shape)
        h = np.zeros_like(l)
        h[..., 0] = 1
        h[p::2] = rand(t//2, n, n+1)
        if typ == 1:
            h[p::2, ::2] = -np.array(one)
        if typ == 2:
            h[p::2, ::2] = one
        if typ == 3:
            h[p::2] = rand(t//2, 1, 1)
        H = h.copy()
        H[..., 1:] = 0
        H[..., 0] = 1
        scores = []
        for j in range(3):
            shifted = q.copy()
            shifted[..., 0, :] = tm(H, q[..., 0, :], iq(ahead(H, 0)))
            point = get('wall_gauge')(shifted, iq(H))
            assert np.max(abs(point[..., 0, :]-q[..., 0, :])) < 1e-12
            scores.append(step(point, l, w))
            # The cross-step Haar variables must be transformed at the first wall.
            assert abs(scores[-1]-step(shifted, prodq(H, l), w)) < 2e-10
            H = prodq(h, H)
        total = ans = 0.
        for axis in (1, 2):
            T = lambda x: tm(iq(h), x, ahead(h, axis))
            v = q[..., axis, :]
            edge = q[..., 0, :]
            prev = lambda x: np.roll(x, 1, axis=0)
            lo = prev(tm(iq(edge), v, ahead(edge, axis)))
            hi = tm(edge, ahead(v, 0), iq(ahead(edge, axis)))
            out = tm(l, w[..., axis, :], iq(ahead(l, axis)))
            for y, k in ((lo, .5), (hi, .5), (out, 1.)):
                c = dotq(y, 2*T(v)-T(T(v))-v)
                a, b = norm(T(v)-v), norm(T(y)-y)
                assert (abs(c) <= a*b+1e-12).all()
                bound = 3*a*a+2*norm(h[..., 1:])*a*norm(y-T(v))
                assert (abs(c) <= bound+1e-12).all()
                total += k*float(c.sum())
                ans += k*float(bound.sum())
                edges += c.size//2
        assert abs(2*scores[1]-scores[0]-scores[2]-total) < 2e-10
        assert abs(total) <= ans+2e-10
        count += 1
    print("PR11 complete steps", count, "active face terms", edges)

def check_path():
    for n in range(2, 90):
        l = np.arange(n)
        q = (2/n)**.5*np.cos((l[:,None]+.5)*l*math.pi/n)
        q[:,0] *= .5**.5
        e = 4*np.sin(l*math.pi/(2*n))**2
        u = np.diff(q, axis=0)
        assert np.max(abs(u.T@u-np.diag(e))) < 1e-12
        a = e[:,None]+e
        a[0,0] = np.inf
        assert ((q*q)@(1/a)@(q*q).T).max() <= 4*(1+math.log(n))
    print("PR6 path lengths", n-1)

def check_haar():
    # Quaternion group. One loop at the shared vertex and one at the next x-wall.
    # This only tests the change of variables, not the required four-dimensional geometry.
    G = sorted(set(tuple(s*(i == j) for i in range(4)) for j in range(4) for s in (-1, 1)))
    tr = lambda h: h[0]
    mass = lambda g: F(3+tr(g), 1)
    axis = lambda v: G[(G.index(v)+3) % 8]
    # h selected by v. The point-gauge map on v need not be a permutation.
    ax = {v: next((h for h in G if mul(mul(inv(h), v), h) == v), axis(v))
          if v[1:] > (0,0,0) else next((h for h in G if mul(mul(inv(h),v), h) != v), axis(v))
          for v in G}
    assert len({mul(mul(inv(ax[v]), v), ax[v]) for v in G}) < len(G)
    test = 0
    for v, w, u in product(G, repeat=3):
        h = ax[v]
        vals = set()
        T = lambda g, a: mul(mul(g,a),inv(g))
        score = lambda a,c,z: mass(mul(a,z))*mass(mul(z,inv(c)))
        for j in range(3):
            s = (one,h,mul(h,h))[j]
            left = sum(score(mul(u,inv(s)),s,z) *
                       mass(mul(v,inv(T(z,w)))) for z in G)
            right = sum(score(u,one,z)*mass(mul(T(inv(s),v),inv(T(z,w)))) for z in G)
            assert left == right
            vals.add(left)
            test += 1
    print("PR12 aggregate finite gauge sums", test)

if __name__ == "__main__":
    check_local()
    check_face()
    check_path()
    check_haar()
