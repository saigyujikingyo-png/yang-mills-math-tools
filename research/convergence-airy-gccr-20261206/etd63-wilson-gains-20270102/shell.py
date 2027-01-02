"""SH finite geometry and replica tests. Run python3 -I -B shell.py."""
from itertools import product
from math import pi
import numpy as np


def unit(a):
    return a / np.linalg.norm(a)


def mul(a, b):
    return np.r_[a[0]*b[0] - a[1:]@b[1:],
                 a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]


def inv(a):
    return a * np.array([1., -1, -1, -1])


def strip():
    rng = np.random.default_rng(6531)
    N = 16
    o = (0, N-1, 0)
    B = {(0, N-1+j, 0) for j in range(6*N+1)}

    def step(x, i, s=1):
        v = list(x)
        v[i] += s
        return tuple(v)

    I = set()
    for x in B:
        for i in range(3):
            if step(x, i) not in B:
                I.add((x, i))
            if step(x, i, -1) not in B:
                I.add((step(x, i, -1), i))
    assert len(I) == 4*(6*N+1)+2
    for j in range(6*N+1):
        x = step(o, 1, j)
        assert (x, 0) in I
        if j < 6*N:
            assert (x, 1) not in I and (step(x, 0), 1) not in I
    for r in (1, 2, 4, 8, 16):
        lo, hi = N-r, N-1
        assert lo % r == 0 and o[1]+r-hi == r
        fb = (o[1]+6*r)//r*r
        assert fb-hi == 5*r+1
        assert fb//(2*r)*2*r - (lo//(2*r)*2*r+2*r-1) <= 6*r

    # A noncommuting SU(2) strip with perturbed plaquettes.
    one = np.array([1., 0., 0., 0.])
    a = unit(rng.normal(size=4))
    x = a
    P = Q = Ph = Qh = one
    plc = noise = 0.
    for j in range(6*N):
        l = unit(rng.normal(size=4))
        r = unit(rng.normal(size=4))
        z = 2*l + .02*rng.normal(size=4)
        w = 2*r + .02*rng.normal(size=4)
        err = np.linalg.norm(z-2*l) + np.linalg.norm(w-2*r)
        assert np.linalg.norm(unit(z)-l)+np.linalg.norm(unit(w)-r) <= err+1e-12
        noise += err
        nxt = unit(mul(mul(inv(l), x), r) + .003*rng.normal(size=4))
        f = mul(mul(mul(l, nxt), inv(r)), inv(x))[0]
        plc += np.sqrt(2*(1-f))
        x, P, Q = nxt, mul(P, l), mul(Q, r)
        Ph, Qh = mul(Ph, unit(z)), mul(Qh, unit(w))
        assert np.linalg.norm(a-mul(mul(P, x), inv(Q))) <= plc+1e-11
        assert np.linalg.norm(a-mul(mul(Ph, x), inv(Qh))) <= plc+noise+1e-11
    print("SH1-2 strip: 96 steps, 5 simultaneous dyadic scales, k =", len(I))


def torus(L):
    sites = list(product(range(L), repeat=3))
    edges = [(v, i) for v in sites for i in range(3)]
    adj = {e: set() for e in edges}
    faces = []

    def shift(v, i):
        w = list(v)
        w[i] = (w[i]+1) % L
        return tuple(w)

    for v in sites:
        for i in range(3):
            for j in range(i+1, 3):
                face = {(v, i), (v, j), (shift(v, j), i), (shift(v, i), j)}
                faces.append(face)
                for e in face:
                    adj[e].update(face-{e})
    assert max(map(len, adj.values())) == 12

    def cut(V):
        return {(v, i) for v, i in edges if (v in V) != (shift(v, i) in V)}

    def comps(T):
        seen = set()
        groups = []
        for e in edges:
            if e in T and e not in seen:
                comp, todo = {e}, [e]
                while todo:
                    f = todo.pop()
                    add = (adj[f] & T) - comp
                    todo.extend(add)
                    comp.update(add)
                assert all(len(comp & p) % 2 == 0 for p in faces)
                seen.update(comp)
                groups.append(comp)
        assert seen == T
        return groups

    # A cut can be the union of two individually non-exact cocycles.
    slabs = comps(cut({v for v in sites if v[0] < L//2}))
    assert len(slabs) == 2
    for C in slabs:
        assert len(C) == L**2
        for y, z in product(range(L), repeat=2):
            assert sum(((x, y, z), 0) in C for x in range(L)) == 1
    stars = [{v} for v in [(0, 0, 0), (L//2, L//2, L//2)]]
    assert all(cut(V) in comps(cut(stars[0] | stars[1])) for V in stars)
    print("SH3 torus: two winding components of size", L**2, "and two exact stars")


def replicas():
    # Entire 3x3 open grid. Enumerate all 256 distinct signs and 65536 pairs.
    V = list(product(range(3), repeat=2))
    E = [(a, b) for a in range(9) for b in range(a+1, 9)
         if sum(abs(V[a][i]-V[b][i]) for i in range(2)) == 1]
    vertices = np.array([(1,)+s for s in product((1, -1), repeat=8)])
    signs = np.array([vertices[:, i]*vertices[:, j] for i, j in E]).T
    by_sign = {tuple(s): j for j, s in enumerate(signs)}
    rng = np.random.default_rng(49361)
    b = rng.normal(size=len(E))*.23
    prob = np.exp(signs @ b)
    prob /= prob.sum()
    faces = []
    for i, j in product(range(2), repeat=2):
        p = {k for k, xy in enumerate(E)
             if all(i <= V[a][0] <= i+1 and j <= V[a][1] <= j+1 for a in xy)}
        assert len(p) == 4
        faces.append(p)
    e, f = 0, len(E)-1
    s = signs[:, e]
    h = signs[:, f]
    cov = prob @ (s*h) - (prob@s)*(prob@h)
    pairs, cancelled, retain = 0, 0., 0.
    for T in signs:
        if T[e] == 1 or T[f] == 1:
            continue
        neg = set(np.flatnonzero(T == -1))
        C = {e}
        while True:
            old = len(C)
            for p in faces:
                if p & C:
                    C |= p & neg
            if old == len(C):
                break
        a = np.ones(len(E), dtype=int)
        a[list(C)] = -1
        assert tuple(a) in by_sign
        other = np.array([by_sign[tuple(w*T)] for w in signs])
        swap = np.array([by_sign[tuple(w*a)] for w in signs])
        q = prob*prob[other]
        integrand = (s-s[other])*(h-h[other])*.5
        assert np.max(np.abs(q-q[swap])) < 1e-13
        if f not in C:
            assert np.all(integrand == -integrand[swap])
            cancelled += q@integrand
            pairs += len(signs)
        else:
            retain += q@integrand
    assert abs(cancelled) < 1e-13 and pairs > 0 and abs(retain-cov) < 1e-13
    # For every cut, test the one-replica flip bound for each true sign.
    for C in signs:
        ix = np.flatnonzero(C == -1)
        masses = {}
        for key, mass in zip(signs[:, ix], prob):
            masses[tuple(key)] = masses.get(tuple(key), 0.) + mass
        bound = np.minimum(1., np.exp(-2*(signs[:, ix] @ b[ix])))
        actual = np.array([masses.get(tuple(-key), 0.) for key in signs[:, ix]])
        assert np.all(actual <= bound + 1e-13)
    print("SH3-4 exhaustive pairs:", len(signs)**2, "separated cancellations:", pairs)


def rates():
    # A sample slope only. Thresholds are strict asymptotic inequalities.
    c, theta, b = .5, .5, 11/(3*pi*pi)
    for kind, gain in (("SH4", lambda r: 2*c*b*(4*r+2)),
                       ("SH5", lambda r: c*(1-theta**2/2)*b*r)):
        r = 1
        while gain(r) <= 3:
            r *= 2
        assert gain(r) > 3 and (r == 1 or gain(r//2) <= 3)
        print(kind, "illustrative fixed r0:", r, "power vs 3:", round(gain(r), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    strip()
    torus(6)
    replicas()
    rates()
