"""Finite algebra, geometry and mask checks for M1-M6. No production samples."""
from collections import Counter
from itertools import combinations, product

import numpy as np

rng = np.random.default_rng(281)
counts = Counter()
one = np.array([1., 0., 0., 0.])
norm = np.linalg.norm


def close(a, b, eps=2e-10):
    np.testing.assert_allclose(a, b, atol=eps, rtol=eps)


def mul(a, *others):
    for b in others:
        a = np.r_[a[0]*b[0] - a[1:] @ b[1:],
                  a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]
    return a


def inv(a):
    return a * [1, -1, -1, -1]


def unit():
    a = rng.normal(size=4)
    return a/norm(a)


def expq(v):
    t = norm(v)
    return np.r_[np.cos(t), np.sinc(t/np.pi)*v]


def logq(q):
    t = norm(q[1:])
    return q[1:] * (np.arctan2(t, q[0])/t if t else 0.)


def comm(a, b):
    return mul(a, b, inv(a), inv(b))


def power(a, n):
    q = one
    while n:
        if n % 2:
            q = mul(q, a)
        a = mul(a, a)
        n //= 2
    return q


def spin(l, q):
    m = np.arange(-l, l+1)
    plus = np.diag(np.sqrt((l-m[:-1])*(l+m[:-1]+1)), -1)
    s = np.array([(plus + plus.T)/2, (plus - plus.T)/2j, np.diag(m)])
    w, u = np.linalg.eigh(np.einsum('i,ijk->jk', logq(q), s))
    return (u*np.exp(-2j*w)) @ u.conj().T


def check_amplification():
    for l in range(1, 7):
        a, b = unit(), unit()
        close(spin(l, mul(a, b)), spin(l, a) @ spin(l, b))
    for B in [1., 1.00001, 1.9, 3., 65.2, 1.e4, np.inf]:
        r = 1/np.sqrt(B)
        n = int(np.ceil(B)) if r else 0
        t = n/B if r else 1.
        for h in [.25, .5]:
            u = np.array([0., 0., h])
            H = expq(r*u)

            def amplified(a):
                if not r:
                    return expq(2*t*np.cross(a, u))
                Q = comm(expq(r*a), H)
                assert norm(Q-one) <= .5*r*r + 1.e-12
                q = power(Q, n)
                close(q, expq(t*logq(Q)/(r*r)))
                return q

            stencil = [one]
            for v in np.eye(3):
                ds = 1.e-5
                actual = (amplified(ds*v)-amplified(-ds*v))[1:]/(2*ds)
                target = (t/r)*(v-mul(H, np.r_[0., v], inv(H))[1:]) if r else 2*t*np.cross(v, u)
                close(actual, target, 2.e-8)
                stencil.extend([amplified(.4*v), amplified(-.4*v)])
                counts['M2 derivative'] += 1
            for l in range(1, 7):
                avg = np.mean([spin(l, q) for q in stencil], axis=0)
                assert norm(avg, 2) < .999
                counts['M2 finite stencil'] += 1


def check_masks():
    for size in [1, 2, 4, 9, 16]:
        rows = int(np.ceil(192*np.log(2+size)))
        code = rng.integers(0, 2, size=(rows, size))
        for s in range(1, 5):
            for cols in combinations(range(size), s):
                assert np.mean(np.sum(code[:, cols], axis=1) == 1) >= 1/8
                counts['mask isolation'] += 1


def check_transport():
    for _ in range(100):
        tail, head, g, a, b = (unit() for _ in range(5))
        q = comm(a, b)
        n = int(rng.integers(1, 101))
        p = power(q, n)
        w = mul(head, p, inv(head))
        moved = mul(inv(tail), g, head)
        close(mul(tail, moved, p, inv(head)), mul(g, w))
        f = unit()
        close(mul(moved, inv(mul(inv(tail), f, head)))[0], mul(g, inv(f))[0])
        close(mul(g, q, inv(mul(f, q))), mul(g, inv(f)))
        z, v = np.exp(1j*rng.uniform(-np.pi, np.pi, size=2))
        close(z*v/z/v, 1.)
        counts['M6 transport and obstructions'] += 1


def check_geometry(D):
    periods = np.array(([101, 103, 107, 109][:D] + [1]*(4-D)))
    e1, e2 = np.eye(4, dtype=int)[:2]
    pos = (1, 2, -1, -2)
    neg = (-1, -2, 1, 2)

    def key(z, axis=0):
        return tuple(z % periods), axis

    def path(z, word):
        z = z.copy()
        links = []
        for step in word:
            axis = abs(step)-1
            if step < 0:
                z[axis] -= 1
            links.append((key(z, axis), step > 0))
            if step > 0:
                z[axis] += 1
        return links

    def read(z, word):
        return {k for k, sign in path(z, word)}

    def neighbours(k):
        z, axis = k
        assert axis == 0
        return {(tuple((z-b*np.eye(4, dtype=int)[j]) % periods), j)
                for j in range(1, 4) for b in (0, 1)}

    pool = [i*e1+j*e2 for i in (-1, 0, 1) for j in (-2, -1, 0, 1)]
    for s in range(1, 5):
        for heads in combinations(pool, s):
            layers = {z[1] % periods[1] for z in heads}
            d = next(z for z in heads if not any((z[1]+b) % periods[1] in layers for b in (1, 2)))
            p = key(d+e2)
            assert p in read(d, pos) and p not in read(d, neg)
            assert all(p not in read(z, pos+neg) for z in heads if z is not d)
            counts['M4 exposure'] += 1

    # Across the seam. Two slots coincide and a third reads the second
    # private edge of that group through a differently based plaquette.
    d = -e1-e2
    heads = (d, d, d-e1-e2, d-e2)
    side = 24
    x = np.array([13]*D + [0]*(4-D))
    lines = {key(x+z+(j-x[0])*e1) for z in heads for j in range(side-1)}
    private, incident, prior_reads = set(), set(), set()
    for coords in product(range(0, side, 10), repeat=D):
        y = np.array(list(coords)+[0]*(4-D))
        p, s = key(y+d+e2), key(y+d-e1-e2)
        if {p, s} & lines:
            continue
        assert s in read(y+heads[2], pos)
        assert s in read(y+d, neg) and p not in read(y+d, neg)
        current = set().union(*(read(y+z, pos+neg) for z in heads))
        assert not current & private and not prior_reads & {p, s}
        for z in heads:
            word = [sign*(a+1) for a in range(D)
                    for sign in [int(np.sign(y[a]-x[a]))] for _ in range(abs(y[a]-x[a]))]
            assert {k for k in read(x+z, word) if k[1] == 0} <= lines
        prior_reads |= current
        for k in (p, s):
            assert not incident & neighbours(k)
            private.add(k)
            incident |= neighbours(k)
        counts['M4 separated centres'] += 1
    assert len(private) >= 8

    # Check Wilson conditional additivity on actual oriented faces.
    # Period-one transverse axes read the same private link twice.
    pairs = list(sorted(private))[:6]
    faces = set().union(*(neighbours(k) for k in pairs))
    paths = [path(np.array(z), (1, j+1, -1, -1-j)) for z, j in faces]
    assert all(len({k for k, sign in w} & private) == 1 for w in paths)
    if D < 4:
        assert any(len({k for k, sign in w}) < 4 for w in paths)
    base = {k: unit() for w in paths for k, sign in w}
    alt = {k: unit() for k in pairs}

    def cost(field):
        return sum(1-mul(*(field[k] if sign else inv(field[k]) for k, sign in w))[0]
                   for w in paths)

    before = cost(base)
    close(cost(base | alt)-before, sum(cost(base | {k: alt[k]})-before for k in pairs))
    counts['Wilson action additivity'] += 1


if __name__ == '__main__':
    check_amplification()
    check_masks()
    check_transport()
    for dim in (2, 3, 4):
        check_geometry(dim)
    print('OK', sum(counts.values()), dict(counts))
