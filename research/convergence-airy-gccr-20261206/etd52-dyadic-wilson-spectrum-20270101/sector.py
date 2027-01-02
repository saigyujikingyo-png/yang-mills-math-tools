"""Finite checks for ST. Uses only Python's standard library."""
import cmath
import itertools as it
import math
import random


def check_skew(t, r, w, b, c):
    """(t,-w), (0,rw) and (w,-t), (0,rt) after exchange."""
    dims = (t, r*w, b, c)
    target = (w, r*t, b, c)

    def wrap(x, shape, shift):
        u, v, y, z = x
        return u % shape[0], (v + (u//shape[0])*shift) % shape[1], y % b, z % c

    def switch(x):
        u, v, y, z = x
        return wrap((v, u, y, z), target, t)

    def add(x, i):
        p = list(x)
        p[i] += 1
        return tuple(p)

    vertices = list(it.product(*map(range, dims)))
    assert len(set(map(switch, vertices))) == math.prod(target)
    for x in vertices:
        for i, k in enumerate((1, 0, 2, 3)):
            assert switch(wrap(add(x, i), dims, w)) == wrap(add(switch(x), k), target, t)
    return len(vertices)*4


def check_fourier(L, t):
    """Finite group weights with positive Fourier insertions."""
    grid = list(it.product(*(range(l) for l in L)))
    terms = {}
    for p in grid:
        for c in it.product(range(2), repeat=3):
            energy = sum(1 - math.cos(2*math.pi*x/l) for x, l in zip(p, L))
            terms[p, c] = math.exp(-t*(energy + 0.4*sum(c)))
    total = sum(terms.values())

    def R(s, z):
        trace = sum(q*cmath.exp(2j*math.pi*sum(a*x/l for a, x, l in zip(s, p, L))) *
                    (-1)**sum(a*x for a, x in zip(z, c))
                    for (p, c), q in terms.items())/total
        assert abs(trace.imag) < 1.e-12 and trace.real > -1.e-12
        return trace.real

    V = math.prod(L)
    S = sum(R(s, z) for s in grid for z in it.product(range(2), repeat=3))
    assert abs(S/(8*V) - 1/total) < 1.e-12
    eps = sum(1-R([int(i == k) for k in range(3)], (0, 0, 0)) for i in range(3))
    assert eps >= -1.e-12
    eps = max(0., eps)
    assert 0 <= math.log(total) <= math.log(min(8*V, 16*math.prod(1+l*math.sqrt(eps) for l in L))) + 1.e-12


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def unit(x):
    length = math.hypot(*x)
    return tuple(v/length for v in x)


def deform(h):
    def comm(a, b):
        return math.dist(mul(a, b), mul(b, a))

    delta = max(comm(a, b) for a, b in it.combinations(h, 2))
    if delta > 0.1:
        return 0
    v = max((q[1:] for q in h), key=lambda x: math.hypot(*x))
    u = unit(v) if math.hypot(*v) > math.sqrt(delta) else (0., 0., 0.)

    def interpolate(x, s):
        t = sum(a*b for a, b in zip(u, x[1:]))
        return unit([x[0]] + [(1-s)*a + s*t*b for a, b in zip(x[1:], u)])

    for k in range(11):
        g = [interpolate(q, k/10) for q in h]
        err = max(comm(a, b) for a, b in it.combinations(g, 2))
        assert err <= delta/(1-delta) + 1.e-12
        if k == 10:
            assert err < 1.e-12
    return 1


def check_root(L, rng, tilt):
    one = (1., 0., 0., 0.)
    grid = list(it.product(*map(range, L)))
    gauge = {x: unit([rng.gauss(0, 1) for _ in range(4)]) for x in grid}
    l = max(L)
    angles = [0.6, -2.8, 1.1] if tilt else [0., math.pi, 0.]

    def jump(p, i):
        return tuple((x + int(j == i)) % L[j] for j, x in enumerate(p))

    a = {}
    for x in grid:
        for i in range(3):
            angle = angles[i] if x[i]+1 == L[i] else 0.
            base = (math.cos(angle), math.sin(angle), 0., 0.)
            w = unit([1.] + [rng.gauss(0., 2.e-4) for _ in range(3)])
            a[x, i] = mul(mul(gauge[x], mul(w, base)), conj(gauge[jump(x, i)]))
    S = sum(math.dist(mul(a[x, i], a[jump(x, i), j]), mul(a[x, j], a[jump(x, j), i]))**2
            for x in grid for i, j in it.combinations(range(3), 2))/2
    errors = []
    deformed = 0
    for root in grid:
        h = []
        for i in range(3):
            x, q = root, one
            for _ in range(L[i]):
                q = mul(q, a[x, i])
                x = jump(x, i)
            h.append(q)
        deformed += deform(h)
        P = {}
        for z in grid:
            x, q = root, one
            for i, times in enumerate(z):
                for _ in range(times):
                    q = mul(q, a[x, i])
                    x = jump(x, i)
            P[x] = q
        cost = 0.
        for x in grid:
            for i in range(3):
                target = h[i] if jump(x, i)[i] == root[i] else one
                value = mul(mul(P[x], a[x, i]), conj(P[jump(x, i)]))
                cost += math.dist(value, target)**2
        twist = sum(math.dist(mul(x,y), mul(y,x))**2 for x,y in it.combinations(h, 2))
        errors.append(cost/(S*l**3) + twist*len(grid)/(S*l**4))
    # On these shapes L_i >= l/2. At most 2l swaps off seam, 4l^2
    # swaps on seam, l^2 per commutator, with at most 6v/l seam edges.
    assert sum(errors)/len(errors) <= 24 + 192 + 6
    return len(grid), deformed


if __name__ == '__main__':
    links = sum(check_skew(t, r, w, b, c) for t, r, w, b, c in
                it.product((1, 2, 5), (1, 2, 4), (1, 2, 3), (1, 3), (1, 2)))
    spectra = 0
    for L, t in it.product(((1, 1, 1), (2, 3, 2), (3, 3, 4)), (0.25, 2., 5., 20.)):
        check_fourier(L, t)
        spectra += 1
    rng = random.Random(520701)
    runs = [check_root(L, rng, t) for L, t in it.product(
        ((1, 1, 1), (2, 2, 2), (2, 3, 4), (3, 4, 5), (4, 5, 4)), (0, 1))]
    roots, deformed = map(sum, zip(*runs))
    assert roots == deformed
    print('ST OK | shifted directed links', links, '| Fourier cases', spectra,
          '| SU(2) roots', roots, '| paths', deformed)
