"""Offline checks for the strong-coupling Wilson slice and its diffusion limit.

Only the local graph, rational coefficients, and limiting readouts are tested.
The heat-band test uses the order-four symbol, not a simulation of the Wilson law.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import quad


def coefficients():
    # A rooted face deletion has at most 20 neighbours.
    z = 2**21 * Q(2, 2**34)
    deletion = z/(1-20**2*z)
    assert deletion < Q(1, 2)
    # c(beta) = 1 + a beta^2 + b beta^4 + c beta^6 + ...
    a, b, c = Q(1, 8), Q(1, 192), Q(1, 9216)
    l4, l6 = b-a*a/2, c-a*b+a**3/3
    sigma2 = 4 * 12 * l4 * 4**2
    sigma4 = 4 * 30 * l6 * 4**4
    u3 = 4*l4*4**3
    cap = Q(2**8, 2**12)
    cube = 4 * cap * Q(4**4, 2**6)
    assert (sigma2, sigma4, u3, cube) == (-2, Q(10, 3), Q(-2, 3), 1)
    for top, expected in ((22, Q(-98, 3)), (-2, Q(-26, 3))):
        mass4 = -(sigma4+12+top) + sigma2**2/2 + 2*u3*sigma2
        assert mass4 == expected
        print("order-four mass coefficient in u, branch", top, mass4)
    print("deletion bound, sigma2, sigma4, u3, cube", deletion, sigma2,
          sigma4, u3, cube)


def graph():
    side = 10
    origin = (0, 0, 0)

    def add(x, i, d=1):
        return tuple((v + d*(i == j)) % side for j, v in enumerate(x))

    def edge(x, i, d):
        return (x if d == 1 else add(x, i, -1), i)

    faces, through = {}, defaultdict(set)
    for x in product(range(side), repeat=3):
        for i, j in combinations(range(3), 2):
            p = (x, 3-i-j)
            faces[p] = frozenset(((x, i), (x, j), (add(x, i), j), (add(x, j), i)))
            for e in faces[p]:
                through[e].add(p)

    def closed(p):
        seen, done = set(), []

        def visit(ps):
            if ps in seen:
                return
            seen.add(ps)
            counts = Counter(e for q in ps for e in faces[q])
            # A third face through an edge is allowed. Only edges with exactly
            # one incident active face require another face in this search.
            boundary = {e for e, count in counts.items() if count == 1}
            if not boundary:
                done.append(ps)
                return
            if len(ps) == 6 or len(boundary) > 4*(6-len(ps)):
                return
            for q in through[min(boundary)] - ps:
                visit(ps | {q})
        visit(frozenset({p}))
        assert len(done) == 2 and all(len(cl) == 6 for cl in done)
        for cl in done:
            counts = Counter(e for q in cl for e in faces[q])
            assert set(counts.values()) == {2} and len(counts) == 12
            vs = {x for x, j in counts} | {add(x, j) for x, j in counts}
            assert len(vs) == 8
        return done

    # Two faces with a common edge have a simple six-edge boundary. It fixes
    # the unordered pair, including bent pairs. Each row has two entries.
    pairs = {}
    for neighbours in through.values():
        for p, q in combinations(neighbours, 2):
            cycle = faces[p] ^ faces[q]
            assert len(cycle) == 6 and cycle not in pairs
            vertices = Counter(v for x, j in cycle for v in (x, add(x, j)))
            assert len(vertices) == 6 and set(vertices.values()) == {2}
            pairs[cycle] = frozenset((p, q))
    assert len(pairs) == 6*len(faces)

    def center(p):
        x, normal = p
        return np.array(x) + .5*(np.arange(3) != normal)

    entries = []
    for i in range(3):
        p = (origin, i)
        adjacent = {q for e in faces[p] for q in through[e]} - {p}
        assert len(adjacent) == 12
        row = Counter(adjacent)
        for cube in closed(p):
            row.update(cube - {p})
        assert sum(row.values()) == 22 and len(row) == 14
        for q, w in row.items():
            delta = (center(q)-center(p)+side/2) % side-side/2
            entries.append((i, q[1], delta, w))
    rng = np.random.default_rng(131113)
    err = 0.
    for k in rng.uniform(-pi, pi, size=(60, 3)):
        mat = np.zeros((3, 3), dtype=complex)
        for i, j, delta, w in entries:
            mat[i, j] += w*np.exp(1j*(delta@k))
        err = max(err, abs(mat-symbol(k)).max())
    assert err < 1.e-12
    print("faces, adjacent pairs, max symbol residual", len(faces), len(pairs), err)


def symbol(p):
    x = np.cos(p/2)
    a = 8*x[..., :, None]*x[..., None, :]
    for i in range(3):
        a[..., i, i] = 2*np.cos(p).sum(axis=-1)
    return a


def heat():
    assert np.allclose(np.linalg.eigvalsh(symbol(np.zeros(3))), [-2, -2, 22])
    direction = np.array([1., 2., 3.])/sqrt(14)
    h = .001
    curvature = (22-np.linalg.eigvalsh(symbol(h*direction))[-1])/h**2
    assert abs(curvature-7/3) < 1.e-6
    # A finite integration window in u=sqrt(T)*p, well within the first zone.
    z = np.linspace(-4.8, 4.8, 45)
    u = np.stack(np.meshgrid(z, z, z, indexing="ij"), axis=-1).reshape(-1, 3)
    expected = np.exp(-np.array([1., 4.])/(4*(7/3)))
    print("order-four symbol diffusivity", curvature, "limits", *expected)
    for t in (4, 16, 256, 4096):
        p = u / sqrt(t)
        val, vec = np.linalg.eigh(symbol(p))
        density = np.sum(vec[:, 0, :]**2*np.exp(t*(val-22)), axis=1)*np.sin(p[:, 1])**2
        c = np.array([density@np.cos(k*u[:, 0])/density.sum() for k in (1, 2)])
        print("model T, c1, c2", t, *c)
    assert abs(c-expected).max() < 1.e-5


def probes():
    """Analytic real Gaussian readouts and independent Monte Carlo diagnostics."""
    rng = np.random.default_rng(181320)
    r, diffusivity = 1/sqrt(3), .35
    norm = sqrt(pi**1.5*diffusivity**2.5/2)

    def integ(a, s=0, j=0):
        return quad(lambda x: x**j*exp(-(x-s)**2/(2*diffusivity)), -a, a)[0]

    def inner(a, s=0):
        return (integ(a, s)*integ(a)*integ(a, j=2)
                / (norm*sqrt(8*a**5/3)))

    def verify(cov, exact, derivative=False):
        assert np.linalg.eigvalsh(cov).min() > 0
        x, y, g, h = rng.multivariate_normal(np.zeros(4), cov, 400000).T
        if derivative:
            sample = 2*x*y*(g*h > 0)
        else:
            sample = (x*x-y*y)*(abs(g) > abs(h))
        se = sample.std(ddof=1) / sqrt(len(sample))
        assert abs(sample.mean()-exact) < 6*se
        print("derivative" if derivative else "two blocks",
              "theory, sample, SE", exact, sample.mean(), se)

    s = 2.
    a = s/4
    b, h = r*inner(a), r*inner(a, s)
    c = exp(-s*s/(4*diffusivity))
    assert b > h > 0
    verify([[1, c, b, h], [c, 1, h, b], [b, h, 1, 0], [h, b, 0, 1]],
           2/pi*(b*b-h*h))
    a = 1.
    b = r*inner(a)
    h = r*integ(a)*integ(a, j=2)**2 / (norm*diffusivity*sqrt(8*a**7/9))
    verify([[1, 0, b, 0], [0, 1/(2*diffusivity), 0, h],
            [b, 0, 1, 0], [0, h, 0, 1]], 2/pi*b*h, True)


if __name__ == "__main__":
    coefficients()
    graph()
    heat()
    probes()
