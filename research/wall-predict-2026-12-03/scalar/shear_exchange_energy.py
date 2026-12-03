"""Deterministic checks for shear_exchange_energy.md. Python standard library."""
import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def log_bounds(x, n=32):
    """Positive atanh series and its geometric remainder, 1 <= x <= 2."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    lo = 2 * sum(z ** (2*i + 1) / (2*i + 1) for i in range(n))
    return lo, lo + 2 * z ** (2*n + 1) / ((2*n + 1) * (1-z*z))


def constants():
    log2 = log_bounds(Q(2))
    log450 = log_bounds(Q(450, 256))
    lam = Q(1800, 450**2-1)
    b = [log_bounds(Q(451, 449))[i] + lam * (8*log2[i]+log450[i])/2
         for i in (0, 1)]
    assert Q(3, 2)*log2[1] < Q(106, 100)
    pressure = Q(3, 4)*log_bounds(1/(1-2*lam))[1]+Q(1, 100000)
    margin = b[0]-2*pressure
    assert margin > Q(467, 100000) and 2*b[1] < 1
    assert Q(22, 7)**4/6 < 17
    gauge = (17*72+Q(3, 2)*3*(4+17*72+32))/2
    assert gauge == 3447 < 3500
    coef = Q(106, 100)*12*7000
    assert coef == 89040
    # n=24 and the slope in n. lambda >= 4 exp(-2U), R >= 1.
    assert 4*(100000*22-coef*23) > 22 and 4*(100000-coef) > 1
    # lambda <= 8 exp(-2U), exp(2U) >= (2U)^2/2, R >= 1.
    assert Q(12*8*7000*2, 200000**2) < Q(1, 2)
    return dict(lambda_exact=str(lam), margin_lower_floor_1e12=int(margin*10**12),
                gauge_constant=int(gauge), cube_pressure_coefficient=int(coef))


def exchange():
    """Sum over all ordered paths vs all layerwise unordered pairs."""
    checked = 0
    signs = set()
    example = None
    for n in (2, 3, 4):
        dim = 3
        states = range(dim)
        pairs = list(combinations(states, 2))
        inners = pairs + [(x, x) for x in states]
        kernels = [[[1+(3*i+7*x+5*y+3*x*y+i*x*y) % 13
                     for y in states] for x in states] for i in range(n)]
        def weight(i, x):
            return 1 + (i*5+x*3) % 7 if 0 < i < n else 1
        K = [[int(x == y) for y in states] for x in states]
        for i, k in enumerate(kernels):
            K = [[sum(K[x][z]*k[z][y] for z in states)*weight(i+1, y)
                  for y in states] for x in states]
        for left, right in product(pairs, repeat=2):
            x, u = left
            y, v = right
            a, b = K[x][y]*K[u][v], K[x][v]*K[u][y]
            total = signed = 0
            for mid in product(inners, repeat=n-1):
                row = (left,) + mid + (right,)
                w = prod(weight(i, r)*weight(i, s) for i, (r, s) in enumerate(row))
                den = 2**sum(r == s for r, s in mid)
                pos = neg = w
                for k, (r, s), (t, z) in zip(kernels, row, row[1:]):
                    A, B = k[r][t]*k[s][z], k[r][z]*k[s][t]
                    pos *= A+B
                    neg *= A-B
                total += Q(pos, den)
                signed += Q(neg, den)
            assert (total, signed) == (a+b, a-b)
            signs.add((a > b) - (a < b))
            example = str(Q(signed, total))
            checked += 1
    assert {-1, 1} <= signs
    return dict(endpoint_tests=checked, last_signed_ratio=example)


def free_ends():
    """Non-uniform left and right messages. Check the sign in (10)."""
    k = [((1, 5), (2, 7)), ((9, 3), (5, 8)), ((2, 3), (4, 5))]
    paths = list(product(range(2), repeat=4))
    left, right = (2, 7), (11, 3)
    f, g = (3, -1), (2, 5)
    def mass(x):
        return left[x[0]]*right[x[-1]]*prod(
            a[i][j] for a, i, j in zip(k, x, x[1:]))
    Z = sum(map(mass, paths))
    def average(fn):
        return Q(sum(fn(x)*mass(x) for x in paths), Z)
    cov = (average(lambda x: f[x[0]]*g[x[-1]])
           - average(lambda x: f[x[0]])*average(lambda x: g[x[-1]]))
    total = Q(0)
    for x, y in product(paths, repeat=2):
        u, v = zip(*(sorted(pair) for pair in zip(x, y)))
        z = Q((f[u[0]]-f[v[0]])*(g[u[-1]]-g[v[-1]]), 2)
        for i, a in enumerate(k):
            j = i+1
            A = a[u[i]][u[j]]*a[v[i]][v[j]]
            B = a[u[i]][v[j]]*a[v[i]][u[j]]
            z *= Q(A-B, A+B)
        total += mass(x)*mass(y)*z/Z**2
    assert cov == total != 0
    return dict(path_pairs=len(paths)**2, signed_covariance=str(cov))


def curved():
    """Exact quaternion test with a non-flat wall and interior gauge freedom."""
    one = (1, 0, 0, 0)
    i = (0, 1, 0, 0)
    j = (0, 0, 1, 0)
    h = (Q(3, 5), Q(4, 5), 0, 0)
    def mul(q, r):
        a, b, c, d = q
        w, x, y, z = r
        return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
                a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)
    def inv(q):
        return (q[0], -q[1], -q[2], -q[3])
    def step(x, k):
        return tuple(v+(t == k) for t, v in enumerate(x))
    points = list(product(range(3), repeat=3))
    edges = [(x, t) for x in points for t in range(3) if x[t] < 2]
    U = {e: one for e in edges}
    U[(0, 0, 0), 1] = i
    U[(0, 0, 0), 2] = j
    V = U.copy()
    V[(0, 1, 1), 0] = h
    def act(F, q):
        def g(x):
            return q if x == (1, 1, 1) else one
        return {(x, t): mul(mul(g(x), F[x, t]), inv(g(step(x, t))))
                for x, t in edges}
    def energy(F):
        return sum(1-mul(mul(F[x, a], F[step(x, a), b]),
                         inv(mul(F[x, b], F[step(x, b), a])))[0]
                   for x in points for a, b in combinations(range(3), 2)
                   if max(x[a], x[b]) < 2)
    def k(F, G):
        return sum(1-mul(F[e], inv(G[e]))[0] for e in edges)
    V2 = act(V, j)
    assert energy(V) == energy(V2) and energy(U) > 0
    assert act(V2, inv(j)) == V and k(U, V2) > k(U, V) > 0
    assert mul(i, j) != mul(j, i)
    assert sum(U[e] != V2[e] for e in edges) == 6
    return dict(raw=str(k(U, V2)), aligned=str(k(U, V)),
                energy_U=str(energy(U)), energy_V=str(energy(V)))


def det(a):
    """Bareiss elimination, positive definite integral input."""
    a = [list(row) for row in a]
    d = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                num = pivot*a[i][j] - a[i][k]*a[k][j]
                assert num % d == 0
                a[i][j] = num//d
        d = pivot
    return a[-1][-1]


def incidence():
    """2^4 open vertices. One non-symmetric gauge tree, six weakenings."""
    axes = range(4)
    verts = list(product((0, 1), repeat=4))
    def step(x, i):
        return x[:i]+(1,)+x[i+1:]
    chords = [(x, i) for x in verts for i in axes
              if not x[i] and any(x[j] for j in range(i))]
    m = len(chords)
    assert m == 17
    groups = list(combinations(axes, 2))
    faces = []
    for i, j in groups:
        for x in verts:
            if x[i] or x[j]:
                continue
            row = {(x, i): 1, (step(x, i), j): 1, (step(x, j), i): -1, (x, j): -1}
            faces.append(((i, j), [row.get(c, 0) for c in chords]))
    def gram(o):
        return [[sum(r[k]*r[l] for g, r in faces if o is None or g == o)
                 for k in range(m)] for l in range(m)]
    H = gram(None)
    d = det(H)
    assert d > 0
    vals = []
    for o in groups:
        A = gram(o)
        # rank(A) <= 4. Interpolate the derivative of det(H+j A) at zero.
        def lin(w, u):
            return det([[w*h+u*a for h, a in zip(row, ar)] for row, ar in zip(H, A)])
        deriv = sum(w*lin(1, i) for i, w in enumerate((-25, 48, -36, 16, -3)))
        assert Q(deriv, 12*d) == Q(m, 6)
        half = Q(lin(2, -1), 2**m*d)
        assert half**6 >= Q(1, 2)**m
        vals.append(half)
    assert len(set(vals)) == 1
    return dict(faces=len(faces), chords=m, orientations=len(vals), determinant=d,
                trace_fraction=str(Q(m, 6)), half_ratio=str(vals[0]))


def wall_control():
    # Wall is a slow sign chain, the released sign is refreshed independently.
    delta = Q(1, 10**6)
    n = 24
    wall = (1-delta)**n
    assert wall > Q(99997, 100000)
    return dict(released_cross_ratio_log=0, wall_eigenvalue=str(1-delta),
                wall_lag_24_floor_1e12=int(wall*10**12))


if __name__ == "__main__":
    print(json.dumps({"constants": constants(), "exchange": exchange(),
                      "free_ends": free_ends(), "curved": curved(),
                      "incidence": incidence(), "wall_control": wall_control()},
                     indent=2, sort_keys=True))
