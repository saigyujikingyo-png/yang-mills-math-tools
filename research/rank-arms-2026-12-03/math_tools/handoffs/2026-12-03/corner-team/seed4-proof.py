"""Finite checks for seed4-proof.md. Standard library only, Python 3.11+."""
from fractions import Fraction as F
from itertools import combinations, product
from cmath import exp as cexp
from math import comb, cos, exp, pi, sqrt
from random import Random


def det(rows):
    a = [list(row) for row in rows]
    d = F(1)
    for j in range(len(a)):
        k = next((i for i in range(j, len(a)) if a[i][j]), None)
        if k is None:
            return F(0)
        if k != j:
            a[j], a[k] = a[k], a[j]
            d = -d
        d *= a[j][j]
        for i in range(j + 1, len(a)):
            t = a[i][j] / a[j][j]
            for l in range(j, len(a)):
                a[i][l] -= t * a[j][l]
    return d


def mul(v):
    p = F(1)
    for x in v:
        p *= x
    return p


def elem(w, j):
    return sum(mul(s) for s in combinations(w, j))


def exact_deficits():
    """All subsets of the group (Z/2)^3, including a singular covariance."""
    n, count = 8, 0
    g = range(n)
    sign = lambda k, x: (-1) ** ((k & x).bit_count())
    for z in ([41, 1, 4, 7, 2, 6, 3, 5], [15, 0, 1, 0, 2, 3, 0, 0]):
        w = [F(x, sum(z)) for x in z]
        phi = [sum(w[k] * sign(k, x) for k in g) for x in g]
        assert min(phi) > 0
        edge = [1 - x for x in phi]
        mat = [[phi[i ^ j] for j in g] for i in g]
        order = sorted(g, key=lambda k: -w[k])
        for r in range(1, n + 1):
            cf = [F(sum(sign(k, x) for k in order[:r]), n) for x in g]
            assert sum(cf) == 1
            tail = sum(w[k] for k in order[r:])
            assert sum(cf[x] * edge[x] for x in g) == tail
            unseen = sum(p * (1 - p)**r for p in w)
            closed = F(0)
            for j in range(r + 1):
                closed += (-1)**j * comb(r, j) * sum(p**(j + 1) for p in w)
            assert unseen == closed
            assert sum(w[k] for k in order[2*r:]) <= 2 * unseen
            for sa in combinations(g, r):
                if 0 not in sa:
                    continue
                assert sum(F(sum(sign(k, x) for k in sa), n) * edge[x]
                           for x in g) >= tail
        for seed in ([1] * n, [1, 3, 2, 1, 5, 1, 9, 2]):
            mu = [F(x, sum(seed)) for x in seed]
            e = [F(0)] * (n + 2)
            err = [F(0)] * (n + 1)
            for r in range(n + 1):
                for ss in combinations(g, r):
                    a = [[mat[i][j] for j in ss] for i in ss]
                    d = det(a)
                    assert d >= 0
                    wt = mul(mu[i] for i in ss) * d
                    e[r] += wt
                    if not d or r == n:
                        continue
                    for x in g:
                        if x in ss:
                            continue
                        v = [mat[i][x] for i in ss]
                        coeff = [det([[v[i] if l == j else a[i][l] for l in range(r)]
                                      for i in range(r)]) / d for j in range(r)]
                        vloss = (1 - sum(coeff))**2
                        vloss += 2 * sum(c * edge[x ^ i] for c, i in zip(coeff, ss))
                        vloss -= sum(c * b * edge[i ^ j] for c, i in zip(coeff, ss)
                                     for b, j in zip(coeff, ss))
                        assert 0 <= vloss <= 1
                        err[r] += wt * mu[x] * vloss
                        count += 1
            for r in range(n + 1):
                assert err[r] == (r + 1) * e[r + 1]
                if seed == [1] * n:
                    assert e[r] == elem(w, r)
                    for s in range(1, r + 1):
                        tail = sum(w[k] for k in order[s:])
                        assert (r + 1 - s) * e[r + 1] <= tail * e[r]
    return count


def inner(a, b):
    return sum(x.conjugate() * y for x, y in zip(a, b))


def random_gram():
    """Test the feature Gram identity, compression and the angular Holder step."""
    rg = Random(190874)
    worst = 0.
    for n in range(5, 21):
        d = 4
        zs = rg.sample(range(n), d)
        ss = [rg.uniform(.1, 1.) for _ in zs]
        mu = [v / sum(ss) for v in ss]
        xi = [[sqrt(m) * cexp(2j * pi * k * z / n)
               for m, z in zip(mu, zs)] for k in range(n)]
        v = [[rg.uniform(-1, 1) + 1j * rg.uniform(-1, 1) for _ in range(2)]
             for _ in range(n)]
        w = [rg.uniform(.1, 1.) for _ in range(n)]
        x = [k / sum(w) for k in w]
        op = lambda i, j: abs(inner(v[i], v[j]))**2
        joint = sum(op(i, j)*abs(inner(xi[i], xi[j]))**2
                    for i, j in product(range(n), repeat=2))
        blk = sum(abs(sum(v[k][a] * v[k][b].conjugate() * xi[k][t] * xi[k][u].conjugate()
                          for k in range(n)))**2 for a, b in product(range(2), repeat=2)
                  for t, u in product(range(d), repeat=2))
        worst = max(worst, abs(joint - blk))
        assert abs(joint - blk) < 1e-10
        basis = []
        for p in rg.sample(range(n), 2):
            y = xi[p][:]
            for q in basis:
                c = inner(q, y)
                y = [a - c*b for a, b in zip(y, q)]
            z = sqrt(abs(inner(y, y)))
            if z > 1e-10:
                basis.append([j/z for j in y])
        h = [sum(abs(inner(q, y))**2 for q in basis) for y in xi]
        got = sum(h[i]*h[j]*op(i, j) for i, j in product(range(n), repeat=2))
        assert got <= len(basis) * joint + 1e-10
        ell = [abs(y[0])**2 for y in v]
        b = [1 + 2*y for y in h]
        lhs = sum(x[k]**.25 * ell[k]**.5 * (1/n)**.25 for k in range(n))**4
        assert lhs <= sum(xx/(a*a) for xx, a in zip(x, b))*sum(
            y*a for y, a in zip(ell, b))**2 + 1e-10
        ub = sum(xx*(1 - y + y/9) for xx, y in zip(x, h)) * (
            d + 8*len(basis)) * joint
        assert lhs <= ub + 1e-10
    return worst


def orbit_model(q):
    assert all(q % p for p in range(2, int(sqrt(q)) + 1))
    h = min(q, 7)
    support = {(b, b*t % q, b*t*t % q) for t in range(h) for b in range(q)}
    assert len(support) == 1 + h * (q - 1)
    max_hits = max(sum((i + t*j + t*t*k) % q == 0 for t in range(h))
                   for i, j, k in product(range(q), repeat=3) if i or j or k)
    assert max_hits <= 2
    return q, h, len(support), max_hits


def long_step(p):
    assert p % 4 == 0
    k = p//2 - 1
    assert (k*k - 1) % p == 0
    w = [exp(-.1 * p**2 * (1 - cos(2*pi*((j*k) % p)/p))) for j in range(p)]
    def deficit(z):
        return sum(t*(1-cos(2*pi*((j*z) % p)/p)) for j, t in enumerate(w)) / sum(w)
    return p, round(deficit(1), 6), round(deficit(k)*p*p, 6)


def fixed_mass(p):
    """Even chirps. The three-dimensional overlap factors by coordinate."""
    f = [cexp(1j*pi*x*x/p) for x in range(p)]
    for y in range(p):
        c = inner(f, [f[(x+y) % p] for x in range(p)])/p
        assert abs(c - (y == 0)) < 1e-11
    return p


def packing():
    """Correlated half-step grids, unnormalized on each of the macro boxes."""
    rg = Random(784302)
    count = 0
    for p in (128, 256, 512):
        b = p//32
        # All z sampled in one macro box, with possible fine-site coincidences.
        cells, sites = {}, {}
        for _ in range(85):
            x, y = rg.randrange(2*b), rg.randrange(2*b)
            v = x, y, (x + 3*y) % (2*b)
            u = tuple(j//2 for j in v)
            t = rg.randrange(1, 12)
            cells[u] = cells.get(u, 0) + t
            sites[v] = sites.get(v, 0) + t
        cost = sum(x*x for x in cells.values())
        weights = {}
        for x, a in sites.items():
            for y, c in sites.items():
                z = tuple(xx - yy for xx, yy in zip(x, y))
                weights[z] = weights.get(z, 0) + a*c
        for radius in (0, 1, 2, 3, 6):
            for j in range(4):
                for axes in combinations(range(3), j):
                    observed = sum(w for z, w in weights.items()
                                   if all(abs(z[i]) <= radius for i in axes))
                    assert observed <= (radius+3)**j * p**(3-j) * cost
                    count += 1
            by_z = {z: sum(b-abs(x) for x in range(1-b, b)
                           if min(abs(x*2), abs(z), abs(x*2 + z)) <= radius)
                    for z in range(1-2*b, 2*b)}
            observed = sum(w * mul(by_z[x] for x in z) for z, w in weights.items())
            upper = cost * ((radius+3)*b*b + 2*(radius+1)*b*p)**3
            assert observed <= upper
            count += 1
    return count


def diagonal_checks():
    # Spatial and temporal powers are written as fractions of the original N.
    weights = [(F(1,8), 1, 1), (F(1,8), 3, 1),
               (F(1,2), F(1,4), 2), (F(1,4), F(1,2), 2)]
    assert sum(v for v, _, _ in weights) == 1
    assert sum(v*t*x for v, t, x in weights) == 1
    assert sum(v*(t+x) for v, t, x in weights)-2 == F(1,2)
    assert F(1,3) == F(2,3)*F(1,4) + F(1,3)*F(1,2)
    for m in (4, 12, 20, 36, 108, 324):
        assert F(m//4, m) + F(m//4, 1)/F(m, 3) == 1
        assert F(m//2, m) + F(3*m//2, 3*m) == 1
    # Integer lattice generated by (N/2,N/2), (N,-N).
    tests = 0
    for f in (3, 4, 7, 9, 16, 25):
        for l in (4, 12, 20):
            n = l*f
            assert (n//2)*(2*n) == n**2
            def twist(t, x):
                q, r = divmod(t, n//2)
                return r, (x-q*(n//2)) % (2*n)
            def diag(t, x):
                return (t+x) % n, (t-x) % (2*n)
            seen = {diag(t,x) for t in range(n//2) for x in range(2*n)}
            assert len(seen) == n*n and all((s-d) % 2 == 0 for s,d in seen)
            for i in range(31):
                t, x = 5*i, 3-2*i
                assert twist(t+n//2, x+n//2) == twist(t+n, x-n) == twist(t,x)
                assert diag(t,x) == diag(*twist(t,x))
                assert diag(f-x, f-t) == ((2*f-t-x) % n, (t-x) % (2*n))
                tests += 1
    return tests


if __name__ == "__main__":
    print("exact Schur comparisons", exact_deficits())
    print("feature Gram maximum error", f"{random_gram():.3g}")
    print("orbit q, lines, support, max hits", [orbit_model(q) for q in (5, 13, 29)])
    print("P, unit deficit, P^2 long deficit", [long_step(p) for p in (16, 64, 256, 1024)])
    print("chirp checks", [fixed_mass(p) for p in (8, 16, 32, 64)])
    print("dependent-coordinate packing checks", packing())
    print("diagonal lattice checks", diagonal_checks())
