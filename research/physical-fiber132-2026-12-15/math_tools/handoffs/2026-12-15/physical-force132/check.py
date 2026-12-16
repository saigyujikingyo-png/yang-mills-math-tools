"""Deterministic finite checks for PF1–PF16. Standard library, no file writes."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from random import Random

rng = Random(132)
I = (1, 0, 0, 0)
basis = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def mul(k, x):
    return tuple(k * t for t in x)


def sub(x, y):
    return add(x, mul(-1, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def qm(x, y):
    a, b, c, d = x
    w, i, j, k = y
    return (a*w-b*i-c*j-d*k, a*i+b*w+c*k-d*j,
            a*j-b*k+c*w+d*i, a*k+b*j-c*i+d*w)


def randvec(n):
    return tuple(Q(rng.randrange(-9, 10), rng.randrange(1, 7)) for _ in range(n))


def sphere(n):
    v = randvec(n-1)
    s = dot(v, v)
    w = ((1-s)/(1+s),) + mul(2/(1+s), v)
    assert dot(w, w) == 1
    return w


def project(x, y):
    return sub(y, mul(dot(x, y), x))


def pf7_and_frame():
    # Spot-check the vector identities, including noncommuting quaternion factors.
    trials = 128
    nonzero_skew = 0
    for k in range(trials):
        x = sphere(4)
        r = sphere(4)
        five = [sphere(4) for _ in range(5)]
        a, b = sphere(2)
        c = Q(1, k % 7 + 2)
        beta = 1/(c*c)
        z = randvec(4)
        observed = add(mul(a, x), mul(b*c, z))
        v = add(mul(a, observed), mul(b*b, r))
        d = sub(mul(b/c, sub(x, r)), mul(a, z))
        assert x == add(v, mul(b*c, d))
        f5 = mul(beta, project(x, add(*five)))
        force = add(f5, mul(beta, project(x, r)))
        for h in [r] + five:
            # -Im(x h*) expressed in the D_i x frame
            left = tuple(dot(qm(e, x), h) for e in basis)
            right = mul(-1, qm(x, (h[0],) + mul(-1, h[1:]))[1:])
            assert left == right
        result = mul(c, add(f5, mul(-3, x), mul(dot(x, d), d), mul(dot(d, d)/2, v)))
        signed = add(x, mul(-(3-dot(v, v))/2, v),
                     mul(b*b*c*c, add(force, mul(-3, x))), project(x, mul(a, observed)))
        assert mul(b*b*c, result) == signed
        # PF9 applied to D_i x and summed, with Y held fixed.
        by_parts = []
        for e in basis:
            dx = qm(e, x)
            by_parts.append(add(mul(-b*c, x), mul(b*c*dot(force, dx)+a*dot(dx, z), dx)))
        assert mul(b*c, add(*by_parts)) == add(mul(b*b*c*c, add(force, mul(-3, x))),
                                               project(x, mul(a, observed)))
        # D_i(L f)-L(D_i f), evaluated for arbitrary linear f=t.x.
        t = randvec(4)
        g = [dot(qm(e, x), r) for e in basis]
        df = [dot(qm(e, x), t) for e in basis]
        m = [[dot(qm(ei, qm(ej, x)), r) for ej in basis] for ei in basis]
        for i, ei in enumerate(basis):
            lhs = sum(dot(qm(ej, qm(ei, x)), r)*df[j] +
                      g[j]*dot(sub(qm(ej, qm(ei, x)), qm(ei, qm(ej, x))), t)
                      for j, ej in enumerate(basis))
            assert lhs == dot(m[i], df)
            for j in range(3):
                assert m[i][j] + m[j][i] == (-2*dot(x, r) if i == j else 0)
        if dot(df, df) and any(m[i][j] for i, j in combinations(range(3), 2)):
            nonzero_skew += 1
            if m[0][1] and df[0]:
                assert m[0][1] != m[1][0]
    assert nonzero_skew > 110
    return trials, nonzero_skew


def poly_add(*ps):
    return tuple(sum(p[i] for p in ps if i < len(p)) for i in range(max(map(len, ps))))


def poly_mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return tuple(out)


def pf6():
    # Exact polynomial certificate valid on the entire continuous range.
    q = Q(41, 20)
    c = Q(1, 20)
    den = (3, 1)
    den2 = poly_mul(den, den)
    # (L/β-qz+c)W / W, times (y+3)^2, split by w=1+z.
    n0 = poly_add((0, 24), poly_mul((-9, -6), den), mul(q+c, den2))
    n1 = poly_add((0, -12), poly_mul((9, 3), den), mul(-q, den2))
    assert n0 == (Q(-81, 10), Q(48, 5), Q(-39, 10))
    assert n1 == poly_add(mul(Q(19, 20), den2), (0, -12))
    low = poly_add(n0, poly_mul((0, Q(1, 2)), n1))
    assert low[3] > 0
    upper = low[0], low[1], low[2] + 2*low[3]
    assert upper == (Q(-81, 10), Q(111, 8), Q(-61, 10))
    discs = []
    for p in (n0, upper):
        disc = p[1]**2 - 4*p[0]*p[2]
        assert p[2] < 0 and disc < 0
        discs.append(str(disc))
    assert poly_add(n0, mul(2, n1)) == poly_mul((3, 1), (3, -2))
    assert 1/(1 + c - q/2) == 40
    # The same barrier fails at the antipode on a one-dimensional sphere.
    assert -1 + q + c > 0
    return discs


def shift(v, i):
    a = list(v)
    a[i] += 1
    return tuple(a)


def cubical(bounds):
    verts = list(product(*(range(lo, hi+1) for lo, hi in bounds)))
    edges = [(v, i) for v in verts for i in range(4) if v[i] < bounds[i][1]]
    faces = []
    for v in verts:
        for i, j in combinations(range(4), 2):
            if v[i] < bounds[i][1] and v[j] < bounds[j][1]:
                faces.append(((v, i), (shift(v, i), j), (shift(v, j), i), (v, j)))
    return verts, edges, faces


def in_box(edge, bounds):
    v, i = edge
    return all(l <= v[j] and v[j]+(j == i) <= h for j, (l, h) in enumerate(bounds))


def wall(edge, bounds, axis):
    v, i = edge
    return axis != i and v[axis] in bounds[axis]


def earlier(edge, j, mask):
    v, i = edge
    if v[0] or not i:
        return False
    if i == 1 or v[1] < j:
        return True
    if v[1] != j:
        return False
    if v[2:] == (0, 0) and i == mask[0]:
        return False
    return ((v[2] + 3*v[3] + i + mask[1]) % 4) < mask[1]


def pf4_geometry():
    experiments = 0
    checks = 0
    for d, n in ((3, 4), (3, 6), (4, 5)):
        box = ((-d, d), (0, n), (-d, d), (-d, d))
        _, big_edges, faces = cubical([(l-1, h+1) for l, h in box])
        inside = {e for e in big_edges if in_box(e, box)}
        shell = {e for e in inside if any(wall(e, box, a) for a in range(4))}
        strict = inside-shell
        # No original plaquette crosses from a strictly interior edge to the exterior.
        for face in faces:
            if any(e in strict for e in face):
                assert all(e in inside for e in face)
            lines = [e[0][2:] for e in face if e[1] == 1 and e[0][0] == 0]
            assert len(lines) == len(set(lines))
        checks += len(faces)
        for j, direction, case in product(range(1, n), (2, 3), range(4)):
            e = ((0, j, 0, 0), direction)
            c = {u for u in inside if wall(u, box, 1) or earlier(u, j, (direction, case))}
            b = shell-c
            assert e not in c | b and shell <= c | b
            assert all(wall(u, box, 0) or wall(u, box, 2) or wall(u, box, 3) for u in b)
            touch = [set(f) for f in faces if e in f]
            assert len(touch) == 6
            anchor = [f for f in touch if ((0, j-1, 0, 0), direction) in f]
            assert len(anchor) == 1 and anchor[0] - {e} <= c
            assert all(not (f & b) for f in touch)
            experiments += 1
    return experiments, checks


def pf2_group():
    # Q8 Haar counting models the change from links to partial and total products.
    group = (I,) + basis + (mul(-1, I),) + tuple(mul(-1, e) for e in basis)
    assert qm(basis[0], basis[1]) != qm(basis[1], basis[0])
    reports = set()
    for x, y, z in product(group, repeat=3):
        reports.add((x, qm(x, y), qm(qm(x, y), z)))
    assert len(reports) == len(group)**3
    # A rational check on a superpolynomially small instance of ε_n.
    beta, n = 12, 8192
    assert 32*(1+6*beta)**2 * Q(6*beta, 1+6*beta)**(n-1) < Q(1, n**10)
    return len(reports)


def exp_mi(counts, x, y, z):
    def mass(indices):
        table = {}
        for key, w in counts.items():
            idx = tuple(key[i] for i in indices)
            table[idx] = table.get(idx, 0)+w
        return prod(v**v for v in table.values())
    return Q(mass(x+y+z)*mass(z), mass(x+z)*mass(y+z))


def pf4_counts():
    positive = 0
    for _ in range(8):
        first = [rng.randrange(1, 4) for _ in range(8)]
        last = [rng.randrange(1, 4) for _ in range(16)]
        # Exact conditional independence X ⟂ (D,E) | (C,B).
        counts = {(x, c, b, d, e): first[4*x+2*c+b]*last[8*c+4*b+2*d+e]
                  for x, c, b, d, e in product(range(2), repeat=5)}
        lhs = exp_mi(counts, [0], [2], [1])/exp_mi(counts, [0], [4], [1, 3])
        rhs = exp_mi(counts, [0], [3], [1])*exp_mi(counts, [0], [2], [1, 3, 4])
        assert lhs == rhs and lhs >= 1
        positive += lhs > 1
    # Giving a nearby old edge after marginalization can raise the information.
    collider = {(x, b, c): (3 if c == (x ^ b) else 1)
                for x, b, c in product(range(2), repeat=3)}
    assert exp_mi(collider, [0], [1], []) == 1 < exp_mi(collider, [0], [1], [2])
    return positive


def rank_lower(vectors):
    # Modular rank gives an exact lower bound on rational rank.
    prime = 1009
    pivots = {}
    for row in vectors:
        z = list(row)
        for j in range(len(z)):
            if z[j] % prime == 0:
                continue
            if j in pivots:
                factor = z[j]
                for k in range(j, len(z)):
                    z[k] = (z[k] - factor*pivots[j][k]) % prime
            else:
                inverse = pow(z[j], -1, prime)
                pivots[j] = [(t*inverse) % prime for t in z]
                break
    return len(pivots)


def graph_cycles(edges, known):
    # Fundamental edge currents in the observed subgraph.
    tree = {}
    rows = []
    for t, (v, i) in enumerate(edges):
        if t not in known:
            continue
        w = shift(v, i)
        history = {w: []}
        queue = [w]
        for u in queue:
            for dest, index, sign in tree.get(u, []):
                if dest not in history:
                    history[dest] = history[u]+[(index, sign)]
                    queue.append(dest)
        if v in history:
            row = [0]*len(edges)
            row[t] = 1
            for index, sign in history[v]:
                row[index] = sign
            rows.append(tuple(row))
        else:
            tree.setdefault(v, []).append((w, t, 1))
            tree.setdefault(w, []).append((v, t, -1))
    return rows


def pf12(wall_location=None):
    # Finite open cubical box. Represent P h by its edge current d_1^* h.
    x_range = (-1, 1) if wall_location is None else (-2, 2)
    vertices, edges, faces = cubical([(-1, 1), x_range, (0, 1), (0, 1)])
    ids = {e: i for i, e in enumerate(edges)}
    n = len(edges)
    h = []
    for face in faces:
        current = [0]*n
        for edge, sign in zip(face, (1, 1, -1, -1)):
            current[ids[edge]] = sign
        h.append(tuple(current))
    dim = n-len(vertices)+1
    assert rank_lower(h) == dim
    # Columns of d_1^* d_1 for the root and the free tests.
    columns = [tuple(sum(r[i]*r[j] for r in h) for j in range(n)) for i in range(n)]

    def closed(row):
        div = dict.fromkeys(vertices, 0)
        for val, (v, i) in zip(row, edges):
            div[v] -= val
            div[shift(v, i)] += val
        return not any(div.values())

    assert all(closed(r) for r in columns)
    trials = 0
    for direct in (2, 3):
        e = ids[((0, 0, 0, 0), direct)]
        previous = ids[((0, -1, 0, 0), direct)]
        anchor, = [mul(row[e], row) for row in h if row[e] and row[previous]]
        unsure = [t for t, (v, i) in enumerate(edges)
                  if v[:2] == (0, 0) and i >= 2 and t != e]
        for mask in product((0, 1), repeat=len(unsure)):
            known = {t for t, (v, i) in enumerate(edges)
                     if v[0] == 0 and i and (i == 1 or v[1] < 0)}
            known.update(t for t, flag in zip(unsure, mask) if flag)
            if wall_location is not None:
                if wall_location == -1:
                    known = {i for i in known if edges[i][0][1] >= -1}
                else:
                    known = {i for i in known if shift(*edges[i])[1] <= 1}
                known.update(t for t, (v, i) in enumerate(edges)
                             if v[1] == wall_location and i != 1)
            assert {i for i, val in enumerate(anchor) if val} - {e} <= known
            loops = graph_cycles(edges, known)
            assert all(closed(row) for row in loops)
            fixed = [v+(0,) for v in loops]
            fixed += [columns[i]+(0,) for i in range(n) if i not in known | {e}]
            assert rank_lower(fixed) == dim-1
            target = sub(anchor, columns[e])+(0,)
            for aa, bb in ((1, 0), (0, 1), (3, 4), (3, -4), (-5, 12), (-8, -15)):
                obs = mul(aa, anchor)+(bb,)
                root = mul(-bb, columns[e])+(aa,)
                assert closed(obs) and closed(root) and closed(target)
                tests = fixed+[obs, root]
                assert rank_lower(tests) == dim+1
                assert rank_lower(tests+[target]) == dim+1
                trials += 1
    return trials, dim+1



def pf17():
    # The equilibrium autocorrelation is a decreasing upper bound at every depth.
    states = list(product(range(2), repeat=3))
    total = 0
    for rep in range(6):
        weights = {s: rng.randint(1, 8) for s in states}
        observed = {s: Q(rng.randint(-10, 10)) for s in states}
        norm = sum(weights.values())

        def ip(f, g):
            return sum(weights[s] * f[s] * g[s] for s in states)/norm

        def update(f, s, i):
            t = s[:i]+(1-s[i],)+s[i+1:]
            return (weights[s]*f[s]+weights[t]*f[t])/(weights[s]+weights[t])

        def heat(f):
            return {s: sum(update(f, s, i) for i in range(3))/3 for s in states}

        one = {s: Q(1) for s in states}
        assert heat(one) == one
        mean = ip(observed, one)
        powers = [observed]
        for _ in range(16):
            nxt = heat(powers[-1])
            assert ip(one, nxt) == mean
            powers.append(nxt)
        prev = ip(observed, observed)
        for k in range(1, len(powers)):
            corr = ip(observed, powers[k])
            assert corr == ip(powers[k//2], powers[k-k//2])
            assert mean*mean <= corr <= prev
            if k % 2 == 0:
                assert corr == ip(powers[k//2], powers[k//2])
            prev = corr
            total += 1
    # Two conditional projections need not have a nonnegative product.
    # E[XY]=1/2 on fair signs, g=X-Y, P_X g=X/2 and P_Y g=-Y/2.
    pairs = {(x, y): Q(2+x*y, 8) for x in (-1, 1) for y in (-1, 1)}
    assert sum(pairs.values()) == 1
    assert sum(w*Q(-x*y, 4) for (x, y), w in pairs.items()) == Q(-1, 8)
    for d in range(2, 258):
        lo = Q(1, 2*d*d)
        hi = Q(1, 2*(d*d-1))
        assert 0 < lo <= hi <= Q(1, d*d)
        assert Q(3*d, 2) == 3*d**3*lo
    return total

def main():
    print("PF2 partial product bijection", pf2_group())
    print("PF4 positive exact entropy differences", pf4_counts())
    print("PF4 geometries and plaquettes", pf4_geometry())
    print("PF6 strict quadratic discriminants", pf6())
    print("PF7, PF9 and frame, skew nonzero", pf7_and_frame())
    print("PF12 finite spans and dimension", pf12())
    assert 2*2*8*32 == 1024 and 2*1024 == 2048 and 2*8*32 == 512
    print("PF12 left / right wall and exterior", pf12(-1), pf12(1))
    print("PF17 exact finite heat-bath lags", pf17())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()

