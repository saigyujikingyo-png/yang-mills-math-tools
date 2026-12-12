"""Exact finite audits for README.md. Python 3 standard library, no file writes."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random


def axis_neighbor(x, axis, step=1):
    y = list(x)
    y[axis] += step
    return tuple(y)


def qmul(a, b):
    """Signed elements of Q8 using 1, 2, 3, 4 for 1, i, j, k."""
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    return (1 if a*b > 0 else -1) * table[abs(a)-1][abs(b)-1]


def qinv(a):
    return a if abs(a) == 1 else -a


def path_product(field, edges):
    ans = 1
    for a, b in edges:
        g = field[a, b] if a < b else qinv(field[b, a])
        ans = qmul(ans, g)
    return ans


def change_frame(field, frames):
    return {(a, b): qmul(qmul(frames[a], w), qinv(frames[b]))
            for (a, b), w in field.items()}


def forest_audit():
    # [1,4]^4 is tiled by 16 disjoint axis trees of side two.
    domain = set(product(range(-1, 7), repeat=4))
    cube = set(product(range(6), repeat=4))
    interior = set(product(range(1, 5), repeat=4))
    rng = Random(20261212)
    alphabet = (1, 2, 3, 4, -1, -2, -3, -4)
    field = {(x, axis_neighbor(x, i)): rng.choice(alphabet)
             for x in sorted(domain) for i in range(4) if axis_neighbor(x, i) in domain}
    forest = {}
    local_roots = {}
    for v in interior:
        r = tuple(1+2*((c-1)//2) for c in v)
        local_roots[v] = r
        axes = [i for i in range(4) if v[i] != r[i]]
        # Inside the tile, reverse the forward coordinate order.
        axis = max(axes) if axes else next((i for i in range(4) if r[i] > 1), 0)
        forest[v] = axis_neighbor(v, axis, -1)
    frame = {v: 1 for v in domain - interior}
    depth = {v: 0 for v in frame}
    for v in sorted(interior, key=sum):
        p = forest[v]
        assert p in cube and p in frame
        frame[v] = qmul(frame[p], field[p, v])
        depth[v] = depth[p]+1
        assert depth[v] == sum(v)-3
    fixed = change_frame(field, frame)
    assert all(fixed[p, x] == 1 for x, p in forest.items())
    assert all(field[a, b] == fixed[a, b] for a, b in field
               if a not in cube or b not in cube)
    assert change_frame(fixed, {x: qinv(q) for x, q in frame.items()}) == field
    full = mixed = 0
    for x in sorted(domain):
        for i, j in combinations(range(4), 2):
            a, b = axis_neighbor(x, i), axis_neighbor(x, j)
            c = axis_neighbor(a, j)
            if c not in domain:
                continue
            edges = [(x, a), (a, c), (c, b), (b, x)]
            active = sum(y in cube and z in cube for y, z in edges)
            assert active in (0, 1, 4)
            mixed += (active == 1)
            full += (active == 4)
            assert path_product(fixed, edges) == qmul(
                qmul(frame[x], path_product(field, edges)), qinv(frame[x]))
    assert full == 6*5**2*6**2 and mixed == 24*5*6**2

    # A complete small noncommuting gauge orbit, with a fixed boundary root.
    # Independent frames and independent tree links have the same counting law.
    v0 = (0, 1, 1, 1)
    verts = [axis_neighbor(v0, 0)]
    for i in (1, 2, 3):
        verts.append(axis_neighbor(verts[-1], i))
    tree = list(zip([v0]+verts[:-1], verts))
    images = set()
    for qs in product(alphabet, repeat=4):
        fr = dict(zip(verts, qs))
        fr[v0] = 1
        images.add(tuple(qmul(qinv(fr[a]), fr[b]) for a, b in tree))
    assert len(images) == 8**4
    assert qmul(2, 3) != qmul(3, 2)
    # Two vertex-disjoint adjacent squares in 4D can still share a plaquette.
    v = (0, 0, 0, 0)
    a, b = axis_neighbor(v, 0), axis_neighbor(v, 1)
    c = axis_neighbor(a, 1)
    assert {v, a}.isdisjoint({b, c})
    assert (v, a) in field and (b, c) in field
    print(f"forest: {len(set(local_roots.values()))} tiles, {len(forest)} tree edges, "
          f"{full} full and {mixed} mixed plaquettes, {len(images)} frame assignments")


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    work = [list(map(F, row))+extra for row, extra in zip(a, identity(n))]
    for i in range(n):
        p = work[i][i]
        assert p > 0
        work[i] = [x/p for x in work[i]]
        for j in range(n):
            c = work[j][i]
            if j != i and c:
                work[j] = [x-c*y for x, y in zip(work[j], work[i])]
    assert [row[:n] for row in work] == identity(n)
    return [row[n:] for row in work]


def matrix_product(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col) if x and y)
             for col in cols] for row in a]


def verify_psd(a):
    work = [row[:] for row in a]
    rank = 0
    for i, row in enumerate(work):
        pivot = row[i]
        assert pivot >= 0
        if pivot == 0:
            assert not any(row[i:])
            continue
        rank += 1
        for j in range(i+1, len(work)):
            factor = work[j][i]/pivot
            for k in range(i+1, len(work)):
                work[j][k] -= factor*row[k]
    return rank


def precision_audit():
    # Restrict a 4D curl to parallel links at distinct transverse positions.
    # Every link belongs to six faces. Each neighboring pair contributes -1.
    points = list(product(range(6), range(2), range(2)))
    n = len(points)
    q = [[F(6 if i == j else -int(sum(abs(a-b) for a, b in zip(x, y)) == 1))
          for j, y in enumerate(points)] for i, x in enumerate(points)]
    qi = inverse(q)
    assert matrix_product(q, qi) == identity(n)
    v = [row[:] for row in qi]
    masks = [[i for i, p in enumerate(points) if r <= p[0] <= r+1]
             for r in range(5)]
    for r, indices in enumerate(masks):
        for s in range(r):
            if (r-s) % 3 == 0:
                assert all(q[i][j] == 0 for i in indices for j in masks[s])
        k = inverse([[q[i][j] for j in indices] for i in indices])
        e = [[F(0)] * n for _ in range(n)]
        for ii, i in enumerate(indices):
            for jj, j in enumerate(indices):
                e[i][j] = k[ii][jj]
                v[i][j] -= k[ii][jj]/3
        p = matrix_product(e, q)
        assert matrix_product(p, p) == p
    rank = verify_psd(v)
    # Taking a block of the inverse instead of the inverse of a block can fail.
    # Q is a four-node Dirichlet path. Three-colour padding is unnecessary here.
    lap = [[F(2*(i == j)-(abs(i-j) == 1)) for j in range(4)] for i in range(4)]
    green = inverse(lap)
    # Singleton patches are two-colourable. Test against the central difference.
    defect = (green[1][1]+green[2][2])/2-2*green[1][2]
    assert defect == -F(2, 5)
    # Midpoint partition of unity including half-integer edge centers.
    for x in product((F(-1, 2), F(3, 2), F(5, 2)), repeat=4):
        chi = [1]
        for s in x:
            chi = [p*(1-abs(s/3-z)) for p in chi
                   for z in range(-1, 2) if abs(s/3-z) < 1]
        assert sum(chi) == 1 and len(chi) <= 16
    print(f"precision: {n} chords, {len(masks)} overlapping patches, "
          f"residual rank {rank}, wrong inverse witness {defect}")


def hodge_audit():
    # A four-dimensional cube, tangential trace pinned by all mixed faces.
    n = 4
    grid = list(product(range(n), repeat=4))
    interior = list(product(range(1, n-1), repeat=4))
    edges = [(x, i) for x in grid for i in range(4) if x[i] < n-1]
    tangent = {(x, i) for x, i in edges
               if any(x[j] in (0, n-1) for j in range(4) if j != i)}
    tree = {(axis_neighbor(x, 0, -1), 0) for x in interior}
    assert tree.isdisjoint(tangent)

    def adjoint(field, x, i):
        return field[axis_neighbor(x, i, -1), i]-field[x, i]

    def transverse_difference(field, x, i, j):
        return field[axis_neighbor(x, j), i]-field[x, i]

    def mixed(field):
        return sum(field[x, i]**2 * sum(x[j] in (0, n-1)
                   for j in range(4) if j != i) for x, i in tangent)

    def energy(field):
        ans = mixed(field)
        for x in grid:
            for i, j in combinations(range(4), 2):
                if x[i] < n-1 and x[j] < n-1:
                    ans += (transverse_difference(field, x, i, j) -
                            transverse_difference(field, x, j, i))**2
        return ans

    def hodge_components(field):
        div = sum(sum(adjoint(field, x, i) for i in range(4))**2 for x in interior)
        time = total = F(0)
        for i in range(4):
            axis = sum(adjoint(field, x, i)**2 for x in interior)
            total += axis
            if i == 3:
                time += axis
            for j in range(4):
                if i != j:
                    side = sum(transverse_difference(field, x, i, j)**2
                               for x in grid if x[i] < n-1 and x[j] < n-1)
                    total += side
                    if j == 3:
                        time += side
        assert energy(field)+div == total
        return div, total, time

    lap = [[F(8 if x == y else -int(sum(abs(s-t) for s, t in zip(x, y)) == 1))
            for y in interior] for x in interior]
    green = inverse(lap)
    rng = Random(5304)
    for _ in range(6):
        c = {edge: F(0 if edge in tree else rng.randint(-4, 4)) for edge in edges}
        boundary = {edge: val if edge in tangent else F(0) for edge, val in c.items()}
        rel = {edge: c[edge]-boundary[edge] for edge in edges}
        assert sum(a*a for a in boundary.values()) <= mixed(c) <= energy(c)
        a = [sum(adjoint(rel, x, i) for i in range(4)) for x in interior]
        phi = {x: sum(t*s for t, s in zip(row, a))
               for x, row in zip(interior, green)}
        grad = {(x, i): phi.get(axis_neighbor(x, i), 0)-phi.get(x, 0)
                for x, i in edges}
        z = {edge: rel[edge]-grad[edge] for edge in edges}
        assert energy(grad) == 0 and energy(z) == energy(rel)
        assert all(z[e] == 0 for e in tangent)
        assert hodge_components(rel)[0] > 0
        div, total, time = hodge_components(z)
        assert not div and total >= time > 0
        norm = sum(a*a for a in z.values())
        assert norm <= (n-1)**2*total
        for t in range(n):
            trace = sum(a*a for (x, i), a in z.items() if x[3] == t)
            assert trace <= F(2, n-1)*norm+2*n*time
    print(f"hodge: {len(edges)} edges, {len(tangent)} tangential, "
          f"{len(interior)} scalar potentials, 24 time-slice tests")


def bernoulli_coefficients(values, active):
    coeff = [F(0)]*(len(active)+1)
    for r in range(len(active)+1):
        for chosen in combinations(active, r):
            mask = sum(1 << a for a in chosen)
            for i in range(r, len(active)+1):
                coeff[i] += values[mask]*(-1)**(i-r)*comb(len(active)-r, i-r)
    return coeff


def sparse_audit():
    # k=3, theta=1/2 is rational and reaches the boundary theta*K=2.
    def h(t):
        x = 1-F(t, 2)
        return (1-4*x**3+3*x)/2

    assert h(0) == 0 and h(1) == 1 and all(0 <= h(i) <= 1 for i in range(5))
    assert h(5) > 1   # the allowed load matters
    sets = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 3, 4, 6), (1, 2, 5, 7)]
    samples = [tuple((a+i) % 3 + 1 if a in s else 0 for i, s in enumerate(sets))
               for a in range(8)]

    def f(means):
        x, y, z, w = means
        return 2*x*y+z*w+2*x-y-3*z+w

    values = []
    for mask in range(256):
        means = []
        for i, indices in enumerate(sets):
            chosen = [a for a in indices if mask & (1 << a)]
            mass = h(len(chosen))
            means.append(mass*sum(samples[a][i] for a in chosen)/len(chosen)
                         if chosen else F(0))
        values.append(f(means))
    base = values[0]
    assert base == f((0,)*4)
    assert all(values[1 << a] == f(y) for a, y in enumerate(samples))
    poly = bernoulli_coefficients(values, list(range(8)))
    assert poly[6] and not any(poly[7:])
    positives = [a for a, y in enumerate(samples) if f(y) >= base]
    negatives = [a for a in range(8) if a not in positives]
    assert positives and negatives
    rows = [bernoulli_coefficients(values, side) for side in [positives, negatives]]
    abs_change = sum(abs(f(y)-base) for y in samples)
    assert rows[0][1]-rows[1][1] == abs_change
    # Signed extrapolation on separated coordinates preserves the polynomial.
    # A shared activation would instead give theta*t, not theta^2*t^2.
    theta = F(1, 5)
    nodes = [F(i, 2) for i in range(3)]
    def extrapolate(g):
        ans = F(0)
        for i, t in enumerate(nodes):
            p = F(1)
            for j, tj in enumerate(nodes):
                if i != j:
                    p *= (1/theta-tj)/(t-tj)
            ans += p*g(t)
        return ans

    assert extrapolate(lambda t: (theta*t)**2) == 1
    assert extrapolate(lambda t: theta**2*t) == theta != 1
    print(f"sparse: 256 masks, top degree 6, absolute derivative sum {abs_change}, "
          f"shared-activation witness {theta}")


def coupled_row(base, target, x):
    stay = min(F(1), target[x]/base[x])
    left = [max(F(0), q-p) for p, q in zip(base, target)]
    mass = sum(left)
    if not mass:
        assert stay == 1
        return [F(y == x) for y in range(len(base))]
    return [F(y == x)*stay+(1-stay)*r/mass for y, r in enumerate(left)]


def coupling_audit():
    reference = [F(1, 2), F(1, 2), F(0)]
    targets = [[F(1, 4), F(1, 2), F(1, 4)], [F(3, 4), F(1, 4), F(0)]]
    rows = [[coupled_row(reference, target, x) for x in range(2)]
            for target in targets]
    for matrix, target in zip(rows, targets):
        assert all(sum(row) == 1 and min(row) >= 0 for row in matrix)
        assert [sum(reference[x]*matrix[x][y] for x in range(2))
                for y in range(3)] == target
    # Two sites share one hidden bit. First condition on it, then draw separately.
    fixed_prob = sum(target[0]**2 for target in targets)/2
    averaged_first = (sum(target[0] for target in targets)/2)**2
    assert fixed_prob == F(5, 16) and fixed_prob-averaged_first == F(1, 16)
    # A freeze switch may overwrite a whole box, with independent sites elsewhere.
    actual = F(0)
    for bit, x, y in product(range(2), repeat=3):
        for i, j in product(range(3), repeat=2):
            out = (2, 2) if bit else (i, j)
            if out[0] == out[1]:
                actual += reference[x]*reference[y]*rows[bit][x][i]*rows[bit][y][j]/2
    assert actual == (1+sum(a*a for a in targets[0]))/2
    # Exactly stationary active resampling and identity on a frozen state.
    law = [F(2, 7), F(4, 7), F(1, 7)]
    kernel = [[F(1, 3), F(2, 3), F(0)]]*2+[[F(0), F(0), F(1)]]
    assert matrix_product(kernel, kernel) == kernel
    assert matrix_product([law], kernel) == [law]
    assert all(law[i]*kernel[i][j] == law[j]*kernel[j][i]
               for i, j in product(range(3), repeat=2))
    # An L2-normalized tilt of an environment need not be a probability.
    # The missing mass stays at the reference letter, as in (P2).
    mu = [F(1, 4), F(3, 4)]
    weight = [F(2), F(0)]
    assert sum(p*w*w for p, w in zip(mu, weight)) == 1
    extra = 1-sum(p*w for p, w in zip(mu, weight))
    assert extra == F(1, 2)
    for miss in product((F(0), F(1, 4), F(1)), repeat=2):
        tilted = sum(p*w*z for p, w, z in zip(mu, weight, miss))
        assert tilted**2 <= sum(p*z*z for p, z in zip(mu, miss))
        assert tilted <= 1-extra
    # The frozen probability may genuinely deteriorate to its square root.
    assert mu[0]*weight[0] == F(1, 2) > mu[0]
    print(f"coupling: shared-environment discrepancy {fixed_prob-averaged_first}, "
          f"freeze-switch match probability {actual}")


def rates_audit():
    # Pair of exponents (beta, log beta). Lexicographic order is asymptotic order.
    def terms(h, u, t, r):
        def add(*args):
            return tuple(sum(row) for row in zip(*args))
        def neg(x):
            return tuple(-a for a in x)
        assert h < u < t < r <= (F(1, 200), 0)
        return (add(t, neg(r)), add(h, neg(u)), (-F(1, 50), 0),
                add(h, u, (-F(1, 160), F(3, 4))),
                add(h, u, neg(t), neg(t), (0, F(1, 2))))
    assert max(terms((F(5, 2560), 0), (F(8, 2560), -F(3, 8)),
                     (F(8, 2560), -F(1, 8)), (F(11, 2560), 0))) == (
                         -F(3, 2560), F(3, 8))
    assert max(terms((F(8, 4096), 0), (F(9, 4096), -F(1, 8)),
                     (F(9, 4096), F(1, 8)), (F(10, 4096), 0))) == (
                         -F(1, 4096), F(1, 8))
    assert F(11, 2560) < F(1, 200)
    assert F(10, 4096) == F(5, 2048)
    assert F(1, 20)+F(5, 200)-F(1, 2) == -F(425, 1000)
    assert F(4, 200)+F(3, 20)-F(1, 2) == -F(33, 100)
    assert F(4, 200)+F(5, 20)-F(1, 2) == -F(23, 100)
    # Mixed anchored derivative of the product on d+1 separated test sites.
    for d in range(1, 8):
        assert sum((-1)**(d+1-k)*comb(d+1, k)*F(k == d+1)
                   for k in range(d+2)) == 1
        assert all(sum((-1)**(d+1-k)*comb(d+1, k)*k**i
                       for k in range(d+2)) == 0 for i in range(d+1))
    print("rates: wide beta^(-3/2560) log^(3/8), narrow beta^(-1/4096) log^(1/8)")


def main():
    forest_audit()
    precision_audit()
    hodge_audit()
    sparse_audit()
    coupling_audit()
    rates_audit()


if __name__ == "__main__":
    main()
