"""Offline finite identities for physical-relax95. Run with python3 -I -B."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import log, sqrt
from random import Random

RNG = Random(950003)
I2 = ((1, 0), (0, 1))
K = ((3, 1), (1, 2))
POW = [I2]
for _ in range(24):
    POW.append(tuple(tuple(sum(POW[-1][i][t] * K[t][j] for t in range(2))
                           for j in range(2)) for i in range(2)))


def trace_r(r):
    return POW[r][0][0] + POW[r][1][1]


def cycle_weight(r, observed):
    points = sorted((s % r, v) for s, v in observed.items())
    assert len({s for s, _ in points}) == len(points)
    ans = 1
    for (s, x), (t, y) in zip(points, points[1:] + points[:1]):
        ans *= POW[(t-s) % r][x][y]
    return ans


def binary_t(table, normal):
    assert sum(v[0] for v in table.values()) == normal
    assert sum(v[1] for v in table.values()) == normal
    return sum((Q((x-y)**2, 2*normal*(x+y)) for x, y in table.values()), Q(0))


def posterior(table):
    return {key: Q(x-y, x+y) for key, (x, y) in table.items()}


def total_corr(table, normal):
    marginal = [Counter() for _ in next(iter(table))]
    for key, (x, _) in table.items():
        for t, v in enumerate(key):
            marginal[t][v] += x
    return sum(x/normal*(log(x/normal) - sum(log(marginal[t][v]/normal)
                                              for t, v in enumerate(key)))
               for key, (x, _) in table.items())


def check_collar():
    r, centers = 15, (0, 4, 9)
    gaps = (4, 5, 6)
    nrm = trace_r(r)
    x_tab = defaultdict(lambda: [0, 0])
    y_tab = defaultdict(lambda: [0, 0])
    joint = defaultdict(lambda: [0, 0])
    for row in product(range(2), repeat=9):
        triples = tuple(row[3*i:3*i+3] for i in range(3))
        obs = {s+u-1: triple[u] for s, triple in zip(centers, triples) for u in range(3)}
        weight = cycle_weight(r, obs)
        for j, perm in enumerate(((0, 1, 2), (0, 2, 1))):
            x = tuple(triples[i][1] for i in perm)
            y = tuple((triples[i][0], triples[i][2]) for i in perm)
            x_tab[x][j] += weight
            y_tab[y][j] += weight
            joint[x, y][j] += weight
    tx, ty = binary_t(x_tab, nrm), binary_t(y_tab, nrm)
    rx, ry = posterior(x_tab), posterior(y_tab)
    lost = Q(0)
    cond = {}
    for (x, y), (a, b) in joint.items():
        assert (a+b)*ry[y] == a-b
        lost += Q(a+b, 2*nrm) * (ry[y]-rx[x])**2
        cond[x, y] = Q(a+b, sum(x_tab[x]))
    assert lost == ty-tx and ty > tx > 0
    lam = (5+sqrt(5))/2
    sr = log(nrm) - r*log(lam)
    pi = [POW[r][i][i]/nrm for i in range(2)]

    def h(s):
        return sum(POW[s][i][j]*POW[r-s][j][i]/nrm *
                   (log(POW[s][i][j]/sqrt(pi[i]*pi[j]))-s*log(lam))
                   for i, j in product(range(2), repeat=2))

    delta = sum(h(u-2)-h(u) for u in gaps) - 3*(h(r-2)-sr)
    assert abs(total_corr(y_tab, nrm)-total_corr(x_tab, nrm)-delta) < 1e-12
    assert lost <= 2*delta + 1e-15
    # Finite version of (5), with the price log 3 for one changed coordinate.
    for x in rx:
        v = sum(cond[x, y]*(ry[y]-rx[x])**2 for y in ry)
        for z in rx:
            n = sum(i != j for i, j in zip(x, z))
            assert all(cond[z, y] <= 3**(4*n)*cond[x, y] for y in ry)
            assert (rx[z]-rx[x])**2 <= 3**(4*n)*v
    print("collar: paths=512 T_X=%.10g T_Y=%.10g lost=%.10g 2*delta=%.10g"
          % (tx, ty, lost, 2*delta))


def check_reversal():
    r, w, ell = 13, 2, 3
    endpoints = defaultdict(lambda: [0, 0])
    paths = defaultdict(lambda: [0, 0])
    hist = [Counter(), Counter()]
    for row in product(range(2), repeat=6):
        a, b = row[:3], row[3:]
        obs = dict(zip((-w, -1, 0, ell, ell+1, ell+w), row))
        wt = cycle_weight(r, obs)
        for j, c in enumerate((b, b[::-1])):
            endpoints[a[0], a[2], c[0], c[2]][j] += wt
            paths[a, c][j] += wt
            hist[j][(a[-1]-a[0])*(c[0]-c[-1])] += wt
    t = binary_t(paths, trace_r(r))
    assert t == binary_t(endpoints, trace_r(r))
    assert all(hist[0][i] == hist[1][-i] for i in (-1, 0, 1))
    assert hist[0][1] > hist[0][-1]
    print("reversal: paths=64 endpoint_T=path_T=%.10g odd_tail=%d/%d"
          % (t, hist[0][1]-hist[0][-1], trace_r(r)))


# Integer quaternion rules, including the noncommutative order of multiplication.
def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


ONE = (1, 0, 0, 0)
Q8 = tuple(tuple(s*int(i == j) for j in range(4)) for i in range(4) for s in [1, -1])


def check_noise():
    # One plaquette. Haar refresh of any vertex star hits the face.
    density = []
    for a, b, c, d in product(Q8, repeat=4):
        density.append(2+mul(mul(a, b), mul(inv(c), inv(d)))[0])
    assert sum(density) == 2*8**4 and set(density) == {1, 2, 3}
    p = Q(1, 13)
    active = 1-(1-p)**4
    chi2 = sum(Q(w, sum(density))*(active*(Q(2, w)-1))**2
               for w in set(density) for _ in range(density.count(w)))
    assert 0 < chi2 <= (1+p*((1+2*p)**4-1))**4-1
    # Two different endpoint variables on one common link.
    assert mul(Q8[2], Q8[4]) != mul(Q8[4], Q8[2])
    nu = {g: p/8+(1-p)*(g == ONE) for g in Q8}
    x = Q8[2]
    f = {(a, b): Q(mul(mul(a, x), inv(b))[0] + 2*mul(mul(a, x), inv(b))[2], 3)
         for a, b in product(Q8, repeat=2)}
    mean = sum(nu[a]*nu[b]*f[a, b] for a, b in f)
    u = {a: sum(nu[b]*f[a, b] for b in nu)-mean for a in nu}
    v = {b: sum(nu[a]*f[a, b] for a in nu)-mean for b in nu}
    z = {(a, b): f[a, b]-mean-u[a]-v[b] for a, b in f}
    assert all(sum(nu[b]*z[a, b] for b in nu) == 0 for a in nu)
    assert all(sum(nu[a]*z[a, b] for a in nu) == 0 for b in nu)
    s1, s2 = Q(0), Q(0)
    for a, b in f:
        du, dv = u[a]-u[ONE], v[b]-v[ONE]
        dz = z[a, b]-z[a, ONE]-z[ONE, b]+z[ONE, ONE]
        lhs = sum(nu[g]*nu[h]*f[mul(g, a), mul(h, b)] for g, h in f)
        assert lhs-mean == (1-p)*(du+dv) + (1-p)**2*dz
        s1 += (du*du+dv*dv)/64
        s2 += dz*dz/64
    assert s1 <= 4/p and s2 <= (4/p)**2
    print("noise: Q8 plaquettes=4096 chi2=%s ANOVA_shifts=64 layer_L2=%s,%s"
          % (chi2, s1, s2))


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def neg(a):
    return tuple(-i for i in a)


ORIGIN = (0, 0, 0)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
DIRS = AXES + tuple(map(neg, AXES))
EDGES = tuple((i, j) for i, j in combinations(DIRS, 2) if i != neg(j))
TRI = tuple(tuple(tuple(s*a for a in ax) for s, ax in zip(signs, AXES))
            for signs in product((-1, 1), repeat=3))


def rank_mod(matrix, p):
    a = [list(row) for row in matrix]
    r = 0
    for j in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if a[i][j] % p), None)
        if i is None:
            continue
        a[i], a[r] = a[r], a[i]
        k = pow(a[r][j], -1, p)
        a[r] = [k*x % p for x in a[r]]
        for i in range(r+1, len(a)):
            a[i] = [(x-a[i][j]*y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def check_oct():
    vertices = set(DIRS)
    offset_edges = {plus(i, j): (i, j) for i, j in EDGES}
    offsets = tuple(vertices.union(offset_edges))
    counts = Counter()
    for n in range(5):
        for bad in combinations(offsets, n):
            alive = vertices.difference(bad)
            e = [(i, j) for i, j in EDGES if i in alive and j in alive and plus(i, j) not in bad]
            seen = {min(alive)}
            for _ in range(5):
                seen = seen.union(*(set(ij) for ij in e if seen.intersection(ij)))
            if seen != alive:
                counts[n] += 1
    assert sum(counts[i] for i in range(4)) == 0
    assert counts[4] > 0
    checked = 0
    for b in product(range(-1, 2), repeat=3):
        # A zero offset denotes the sphere with nothing removed.
        v = vertices.difference([b])
        e = [(i, j) for i, j in EDGES if i in v and j in v and plus(i, j) != b]
        triangles = [t for t in TRI if set(t) <= v and plus(plus(*t[:2]), t[2]) != b
                     and all(plus(*edge) != b for edge in combinations(t, 2))]
        rows = []
        for t in triangles:
            pairs = [(t[i], t[(i+1) % 3]) for i in range(3)]
            rows.append([int(pair in pairs)-int(pair[::-1] in pairs) for pair in e])
        assert all(rank_mod(rows, p) == len(e)-len(v)+1 for p in (2, 3, 5))
        checked += 1
    print("octahedron: H1_zero_cases=%d cuts_at_cost_0_to_4=%s"
          % (checked, [counts[i] for i in range(5)]))


def add(chain, pos, value, mod):
    chain[pos] = (chain.get(pos, 0)+value) % mod
    if not chain[pos]:
        del chain[pos]


def unit_step(i, sign=1):
    return tuple(sign*x for x in AXES[i])


def path_to(v):
    return [(i, 1 if v[i] >= 0 else -1) for i in range(3) for _ in range(abs(v[i]))]


def boundary(faces, mod):
    out = {}
    for (x, i, j), k in faces.items():
        add(out, (x, i), k, mod)
        add(out, (plus(x, AXES[i]), j), k, mod)
        add(out, (plus(x, AXES[j]), i), -k, mod)
        add(out, (x, j), -k, mod)
    return out


def cone(edges, mod):
    faces = {}
    for (v, i), k in edges.items():
        path = path_to(v)
        # Swap the final positive i-step left past the heavier coordinates.
        while path and path[-1][0] > i:
            j, s = path.pop()
            start = tuple(sum(unit_step(t, z)[h] for t, z in path) for h in range(3))
            base = start if s == 1 else plus(start, unit_step(j, -1))
            add(faces, (base, i, j), -s*k, mod)
    return faces


def check_filling():
    for mod in (2, 3, 4, 5, 6):
        for _ in range(40):
            faces = {}
            for _ in range(30):
                v = tuple(RNG.randrange(-3, 4) for _ in range(3))
                i, j = sorted(RNG.sample(range(3), 2))
                add(faces, (v, i, j), RNG.randrange(mod), mod)
            z = boundary(faces, mod)
            assert boundary(cone(z, mod), mod) == z
    # All two-chains on a 4x4 torus, coefficients in F_2.
    def row(i, j):
        return 4*(i % 4) + (j % 4)
    bmask = [sum(1 << (2*k+t) for k, t in
                 ((row(i, j), 0), (row(i, j), 1), (row(i+1, j), 1), (row(i, j+1), 0)))
             for i, j in product(range(4), repeat=2)]
    target = bmask[0] ^ bmask[1] ^ bmask[4] ^ bmask[5]
    fillings = []
    for mask in range(1 << 16):
        bdry = 0
        for i in range(16):
            if mask >> i & 1:
                bdry ^= bmask[i]
        if bdry == target:
            fillings.append(mask.bit_count())
    assert sorted(fillings) == [4, 12]
    print("center: oriented_cones=200 moduli=2,3,4,5,6 torus_fill_areas=%s" % sorted(fillings))


def check_local_elimination():
    # Equation (26a) at a common basepoint. Two outer edges carry
    # arbitrary central signs, the new edge is fixed modulo its sign.
    for _ in range(500):
        a, b, c, d, g = (RNG.choice(Q8) for _ in range(5))
        h = mul(mul(mul(a, b), inv(c)), inv(d))
        # a,b are the path from the known diagonal to the missing vertex.
        # c,d give the reversed path on the other side.
        aa, bb = RNG.choice((a, tuple(-x for x in a))), mul(b, inv(g))
        dd = RNG.choice((d, tuple(-x for x in d)))
        # The unknown c' is solved directly from H=a'b'c'^{-1}d'^{-1}.
        cc = mul(mul(inv(mul(h, dd)), aa), bb)
        c_gauge = mul(c, inv(g))
        assert cc in (c_gauge, tuple(-x for x in c_gauge))
        assert mul(mul(mul(aa, bb), inv(cc)), inv(dd)) == h
    print("nonabelian: Q8 common_corner_eliminations=500")



def prod_q(*items):
    out = ONE
    for item in items:
        out = mul(out, item)
    return out


def conj(g, h):
    return prod_q(g, h, inv(g))


def check_stripes_matrices():
    # Distinct noncommuting holonomies. Unknown v_A's are the only free entries.
    strips = 0
    generic = 0
    for sample in range(80):
        rows = [[RNG.choice(Q8) for _ in range(4)] for _ in range(4)]
        a, b, c, d = rows
        x = [prod_q(a[j], b[j], inv(d[j]), inv(c[j])) for j in range(4)]
        vb = [RNG.choice(Q8) for _ in range(3)]
        images = set()
        va_cases = (product(Q8, repeat=3) if sample == 0
                    else (tuple(RNG.choice(Q8) for _ in range(3)) for _ in range(4)))
        for va in va_cases:
            p = prod_q(a[0], b[0])
            dp, lp = ONE, ONE
            hs, rhs = [], []
            for j in range(3):
                la = prod_q(a[j], va[j], inv(a[j+1]))
                lb = prod_q(c[j], vb[j], inv(c[j+1]))
                da = prod_q(inv(b[j]), va[j], b[j+1])
                db = prod_q(inv(d[j]), vb[j], d[j+1])
                h = conj(dp, prod_q(da, inv(db)))
                right = conj(lp, prod_q(la, x[j+1], inv(lb), inv(x[j])))
                assert conj(p, h) == right
                hs.append(h)
                rhs.append(right)
                lp, dp = mul(lp, la), mul(dp, da)
            images.add(tuple(hs))
            candidates = {g for g in Q8 if all(conj(g, h) == r for h, r in zip(hs, rhs))}
            assert p in candidates
            if len(candidates) == 2:
                generic += 1
                assert candidates == {p, tuple(-v for v in p)}
            strips += 1
        if sample == 0:
            assert len(images) == len(Q8)**3
    assert generic > 300
    print("stripes: Q8 three_step_tests=%d unique_mod_center=%d triangular_image=512" %
          (strips, generic))


def check_stripes_grid():
    totals = Counter()
    for n in range(4, 51):
        def color(xy):
            return sum(xy) % 3

        def report(xy):
            return color(xy) == 0 or any(x in (0, n-1) for x in xy)

        def edge(x, y):
            return tuple(sorted([x, y]))

        def loop_vertices(x, y):
            return ((x, y), ((x+1) % n, y), ((x+1) % n, (y+1) % n), (x, (y+1) % n))

        def loop_edges(verts):
            return {edge(verts[t], verts[(t+1) % 4]) for t in range(4)}

        points = list(product(range(n), repeat=2))
        loops = [loop_vertices(*v) for v in points]
        assert all(any(map(report, l)) for l in loops)
        edges = set().union(*(loop_edges(l) for l in loops))
        assert len(edges) == 2*n*n
        known = {e for e in edges if all(map(report, e))}
        vertical_faces = {e for e in edges if any(map(report, e))}
        vertical_links = set(v for v in points if report(v))
        for v in points:
            if report(v):
                continue
            s = -1 if color(v) == 1 else 1
            r, t = (v[0]+s, v[1]), (v[0], v[1]+s)
            other = (v[0]+s, v[1]+s)
            assert r in points and t in points and other in points
            assert color(r) == color(t) == 0
            assert {color(v), color(other)} == {1, 2}
            known.add(edge(v, r))
            known.add(edge(v, t))
            vertical_links.add(v)
        assert len(vertical_links) == len(points)
        for s in range(1, 2*n-2, 3):
            j0 = 0 if s <= n-2 else n-1
            seed = edge((j0, s-j0), (j0, s+1-j0))
            assert seed in known
            assert seed in vertical_faces
        pending = [loop_edges(l) for l in loops]
        rounds = 0
        while len(known) < len(edges) or len(vertical_faces) < len(edges):
            before = len(known)+len(vertical_faces)
            for cycle in pending:
                if len(cycle-known) == 1:
                    known.update(cycle)
                if len(cycle-vertical_faces) == 1:
                    vertical_faces.update(cycle)
            rounds += 1
            assert before < len(known)+len(vertical_faces)
            assert rounds <= 2*n
        assert known == vertical_faces == edges
        totals["vertices"] += len(points)
        totals["loops"] += len(loops)
        totals["max_rounds"] = max(totals["max_rounds"], rounds)
        totals["reports"] += sum(map(report, points))
    print("stripes: side=4..50 vertices=%d reports=%d horizontal_squares=%d max_sweeps=%d"
          % (totals["vertices"], totals["reports"], totals["loops"], totals["max_rounds"]))



def check_center_counterexample():
    for n in (6, 9, 12):
        nz = set()
        for i, j in product(range(n), repeat=2):
            if (i+j) % n == 1:
                for k in (0, 1):
                    nz.add(((i, j, 2), k))
        def forward(v, i):
            return tuple(x % n for x in plus(v, AXES[i]))
        bad = 0
        for v in product(range(n), repeat=3):
            for i, j in combinations(range(3), 2):
                vz = [v, forward(v, i), forward(v, j), forward(forward(v, i), j)]
                turn = (int((v, i) in nz) + int((vz[1], j) in nz)
                        - int((vz[2], i) in nz) - int((v, j) in nz))
                if turn:
                    bad += 1
                    assert j == 2 and all((x+y) % 3 != 0 for x, y, _ in vz)
        assert bad == 4*n
        for i in range(3):
            assert not any((tuple(t*e for e in AXES[i]), i) in nz for t in range(n))
    print("stripes: omitted_boundary_counterexample=6,9,12 hidden_flux_faces=4*n")



def check_quarter():
    for n in range(4, 51):
        pts = set(product(range(n), repeat=2))
        sel = {(x, y) for x, y in pts if x in (0, n-1) or y in (0, n-1)
               or (y % 2 == 0 and x % 2 == (y//2) % 2)}
        def e(a, b):
            return tuple(sorted((a, b)))
        all_e = {e((x, y), ((x+i) % n, (y+j) % n)) for x, y in pts
                 for i, j in ((1, 0), (0, 1))}
        known = {b for b in all_e if set(b) & sel}
        assert set().union(*known) == pts
        for y in range(1, n-1, 2):
            def outer(x):
                return (x, y+1 if (y//2) % 2 == x % 2 else y-1)
            for x in range(n-1):
                h = e((x,y), (x+1,y))
                for a, b in ((x,x+1), (x+1,x)):
                    corner = (b, outer(a)[1])
                    assert corner in sel
                    assert e(corner, outer(a)) in known and e(corner,(b,y)) in known
                    arm = e((a,y),outer(a))
                    if a == x:
                        assert arm in known
                        known.add(h)
                    else:
                        assert h in known
                        known.add(arm)
        assert known == all_e
    print("quarter: staggered_columns=4..50 all_links_and_vertical_faces_recovered")


if __name__ == "__main__":
    check_collar()
    check_reversal()
    check_noise()
    check_oct()
    check_filling()
    check_local_elimination()
    check_stripes_matrices()
    check_stripes_grid()
    check_center_counterexample()
    check_quarter()
    print("OK. Finite identities only. No mass-gap or limiting-rate assertion.")

