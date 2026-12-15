"""Finite checks of the tilted cuts, Wilson measures and conditional resampling.

Run with python3 -I -B. No files are written.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, cos, exp, fsum, gcd, isclose, log, log1p, pi, prod, sqrt
from pathlib import Path
from random import Random
import re


def close(a, b, tol=2e-10):
    assert isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def unit(i, size=4):
    return tuple(int(j == i) for j in range(size))


def shift(x, y, n=1):
    return tuple(a + n*b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm(x):
    return sum(abs(a) for a in x)


axes = tuple(unit(i) for i in range(4))
normals = axes + tuple(shift(axes[i], axes[j], s)
                       for i, j in combinations(range(4), 2) for s in (-1, 1))


def finite_group():
    trials = 0
    for q in range(2, 258):
        l = (q - 1) // 2
        bins = []
        for j in range(q):
            k = min(j, q-j)
            c = max(0., 1-k/(l+1))
            d = 1-cos(2*pi*j/q)
            assert 1-c*c <= 4*k/q + 1e-14 <= 2*sqrt(d) + 2e-13
            bins.append((c, d))
        for time in (0.1, 5., q, q*q):
            eig = [exp(-time*d) for _, d in bins]
            total = fsum(a*a for a in eig)
            step = fsum(d*a*a for (_, d), a in zip(bins, eig))
            tail = fsum((1-c*c)*a*a for (c, _), a in zip(bins, eig))
            defect = fsum((a*a-a)**2 for a in eig)
            assert tail <= 2*sqrt(step*total) + 2e-12
            assert total-1 <= 100*(defect+sqrt(step*total)) + 2e-12
            trials += 1
    # The seam is a commuting involution. The matrices here are actual
    # strictly positive heat kernels of a two-point exchange process.
    for scale, rate, g in product((0.1, 1., 10.), (0.002, 1., 20.), (1/8, 1/4)):
        def kernel(t):
            return [scale**t * (1+s*exp(-2*t*rate))/2 for s in (1, -1)]
        u, v = kernel(g), kernel(1-g)
        diff = fsum((a-b)**2 for a, b in zip(u, reversed(u)))
        lhs = fsum(w*(sqrt(a)-sqrt(b))**2 for a, b, w in zip(u, reversed(u), v))
        assert lhs <= diff + sqrt(diff*fsum((a-b)**2 for a, b in zip(u, v))) + 1e-12
        close(fsum(a*b for a, b in zip(u, reversed(v))), kernel(1)[1])
        seam_l1 = 2*fsum(w*abs(a-b) for a, b, w in zip(u, reversed(u), v))
        close(seam_l1, 2*scale*exp(-2*g*rate))
    return trials


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * v * det(tuple(r[:j]+r[j+1:] for r in rows[1:]))
               for j, v in enumerate(rows[0]) if v)


def quotient(periods):
    """Construct the directed torus graph from the actual period rows."""
    dim = len(periods)
    volume = abs(det(periods))
    assert volume
    # Cramer's rule gives residues on the quotient without a chosen seam.
    generators = tuple(tuple(det(periods[:i]+(unit(j, dim),)+periods[i+1:]) % volume
                             for i in range(dim)) for j in range(dim))
    origin = (0,) * dim
    points, indices, table = [origin], {origin: 0}, []
    for v in points:
        row = []
        for g in generators:
            w = tuple(a % volume for a in shift(v, g))
            if w not in indices:
                indices[w] = len(points)
                points.append(w)
            row.append(indices[w])
        table.append(tuple(row))
    assert len(points) == volume
    return table


def faces(table):
    dim = len(table[0])
    out = []
    for p, row in enumerate(table):
        for i, j in combinations(range(dim), 2):
            # Repeated directed bonds on a one-site circle cancel over Z/2.
            out.append((1 << (dim*p+i)) ^ (1 << (dim*row[i]+j))
                       ^ (1 << (dim*row[j]+i)) ^ (1 << (dim*p+j)))
    return out


def histogram(table):
    """Count all Z/2 fields by the number of negative plaquettes."""
    loops = faces(table)
    number = len(table)*len(table[0])
    assert number <= 16
    return Counter(sum((x & m).bit_count() & 1 for m in loops)
                   for x in range(1 << number))


def integer_bases():
    tested, totals = 0, []
    spectators = ((0, 0, 2, 0), (0, 0, 0, 1))
    for b in (0, 1):
        old = ((1, 1, b, 0), (-1, 1, 0, 0)) + spectators
        new = ((1, -1, 0, 0), (0, 2, b, 0)) + spectators
        a, c = histogram(quotient(old)), histogram(quotient(new))
        assert a == c and sum(a.values()) == 65536
        totals.append(sum(v * 2**(24-i) for i, v in a.items()))
    assert totals[0] > totals[1]
    for i, j in combinations(range(4), 2):
        other = tuple(e for a, e in enumerate(axes) if a not in (i, j))
        for s in (-1, 1):
            t, x = axes[i], tuple(s*v for v in axes[j])
            # The original cube is twisted by half of its v period.
            u, v = shift(t, x), shift(x, t, -1)
            assert (dot(u, x), dot(v, x), dot(u, v), dot(v, v)) == (1, 1, 0, 2)
            assert abs(det((x, v) + other)) == 1
            for length in (1, 2, 3, 8, 127):
                for dy, dz in ((0, 0), (2, -3), (7, 19)):
                    w = shift(shift(tuple(length*n for n in u), other[0], dy),
                              other[1], dz)
                    space = shift(w, v, length)
                    assert dot(t, space) == 0 and dot(x, space) == 2*length
                    assert abs(det((w, v) + other)) == abs(det((v, space) + other))
                    tested += 1
    return tested, totals


def thin_cells(n, rows, q, phase, den):
    """Explicit BFS on a two-axis projection of all raw face adjacencies."""
    period = n*den
    free = set()
    for x, y in product(range(n), repeat=2):
        for a, b in rows:
            u = (q*den*(a*x+b*y)-phase*n) % period
            if min(u, period-u) <= 2*den*q*(abs(a)+abs(b)):
                break
        else:
            free.add((x, y))
    assert free and n*n-len(free) <= 5*q*n*sum(map(norm, rows))
    sites = len(free)
    moves = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
    components = 0
    while free:
        points = [free.pop()]
        for x, y in points:
            for dx, dy in moves:
                other = ((x+dx) % n, (y+dy) % n)
                if other in free:
                    free.remove(other)
                    points.append(other)
        for a, b in ((1, 0), (0, 1), (1, 1), (1, -1)):
            marks = set()
            for x, y in points:
                v = (a*x+b*y+2) % n
                if v % (n//4) <= 4:
                    marks.add(v // (n//2))
            assert len(marks) <= 1
        components += 1
    return sites, components


def geometry():
    assert len(set(normals)) == 16
    grouped = 0
    for n in (64, 128, 320):
        def layer(z):
            return ((z+4) % n)//8
        for d in normals:
            for i, j in combinations(range(4), 2):
                for z in range(n):
                    layers = {layer(z), layer(z+d[i]), layer(z+d[j])}
                    assert len(layers) == 1 or (len(layers) == 2 and
                           max(layers)-min(layers) in (1, n//8-1))
                    grouped += 1
            for j in range(4):
                assert {layer(j*n//4+i) for i in range(-2, 3)} == {j*n//32}
    counts = []
    for n, rows, q in ((256, ((1, 1), (1, -1)), 8),
                       (512, ((1, 2), (0, 1)), 32)):
        counts += [thin_cells(n, rows, q, k, 3) for k in range(3)]
    pairs = ((1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1))
    matrices = [(pairs, 16)]
    for shear in (-11, -2, 0, 1, 5):
        matrices.append(((shift(axes[0], axes[1], shear),) + axes[1:],
                         8*(2+abs(shear))))
    n = 32768
    for mat, q in matrices:
        for d in normals:
            coefs = tuple(F(det(mat[:j]+(d,)+mat[j+1:]), det(mat)) for j in range(4))
            assert tuple(dot(coefs, col) for col in zip(*mat)) == d
            assert q >= 8*norm(coefs)
        for row in set(mat):
            g = gcd(n, *row)
            assert n > 20*q*norm(row)
            # One row cannot be responsible for freezing the same bond twice.
            covered = set()
            for k in range(5):
                hits = {(x % n) for x in range(0, n, g)
                        if min((5*q*x-k*n) % (5*n), (k*n-5*q*x) % (5*n))
                        <= 2*5*q*norm(row)}
                assert covered.isdisjoint(hits)
                covered.update(hits)
                assert g*len(hits) <= 5*q*norm(row)
    return grouped, counts


def reduced_slice(x, d, side):
    # Gauge orbit of a complete spatial slice on the 2 x 2 x 1 x 1 torus.
    a, b = (2*side, 2*side+1) if d == 0 else (side, side+2)
    loop = ((x >> (4*a+1-d)) ^ (x >> (4*b+1-d))) & 1
    return loop + 2*((x >> (4*a+2)) & 3) + 8*((x >> (4*b+2)) & 3)


def raw_loops(x):
    t = (x ^ (x >> 8)) & 1
    u = ((x >> 1) ^ (x >> 5)) & 1
    return t + 2*u + (x & 12)


def opposite_grams(counts, z):
    amp = [[sqrt(counts[i, j]/z) for j in range(32)] for i in range(32)]
    rho = [[dot(u, v) for v in amp] for u in amp]
    tr2 = fsum(a*a for row in rho for a in row)
    tr3 = fsum(rho[i][j]*dot(rho[i], rho[j]) for i, j in product(range(32), repeat=2))
    rank = 1/tr2
    excess = rank*(rank**2*tr3 - 1)
    def swap(i):
        return (i & 1) + ((i & 6) << 2) + ((i & 24) >> 2)
    # Project onto the odd momentum of the nontrivial spatial shift.
    odd = fsum((amp[i][j]-amp[swap(i)][j])**2
               for i, j in product(range(32), repeat=2))/4
    # Distance to the flat rank-eight operator bounds each spectral error.
    dist = sqrt(fsum((rho[i][j] - (1/8 if i == j == swap(i) else 0.))**2
                     for i, j in product(range(32), repeat=2)))
    return rank, excess, odd, dist


def tiny_wilson():
    """A direct positive-weight test using single, opposite raw slices."""
    table = [(i ^ 2, i ^ 1, i, i) for i in range(4)]
    loops = faces(table)
    states = []
    # Two complementary pairs of loops at opposite corners. No plaquette
    # touches both pairs. Each pair misses one of the two anchors per axis.
    free0, free1 = 12, 12 << 12
    for i, row in enumerate(table):
        for a, b in combinations(range(4), 2):
            touched = ((1 << (4*i+a)) | (1 << (4*i+b)) |
                       (1 << (4*row[a]+b)) | (1 << (4*row[b]+a)))
            assert not (touched & free0 and touched & free1)
    for x in range(1 << 16):
        bad = sum((x & m).bit_count() & 1 for m in loops)
        tags = tuple(reduced_slice(x, d, s) for d in (0, 1) for s in (0, 1))
        joint = raw_loops(x)
        assert tags[0] & 7 == joint >> 1
        assert tags[2] & 7 == (joint & 1) + ((joint & 12) >> 1)
        states.append((bad, tags, joint, x & ~(free0 | free1)))
    out = []
    for base in (2, 8, 128, 0):
        weights = [base**(24-n) if base else int(n == 0) for n in range(25)]
        joint_table, cut, mismatch = Counter(), defaultdict(Counter), 0
        p, by_i, by_j = Counter(), defaultdict(Counter), defaultdict(Counter)
        for bad, (i, j, k, l), a, gamma in states:
            w = weights[bad]
            if not w:
                continue
            joint_table[i, j] += w
            by_i[i][a] += w
            by_j[j][a] += w
            p[a] += w
            cut[gamma][a] += w
            mismatch += w*(int((i & 7) != (j & 7))+int((k & 7) != (l & 7)))
        z = sum(p.values())
        assert len(set(p.values())) == 1 and len(p) == 16
        # True conditional resampling. All numerators are integer counts.
        flip = 1-sum(F(sum(w*w for w in c.values()), z*sum(c.values()))
                     for c in cut.values())
        assert 0 <= flip <= 2*F(mismatch, z)
        # The paired endpoints of P_S P_S' have joint S,S' law equal to
        # joint_table, independently lifted at their respective ends.
        same, affinity = [], []
        for (i, j), w in joint_table.items():
            lhs, rhs = by_i[i], by_j[j]
            s, t = sum(lhs.values()), sum(rhs.values())
            same.append(F(w*sum(a*rhs[b] for b, a in lhs.items()), z*s*t))
            # P(F_0=f(i) | S') for the right endpoint of the lifting.
            mass = sum(a for b, a in rhs.items() if (b >> 1) == (i & 7))
            affinity.append(sqrt((w/z)*(s/z)*(t/z)*8)*mass/t)
        retained = sum(same)
        assert retained <= F(1, 2)
        rank, excess, odd, dist = opposite_grams(joint_table, z)
        error = 1-fsum(affinity)
        assert -1e-12 <= error < 1
        assert rank >= 1 and excess >= -1e-10
        if base == 0:
            assert retained == F(1, 2) and flip == 0 and mismatch == 0
            for a, b in zip((rank, excess, odd, dist, error), (8, 0, 0, 0, 0)):
                close(a, b)
        else:
            assert flip > 0 and dist > 0 and odd > 0
            if base == 128:
                assert dist < 1/16 and odd < 1/8-dist
        out.append((base, rank, excess, odd, dist, float(flip), float(retained), error))
    assert all(out[i][j] > out[i+1][j] for i in (0, 1) for j in (4, 5, 7))
    return out


def flat_holonomy():
    # Store all 16 tangent restrictions directly. No quotient labels are
    # assumed in checking their joint multiplicities.
    results = []
    for q in (3, 5, 7):
        samples = tuple(product(range(q), repeat=4))
        charts = []
        for d in normals:
            i = d.index(1)
            tangent = [shift(axes[j], axes[i], -d[j]) for j in range(4) if j != i]
            assert all(dot(v, d) == 0 for v in tangent)
            for v in tangent:
                assert norm(v) in (1, 2)
                increments = [v[j]*d[j] for j in range(4) if v[j]]
                assert max(abs(sum(increments[:r])) for r in range(len(increments)+1)) <= 1
            chart = [tuple(dot(v, g) % q for v in tangent) for g in samples]
            assert Counter(chart).most_common()[0][1] == q
            assert len(set(chart)) == q**3
            charts.append(chart)
        for a, b in combinations(charts, 2):
            assert len(set(zip(a, b))) == q**4
        h = q**3
        for k in (2, 4, 16):
            joint = Counter(zip(*charts[:k]))
            assert len(joint) == q**4
            delta = 1-fsum(sqrt(w/q)*w/(q**4) for w in joint.values())
            close(delta, 1-q**(-0.5))
            close(h/(1-delta)**2, q**4)
            for lam in (1, h**(k-1), h**k):
                val = sum(F(w*lam, (q**4)*lam + h**k*w) for w in joint.values())
                assert val == F(lam*q**4, h**k+lam*q**4)
        results.append((q, h, len(joint), delta))
    return results


def normalized(weights):
    total = sum(weights.values())
    return {a: F(w, total) for a, w in weights.items() if w}


def marginals(p):
    out = tuple(Counter() for _ in next(iter(p)))
    for a, w in p.items():
        for j, v in enumerate(a):
            out[j][v] += w
    return out


def b_product(p, lam):
    # The second source has independent marginals of p.
    margins = marginals(p)
    def term(a, w):
        v = lam*prod(c[x] for x, c in zip(a, margins))
        return w*v/(w+v)
    return sum(term(a, w) for a, w in p.items())


def distance(p, q):
    return sum(abs(p.get(a, 0)-q.get(a, 0)) for a in p.keys() | q.keys())/2


def posterior():
    rng = Random(12459)
    tested = 0
    for h, k, copies in product((2, 3, 5, 7), (2, 3, 4), (1, 2, 5)):
        atoms = tuple(range(h))
        counts = Counter()
        for _ in range(copies):
            perms = [rng.sample(atoms, h) for _ in range(k)]
            counts.update(zip(*perms))
        p = normalized(counts)
        skew = normalized({a: rng.randrange(1, 100) for a in p})
        perturbed = {a: F(97, 100)*w + F(3, 100)*skew[a] for a, w in p.items()}
        diag = {(a, a): w for a, w in p.items()}
        c = h*sum(w*w for w in p.values())
        for j, marg in enumerate(marginals(p)):
            assert all(x == F(1, h) for x in marg.values()) and len(marg) == h
            resample = {(a, b): w*v/marg[a[j]]
                        for a, w in p.items() for b, v in p.items() if a[j] == b[j]}
            assert sum(resample.values()) == 1
            assert sum(resample[a, a] for a in p) == c
            assert distance(diag, resample) == 1-c
            delta = 1-fsum(sqrt(w*resample[a, a]) for a, w in p.items())
            close(delta, 1-sqrt(h)*fsum(w**1.5 for w in p.values()))
            err = 1-sum(max(w for a, w in p.items() if a[j] == tag) for tag in marg)
            assert err/2-1e-12 <= delta <= 2*err+1e-12
            assert (1-delta)**2 <= c+1e-12
        for y in (F(1, 10**9), F(1), F(h), F(h**k), F(10**12)):
            lam = h**k/y
            g = sum(w/(1+y*w) for w in p.values())
            assert b_product(p, lam) == g and b_product(diag, y) == 1-g
            assert abs(b_product(p, lam) - b_product(perturbed, lam)) <= (
                2*(k+1)*distance(p, perturbed))
            if y == h:
                assert g >= 1/(1+c)
            u = {a: F(rng.randrange(1, 11), 10) for a in p}
            agg, mass = sum(u.values()), sum(w*u[a] for a, w in p.items())
            assert g <= 1-mass+mass*agg/(agg+y*mass) <= 1-mass+agg/(agg+y)
            assert fsum(w**1.5 for w in p.values()) >= mass**1.5/sqrt(agg)-1e-12
            tested += 1
    return tested


def multiply(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def dot_kernel(a, b):
    return sum(dot(row, col) for row, col in zip(a, b))


def commutators(w, shift_index, t):
    """Exact S20d matrix identities even for arbitrary symmetric labels."""
    n = len(w)
    z = range(n)
    label = [[(a+b+a*b) % 3 for b in z] for a in z]
    blocks = [[[w[a][b]*int(label[a][b] == j) for b in z] for a in z]
              for j in range(3)]
    bad = (0, 2)
    comm, transformed = 0, 0
    w2 = multiply(w, w)
    for j, block in enumerate(blocks):
        wh, hw = multiply(w, block), multiply(block, w)
        comm += sum((wh[a][b]-hw[a][b])**2 for a, b in product(z, repeat=2))
        if j in bad:
            rotated = [[block[shift_index(a, t)][shift_index(b, t)] for b in z] for a in z]
            transformed += dot_kernel(multiply(block, rotated), w2)
    adjacent = opposite = mixed = 0
    for a, b, c, d in product(z, repeat=4):
        v = w[a][b]*w[b][c]*w[c][d]*w[d][a]
        adjacent += v * int(label[a][b] == label[b][c])
        opposite += v * int(label[a][b] == label[c][d])
        mixed += v * int(label[a][b] in bad and
                         label[a][b] == label[shift_index(b, t)][shift_index(c, t)])
    assert comm == 2*(adjacent-opposite)
    assert transformed == mixed


def finite_characters():
    checked = 0
    for q in (2, 3, 4, 6, 8, 9, 12, 16, 24):
        # Translations by k on a disjoint union of cyclic quotient sets.
        indices = [j for j in range(1, q+1) if q % j == 0]
        points = [(j, i) for j in indices for i in range(j)]
        character = [F(sum((i+k) % j == i for j, i in points), len(points))
                     for k in range(q)]
        for k in range(q):
            assert character[k] == sum(F(j, len(points)) for j in indices if k % j == 0)
            for u in range(q):
                if gcd(u, q) == 1:
                    assert character[k] == character[(k*u) % q]
            fourier = fsum(c*cos(2*pi*k*j/q) for j, c in enumerate(character))/q
            close(fourier, sum(F(1, len(points)) for i in indices if (i*k) % q == 0))
            checked += 1
    return checked


def ternary_centre():
    points = list(product(range(3), repeat=3))
    zero = (0, 0, 0)
    # Build the closure under adjoining individual generators, without
    # assuming a prior list of the possible subgroup orbits.
    groups = {frozenset([zero])}
    for v in points[1:]:
        groups |= {frozenset(tuple(a % 3 for a in shift(x, v, k))
                             for x in group for k in range(3)) for group in groups}
    assert len(groups) == 28
    size = lambda v: sum(a != 0 for a in v)
    totals = Counter(map(size, points))
    assert [totals[j] for j in range(4)] == [1, 6, 12, 8]
    def excess(t1, t2, t3):
        return 12*t2-2-3*t1-16*t3
    for group in groups:
        counts = Counter(map(size, group))
        assert excess(*(F(counts[j], totals[j]) for j in (1, 2, 3))) <= 0
    traces = {}
    for v in points:
        cyc = Counter()
        for w in points:
            cyc[dot(v, w) % 3] += (12, 3, 1, 5)[size(w)]
        assert cyc[1] == cyc[2]
        traces[v] = cyc[0]-cyc[1]
        assert traces[v] == (82, 1, 19, 1)[size(v)]
    vals = [F(sum(a for v, a in traces.items() if size(v) == j),
              totals[j]*traces[zero]) for j in (1, 2, 3)]
    assert excess(*vals) == F(45, 82)
    return len(groups), str(excess(*vals))


def centre():
    # Directly compare two seams and the one-seam trace in S20b. The
    # kernel is a positive Gram matrix on a cyclic space with two fibres.
    rng = Random(9319)
    trials = 0
    for q in (2, 3, 5):
        cells = list(product(range(q), repeat=2))
        step = F(1, q)
        # One hidden winding for each of the two readouts. One is invisible
        # to the centre action, while the other is acted on by translation.
        prior = F(1, q*q)
        centre_projection = sum(prior for a, b in cells if b == 0)
        collision = sum(prior*prior/step for _ in cells)
        assert collision == centre_projection == step
        states = list(product(range(q), range(2)))
        for _ in range(3):
            v = [rng.randrange(1, 101) for _ in states]
            def shifted(a, t):
                return (a//2+t) % q * 2 + a % 2
            def gram(a, b):
                return sum(v[shifted(a, t)]*v[shifted(b, t)] for t in range(q)) + int(a == b)
            n = len(states)
            w = [[gram(i, j) for j in range(n)] for i in range(n)]
            ww = [[dot(row, col) for col in w] for row in w]
            fourth = [[dot(row, col) for col in ww] for row in ww]
            z = sum(fourth[i][i] for i in range(n))
            for t in range(q):
                commutators(w, shifted, t)
                def both(i, j, k, l):
                    outside = w[i][j]*w[k][l]
                    left, right = w[j][k], w[l][i]
                    lz, rz = w[j][shifted(k, t)], w[shifted(l, t)][i]
                    return (outside*sqrt(left*right*lz*rz),
                            outside*(left*rz+right*lz))
                terms = tuple(both(*v) for v in product(range(n), repeat=4))
                target = sum(fourth[i][shifted(i, t)] for i in range(n))
                assert sum(r for _, r in terms) == 2*target
                assert fsum(a for a, _ in terms) <= target*(1+1e-12)
                assert 0 < target <= z
                trials += 1
    # Cocycles on a raw four-torus. Include negative components and
    # explicitly evaluate the plaquette coboundary across periodic seams.
    n, q = 64, 7
    for d in normals:
        def potential(x):
            return (dot(x, d)-n//8)//n
        def cocycle(x, i):
            return (potential(shift(x, axes[i]))-potential(x)) % q
        pivot = d.index(1)
        for layer in range(n):
            x = tuple(layer*a for a in axes[pivot])
            for i, j in combinations(range(4), 2):
                y = tuple(b % n for b in shift(x, axes[i]))
                z = tuple(b % n for b in shift(x, axes[j]))
                assert (cocycle(x, i)+cocycle(y, j)-cocycle(z, i)-cocycle(x, j)) % q == 0
            if (layer+2) % (n//4) <= 4:
                assert all(cocycle(x, i) == 0 for i in range(4))
        for i in range(4):
            winding = sum(cocycle(tuple(j*a for a in axes[i]), i) for j in range(n))
            assert winding % q == d[i] % q
    return trials


def theta(t):
    bound = ceil(sqrt(48/(pi*t)))
    return fsum(exp(-pi*t*k*k) for k in range(-bound, bound+1))


def radiative(r, factors):
    box = range(-12, 13)
    return exp(-6*fsum(log1p(-exp(-2*pi*r*sqrt(fsum((a*b)**2
                    for a, b in zip(index, factors)))))
                    for index in product(box, repeat=len(factors)) if any(index)))


def hidden_bridges():
    """Two independent components conditioned on their common separator.

    Here the additional endpoint variables have fluctuations of order 1/q.
    The mixture after forgetting the separator differs at order 1/q**2.
    """
    count = 0
    for h, q in product((2, 3, 5), (4, 8, 16, 64)):
        prior = F(1, 2*h)
        channels = {}
        mix = Counter()
        conditional = [Counter() for _ in range(h)]
        for i, sign in product(range(h), (-1, 1)):
            p = {(j, b): (1-F(1, q*q) if j == i else F(1, (h-1)*q*q)) *
                 (F(1, 2)+F(b*sign, q)) for j, b in product(range(h), (-1, 1))}
            assert sum(p.values()) == 1
            channels[i, sign] = p
            for a, w in p.items():
                conditional[i][a] += w/2
                for c, v in p.items():
                    mix[a, c] += prior*w*v
        adjusted = Counter()
        for i in range(h):
            base = conditional[i]
            for a, c in product(base, repeat=2):
                adjusted[a, c] += base[a]*base[c]/h
                linear = sum((channels[i, b][a] - base[a])*base[c] +
                             base[a]*(channels[i, b][c] - base[c]) for b in (-1, 1))
                assert linear == 0
        assert distance(mix, adjusted) == F(2, q*q)
        # Verify the exact raw lifts of two conditional updates by hand.
        if h == 2:
            margin = Counter()
            for (a, _), w in mix.items():
                margin[a] += w
            assert all(sum(w for (_, b), w in mix.items() if b == a) == v
                       for a, v in margin.items())
            actual, ideal = Counter(), Counter()
            for ((a, b), w), ((c, d), v) in product(mix.items(), repeat=2):
                # Start state (a,b), freeze a, then keep d and resample c.
                actual[a, b, c, d] = w*mix[a, d]*v/(margin[a]*margin[d])
                if a[0] == c[0]:
                    ideal[a, b, c, d] = h*w*v
            assert sum(actual.values()) == sum(ideal.values()) == 1
            assert distance(actual, ideal) <= F(8, q*q)
        count += 1
    return count


def controls():
    # Constant aspect ratio of time to x. Sum the full three-dimensional
    # oscillator product (truncated), with direct sums of all flux factors.
    g, z, rho = 1.25, 1, 0.5
    photon = []
    for x, y in ((48, 48), (96, 96), (48, 2), (96, 2)):
        traces = []
        for r in (rho, 2*rho, 3*rho):
            flux = prod((theta(r*(a*g)**2/(y*z))*theta(r*(a/g)**2/(y*z)))**3
                        for a in (x, y, z))
            full = flux*radiative(r, (1, x/y, x/z))
            if x == y:
                limit = (x/(r*z))**3 * radiative(r, (1, 1))
            else:
                limit = radiative(r, (1,))*prod((theta(r*s*g*g)*theta(r*s/g**2))**3
                                                  for s in (y/z, z/y))
            close(full, limit)
            traces.append(full)
        a, b, c = traces
        photon.append((a*a/b, a*c/b**2-1))
    close(photon[1][0], 8*photon[0][0])
    close(photon[3][0], photon[2][0])
    assert photon[1][1] > 64/27-1 and photon[3][1] > 0
    # Fixed positive limiting heat trace with a vacuum and excitations.
    for e in (0.01, 0.1, 0.5, 2, 5):
        def k(t):
            return 1 + 3*exp(-t*e) + 5*exp(-2*t*e)
        assert k(1) > k(2) and k(1)*k(32) > k(16.5)**2
    # A fixed physical box in the compact U(1) comparison.
    v, w = ((1+exp(-pi*t/16))/(1-exp(-pi*t/16)) for t in (1, 3))
    ratios = [(2*sqrt(v*w)/(v+w))**(2*c) for c in (1, 3)]
    assert 0 < ratios[1] < ratios[0] < 1
    # Fixed six-bond Ising segment with arbitrary signs of external fields.
    # exp(beta)=2. Multiply each transfer and emission by a common scalar.
    chains = 0
    for fields in product((-6, 0, 6), repeat=7):
        a, b, c, d = 2**(6+fields[0]), 0, 0, 2**(6-fields[0])
        for f in fields[1:]:
            plus, minus = 2**(6+f), 2**(6-f)
            a, b, c, d = ((4*a+b)*plus, (a+4*b)*minus,
                          (4*c+d)*plus, (c+4*d)*minus)
        assert a*d-b*c == 15**6*2**84
        assert (a+d-b-c)*(a+b+c+d)-(a+b-c-d)*(a+c-b-d) == 4*(a*d-b*c)
        chains += 1
    return photon, ratios, chains


def links():
    page = Path(__file__).with_name("README.md")
    content = page.read_text(encoding="utf-8")
    targets = re.findall(r"\]\(([^)\s]+)\)", content)
    for target in targets:
        assert (page.parent / target.split("#", 1)[0]).is_file(), target
    tags = re.findall(r"\\tag\{([^}]+)\}", content)
    assert len(tags) == len(set(tags)) and set(tags) >= {f"S{i}" for i in range(1, 22)}
    assert content.count(r"\[") == content.count(r"\]")
    assert content.count(r"\(") == content.count(r"\)")
    return len(targets), len(tags)


def main():
    print("finite cyclic tests", finite_group())
    print("period bases and Z2 counts", integer_bases())
    print("layer tests, (unfrozen sites, components)", geometry())
    print("Z2 weights, X, V, odd, norm, cut flip, axis retained, H^2")
    for row in tiny_wilson():
        print("  ", " ".join(f"{x:.10g}" for x in row))
    print("flat windings", flat_holonomy())
    print("posterior and rank tests", posterior())
    print("one-seam trace tests", centre())
    print("finite character tests", finite_characters())
    print("ternary subgroups and test violation", ternary_centre())
    print("hidden conditional products", hidden_bridges())
    print("Maxwell, U1, Ising", controls())
    print("local links and tags", links())
    print("OK")


if __name__ == "__main__":
    main()
