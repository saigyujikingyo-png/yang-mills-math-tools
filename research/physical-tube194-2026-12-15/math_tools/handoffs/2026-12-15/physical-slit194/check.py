#!/usr/bin/env python3
"""Finite NS audit. All data are generated here, with no production inputs."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import asin, asinh, cos, exp, log, pi, prod, sin, sqrt, tanh
import os
from pathlib import Path
from random import Random
import re
import subprocess

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"
HERE = Path(__file__).resolve().parent
RNG = Random(1941202)


def normalize(row):
    total = sum(row)
    assert total > 0
    return [Q(v, total) for v in row]


def rank(matrix):
    """Rational elimination, no tolerance or assumed block structure."""
    m = [list(map(Q, row)) for row in matrix]
    assert m and all(len(row) == len(m[0]) for row in m)
    i = 0
    for j in range(len(m[0])):
        k = next((k for k in range(i, len(m)) if m[k][j]), None)
        if k is None:
            continue
        m[i], m[k] = m[k], m[i]
        for a in range(i+1, len(m)):
            if m[a][j]:
                factor = m[a][j]/m[i][j]
                m[a] = [x-factor*y for x, y in zip(m[a], m[i])]
        i += 1
        if i == len(m):
            break
    return i


def wall_transfer():
    def mul(A, B):
        return [[sum(a*b for a, b in zip(row, col)) for col in zip(*B)] for row in A]

    C = 0
    for r in range(1, 9):
        p = Q(r, 10)
        A = [[(1-p)/3+p*(x == y) for y in range(3)] for x in range(3)]
        T = mul(A, A)
        B = mul(mul(A, T), T)
        short = [T[x][y]**2 for x, y in product(range(3), repeat=2)]
        long = [T[x][y]*B[x][y] for x, y in product(range(3), repeat=2)]
        defect = sum((T[x][y]-B[x][y])**2 for x, y in product(range(3), repeat=2))
        assert sum(short) == 1+2*p**4
        assert sum(long) == 1+2*p**7
        for mask in range(1 << 9):
            a = sum(v for j, v in enumerate(short) if mask >> j & 1)
            b = sum(v for j, v in enumerate(long) if mask >> j & 1)
            assert 2*b <= 3*a+defect
            C += 1
    for x in map(lambda n: Q(n, 32), range(257)):
        assert x-2*x*x+x**3 == x*(1-x)**2 >= 0
        if x <= Q(1, 2):
            assert x/4 <= x*(1-x)**2
        if x >= 2:
            assert x <= x*(1-x)**2
    print("NS3–7    ", C, "events on tilted wall laws, 257 heat roots")


def grids():
    phases = 0
    for power in range(1, 12):
        n0 = 2**power
        full = {Q(2*k+1, 4*n0) for k in range(2*n0)}
        for u in range(power+1):
            n = 2**u
            g = n0//n
            grid = []
            b = Q(1, 4*n)
            for d in range(g):
                off = Q(2*d+1-g, 4*n0)
                assert abs(off) <= b
                assert Q(1, 2)+off+4*n*b+Q(1, 2)-off == 2
                points = [(2*k+1)*b+off for k in range(2*n)]
                assert all(0 < y < 1 for y in points)
                grid.extend(points)
                phases += 1
            assert len(grid) == len(set(grid)) and set(grid) == full
    tests = 0
    for s, S in product(range(1, 80), range(1, 80)):
        if s < S:
            continue
        t = Q(s)
        while t >= S:
            assert 3*t/64+t/64+t/16 == t/8
            assert 2*t/8 <= t
            t /= 2
        assert (2*t)/8 <= Q(S, 4)
        tests += 1
    for m in range(4, 17):
        eta = 2.**-m
        u, tau = eta/16, eta**2/256
        for j in range(101):
            t = j/100
            coeff = exp(u*eta/4)*(exp(-u)*sqrt(1+t*(exp(2*u)-1))+tau)
            assert coeff <= exp(u*(t-1+eta/2)) + 2.e-15
    print("NS13–19  ", phases, "offset grids,", tests, "batch cutoffs, 1313 tilt factors")


def gaussian():
    trials = 0
    for n, m in product(range(2, 10), range(2, 7)):
        for case in range(7):
            f = []
            for j in range(m):
                row = [float(RNG.randrange(1, 11)) for _ in range(n)]
                if case == 0:
                    row = [float(x == j % n) for x in range(n)]
                if case == 1:
                    row = [1.]*n
                if case == 2:
                    row[j % n] += 5000.
                z = sqrt(sum(v*v for v in row))
                f.append([v/z for v in row])
            w = [float(v) for v in normalize([1+RNG.randrange(1 << j) for j in range(m)])]
            l = [sum(w[j]*f[j][x]**2 for j in range(m)) for x in range(n)]
            b = [[sqrt(w[j]/l[x])*f[j][x] if l[x] else 0. for j in range(m)]
                 for x in range(n)]
            c = 1-2/pi
            captured = 0.
            for x, y in product(range(n), repeat=2):
                t = min(1., sum(u*v for u, v in zip(b[x], b[y])))
                a = sqrt(l[x]*l[y])
                cov = 2/pi*a*(sqrt(max(0., 1-t*t))+t*asin(t)-1)
                assert -1.e-12 <= cov <= c*a*t*t+1.e-12
                captured += cov*sum(row[x]*row[y] for row in f)
            sum_norm = sum(sum(f[j][x]*sqrt(l[x])*b[x][u]*b[x][v] for x in range(n))**2
                           for j, u, v in product(range(m), repeat=3))
            off_diag = sum(sum(a*b0 for a, b0 in zip(f[j], f[k]))**2
                           for j, k in product(range(m), repeat=2) if j != k)
            right = sum(w[j]*f[j][x]**2*b[x][j]**2
                        for x, j in product(range(n), range(m)))
            map_success = sum(max(w[j]*f[j][x]**2 for j in range(m)) for x in range(n))
            assert captured/c <= sum_norm+1.e-10
            assert sum_norm <= right+2*max(w)*off_diag+1.e-10
            assert right <= map_success+1.e-12 <= 1+1.e-11
            trials += 1
    # A hidden pair of identical rows can carry the entire new prior.
    for M in (8, 64, 512, 4096):
        assert Q(1, M) < Q(1, 2)
    print("NS20–23  ", trials, "weighted Gaussian covariance and MAP inequalities")


def incidence():
    # Nonidentical row priors, three output labels, binary first observations.
    slots = range(6)
    prior = [normalize((2+j, 9-j)) for j in slots]
    rows = [[normalize((2+u*j, 1+(1-u)*(j+2), 1+j*j)) for u in range(2)] for j in slots]
    mu = [[sum(prior[j][u]*rows[j][u][t] for u in range(2)) for t in range(3)] for j in slots]
    total = 0
    for b in range(2, 7):
        for I in combinations(slots, b):
            avg = [sum(mu[j][t] for j in I)/b for t in range(3)]
            left = 0
            for values in product(range(2), repeat=b):
                weight = prod(prior[j][u] for j, u in zip(I, values))
                left += weight*sum(prod(rows[j][u][t] for j, u in zip(I, values))
                                   /avg[t]**(b-1) for t in range(3))
            exact = sum(prod(mu[j][t] for j in I)/avg[t]**(b-1) for t in range(3))
            assert left == exact <= sum(avg) == 1
            total += 1
    # Holding a target fixed gives a subprobability. Choosing it locally can lose q.
    for m in range(2, 15):
        p = [Q(1, m)]*m
        for j in range(m):
            assert sum(p[x]/p[j] for x in range(m) if x == j) == 1
        assert sum(p[x]/p[x] for x in range(m)) == m
    # Exact inequality in log coordinates, including arbitrary failed test locations.
    count = 0
    for b in range(2, 6):
        B, s, k = 6*b, 1, 5
        lower = (b-1)*B-b*s
        cut = (b-1)*6-2*s
        levels = [cut-2, cut-1, cut, cut+1, cut+5]
        for losses in product(levels, repeat=k):
            if min(sum(losses[i] for i in I) for I in combinations(range(k), b)) < lower:
                continue
            low_good = sum(l-s < cut for l in losses)
            assert low_good < b
            for mask in (0, 1, 3, 7, 13, 29, 31):
                z = [0 if mask >> i & 1 else losses[i]-s for i in range(k)]
                bad = sum(a < u-s for a, u in zip(z, losses))
                assert sum(a < cut for a in z) <= b-1+bad
                count += 1
    print("NS24–26  ", total, "exact product laws,", count, "subset and failed-test counts")


def signed_ranks():
    count = valid = negative = 0
    for n in range(2, 9):
        for _ in range(15):
            a = normalize([RNG.randrange(1, 9) for _ in range(n)])
            b = normalize([RNG.randrange(1, 9) for _ in range(n)])
            u, v = RNG.randrange(n), RNG.randrange(n)
            z = Q(RNG.randrange(1, 5), 10)
            P = [[(1-z)*a[i]*b[j]+z*a[i]*(i == j) for j in range(n)] for i in range(n)]
            M = list(map(sum, P))
            N = list(map(sum, zip(*P)))
            for lam in (0, 2, -2):
                R = [[(1-z)*a[i]*b[j]*(1+lam*(i == u)*(j == v)) for j in range(n)]
                     for i in range(n)]
                r = rank(R)
                negative += any(x < 0 for row in R for x in row)
                assert r <= 2
                err = sum(abs(P[i][j]-R[i][j]) for i, j in product(range(n), repeat=2))
                for scale in (2, 3, 4, 5, 8, 13):
                    E = [(i, j) for i, j in product(range(n), repeat=2) if P[i][j] >= scale*M[i]*N[j]]
                    assert all(scale*sum(N[j] for k, j in E if k == i) <= 1 for i in range(n))
                    assert all(scale*sum(M[i] for i, k in E if k == j) <= 1 for j in range(n))
                    assert sum(P[i][j] for i, j in E) <= err+Q(r, scale)
                    count += 1
                    valid += err+Q(r, scale) < 1 and bool(E)
    assert negative > 0 and valid > 50
    print("NS27     ", count, "signed tests,", negative, "negative tables,", valid, "nontrivial events")


def public():
    tested = 0
    for n, m, g in product(range(2, 7), range(2, 6), range(1, 5)):
        keys = list(product(range(n), range(m), range(g)))
        law = dict(zip(keys, normalize([RNG.randint(1, 91) for _ in keys])))
        p_i, p_j, p_g = Counter(), Counter(), Counter()
        p_ij, p_ig, p_jg = Counter(), Counter(), Counter()
        for (i, j, k), x in law.items():
            p_i[i] += x
            p_j[j] += x
            p_g[k] += x
            p_ij[i, j] += x
            p_ig[i, k] += x
            p_jg[j, k] += x
        inverse = 0
        for (i, j, k), x in law.items():
            cond = p_ij[i, j]/p_i[i]
            updated = x/p_ig[i, k]
            ratio = updated/(p_jg[j, k]/p_g[k])
            inverse += x*cond/updated
            assert 1/p_j[j] <= 1/p_jg[j, k] == ratio/(updated*p_g[k])
            for t in (1, 2, 5):
                if updated*t >= cond and ratio <= t*m:
                    assert 1/p_j[j] <= t*t*m/(cond*p_g[k])
            tested += 1
        assert inverse == 1
    for p, q in product(range(1, 6), repeat=2):
        labels = list(product(range(p), range(q)))
        table = [[Q(int(a == b), p*q*q) for b, _ in labels] for a, _ in labels]
        assert sum(map(sum, table)) == 1 and rank(table) == p
        assert rank(table[:q]) == 1
        assert rank(table)*q == p*q
    print("NS28–30  ", tested, "public posterior atoms, 25 hybrid ranks")


def plaquette():
    count = 0
    for q, maximum in ((2, 4), (3, 3), (4, 2), (5, 2)):
        for m in range(1, maximum+1):
            rows = list(product(range(q), repeat=m))
            for e in (Q(0), Q(1, 7), Q(2, 5)):
                def face(z):
                    return e+q*(1-e)*(z % q == 0)
                values = {}
                for d in rows:
                    values[d] = sum(prod(face(v[(x+1) % m]-v[x]-d[x]) for x in range(m))
                                    for v in rows)/len(rows)
                    assert values[d] == 1+(1-e)**m*(q*(sum(d) % q == 0)-1)
                    if e:
                        assert values[d] > 0
                    count += 1
                assert sum(values.values()) == len(rows)
                assert sum(v*v for v in values.values())/len(rows) == 1+(q-1)*(1-e)**(2*m)
                if m % 2 == 0:
                    for a, b in product(rows, repeat=2):
                        d = tuple((x-y) % q for x, y in zip(a, b))
                        shift = b[m//2:]+b[:m//2]
                        d1 = tuple((x-y) % q for x, y in zip(a, shift))
                        assert values[d] == values[d1]
    print("NS33     ", count, "direct plaquette sums, trace and half-shift tests")


def flat_pairs():
    cells = samples = pins = 0
    for q, n in ((2, 1), (2, 2), (3, 1), (3, 2), (4, 1)):
        columns = list(product(range(q), repeat=n))
        arrays = defaultdict(Counter)
        walls = defaultdict(Counter)
        for b in product(range(q), repeat=3):
            i = sum(b) % q
            for v in product(columns, repeat=3):
                u = [sum(col) % q for col in v]
                c = tuple((b[x]+u[(x+1) % 3]-u[x]) % q for x in range(3))
                assert sum(c) % q == i
                arrays[i, b[:2], c[:2]][(v[0], v[2]), v[1]] += 1
                walls[b, c][tuple(u)] += 1
                samples += 1
        for (i, b, c), table in arrays.items():
            A, V = sorted({a for a, _ in table}), sorted({v for _, v in table})
            mat = [[table[a, v] for v in V] for a in A]
            assert rank(mat) == q
            R, C = list(map(sum, mat)), list(map(sum, zip(*mat)))
            for x, y in product(range(len(A)), range(len(V))):
                if mat[x][y]:
                    assert mat[x][y]*sum(R) == q*R[x]*C[y]
                    cells += 1
        for (b, c), table in walls.items():
            assert len(table) == q and len(set(table.values())) == 1
            J = Counter()
            for v, w in product(table, repeat=2):
                j = (v[0]-w[0]) % q
                assert all((x-y) % q == j for x, y in zip(v, w))
                assert all(((-y)-(-x)) % q == j for x, y in zip(v, w))
                J[j] += table[v]*table[w]
            assert len(J) == q and len(set(J.values())) == 1
            # Shift the vertical variables with D fixed. Nonconstant D breaks invariance.
            if len({(x-y) % q for x, y in zip(b, c)}) > 1:
                assert all(v[1:]+v[:1] not in table for v in table)
                pins += 1
    print("NS31–32  ", samples, "flat strips,", cells, "occupied cells,", pins, "pinned shifts fail")


def positive_example():
    # Direct finite conditioning at strictly positive plaquette weights, with no hard constraints.
    records = []
    for q in (2, 3):
        vectors = list(product(range(q), repeat=3))
        for t in (3, 11, 701):
            face = [1+q*(t-1)]+[1]*(q-1)
            tables = defaultdict(Counter)
            for b, c, v in product(vectors, repeat=3):
                w = prod(face[(v[(x+1) % 3]-v[x]-c[x]+b[x]) % q] for x in range(3))
                tables[sum(b) % q, b[:2], c[:2]][(v[0], v[2]), v[1]] += w
            total = sum(sum(tb.values()) for tb in tables.values())
            mi = 0.
            for table in tables.values():
                M, N = Counter(), Counter()
                for (a, v), num in table.items():
                    M[a] += num
                    N[v] += num
                mass = sum(M.values())
                assert rank([[table[a, v] for v in N] for a in M]) == q
                mi += sum(num/total*log(num*mass/(M[a]*N[v])) for (a, v), num in table.items())
            assert 0 < mi < log(q)
            records.append((q, t, mi))
        assert log(q)-records[-1][-1] < .003
        assert records[-3][-1] < records[-2][-1] < records[-1][-1]
    print("NS32–33  ", [(q, t, round(h, 6)) for q, t, h in records])


def symmetric_groups():
    # Use actual permutations and build classes by conjugating, without invoking cycle types.
    checks = 0
    for f in (4, 3):
        perm = list(permutations(range(f)))
        q = len(perm)
        ind = {g: i for i, g in enumerate(perm)}
        mul = [[ind[tuple(g[x] for x in h)] for h in perm] for g in perm]
        inv = [row.index(0) for row in mul]
        cl = [min(mul[mul[inv[u]][v]][u] for u in range(q)) for v in range(q)]
        central = [sum(mul[v][u] == mul[u][v] for u in range(q)) for v in range(q)]
        for x in range(q):
            assert cl[inv[x]] == cl[x] and central[x]*cl.count(cl[x]) == q
        def ordered(b):
            v = 0
            for x in b:
                v = mul[v][x]
            return v
        def reverse(b):
            return tuple(inv[x] for x in reversed(b))
        rows = list(product(range(q), repeat=2))
        used = rows if f == 3 else rows[::37]
        for b, c in product(used, repeat=2):
            B, C = ordered(b), ordered(c)
            assert cl[ordered(reverse(c))] == cl[C] == cl[ordered(c[::-1])]
            coeff = central[B]*(cl[B] == cl[C])
            raw = 0
            for v in rows:
                raw += prod(1+6*q*(mul[b[x]][v[1-x]] == mul[v[x]][c[x]]) for x in range(2))
            assert Q(raw, 49*q*q) == 1+Q(6, 7)**2*(coeff-1)
            checks += 1
    # S3 complete three-column torus, both bridges enumerated for every pair of walls.
    assert q == 6 and len(set(cl)) == 3
    words = list(product(range(q), repeat=3))
    walls = defaultdict(list)
    for b, v in product(words, repeat=2):
        c = tuple(mul[mul[inv[v[x]]][b[x]]][v[(x+1) % 3]] for x in range(3))
        assert mul[ordered(b)][v[0]] == mul[v[0]][ordered(c)]
        walls[b, c].append(v)
    slit = defaultdict(Counter)
    joint = Counter()
    count = 0
    for (b, c), paths in walls.items():
        B, C = ordered(b), ordered(c)
        assert cl[B] == cl[C] and len(paths) == central[B]
        complete = defaultdict(Counter)
        for v, w in product(paths, repeat=2):
            a = tuple(mul[x][inv[y]] for x, y in zip(v, w))
            j = cl[a[0]]
            assert all(cl[x] == j for x in a)
            assert mul[a[0]][B] == mul[B][a[0]]
            assert cl[mul[w[0]][inv[v[0]]]] == j
            joint[cl[B], j] += 1
            complete[j][v[1]] += 1
            slit[cl[B], j, b[:2], c[:2]][(v[0], v[2]), v[1]] += 1
            count += 1
        for row in complete.values():
            assert len(row) == central[B] and len(set(row.values())) == 1
    X = len(set(cl))
    assert count == X*q**6
    for i in set(cl):
        assert sum(joint[i, j] for j in set(cl)) == q**6
        assert sum(joint[j, i] for j in set(cl)) == q**6
    for table in slit.values():
        end = sorted({a for a, _ in table})
        assert len(end) == q and len(table) == q
        assert len(set(table.values())) == 1
        assert rank([[table[a, v] for v in range(q)] for a in end]) == q
    # Compute partition numbers by coefficient recursion and test the elementary bounds.
    parts = [1]+[0]*160
    for k in range(1, len(parts)):
        for i in range(k, len(parts)):
            parts[i] += parts[i-k]
    log_factorial = 0.
    for f in range(1, len(parts)):
        log_factorial += log(f)
        assert 1+f//2 <= parts[f] and log(parts[f]) <= 3*sqrt(f)
        assert log_factorial+1.e-14 >= (f/2)*log(f/2)
    print("NS34–37  ", checks, "positive group sums,", count, "S3 bridge pairs,",
          len(slit), "rank-six local tables, 160 partitions")


def subgroup_bound():
    # Twice each quaternion coordinate is stored in Z[phi], phi^2 = phi+1.
    def mul(a, b):
        x, y = a
        u, v = b
        return (x*u+y*v, x*v+y*u+y*v)

    def coord(terms):
        x = sum(k*a for k, (a, _) in terms)
        y = sum(k*b for k, (_, b) in terms)
        assert x % 2 == y % 2 == 0
        return x//2, y//2

    def quaternion(x, y):
        a, b, c, d = x
        u, v, w, t = y
        return (coord([(1, mul(a, u)), (-1, mul(b, v)), (-1, mul(c, w)), (-1, mul(d, t))]),
                coord([(1, mul(a, v)), (1, mul(b, u)), (1, mul(c, t)), (-1, mul(d, w))]),
                coord([(1, mul(a, w)), (-1, mul(b, t)), (1, mul(c, u)), (1, mul(d, v))]),
                coord([(1, mul(a, t)), (1, mul(b, w)), (-1, mul(c, v)), (1, mul(d, u))]))

    zero = (0, 0)
    elements = set()
    for a in (-2, 2):
        elements.update(permutations([(a, 0), zero, zero, zero]))
    for signs in product((-1, 1), repeat=4):
        elements.add(tuple((a, 0) for a in signs))
    for a, b, c in product((-1, 1), repeat=3):
        row = (zero, (a, 0), (0, b), (-c, c))
        for order in permutations(range(4)):
            inversions = sum(order[i] > order[j] for i, j in combinations(range(4), 2))
            if inversions % 2 == 0:
                elements.add(tuple(row[i] for i in order))
    assert len(elements) == 120
    ident = ((2, 0), zero, zero, zero)
    def conj(x):
        return (x[0],)+tuple((-u, -v) for u, v in x[1:])
    assert all(quaternion(x, conj(x)) == ident for x in elements)
    table = {(x, y): quaternion(x, y) for x in elements for y in elements}
    assert set(table.values()) == elements
    classes = {frozenset(table[table[x, y], conj(x)] for x in elements) for y in elements}
    sizes = sorted(len(c) for c in classes)
    assert sum(sizes) == len(elements) and Q(len(elements), len(classes)) == Q(40, 3)
    assert sum(v == table[y, x] for (x, y), v in table.items()) == 120*len(classes)
    for b in (1, 2, 4, 8, 16, 32, 64):
        cnt = sum(n > b for n in sizes)
        assert cnt*b <= 120
    for _ in range(100):
        weights = [RNG.randint(1, 35) for _ in sizes]
        c = sum(w*w for w in weights)
        assert sum(x*sqrt(y) for x, y in zip(weights, sizes))**2 <= 120*c+1.e-8
        for b in (1, 2, 4, 8, 16, 32, 64):
            weight = sum(x for x, y in zip(weights, sizes) if y > b)
            assert weight**2*b <= 120*c
    for triple in [(2, 2, m) for m in range(2, 155)]+[(2, 3, j) for j in (3, 4, 5)]:
        n = 2/(sum(Q(1, v) for v in triple)-1)
        assert n.denominator == 1
        k = 1+sum(Q(v-1, 2) for v in triple)
        assert n/k <= Q(40, 3)
    print("NS38–40   14400 exact quaternion products, class sizes", sizes, "ratio 40/3")


def public_after_both():
    atoms = 0
    for seed in range(20):
        prior = normalize([RNG.randrange(1, 10) for _ in range(8)])
        kernel = {(a, d): normalize([RNG.randrange(1, 8), RNG.randrange(1, 8)])
                  for a, d in product(range(2), repeat=2)}
        table = {}
        for i, d, a, v in product(range(2), repeat=4):
            cond = normalize([RNG.randrange(1, 12) for _ in range(4)])
            for j, g in product(range(2), repeat=2):
                table[i, d, a, v, j, g] = prior[4*i+2*d+a]*kernel[a, d][v]*cond[2*j+g]
        assert sum(table.values()) == 1
        marginals = {}

        def mass(k, idx):
            if idx not in marginals:
                values = Counter()
                for t, weight in table.items():
                    values[tuple(t[i] for i in idx)] += weight
                marginals[idx] = values
            return marginals[idx][tuple(k[i] for i in idx)]

        for atom in table:
            def p(i, *given):
                return mass(atom, given+(i,))/mass(atom, given)
            i, d, a, v, j, g = range(6)
            K = p(v, a, d)
            assert K == p(v, a, d, i)
            Z = K/p(v, d, i)
            T = p(v, i, d, g)/p(v, i, d)
            L = p(j, i)/p(j)
            LG = p(j, i, g)/p(j, g)
            P0 = p(g, i)/p(g)
            P1 = p(g, i, j)/p(g, j)
            P2 = p(g, i, d)/p(g, i)
            M = p(g, i, d, v)/p(g)
            assert L == LG*P0/P1 and T == M/P0/P2
            assert M <= 1/p(g)
            for given in ((d,), (i, d)):
                ZG = p(v, a, g, *given)/p(v, g, *given)
                assert ZG/Z*T == (p(v, a, g, *given)/K)*(p(v, i, d, g)/p(v, g, *given))
            for b in (2, 3, 4, 5, 8):
                assert T**b*L**(b-1)*P0*P1**(b-1)*P2**b == M**b*LG**(b-1)
            atoms += 1
    print("NS41–44  ", atoms, "joint public atoms, both conditional bases, five exponents")


def physical():
    for j, aspect in product(range(3, 15), (1, 4, 64)):
        n, N = 2**j, aspect*2**j
        energy = 2*n*asinh(sin(pi/N))
        mass = 4*sin(pi/N)**2
        fraction = (2/mass)/sum((1+cos(pi*k/2))/(mass+4*sin(pi*k/n)**2) for k in range(n))
        if aspect == 1:
            assert energy < 2*pi and fraction <= 2/3
        if aspect == 64:
            assert energy < .1 and fraction > .99
        if n >= 64:
            assert 4*sin(pi/n)**2 < 1/log(n)
    v, w = 1/tanh(pi/32), 1/tanh(3*pi/32)
    r = 4*v*w/(v+w)**2
    assert 0 < r**3 < r < 1 and Q(4, 3)**3 == Q(64, 27)
    assert 4*pi < 32 and 2-40*Q(1, 20) == 0
    assert abs(8*sin(pi/4)**2-4) < 1.e-12 and 0 < tanh(1)**100 < 1.e-10
    for p, q, u, v in product(range(1, 6), repeat=4):
        assert (p*u+q*v)*(p*u**3+q*v**3)-(p*u*u+q*v*v)**2 == p*q*u*v*(u-v)**2
    print("Physical  36 Maxwell shapes, compact U(1), 625 conformal pairs, Ising and UV")


def audit():
    text = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NS(\d+)\}", text)
    assert list(map(int, tags)) == list(range(1, 45))
    links = re.findall(r"\]\(([^)]+)\)", text)
    assert all((HERE/p).is_file() for p in links)
    assert text.count(r"\[") == text.count(r"\]") == len(tags)
    assert text.count(r"\(") == text.count(r"\)")
    source = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert names == re.findall(r"^#print axioms (\w+)", source, re.M)
    assert len(names) == len(set(names)) >= 110
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque)\b", source)
    print("Audit    ", len(tags), "equations,", len(links), "links,", len(names), "Lean lemmas")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    process = subprocess.run(["elan", "run", tc, "lean", "-j1", "-DwarningAsError=true", "Audit.lean"],
                             cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if process.returncode:
        print(process.stdout)
    process.check_returncode()
    deps = re.findall(r"'Slit194\.(\w+)' depends on axioms: \[([^\]]+)\]", process.stdout)
    deps.extend((n, "") for n in re.findall(r"'Slit194\.(\w+)' does not depend on any axioms", process.stdout))
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in deps) and "warning:" not in process.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = audit()
    wall_transfer()
    grids()
    gaussian()
    incidence()
    signed_ranks()
    public()
    plaquette()
    flat_pairs()
    positive_example()
    symmetric_groups()
    subgroup_bound()
    public_after_both()
    physical()
    if args.lean:
        lean(names)
