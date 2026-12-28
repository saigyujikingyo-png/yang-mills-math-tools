"""Exact small checks for SHU. No downloads or statistical estimates."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    path = here / 'Audit.lean'
    source = path.read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe)\b', source)
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Shutter251\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shutter251\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 37
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', source, flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def wilson_faces():
    # Q8 inside SU(2), used for exact evaluation on particular fields only.
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))

    def mul(a, b):
        return (1 if a*b > 0 else -1)*table[abs(a)-1][abs(b)-1]

    def inv(a):
        return a if abs(a) == 1 else -a

    shape = (6, 10, 2, 2)
    dirs = range(4)
    pts = list(product(*map(range, shape)))
    links = list(product(pts, dirs))

    def shift(u, i, sign=1):
        a = list(u)
        a[i] = (a[i]+sign) % shape[i]
        return tuple(a)

    def reflect(u, i):
        a = list(u)
        a[i] = -a[i] % shape[i]
        return tuple(a)

    field, seed = {}, 137
    for edge in links:
        seed = (1664525*seed+1013904223) % (1 << 32)
        field[edge] = (1, 2, 3, 4, -1, -2, -3, -4)[seed >> 29]

    def action(g, u, i, j):
        a = mul(g[u, i], g[shift(u, i), j])
        b = mul(g[u, j], g[shift(u, j), i])
        v = mul(a, inv(b))
        return 1-(v if abs(v) == 1 else 0)

    def regions(u, i, j, d, cuts):
        x = u[d]
        right = next(k for k in range(len(cuts)-1) if cuts[k] <= x < cuts[k+1])
        if x == cuts[right] and d not in (i, j):
            return (right, (right-1) % (len(cuts)-1))
        return (right,)

    def split(g):
        pieces, total = Counter(), 0
        for u in pts:
            for i, j in combinations(dirs, 2):
                e = action(g, u, i, j)
                total += e
                ts = regions(u, i, j, 0, (0, 2, 3, 4, 6))
                xs = regions(u, i, j, 1, (0, 2, 4, 6, 8, 10))
                for t, x in product(ts, xs):
                    pieces[t, x] += (4//(len(ts)*len(xs)))*e
        assert sum(pieces.values()) == 4*total
        return pieces

    base = split(field)
    for axis in (0, 1):
        reflected = {}
        for u, d in links:
            v = reflect(u, axis)
            reflected[u, d] = inv(field[shift(v, d, -1), d]) if d == axis else field[v, d]
        pieces = split(reflected)
        for t, x in base:
            assert pieces[t, x] == base[(3-t, x) if axis == 0 else (t, 4-x)]
    # Vary one longitudinal edge inside each seam and recombine. No boundary key moves.
    changes = {}
    for x, a in product((1, 3), range(8)):
        g = dict(field)
        g[(1, 2*x+1, 1, 0), 1] = (1, 2, 3, 4, -1, -2, -3, -4)[a]
        pieces = split(g)
        assert all(pieces[key] == base[key] for key in base if key != (0, x))
        changes[x, a] = pieces[0, x]-base[0, x]
    for a, b in product(range(8), repeat=2):
        g = dict(field)
        for x, y in ((1, a), (3, b)):
            g[(1, 2*x+1, 1, 0), 1] = (1, 2, 3, 4, -1, -2, -3, -4)[y]
        assert sum(split(g).values()) == sum(base.values())+changes[1, a]+changes[3, b]
    print('Wilson Q8 faces, two axes and paired changes', 6*len(pts), 2, 64)


def rows(n):
    return list(product(range(2), repeat=n))


def horizontal(x):
    return sum(a == b for a, b in zip(x, x[1:]+x[:1]))


def vertical(x, y):
    return sum(a == b for a, b in zip(x, y))


def transport():
    # Costs in base 2. For the signed two-dimensional test use row unit vectors
    # and columns (1,1), (1,-2). Column normalizations drop out of the gap.
    count = 0
    for logs, shift in product(product(range(-1, 2), repeat=4), (0, 1)):
        c = [x-shift*(i == 3) for i, x in enumerate(logs)]
        delta = c[0]+c[3]-c[1]-c[2]
        bad = (0, 3) if delta >= 0 else (1, 2)
        choices = []
        for h, k, l in product(range(7), repeat=3):
            d = (h, k, l, delta-h+k+l)
            if not (0 <= d[3] <= 6):
                continue
            costs = [x-y for x, y in zip(c, d)]
            assert costs[0]+costs[3] == costs[1]+costs[2]
            choices.append(tuple(4**(6-y) for y in d))
        for weights in ((1, 2, 3, 4), (5, 7, 4, 3), (1, 1, 1, 1)):
            best = max(sum(p*f for p, f in zip(weights, q)) for q in choices)
            loc = min(bad, key=weights.__getitem__)
            d = [abs(delta)*int(i == loc) for i in range(4)]
            q = [w*4**(6-y) for w, y in zip(weights, d)]
            assert sum(q) == best
            # Exact tilt densities. The entropy equality reduces to a linear transport cost.
            for i in range(4):
                assert F(q[i], weights[i])*4**d[i] == 4**6
            a, b, g, h = q
            corners = [(a+t, b-t, g-t, h+t) for t in (-min(a, h), min(b, g))]
            gap = sum(z*x for z, x in zip(q, c))-min(sum(z*x for z, x in zip(r, c)) for r in corners)
            assert gap == sum(z*x for z, x in zip(q, d))
            count += 1
    print('Entropy tilt and same-marginal costs', count)


def transfer(x, y):
    return 2**(horizontal(x)+horizontal(y)+2*vertical(x, y))


def two_seams():
    # Two-step strip of a positive spin model. The gap in U is at 0 and in V at 4.
    states = rows(8)
    walls = rows(2)
    trials = unbounded = signed = 0
    for k in (9, 27, 49, 133):
        u0, v0 = states[k], states[(43*k+13) % 256]

        def uv(i, j):
            return (i,)+u0[1:], v0[:4]+(j,)+v0[5:]

        def piece(u, v, path, z, seam=False, seed=None):
            def hor(q):
                i, m, j = path
                return int(q[i] == q[m])+int(q[m] == q[j])

            def single(bit):
                x = (z[0], bit, z[1])
                h = sum(a == b for a, b in zip(x, x[1:]))
                for i in (range(3) if seam else (1,)):
                    h += int(x[i] == u[path[i]])+int(x[i] == v[path[i]])
                return 2**(hor(u)+hor(v)+2*h)

            if seed is None:
                return single(0)+single(1)
            if seed < 2:
                return 2*single(seed)
            return 2**(hor(u)+hor(v)+8)*(1, -2)[z[0]]*(-1, 2)[z[1]]

        A, B, K, D = {}, {}, {}, {}
        for i, j in walls:
            u, v = uv(i, j)
            for x in walls:
                A[i, x] = piece(u, v, (1, 0, 7), x)
                B[j, x] = piece(u, v, (3, 4, 5), x)
            D[i, j] = sum(transfer(u, z)*transfer(z, v) for z in states)
        paths = ((1, 2, 3), (7, 6, 5))
        for x, z in product(walls, repeat=2):
            K[x, z] = prod(piece(u0, v0, p, pair, True) for p, pair in zip(paths, zip(x, z)))
        for i, j in walls:
            assert D[i, j] == sum(A[i, x]*K[x, z]*B[j, z] for x, z in product(walls, repeat=2))
        avg = Counter()
        for seeds in walls+[(2, 1), (0, 2), (2, 2)]:
            R = {(x, z): prod(piece(u0, v0, p, pair, True, s)
                               for p, pair, s in zip(paths, zip(x, z), seeds))
                 for x, z in product(walls, repeat=2)}
            if 2 not in seeds:
                avg.update(R)
            assert all(R[x, z]*R[walls[0], walls[0]] == R[x, walls[0]]*R[walls[0], z]
                       for x, z in R)
            H = {(i, j): sum(A[i, x]*abs(R[x, z])*B[j, z] for x, z in R) for i, j in walls}
            signed += sum(v < 0 for v in R.values())
            unbounded += sum(abs(R[t]) > K[t] for t in R)
            entries = {}
            for (x, z), (w, y) in product(R, repeat=2):
                m, n = K[x, z], K[w, y]
                a, b = max(m, abs(R[x, z])), max(n, abs(R[w, y]))
                num = abs(R[x, y]*R[w, z])
                assert min(1, F(num, a*b)) <= min(1, F(num, m*n))
                assert F(abs(R[x, z]), a)**2 == min(1, F(R[x, z], m)**2)
                entries[x, z, w, y] = F(num, m*n)
            for (i, j), (ip, jp) in product(walls, repeat=2):
                total = sum(A[i, x]*K[x, z]*B[j, z]*A[ip, w]*K[w, y]*B[jp, y]*ratio
                            for (x, z, w, y), ratio in entries.items())
                assert total == H[i, jp]*H[ip, j]
                trials += 1
        assert all(avg[t] == 4*K[t] for t in K)
    assert signed > 0 and unbounded > 0
    print('Crossed sums, negative entries, excesses', trials, signed, unbounded)


def multiply(X, Y):
    cols = list(zip(*Y))
    return [[sum(a*b for a, b in zip(row, col)) for col in cols] for row in X]


def transpose(X):
    return list(zip(*X))


def dot(X, Y):
    return sum(a*b for row, col in zip(X, Y) for a, b in zip(row, col))


def rotated():
    # Time length 4, x length 6. The trial occupies just the first of two time steps.
    t, x = rows(6), rows(4)
    T = [[transfer(a, b) for b in t] for a in t]
    X = [[transfer(a, b) for b in x] for a in x]
    S = multiply(T, T)
    heat = dot(S, S)
    X3 = multiply(multiply(X, X), X)
    assert heat == dot(X3, X3)

    def r(a, b, c, d):
        return 1+2*a+3*b+5*c+7*d

    def step(u, v, j):
        return r(u[j], v[j], u[(j+1) % 6], v[(j+1) % 6])*r(
            u[-j % 6], v[-j % 6], u[5-j], v[5-j])

    L = [[[T[i][k]*step(u, v, j) for k, v in enumerate(t)] for i, u in enumerate(t)]
         for j in range(3)]
    P = [multiply(l, T) for l in L]
    hs2 = sum(transfer(a, b)**2*r(a[0], a[1], b[0], b[1])**2 for a, b in product(x, repeat=2))
    tr = sum(transfer(a, a) for a in x)
    tests = 0
    for j, k in permutations(range(3), 2):
        def term(a, b, step_no):
            for d, time, end in ((j, 0, 1), (k, 0, 3)):
                if step_no == d:
                    return r(a[time], a[end], b[time], b[end])
                if step_no == 5-d:
                    return r(b[time], b[end], a[time], a[end])
            return 1

        W = [[int(a == b) for b in x] for a in x]
        for ell in range(6):
            V = [[transfer(a, b)*term(a, b, ell) for b in x] for a in x]
            W = multiply(W, V)
        z = sum(W[i][i] for i in range(len(x)))
        assert z == dot(P[j], P[k]) <= hs2**2*tr**2
        # The same extra partial row is public in both tests. Integrate before taking a product.
        for i, v in product((9, 21, 58), (7, 42, 43)):
            H = [[sum(L[d][i][l]*T[l][v] for l, a in enumerate(t) if a[:2] == e)
                  for e in rows(2)] for d in (j, k)]
            assert [sum(h) for h in H] == [P[d][i][v] for d in (j, k)]
            q = (1, 2, 4, 5)
            for b in (1, P[j][i][v], P[k][i][v], 10**50):
                mass = sum(w for a, c, w in zip(*H, q) if min(a, c)*sum(q) >= w*b)
                assert (mass*b)**2 <= sum(q)**2*P[j][i][v]*P[k][i][v]
                tests += 1
    print('Padded time strip, rotated equalities, common-row bounds', heat, 6, tests)


def distinct():
    count = 0
    for m in (2, 4, 6):
        n, cap = m+1, 13
        raw = [[[9+(3*j+5*a+7*b) % 10 for b in range(2)] for a in range(2)] for j in range(n)]
        A = [[[min(cap, z) for z in row] for row in M] for M in raw]
        C = [[max(0, sum(M[a][b] for M in A)-(m-1)*cap) for b in range(2)] for a in range(2)]
        w = (1, 4)
        cyc = 0
        for state in rows(m):
            ind = {0: 1}
            lower = 1
            for j in range(m):
                a, b = state[j], state[(j+1) % m]
                if j % 2:
                    a, b = b, a
                lower *= C[a][b]
                nxt = Counter()
                for mask, mass in ind.items():
                    for i, M in enumerate(A):
                        if not mask & (1 << i):
                            nxt[mask | (1 << i)] += mass*M[a][b]
                ind = nxt
            assert lower <= sum(ind.values())
            cyc += lower*prod(w[i] for i in state)
            count += 1
        mu = sum(w[a]*w[b]*C[a][b] for a, b in rows(2))
        assert cyc*sum(w)**m >= mu**m
    # Exhaust a small Ramsey test for the row argument.
    pairs = list(combinations(range(6), 2))
    masks = [sum(1 << pairs.index(e) for e in combinations(v, 2))
             for v in combinations(range(6), 3)]
    for colors in range(1 << len(pairs)):
        assert any(colors & mask in (mask, 0) for mask in masks)
    print('Distinct choices and two-color tests', count, 1 << len(pairs))


def extract(A, B, C, w, mu, nu):
    # Probabilities w describe the actual endpoints. They need not be a product.
    us, vs = range(len(A)), range(len(C))
    xs, ys = range(len(mu)), range(len(nu))
    uv = list(product(us, vs))
    xy = list(product(xs, ys))
    P = {(x, y): mu[x]*nu[y] for x, y in xy}
    f = {(u, v): {(x, y): A[u][x]*B[x][y]*C[v][y] for x, y in xy} for u, v in uv}
    K = {i: sum(P[t]*f[i][t] for t in xy) for i in uv}
    W = {i: {t: f[i][t]/K[i] for t in xy} for i in uv}
    assert sum(w.values()) == 1 and sum(P.values()) == 1
    d = sum(w[i]*sum(P[t]*min(1, W[i][t]) for t in xy) for i in uv)
    assert 0 < d <= 1
    G = {i: {t for t in xy if d/4 <= W[i][t] <= 4/d} for i in uv}
    eta = d**6/15360
    assert sum(w[i]*sum(P[t] for t in G[i]) for i in uv) >= d/2
    m = {u: sum(w[u, v] for v in vs) for u in us}
    success = ordered = evaluations = 0
    for pivot in uv:
        i, j = pivot
        a = {(u, x): A[u][x]/A[i][x] for u in us for x in xs}
        c = {(v, y): C[v][y]/C[j][y] for v in vs for y in ys}
        for anchor in xy:
            x0, y0 = anchor
            h = {(u, y): sum(P[x, y]/nu[y] for x in xs if (x, y) in G[pivot]
                              and a[u, x] >= a[u, x0]) for u in us for y in ys}
            H = {(u, v): sum(h[u, y]*nu[y] for y in ys if c[v, y] >= c[v, y0]) for u, v in uv}
            pr = w[pivot]*P[anchor]
            for pair in uv:
                if anchor in G[pair] & G[pivot]:
                    ordered += pr*w[pair]*H[pair]
            for uref in us:
                near = {u: sum((h[u, y]-h[uref, y])**2*nu[y] for y in ys) <= eta**2 for u in us}
                R = {}
                for u, v in uv:
                    R[u, v] = (d*eta/4*K[pivot]*a[u, x0]*c[v, y0]
                               if near[u] and H[uref, v] >= 2*eta else 0)
                    assert 0 <= R[u, v] <= K[u, v]
                    if (anchor in G[u, v] & G[pivot] and H[u, v] >= 3*eta and near[u]):
                        assert R[u, v] >= eta*d**3/64*K[u, v]
                        success += pr*m[uref]*w[u, v]
                    evaluations += 1
                for (u, v), (uu, vv) in product(uv, repeat=2):
                    assert R[u, v]*R[uu, vv] == R[u, vv]*R[uu, v]
    assert ordered >= 6*eta
    # In a finite table singleton classes already give a cover with <= |U| cells.
    assert success >= 9*eta**2/len(us)
    return evaluations, d


def masked():
    L = (((4, 1), (3, 7)), ((5, 3), (1, 9)))
    R = (((10, 1), (2, 2)), ((6, 4), (3, 7)))
    dl, dr = (3, 4), (4, 3)
    xi = (2, 1)
    keys = list(product(range(2), repeat=2))
    S = range(2)

    def leg(key, u, x, z):
        i, j = key
        return L[i][u][x]*R[j][x][z]

    def complete(key, u, z):
        return sum(leg(key, u, x, z) for x in S)

    def bare(u, x, z):
        return sum(leg(key, u, x, z) for key in keys)

    def mass(t):
        return sum(xi[v]*bare(v, y, t) for v, y in keys)

    den = sum(mass(t)**2 for t in S)
    q = [F(dl[x]*dr[x], sum(dl[u]*dr[u] for u in S)) for x in S]
    C = F(sum(xi[u]*dl[u]*dl[x]*dr[x]*dr[z]*mass(z) for u, x, z in rows(3)), den)
    one = reduced = two = 0
    for key, (u, z) in product(keys, keys):
        f = [leg(key, u, x, z) for x in S]
        g = [bare(u, x, z) for x in S]
        assert all(g[x] <= dl[u]*dl[x]*dr[x]*dr[z] for x in S)
        for x in S:
            one += F(xi[u]*mass(z), den)*min(f[x], sum(f)*q[x])
            reduced += F(xi[u]*mass(z), den)*min(f[x], F(sum(f)*g[x], sum(g)))
    assert reduced**2 <= C*one
    cnt, mixture = 0, 0
    for key, key2 in product(keys, repeat=2):
        i, j = key
        k, l = key2
        A = [[L[i][u][x]/q[x] for x in S] for u in S]
        B = multiply(R[j], transpose(R[l]))
        E = [[L[k][v][y]/q[y] for y in S] for v in S]
        weight = {}
        for u, v in keys:
            d = sum(complete(key, u, z)*complete(key2, v, z) for z in S)
            weight[u, v] = xi[u]*xi[v]*d
            for x, y in keys:
                joint = sum(leg(key, u, x, z)*leg(key2, v, y, z) for z in S)
                two += F(xi[u]*xi[v], den)*min(joint, d*q[x]*q[y])
        total = sum(weight.values())
        w = {i: F(weight[i], total) for i in keys}
        n, d = extract(A, B, E, w, q, q)
        cnt += n
        mixture += F(total, den)*d
    assert mixture == two and two >= one**2
    # A nonsymmetric three-state test with more concentrated middle weights.
    p, q = [F(1, 7), F(2, 7), F(4, 7)], [F(3, 10), F(1, 10), F(6, 10)]
    M = [[F((i+1)*(j+1)+100*int(i == j)) for i in range(3)] for j in range(3)]
    N = [[F((i+1)*(j+1)+500*int(i == (j+1) % 3)) for i in range(3)] for j in range(3)]
    w = {(u, v): (F(5, 21) if u == v else F(1, 21)) for u, v in product(range(3), repeat=2)}
    n, _ = extract(M, N, N, w, p, q)
    print('One-cut, masked, doubled overlaps, lower-kernel entries', one, reduced, two, n+cnt)


def ordered():
    points = list(product(range(3), repeat=2))
    count = 0
    for sx, sy in product(((1, 1, 1), (2, 1, 5), (1, 19, 3)), repeat=2):
        weights = {(i, j): sx[i]*sy[j] for i, j in points}
        n = sum(weights.values())
        for mask in range(1 << len(points)):
            G = [pt for k, pt in enumerate(points) if mask & (1 << k)]
            z = sum(weights[t] for t in G)
            t = sum(weights[x]*weights[y] for x, y in product(G, repeat=2)
                    if x[0] <= y[0] and x[1] <= y[1])
            assert z**3 <= 40*t*n
            count += 1
    print('Ordered intersections', count)


def heat():
    # Four real Walsh modes. Truncating positive eigenvalues can give a negative entry.
    signs = [[1, (-1)**a, (-1)**b, (-1)**(a+b)] for a, b in rows(2)]
    ok = neg = 0
    for rate in (F(1, 3), F(3, 4), F(9, 10)):
        lam = (1, rate, rate, rate**2)
        diag = sum(lam)
        modes = range(4)
        S = [[sum(a*b*l for a, b, l in zip(x, y, lam)) for y in signs] for x in signs]
        assert all(x > 0 for row in S for x in row)
        H = [[z/4 for z in row] for row in multiply(S, S)]
        z4 = dot(H, H)/16
        for eps in (F(1, 100), F(1, 8), F(7, 8)):
            E = [j for j in modes if lam[j] >= eps]
            assert len(E)*eps <= diag
            err = 0
            for u, v in product(modes, repeat=2):
                tr = sum(signs[u][j]*signs[v][j]*lam[j]**2 for j in E)
                neg += tr < 0
                assert abs(H[u][v]-tr) <= eps*diag
                step = eps*diag/len(E)
                appr = sum(((signs[u][j]*lam[j]**2)//step)*step*signs[v][j] for j in E)
                assert abs(appr-tr) <= eps*diag
                lo = max(0, appr-2*eps*diag)
                assert 0 <= lo <= H[u][v] <= lo+4*eps*diag
                err += (H[u][v]-lo)*H[u][v]/16
                ok += 1
            assert err/z4 <= 4*eps*diag/z4
    assert neg
    print('Positive heat tests and negative truncations', ok, neg)


def cube():
    sizes = (2, 4, 8, 16, 32, 64, 128)
    for n in sizes:
        a = 1-F(1, n)
        mse = ov = sq = fourth = 0
        for k in range(n+1):
            prob, t = F(comb(n, k), 2**n), 1-F(2*k, n)
            pieces = ((F(n-k, 2*n), (1+a)**2), (F(n-k, 2*n), (1-a)**2), (F(k, n), 1-a*a))
            K = sum(p*f for p, f in pieces)
            assert K == 1+a*a*t and K >= F(1, n)
            fourth += prob*t**4
            mse += prob*(1-K)**2/K
            ov += prob*sum(p*min(f, K) for p, f in pieces)
            sq += prob*sum(p*f*f/K for p, f in pieces)
        assert fourth == F(3*n-2, n**3) and mse <= F(50, n)
        assert ov >= F(1, 4) and sq <= 4
    pts = rows(3)
    for x, y in product(pts, repeat=2):
        def ker(x, y):
            return 1+F(4, 9)*(F(2*vertical(x, y), 3)-1)
        assert sum(ker(x, u)*ker(u, y) for u in pts)/8 == 1+F(16, 243)*(F(2*vertical(x, y), 3)-1)
    print('Cube sizes and doubled endpoint tests', sizes, len(pts)**2)


def angles():
    t = (F(0), F(1, 3), F(1, 2), F(1))
    pts = [(1, x, y) for x, y in product(t, repeat=2)] + [
        (-w, -z, 1) for z, w in product(t, repeat=2)]
    eps = F(1, 12)

    def lift(v):
        a, b, c = v
        return (a*a, b*b, c*c, a*b, b*c, c*a, eps**2)

    for u, v in product(pts, repeat=2):
        q = sum(a*b for a, b in zip(u, v))
        w = (1, 1, 1, 2, 2, 2, 1)
        assert q*q+eps**4 == sum(s*a*b for s, a, b in zip(w, lift(u), lift(v)))
    print('Rank-seven squared inner products', len(pts)**2)


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']) or not __debug__:
        raise SystemExit('python3 -IB check.py [--lean]')
    wilson_faces()
    transport()
    two_seams()
    rotated()
    distinct()
    masked()
    ordered()
    heat()
    cube()
    angles()
    if sys.argv[1:]:
        lean()
