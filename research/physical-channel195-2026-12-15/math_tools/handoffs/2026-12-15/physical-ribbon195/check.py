"""DRB. Deterministic, offline finite checks. No external state or samples."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import acosh, asinh, atanh, ceil, comb, cosh, exp, factorial, log, pi, sin, sqrt, tanh
from pathlib import Path
import argparse
import os
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def docs():
    s = (HERE / 'README.md').read_text()
    assert re.findall(r'\\tag\{DRB(\w+)\}', s) == [str(k)+a for k in range(1, 48) for a in (("", "a", "b", "c") if k == 32 else ("",))]
    assert not re.search(r'[\x00-\x09\x0b-\x1f]|(?<!\\)\\$', s, re.M)
    for op, cl in [(r'\(', r'\)'), (r'\[', r'\]')]:
        assert s.count(op) == s.count(cl)
        for b in re.findall(re.escape(op)+'(.*?)'+re.escape(cl), s, re.S):
            assert b.count('{') == b.count('}'), b
            assert b.count(r'\begin{') == b.count(r'\end{'), b
    for env in set(re.findall(r'\\begin\{(\w+)\}', s)):
        assert s.count(r'\begin{'+env+'}') == s.count(r'\end{'+env+'}')
    links = re.findall(r'\]\(([^ #)]+)\)', s)
    for link in links:
        assert not link.startswith('/') and (HERE/link).is_file(), link
    assert s.count('~~~') % 2 == 0
    print('Text        50 DRB formulas, %d relative links' % len(links))


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    ver = (core / 'lean-toolchain').read_text().strip()
    assert ver == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert libs
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) == 95
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    p = subprocess.run(['elan', 'run', ver, 'lean', '-j1', '-DwarningAsError=true',
                        str(path)], cwd=HERE, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    ans = re.findall(r"'Ribbon195\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    ans.extend((n, '') for n in re.findall(
        r"'Ribbon195\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(n for n, _ in ans) == sorted(names)
    for n, used in ans:
        assert not used or set(used.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, n
    print('Lean        %d theorems, Lean 4.32.0, one thread, standard axioms only' % len(names))


def ids(k):
    while k:
        bit = k & -k
        yield bit.bit_length() - 1
        k ^= bit


def mask(items):
    out = 0
    for i in items:
        out |= 1 << i
    return out


def add(img, cols):
    out = 0
    for i in ids(img):
        out ^= cols[i]
    return out


def basis(cols):
    # Binary Gaussian elimination with preimage witnesses.
    out = {}
    for j, z in enumerate(cols):
        w = 1 << j
        while z:
            k = z.bit_length()-1
            if k not in out:
                out[k] = z, w
                break
            a, b = out[k]
            z, w = z ^ a, w ^ b
    return out


def find(z, row):
    w = 0
    while z:
        k = z.bit_length()-1
        if k not in row:
            return None
        a, b = row[k]
        z, w = z ^ a, w ^ b
    return w


def cell_ring(X, T, B, N):
    # Closed square cells in a rectangular annulus, crossed with two cycles.
    cells = [set() for _ in range(5)]
    for x, t in product(range(X), range(T)):
        if B <= x < X-B and B <= t < T-B:
            continue
        for p, q in product(range(3), repeat=2):
            d0 = tuple(i for i, a in enumerate((p, q)) if a == 2)
            for y, z in product(range(N), repeat=2):
                v = (x+int(p == 1), t+int(q == 1), y, z)
                for d1 in ((), (2,), (3,), (2, 3)):
                    ds = d0+d1
                    cells[len(ds)].add((v, ds))
    cells = [sorted(layer) for layer in cells]
    maps = []
    for lo, hi in zip(cells, cells[1:]):
        cols = [0]*len(lo)
        loc = {a: k for k, a in enumerate(lo)}
        for j, (v, ds) in enumerate(hi):
            for b in ds:
                s = tuple(i for i in ds if i != b)
                u = list(v)
                u[b] += 1
                if b >= 2:
                    u[b] %= N
                for w in (v, tuple(u)):
                    cols[loc[w, s]] ^= 1 << j
        maps.append(cols)
    return cells, maps


def ring_test():
    count = Counter()
    for X, T, B, N in ((10, 8, 2, 2), (11, 9, 2, 3), (13, 10, 3, 2)):
        cells, maps = cell_ring(X, T, B, N)
        ranks = [0]+[len(basis(z)) for z in maps]+[0]
        assert [len(a)-r-s for a, r, s in zip(cells, ranks, ranks[1:])] == [1, 3, 3, 1, 0]
        for a, b in zip(maps, maps[1:]):
            assert not any(add(z, b) for z in a)
        V, E, P = cells[:3]
        dv, de, df = maps[:3]
        anchored = basis([0]+dv[1:])
        assert len(anchored) == len(V)-1

        def wall(a, b):
            def included(v, ds):
                x, t = v[:2]
                xmax, tmax = x + (0 in ds), t + (1 in ds)
                return (b <= x <= xmax <= X-b and b <= t <= tmax <= T-b and
                        ((0 not in ds and x in (b, X-b)) or
                         (1 not in ds and t in (b, T-b))))
            return mask(i for i, (v, ds) in enumerate(a) if included(v, ds))

        ei, eo = wall(E, B), wall(E, 0)
        pi_, po = wall(P, B), wall(P, 0)
        assert not ei & eo and not pi_ & po

        def edge(test):
            return mask(i for i, (v, d) in enumerate(E) if test(v, d[0]))

        seam = [edge(lambda v, d: d == 1 and v[0] >= X-B and v[1] == T//2)]
        seam += [edge(lambda v, d: d == h and v[h] == 0) for h in (2, 3)]
        per = [ei & edge(lambda v, d: d < 2 and v[2:] == (0, 0))]
        per += [edge(lambda v, d: d == h and v[0] == v[1] == B and v[5-h] == 0) for h in (2, 3)]

        def phase(h, loops=per):
            return sum(((z & h).bit_count() & 1) << i for i, z in enumerate(loops))

        for j, s in enumerate(seam):
            assert add(s, de) == 0 and phase(s) == 1 << j
            assert find(s, anchored) is None
        assert all(phase(x) == 0 for x in dv)
        upper = edge(lambda v, d: v[1] >= T//2)
        top = [s & upper for s in seam[1:]]
        base = mask(i for i in range(len(E)) if (i*11+7) % 37 < 3)
        near = edge(lambda v, d: B < v[0] and v[0]+(d == 0) < X-B)
        middle = mask(i for i, (v, ds) in enumerate(P)
                      if B < v[0] and v[0]+(0 in ds) < X-B)
        assert not (seam[0] & near)
        for j in top:
            assert add(j, de) and not add(j, de) & middle
        loops = [[edge(lambda v, d: d == h and v[0] == B+1 and v[1] == t and v[5-h] == 0)
                  for h in (2, 3)] for t in (B, T-B)]

        # Same lower strip periods, all four relative classes and both loop bits.
        for cls, z, c in product(range(4), range(4), range(2)):
            glob = add(z, seam[1:])
            relative = add(cls, top)
            noise = add(mask(j for j in range(len(V)) if (j*13+cls+z) % 59 < 3), dv)
            star = base ^ glob ^ relative ^ noise
            assert not add(star ^ base, de) & middle
            assert phase(star ^ base, loops[0]) == z
            assert phase(star ^ base, loops[1]) == (z ^ cls)
            sig = star ^ glob ^ (c*seam[0]) ^ noise
            assert add(sig ^ star, de) == 0 and phase(sig ^ star) == (c+2*z)
            assert not (sig ^ relative ^ base) & near
            count['class'] += 1
        # Recompute grounded primitive in a short x slab; never reuse the
        # generating edge as an explicit witness.
        @lru_cache(None)
        def local_basis(x, inner):
            avoid = ei if inner else eo
            return basis([z if not ((avoid >> j) & 1)
                          and x-2 <= E[j][0][0] <= x+2 else 0 for j, z in enumerate(de)])

        rng = np.random.default_rng(X*31+N)
        candidates = list(ids(ei))+list(ids(eo))
        candidates += [i for i in range(len(E)) if not (ei | eo) >> i & 1]
        for j in candidates[::max(1, len(E)//200)]:
            H = de[j]
            touch = bool(H & pi_)
            assert not (touch and (H & po))
            assert add(H, df) == 0
            t = find(H, local_basis(E[j][0][0], not touch))
            assert t is not None and not t & (eo if touch else ei)
            assert add(t, de) == H
            if touch:
                count['touch'] += 1
            else:
                count['clear'] += 1
            for k in range(8):
                phi = mask(map(int, rng.integers(1, len(V), 13)))
                sig = base ^ add(k, seam)
                s = sig ^ t ^ add(phi, dv)
                assert add(s ^ base, de) == H
                assert phase(s ^ base ^ t) == k
                assert find(s ^ t ^ sig, anchored) == phi
                assert (s ^ add(phi, dv)) == sig ^ t
                count['wrong_raw'] += int(phase(s ^ base) != k)
                count['roundtrip'] += 1
        assert count['wrong_raw'] > 0
    print('DRB10–14   3 cellular rings, classes, local fills, gauge inversions', dict(count))


def exact_open():
    # A planar 6 x 5 square-cell test with an interior 2 x 1 hole.
    # Enumerate all shell syndromes with zero, one or two isolated faces.
    # Brute-force all interior edge signs in two gauges and compare the same
    # integral in plaquette coordinates. Wilson sign weights at beta=log(2).
    X, T = 6, 5
    pl = list(product(range(X), range(T)))
    inner = {(2, 2), (3, 2)}
    ann = [j for j in pl if j not in inner]
    edges = [(x, t, d) for d in range(2) for x in range(X+(d == 1))
             for t in range(T+(d == 0))]
    idx = {a: k for k, a in enumerate(edges)}

    def boundary(x, t):
        return mask(idx[e] for e in ((x, t, 0), (x, t+1, 0), (x, t, 1), (x+1, t, 1)))

    rims = [boundary(*a) for a in pl]
    core = mask(i for i, a in enumerate(pl) if a in inner)
    ring = ((1 << len(pl))-1) ^ core
    ein = rims[pl.index((2, 2))] ^ rims[pl.index((3, 2))]
    shell = 0
    for i in ids(ring):
        shell |= rims[i]
    private = mask(range(len(edges))) ^ shell
    assert private.bit_count() == 1
    eout = 0
    for p in rims:
        eout ^= p
    faces = [mask(i for i, b in enumerate(rims) if b >> j & 1) for j in range(len(edges))]
    h = {}
    for i in ids(ring):
        x, _ = pl[i]
        banned = eout if rims[i] & ein else ein
        a = find(1 << i, basis([z & ring if (shell >> j & 1) and not banned >> j & 1
                                and abs(edges[j][0]-x) <= 2 else 0 for j, z in enumerate(faces)]))
        assert a is not None and not a & banned
        h[i] = a
    seam = mask(i for i, (x, t, d) in enumerate(edges) if x >= 4 and t == 2 and d == 1)
    assert not add(seam, faces) & ring and (seam & ein).bit_count() == 1
    gauge = mask(i for i, (x, t, d) in enumerate(edges)
                 if (x, t) == (2, 2) or (x+(d == 0), t+(d == 1)) == (2, 2))
    assert add(gauge, faces) == 0
    num = 0
    for k in range(3):
        for S in combinations(ids(ring), k):
            if k == 2 and rims[S[0]] & rims[S[1]]:
                continue
            H, theta = mask(S), 0
            for j in S:
                theta ^= h[j]
            for c, twist in product(range(2), range(2)):
                # twist is a signed fixed representative on one interior face.
                alpha = twist*(1 << min(ids(core)))
                predicted = c ^ ((ein & theta).bit_count() & 1)
                brute, canonical = Counter(), Counter()
                for f in (0, 1 << min(ids(core)), 1 << max(ids(core)), core):
                    if f.bit_count() & 1 == predicted:
                        z = f ^ H
                        brute[z] = 4**(len(pl)-(z ^ alpha).bit_count())
                for g, v in product((0, gauge), (0, private)):
                    e = c*seam ^ theta ^ v ^ g
                    z = add(e, faces)
                    assert z & ring == H and ((e ^ theta) & ein).bit_count() & 1 == c
                    canonical[z] += 4**(len(pl)-(z ^ alpha).bit_count())
                assert canonical == Counter({z: 2*w for z, w in brute.items()})
                num += 1
    print('DRB14      %d exact restricted planar Wilson sign integrals in two gauges' % num)


def lex_test():
    # The local exchange lemma on a small binary code with equal-cost ties.
    cases = 0
    code = [3 << (2*k) for k in range(6)]
    words = [add(k, code) for k in range(64)]
    for alpha in range(1 << 8):
        choices = []
        for a in range(16):
            row = alpha ^ (a << 8)
            opt = min((row ^ x for x in words), key=lambda z: (z.bit_count(), z))
            choices.append((opt ^ row) & 255)
            for c in code:
                assert (opt.bit_count(), opt) <= ((opt ^ c).bit_count(), opt ^ c)
            cases += 1
        assert len(set(choices)) == 1
    print('DRB10      %d independently minimized binary rows including ties' % cases)


def columns_and_tables():
    # True posteriors have no reason to coincide with the uniform two-bit mixture.
    cases = 0
    for N in (3, 4):
        p = [F(i+1, N*(N+1)//2) for i in range(N)]
        for u in (3, 9, 24, 67):
            # Hidden bit is biased towards the correct identity row.
            K = [[[F(1+u*int(v == (a+c) % N), u+N) for v in range(N)]
                  for c in (0, 1)] for a in range(N)]
            prior = [[1-F(a+1, 7*N), F(a+1, 7*N)] for a in range(N)]
            P = [[sum(K[a][c][v]*prior[a][c] for c in (0, 1))
                  for v in range(N)] for a in range(N)]
            q = [sum(p[a]*P[a][v] for a in range(N)) for v in range(N)]
            for z in (F(11, 10), F(7, 5), F(17, 10), F(2)):
                T = [{v for v in range(N) if P[a][v] > z*q[v]} for a in range(N)]
                loss = sum(p[a]*(1-sum(P[a][v] for v in T[a])) for a in range(N))
                for v in range(N):
                    assert z*sum(p[a] for a in range(N) if v in T[a]) <= 1
                best = [max(range(2), key=lambda c: sum(K[a][c][v] for v in T[a]))
                        for a in range(N)]
                assert sum(p[a]*(1-sum(K[a][best[a]][v] for v in T[a]))
                           for a in range(N)) <= loss
                for n in (2, 3, 4):
                    cost = F(0)
                    for rows in product(range(N), repeat=n):
                        prob = F(1)
                        for a in rows:
                            prob *= p[a]
                        for i, a in enumerate(rows):
                            ok = {v for v in T[a] if all(v not in T[b]
                                  for j, b in enumerate(rows) if j != i)}
                            cost += prob*(1-sum(K[a][best[a]][v] for v in ok))/n
                        cases += 1
                    assert cost <= loss+(n-1)/z
    print('DRB9       %d exact iid tables with biased latent bit and repetitions' % cases)


def kernel(a):
    den = np.sqrt(a.sum(0)[None, :]*a.sum(1)[:, None])
    return np.divide(a, den, out=np.zeros_like(a), where=den > 0)


def even_odd(path):
    shape = path.shape
    order = tuple(range(0, path.ndim, 2))+tuple(range(1, path.ndim, 2))
    j = path.transpose(order).reshape(int(np.prod(shape[::2])), -1)
    q = kernel(j)
    b = q@q.T
    sides = []
    for v in (0, -1):
        idx = np.indices(shape[::2])[v].ravel()
        g = np.sqrt(j.sum(1)[:, None])*np.eye(shape[v])[idx]
        sides.append(g/np.linalg.norm(g, axis=0))
    return b, sides


def projections():
    rng = np.random.default_rng(195)
    cnt = Counter()
    for m in range(1, 5):
        for j in range(21):
            n = 3 if m < 3 else 2
            p = np.ones(n)/n
            for _ in range(2*m):
                k = rng.integers(0, 4, (n, n)).astype(float)
                k[j % n, (j+1) % n] = 0
                k += np.eye(n)*3800
                k /= k.sum(1)[:, None]
                p = p[..., None]*k
            # Index from central observation to external row.
            p = p.transpose(tuple(range(2*m, -1, -1)))
            assert p.min() == 0
            C0 = p.sum(axis=tuple(range(1, 2*m)))
            err = 1-np.diag(C0)*n
            xi = float(err.max())
            rho = .5
            incoming = n*(C0.sum(1)-np.diag(C0))
            keep = np.flatnonzero(incoming <= xi/rho+1e-12)
            assert len(keep)+1e-12 >= n*(1-rho)
            eta = 2*xi*(1+1/rho)
            assert eta < 1
            for width in range(1, len(keep)+1):
                for S in combinations(keep, width):
                    C = kernel(C0[:, S])
                    assert min(np.linalg.eigvalsh(C.T@C)) >= 1-eta-1e-11
                    cnt['subtables'] += 1
            C = kernel(C0)
            B, (l, v) = even_odd(p)
            w = v.copy()
            for j1 in range(m+1):
                assert np.max(np.abs(l.T@w-C)) < 1e-11
                w = B@w
                cnt['lags'] += 1
            roots = np.linalg.eigvalsh(B)[::-1]
            for i, s in enumerate(np.linalg.svd(C, compute_uv=False)):
                r = min(1., max(0., float(roots[i])))
                bound = 1/cosh(2*m*acosh(1/sqrt(r))) if r else 0
                assert s <= bound+1e-11
                cnt['roots'] += 1
            assert 4*m*m*(1-roots[len(keep)-1]) <= atanh(sqrt(eta))**2+1e-10
            z = rng.normal(size=n)
            values = np.sqrt(n)*z[np.indices(p.shape)[-1]]

            def conditional(f, axes):
                den = p.sum(axis=axes, keepdims=True)
                a = (p*f).sum(axis=axes, keepdims=True)
                return np.divide(a, den, out=np.zeros_like(a), where=den > 0)

            def square(x):
                return (p*x*x).sum()

            mart = [conditional(values, tuple(k for k in range(2*m+1) if k != i))
                    for i in range(2*m+1)]
            energy = [square(mart[i]-mart[i-1]) for i in range(1, 2*m+1)]
            assert abs(sum(energy)-square(values-mart[0])) < 1e-11
            pick = sum(mart[1:])/(2*m)
            for a in range(1, 2*m+1):
                for b in range(a, 2*m+1):
                    test = conditional(pick, tuple(range(a, b+1)))
                    assert square(pick-test) <= ((b-a+1)/(2*m))**2 * sum(energy[a-1:b])+1e-11
                    cnt['blocks'] += 1
            cnt['hard_zero'] += 1
    print('DRB15–20   hard-zero projected chains', dict(cnt))


def perm(A):
    n = len(A)
    if n == 0:
        return 1
    out = 0
    for s in permutations(range(n)):
        q = 1
        for i, j in enumerate(s):
            q *= int(A[i][j])
        out += q
    return out


def refinement():
    rng = np.random.default_rng(782)
    cnt = 0
    # In the left hand side, select one *ordered* color from each fiber,
    # at every inserted layer. The right side sums without those constraints.
    for n, layers in ((2, 1), (2, 2), (3, 1), (3, 2), (4, 1)):
        shape = [n]+[2*n]*layers+[n]
        for rep in range(24):
            mat = [rng.integers(0, 5, (a, b)).astype(object) for a, b in zip(shape, shape[1:])]
            mat[0][0, 0] = 0
            parent = np.linalg.multi_dot(mat) if layers == 2 else mat[0]@mat[1]
            allowed = list(product(*[(2*i, 2*i+1) for i in range(n)]))
            total = 0
            for vals in product(allowed, repeat=layers):
                cuts = [tuple(range(n)), *vals, tuple(range(n))]
                v = 1
                for a, b, k in zip(cuts, cuts[1:], mat):
                    v *= perm(k[np.ix_(a, b)])
                total += v
            assert total <= perm(parent)
            cnt += 1
    print('DRB25      %d integral one- and two-layer simultaneous refinements' % cnt)


def fixed_adaptive():
    # Exact three-row chain. Across layers 0--3, the symbols 0 and 3
    # share one decoder. Zero entries and rare, expensive crossings coexist.
    mats = [
        np.array([[1000, 0, 0, 0], [1, 999, 0, 0], [0, 2, 998, 0], [640, 360, 0, 0]]),
        np.array([[990, 9, 0, 1], [0, 958, 0, 42], [1, 0, 999, 0], [995, 5, 0, 0]]),
        np.array([[995, 4, 0, 1], [2, 992, 2, 4], [0, 1, 999, 0]]),
    ]
    d = len(mats)
    n = 3
    assert all(np.all(m.sum(1) == 1000) for m in mats)
    dec = np.eye(n, dtype=int)[[0, 1, 2, 0]]
    guard, success = [dec > 0], dec
    for j, m in enumerate(mats):
        success = m@success
        guard.append(2*success > 1000**(j+1))
    denom = 1000**d
    xi = F(denom-int(min(np.diag(success))), denom)
    assert 0 < xi < F(1, 4)
    legs = {}
    for j in range(d):
        for k in range(j+1, d+1):
            legs[j, k] = mats[k-1] if k == j+1 else mats[k-1]@legs[j, k-1]

    paths = []
    for i in range(n):
        vals = []
        for core in product(range(4), repeat=d):
            row = core+(i,)
            v = 1
            for j in range(d):
                v *= int(mats[j][row[j+1], row[j]])
            if v:
                ok = all(guard[j][x, i] for j, x in enumerate(row))
                vals.append((row, v, ok))
        assert sum(w for _, w, _ in vals) == denom
        assert sum(w for _, w, ok in vals if not ok) <= denom*2*xi
        paths.append(vals)

    @lru_cache(None)
    def factor(a, b, x, y):
        m = legs[a, b][np.ix_(y, x)]
        v = 1
        for j in range(len(m)):
            v *= int(m[j, j])
        return F(perm(m), v)

    def groups(s, size=1):
        return [S for k in range(size, len(s)+1) for S in combinations(s, k)]

    cnt, removed, err, losses, savings = 0, 0, 0, 0, 0
    charge = F(11, 10)
    schedules = set()
    fixed = {J: F(0) for J in groups(tuple(range(n)), 0)}
    masses = Counter()
    pair_guarded = F(0)
    for sample in product(*paths):
        cnt += 1
        z, wg, ok = zip(*sample)
        w = int(wg[0]*wg[1]*wg[2])
        J = tuple(i for i, g in enumerate(ok) if g)
        masses[J] += w
        first = 1 if z[0][0] == 0 else 2
        schedules.add(first)
        stages = [(0, 3), (0, first, 3), (0, 1, 2, 3)]

        def D(cuts, S):
            out = F(1)
            if len(S) > 1:
                for a, b in zip(cuts, cuts[1:]):
                    out *= factor(a, b, tuple(z[i][a] for i in S), tuple(z[i][b] for i in S))
            return out

        if ok[0] and ok[1]:
            pair_guarded += w*(D(stages[-1], (0, 1))-1)
        live, frozen = J, F(1)
        for cuts in stages:
            while True:
                old = live
                for S in groups(live, 2):
                    v = D(cuts, S)
                    if v > charge**len(S):
                        live = tuple(i for i in live if i not in S)
                        assert v*D(cuts, live) <= D(cuts, old)
                        frozen *= v
                        removed += 1
                        break
                if old == live:
                    break
        for S in groups(live, 2):
            assert all(D(cuts, S) <= charge**len(S) for cuts in stages)
        left = frozen*D(stages[-1], live)
        assert left >= charge**(len(J)-len(live))
        fixed[J] += w*left
        err += w*(n-len(J))
        losses += w*(len(J)-len(live))
        savings += w*n
    assert len(schedules) == 2 and removed
    assert savings == n*denom**n
    assert err <= 2*xi*savings
    assert losses/savings <= -log(1-2*float(xi))/log(float(charge))
    assert pair_guarded <= 4*xi*denom**n
    for J, mass in masses.items():
        assert fixed[J]*(1-2*xi)**len(J) <= mass
    print('DRB22–28   %d exact adaptive path tuples, %d active deletions, %d guard sets' %
          (cnt, removed, len(masses)))


def poly_ranks():
    rng = np.random.default_rng(278)
    grams = minorants = tests = 0

    def polynomial_binomial(x, k):
        return comb(x, k) if x >= 0 else (-1)**k*comb(k-x-1, k)

    for n in range(1, 26):
        residual = F(1)
        for k in range(n+1):
            h = [comb(i, k)*polynomial_binomial(i-n-1, k) for i in range(n+k+1)]
            for _ in range(k):
                h = [b-a for a, b in zip(h, h[1:])]
            assert h[0] == (-1)**k*comb(n, k)
            for l in range(k):
                assert sum(x*(j**l) for j, x in enumerate(h)) == 0
            norm = sum(x*x for x in h)
            assert norm == comb(2*k, k)*comb(n+k+1, 2*k+1)
            assert residual == F(comb(n, k), comb(n+k, k))
            residual -= F(h[0]**2, norm)
            grams += 1
        assert residual == 0

    for n in range(2, 8):
        pi_ = []
        for p in permutations(range(n)):
            parity = sum(p[i] > p[j] for i, j in combinations(range(n), 2))
            pi_.append((p, (-1)**parity, sum(p[i] != i for i in range(n))))
        for r in range(1, n+1):
            for _ in range(8):
                B = rng.integers(1, 5, (n, r)).astype(object)@rng.integers(
                    1, 5, (r, n)).astype(object)
                A = B+rng.integers(0, 6, (n, n)).astype(object)
                score = sum(F(B[i, i], A[i, i]) for i in range(n))
                den = 1
                for k in range(n):
                    den *= A[k, k]
                assert log(perm(A)/den)+1e-12 >= float(score-r)*log(2)
                minorants += 1

                # A signed low-rank kernel. Keep a nonzero diagonal.
                while True:
                    C = rng.integers(-4, 5, (n, r)).astype(object)@rng.integers(
                        -4, 5, (r, n)).astype(object)
                    if all(C[i, i] for i in range(n)):
                        break
                coeff = [0]*(n+1)
                total = 0
                for p, s, k in pi_:
                    v = 1
                    for i, j in enumerate(p):
                        v *= C[i, j]
                    coeff[k] += s*v
                    total += abs(v)
                k = n-r
                assert all(sum(v*(j**l) for j, v in enumerate(coeff)) == 0 for l in range(k))
                assert total >= sum(abs(v) for v in coeff)
                norm = sum(v*v for v in coeff)
                assert norm*comb(n, k) >= coeff[0]**2*comb(n+k, k)
                assert log(total/abs(coeff[0]))+1e-11 >= k*k/(2*n+1)
                tests += 1
    print('DRB30–32   %d positive minorants, %d signed rank tests, %d exact Gram rows' %
          (minorants, tests, grams))



def scaled_signed():
    # Exact principal bounds and a separate numerical scaling check.
    rng = np.random.default_rng(1976)
    cnt = complex_cases = 0
    for n in range(2, 8):
        for r in range(1, n+1):
            for _ in range(6):
                while True:
                    U = rng.integers(-3, 4, (n, r)).astype(object)
                    V = rng.integers(-3, 4, (r, n)).astype(object)
                    B = U@V
                    if all(B[i, i] for i in range(n)):
                        break
                A = abs(B)+rng.integers(0, 4, (n, n)).astype(object)
                order = sorted(range(n), key=lambda i: -F(abs(B[i, i]), A[i, i]))
                for k in range(1, n+1):
                    idx = order[:k]
                    a = A[np.ix_(idx, idx)]
                    b = B[np.ix_(idx, idx)]
                    t = 1
                    for i in range(k):
                        t *= abs(b[i, i])
                    # exp(1) < 11/4; use this weaker rational lower bound.
                    assert perm(a)*(11*r)**k >= (4*k)**k*t
                    assert log(perm(a))+1e-12 >= log(t)+k*(log(k/r)-1)
                    cnt += 1
                C = np.array(U, dtype=float)@(np.array(V, dtype=float)
                    + 1j*rng.integers(-3, 4, (r, n)))
                P = np.abs(C)+.5
                H = np.ones_like(P)
                for _ in range(500):
                    row = P.sum(1, keepdims=True)
                    H /= row
                    P /= row
                    col = P.sum(0, keepdims=True)
                    H /= col
                    P /= col
                    if np.max(abs(P.sum(1)-1)) < 1e-13:
                        break
                assert np.max(abs(P.sum(1)-1)) < 1e-10
                assert np.linalg.norm(C*H, 2) <= 1+1e-10
                assert sum(abs(np.diag(C*H))) <= r+1e-10
                complex_cases += 1
    ds = 0
    for n in range(2, 8):
        for t in range(1, 13):
            A = np.zeros((n, n), dtype=int)
            for j in range(1, t+1):
                A[np.arange(n), rng.permutation(n)] += j
            d = t*(t+1)//2
            assert np.all(A.sum(1) == d) and np.all(A.sum(0) == d)
            assert perm(A)*11**n >= (4*d)**n
            ds += 1
    print('DRB32a–c   %d signed principal sets, %d complex scalings, %d exact doubly stochastic' %
          (cnt, complex_cases, ds))


def signed_mass():
    # True pair law and local two-step transfer with an arbitrary inner
    # normalization. Use a signed basis with disjoint supports for an
    # independently computed pointwise supremum over the entire unit ball.
    rng = np.random.default_rng(394)
    count = informative = 0
    for n, k in product((4, 7, 16, 32), range(12)):
        prior = rng.integers(3, 10, n).astype(float)
        prior /= prior.sum()
        a = rng.integers(1, 5, (n, n)).astype(float)+3000*np.eye(n)
        b = rng.integers(1, 5, (n, n)).astype(float)+3000*np.eye(n)
        c = rng.integers(1, 5, (n, n)).astype(float)+3000*np.eye(n)
        w0 = rng.integers(1, 7, n)
        w1, w2, w3 = c@w0, b@c@w0, a@b@c@w0
        P3, P2, P1 = a*w2[None, :]/w3[:, None], b*w1[None, :]/w2[:, None], c*w0[None, :]/w1[:, None]
        pred = P3@P2@P1
        q = prior@pred
        for z in (1.25, 2., 3., 6., 9.):
            T = pred > z*q[None, :]
            assert max(prior@T) <= 1/z+1e-12
            gamma = 1-prior@(pred*T).sum(1)
            for r in (1, 2, 3):
                f = np.zeros(n)
                for i in range(r):
                    x = rng.integers(-5, 6, len(f[i::r]))
                    if not any(x):
                        x[0] = 1
                    f[i::r] = abs(x)/abs(x).sum()
                clipping = np.minimum(1., f[None, :]/P2)
                guarded = prior@(((P3@(clipping*P2)@P1)*T).sum(1))
                total = prior@P3@((clipping*P2).sum(1))
                assert guarded <= r/z+1e-12
                assert total <= gamma+r/z+1e-12
                informative += int(gamma+r/z < 1)
                count += 1
    assert informative > 0
    print('DRB33–35   %d signed menu tests, %d nontrivial bounds' % (count, informative))



def nested_frames():
    # All integer positions. Adjacent strips overlap extensively. Previously
    # exposed boxes outside the present strip must lie beyond its outer edge.
    geometry = 0
    for r, offset in product((2, 3, 5), (0, 1)):
        w = 8*r
        d = 23*w
        union = {x for x in range(2*d+2*w+1) if abs(x+offset/2-2*d) <= 2*w}
        for b in range(d-4*w, 4*w-1, -1):
            cur = {x for x in range(2*d+2*w+1) if abs(x+offset/2-2*b) <= 2*w}
            assert min(union-cur)+offset/2 > 2*b+2*w
            assert max(cur)+offset/2 < 2*d-2*r
            assert min(cur)+offset/2 > 2*w
            union |= cur
            geometry += 1

    # An exact prefix probability tree with an exceptional shell at one node.
    # Given the two-box symbol and one latent bit, the healthy branch reports Z.
    count = violations = 0
    for n in (3, 4, 6):
        for i in range(n):
            obs = []
            for z in range(n):
                for decoy in product(range(1, n), repeat=3):
                    for bad in (-1, 0, 1, 2):
                        a = tuple(tuple(sorted((z, (z+j) % n))) for j in decoy)
                        if bad >= 0:
                            a = tuple(tuple(sorted(((z+1) % n, (z+2) % n))) if k == bad else v
                                      for k, v in enumerate(a))
                        mass = (1000 if z == i else 1)*(10000 if bad == -1 else 1)
                        obs.append((a, bad, z, mass))
            prefixes = [Counter() for _ in range(3)]
            good = [Counter() for _ in range(3)]
            defects = [Counter() for _ in range(3)]
            for a, bad, z, mass in obs:
                for l in range(3):
                    b = a[:l+1]
                    prefixes[l][b] += mass
                    good[l][b] += mass*int(z == i)
                    defects[l][b] += mass*int(l == bad)
            hit = cost = miss = 0
            u = F(1, 10)
            for a, bad, z, mass in obs:
                failed = False
                for l in range(3):
                    b = a[:l+1]
                    r = F(good[l][b], prefixes[l][b])
                    q = F(defects[l][b], prefixes[l][b])
                    assert r <= q+int(i in a[l])
                    if r > 1-u and q <= u:
                        assert i in a[l]
                    failed |= (r <= 1-u)
                hit += mass*int(failed)
                cost += mass*int(bad != -1)
                miss += mass*int(z != i or any(i not in pair for pair in a))
                count += 1
                violations += int(failed)
            error = sum(mass for _, _, z, mass in obs if z != i)
            assert hit*u <= error
            assert miss <= (1+1/u)*error+cost/u
    print('DRB36–39   %d overlapping strip positions, %d exact tree paths, %d threshold hits' %
          (geometry, count, violations))


def one_frame():
    rng = np.random.default_rng(426)
    nsets = tested = strong = 0
    for n in (4, 6, 8, 16, 30, 48):
        pairs = list(combinations(range(n), 2))
        w = np.arange(1., 6.)
        w /= w.sum()
        noise = .0004
        # Every healthy frame reports a pair, with a nonuniform rival.
        valid = np.array([[int(i in S) for S in pairs] for i in range(n)])
        kernels = []
        for _ in range(len(w)):
            m = valid*rng.integers(1, 13, valid.shape)
            a = (1-noise)*m/m.sum(1, keepdims=True)+noise/len(pairs)
            b = kernel(a)
            assert np.trace(b@b.T) >= n*(1-noise)**2/2-1e-12
            kernels.append(a)
        avg = sum(x*y for x, y in zip(w, kernels))
        miss0 = 1-(avg*valid).sum(1)
        bad = np.zeros((n, n))
        for col, (i, j) in enumerate(pairs):
            bad[i, j] = avg[i, col]
            bad[j, i] = avg[j, col]
        for k in range(2, min(n, 4 if n <= 16 else 3)+1):
            total, best = [], None
            for S in combinations(range(n), k):
                loss = (sum(miss0[i] for i in S)+sum(bad[i, j] for i in S for j in S))/k
                total.append(loss)
                if best is None or loss < best[0]:
                    best = loss, S
                nsets += 1
            a0 = noise+(k-1)/(n-1)
            assert sum(total)/len(total) <= a0+1e-12
            S = best[1]
            dec = valid[list(S), :]
            dec = dec*(dec.sum(0) == 1)[None, :]
            A = avg[list(S), :]@dec.T
            row = 1-np.diag(A)
            col = A.sum(0)-np.diag(A)
            for rho in (.3, .55, .8):
                keep = [S[i] for i in range(k) if row[i]+col[i] <= 2*a0/rho]
                assert len(keep)+1e-12 >= (1-rho)*k
                c = np.zeros((len(keep), len(keep)))
                for f, a in zip(w, kernels):
                    b = kernel(a[keep])
                    c += f*(b@b.T)
                assert min(np.linalg.eigvalsh(c)) >= 1-4*a0/rho-1e-11
                strong += int(4*a0/rho < 1)
                tested += 1
        # Perfect matching example with a small common noise event.
        total = np.zeros((n, n))
        seen = set()
        for j in range(n-1):
            choices = [(n-1, j)]+[((j-i) % (n-1), (j+i) % (n-1)) for i in range(1, n//2)]
            seen.update(tuple(sorted(a)) for a in choices)
            m = np.array([[int(i in a) for a in choices] for i in range(n)])
            assert np.all(m.sum(1) == 1)
            b = kernel((1-noise)*m+noise/(n//2))
            total += b@b.T/(n-1)
        assert len(seen) == len(pairs)
        eig = np.linalg.eigvalsh(total)
        assert abs(eig[-1]-1) < 1e-11
        assert max(abs(eig[:-1]-(1-noise)**2*(n-2)/(2*(n-1)))) < 1e-11
    assert strong
    print('DRB40–41   %d thinned sets, %d projected tests, %d positive lower bounds, 6 matchings' %
          (nsets, tested, strong))



def selected_frame():
    # Two matching-valued observations, one hidden error bit. Exhaustively
    # choose the reported frame as a function of BOTH the input and error.
    total = 0
    for n in (4, 6, 8):
        order = np.arange(n)
        pair = np.array([order//2, ((order+1) % n)//2 + n//2])
        z = n*30/32
        kappa = 8/3
        g = 1/32
        p = np.full(n, 1/n)
        outer = (1-g)*np.eye(n)+g*np.ones((n, n))/n
        hit = outer > z*(p@outer)
        assert np.array_equal(hit, np.eye(n))
        good = np.zeros((n, n), dtype=bool)
        for j in range(n):
            rows = np.flatnonzero((pair == j).any(0))
            assert len(rows) == 2
            inner = outer[rows]
            good[:, j] = (hit@inner.T).max(1) > .75
            assert p@good[:, j] <= kappa/z
        for first in range(0, 1 << (2*n), 512):
            flags = np.arange(first, min(first+512, 1 << (2*n)))[:, None, None]
            choices = (flags >> np.arange(2*n).reshape(1, 2, n)) & 1
            L = len(flags)
            weights = np.zeros((L, n, n))
            for b, w in ((0, 1-g), (1, g)):
                obs = pair[choices[:, b, :], (order+2*b) % n]
                weights[np.arange(L)[:, None], order, obs] += w
            assert (weights*good).sum((1, 2)).min()/n >= 1-g-1e-12
            marginal = weights.mean(1)
            den = marginal[:, None, :]
            trace = np.divide(weights*weights, den, out=np.zeros_like(weights), where=den > 0)
            assert trace.sum((1, 2)).min()/n >= (1-g)**2*z/kappa-1e-11
            for q in (den, p[None, None, :]):
                low = (weights*(weights <= (z/4)*q)).sum((1, 2))/n
                assert low.max() <= g+kappa/4+1e-11
            # Optimize one singleton reference per hidden branch.
            t = (1+order)/(n+2)
            coverage = sum((weights*t0[None, :, None]).sum(1).max(1)/n for t0 in (t, 1-t))
            assert coverage.max() <= g+2*kappa/z+1e-11
            total += L
    print('DRB42–45   %d data-dependent frame choices with recomputed marginals' % total)


def checks():
    for h in range(2, 12):
        e = 1/h
        sig = np.array([1., -1.])
        a = np.ones((2, 2, 2))/8*(1+e*sig[:, None, None]*sig[None, None, :])
        B, (l, v) = even_odd(a)
        assert abs(np.abs(a-.125).sum()/2-e/2) < 1e-12
        assert abs(sig@l.T@B@v@sig) < 1e-12
        assert abs(sig@l.T@v@sig/2-e) < 1e-12
    pairs = 0
    for q in (2, 3, 5, 7, 11):
        rows = list(product(range(q), repeat=2))
        K = np.array([[(q-1)*q*int((x*a+b-y) % q == 0)+1 for x, y in rows]
                      for a, b in rows])
        assert all(K.sum(1) == q**3)
        assert K.max(0).sum() <= q*q**3
        for i, j in combinations(range(q*q), 2):
            assert np.minimum(K[i], K[j]).sum() <= 2*q*q
            pairs += 1
    for n in (9, 17, 67, 193):
        # Integer arithmetic for the permutation count.
        series = [1, 0]
        for k in range(2, n+1):
            series.append((k-1)*(series[-1]+series[-2]))
        val = sum(comb(n, k)*series[k]*4**k*n**(n-k) for k in range(n+1))
        assert val >= factorial(n)*4**n
        assert log(val)-n*log(n) >= n*(log(4)-1)
    cnt = 0
    for rho in (.1, .4, .8, .9):
        mu = 0
        for x, y, u, v in product((-1, 1), repeat=4):
            w = (1+rho*x*y)*(1+rho*u*v)
            ll = log(w/((1+rho*x*v)*(1+rho*u*y)))
            assert abs(ll-(x-u)*(y-v)*atanh(rho)) < 1e-11
            mu += w/16*ll
        assert abs(mu-2*rho*atanh(rho)) < 1e-11
        for p in (11, 37, 101, 1009):
            N = ceil(2*log(p)/abs(log(rho)))
            assert p*(rho**(2*N)) <= p**(-3)*(1+1e-11)
            assert (1+rho**(2*N))**p-1 <= 2*p**(-3)+1e-11
            cnt += 1
    print('DRB46–47   10 strict failures of exact projection, %d line pairs, %d UV products' %
          (pairs, cnt))


def controls():
    v = [1/tanh(pi*j/32) for j in (1, 2, 3)]
    for q in (1, 3):
        assert 0 < (4*v[0]*v[2]/(v[0]+v[2])**2)**q < 1
    assert abs(F(4, 3)**3-F(64, 27)) == 0 and 4*pi < 32
    for x in (1., 2., 8., 128.):
        n = 1 << 15
        a = x/n
        E = 2*asinh(sin(pi*a/x))/a
        assert abs(x*E-2*pi) < 4e-8
        assert abs(E-2*pi/x) < 4e-8/x
        g = [(x/(j*1.25))**3 for j in (1, 2, 3)]
        assert abs(g[0]*g[2]/g[1]**2-64/27) < 1e-12
    for u, v0, a, b in product(range(1, 5), repeat=4):
        k1, k2, k3 = [a*u**j+b*v0**j for j in (1, 2, 3)]
        assert k1*k3-k2*k2 == a*b*u*v0*(u-v0)**2
    assert 2-40*F(1, 20) == 0
    for L in (64, 256, 4096, 65536):
        assert 4*log(L)*sin(pi/L)**2 < .1
        assert abs(8*sin(pi/4)**2-4) < 1e-12
        assert 8/L < .2 and 1/L < .02
    print('Controls    U(1), two Maxwell limits, flux, 256 heat tables, Nf=2, Ising, UV')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lean', action='store_true')
    args = ap.parse_args()
    docs()
    columns_and_tables()
    lex_test()
    ring_test()
    exact_open()
    projections()
    refinement()
    fixed_adaptive()
    poly_ranks()
    scaled_signed()
    signed_mass()
    nested_frames()
    one_frame()
    selected_frame()
    checks()
    controls()
    if args.lean:
        lean()
    print('DRB OK')


if __name__ == '__main__':
    main()
