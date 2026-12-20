"""Finite audits for ES. Standard library, no Wilson production samples."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
from random import Random
import argparse
import math
import os
import re
import subprocess


HERE = Path(__file__).resolve().parent
BITS = (0, 1)


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any("mathlib" in p.parts for p in libs)
    path = HERE / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|set_option)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    assert len(names) == len(set(names)) and len(names) == 120
    run = subprocess.run(['elan', 'run', release, 'lean', '-j1',
                          '-DwarningAsError=true', str(path)],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    deps = re.findall(r"'Strand194\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    deps += [(n, '') for n in re.findall(
        r"'Strand194\.(\w+)' does not depend on any axioms", run.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names), run.stdout
    for n, val in deps:
        assert not val or set(val.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, n
    print('Lean', len(names), release, 'single-threaded, warnings fatal, standard axioms only')


def normalize(p):
    total = sum(p.values())
    return {k: F(v, total) for k, v in p.items()}


def group(p, key):
    d = defaultdict(F)
    for k, v in p.items():
        d[key(k)] += v
    return d


def tv(p, q):
    return sum(abs(p[k]-q[k]) for k in p) / 2


def long_column():
    # A pair of nonnegative end columns, conjugate by the centre.
    paths = list(product(BITS, repeat=8))
    flip = lambda x: tuple(1-i for i in x)
    cases = 0
    for r, d in product((2, 5, 8), (2, 7)):
        f = (3, 4)
        mat = [[d+r, 1], [1, d+r]]
        w = {x: F(f[x[0]] * f[x[-1]] * prod(mat[a][b] for a, b in zip(x, x[1:])), 25)
             for x in paths}
        a = normalize(w)
        b = {x: a[flip(x)] for x in paths}
        assert sum(b.values()) == 1
        assert sum(abs(a[x]-w[x]) for x in paths) == abs(1-sum(w.values()))
        left = group(a, lambda x: x[:3])
        right = group(a, lambda x: x[-3:])
        block = group(a, lambda x: (x[:3], x[-3:]))
        assert all(p > 0 for p in block.values())
        assert 0 < tv(block, {(x, y): left[x]*right[y] for x, y in block}) < 1
        # Remove the first centre bias from an unscreened rank-one term.
        other = group(b, lambda x: x[:3])
        def signed(x, y):
            return (left[x]*(other[y]-left[y])+other[x]*(left[y]-other[y]))
        for x, y in product(left, right):
            odd = (signed(x, y) - signed(x, flip(y))
                   - signed(flip(x), y) + signed(flip(x), flip(y)))/2
            assert odd == -2*(left[x]-other[x])*(left[y]-other[y])
            cases += 1
    return len(paths)*6, cases


def geometry_bounds():
    total = 0
    for w, g, j in product((2, 7, 43, 513), (F(1, 8), F(1, 512), F(1, 131072)),
                           (2, 7, 319, 65536)):
        R = 8*(1+w)
        D = F(R, 1024)
        assert R-2*w-16*D > 16*D and R-2*w-16*D > w
        assert F(R, 2) > 2*w+8*D
        n = math.ceil(2**12*R*j/g)
        h = g / (2**181*j)
        assert 2*2**14*n*h*2**143 <= D and n*h*2**170 >= R
        assert n*g/(2*R) >= 2**10*j
        for b in (R, F(3*R, 2), 2*R):
            T = 12*R*(1+2*b)
            for k in (1, 4, 64, 8192):
                s = 2*T/k
                assert (-s*k/2+T, s*k/2+T) == (0, 2*T)
                assert s*T == (s/2)*(2*T)
                total += 1
    stages = 0
    # U here is measured in base two for the scalar recursion.
    for u in (1, 12, 2048, 2**512):
        for j in range(100):
            x = F(8, 13)**j*u
            k = 2+int(x/13)
            assert 5*k-x <= 10-x*F(8, 13)
            assert -8*k <= -8-x*F(8, 13)
            assert 2**10+F(1, 2**8) <= 2**11
            stages += 1
    for z in (-18., -6., -.5, -.02, 0., .03, .4, 1., 6.):
        assert z*z*math.exp(2*z) <= math.exp(z)-2*math.exp(2*z)+math.exp(3*z)+1e-13
    return total, stages


def chamber_scores():
    rng = Random(510942)
    frames = tuple(range(6))
    ys = list(product(BITS, repeat=3))
    flip = lambda x: tuple(1-j for j in x)
    tails = products = 0
    for _ in range(14):
        a = normalize({d: rng.randrange(1, 21) for d in frames})
        b = {d: a[d^1] for d in frames}
        k = {}
        for d in frames[::2]:
            k[d] = normalize({y: rng.randrange(1, 31) + (135 if y == (0, 0, 0) else 0) for y in ys})
            k[d+1] = {y: k[d][flip(y)] for y in ys}
        kl = {(d, j): group(k[d], lambda y: y[j]) for d, j in product(frames, range(3))}
        eta = [{v: sum(a[d]*kl[d, j][v] for d in frames) for v in BITS} for j in range(3)]
        for j in range(3):
            V = F()
            for v in BITS:
                s = sorted({F(0)} | {kl[d, j][v] for d in frames})
                for l, r in zip(s, s[1:]):
                    V += (r-l)*sum(a[d]-b[d] for d in frames if kl[d, j][v] >= r)**2
            pair = sum((a[d]-b[d])*(a[e]-b[e])*min(kl[d, j][v], kl[e, j][v])
                       for d, e, v in product(frames, frames, BITS))
            assert V == pair >= 0
            dv = tv(eta[j], {v: eta[j][1-v] for v in BITS})
            for L in (F(1, 4), F(1), F(5, 4), F(2), F(15)):
                hit = sum(a[d]*kl[d, j][v] for d, v in product(frames, BITS)
                          if kl[d, j][v] > L*eta[j][v])
                assert max(F(), 2*dv-2*hit)**2 <= 2*L*V
                tails += 1
        for d, inc in product(frames, ys):
            den = sum(k[d][y]*prod((kl[d, j] if inc[j] else eta[j])[v] for j, v in enumerate(y))
                      / k[d][y] for y in ys)
            assert den == 1
            products += len(ys)
    return tails, products


def restricted_event():
    # Two opposite labels, one common subkernel. The event can depend on both
    # reports and need not be invariant under the centre.
    rng = Random(270194)
    frames = range(6)
    ys = range(4)
    checks = asymmetric = counts = 0
    for case in range(30):
        a = normalize({d: rng.randrange(1, 27) for d in frames})
        b = {d: a[d^1] for d in frames}
        k = {}
        for d in range(0, 6, 2):
            k[d] = normalize({v: rng.randrange(1, 14) for v in ys})
            k[d+1] = {v: k[d][v^1] for v in ys}
        restrict = {(d, v): k[d][v]*F(rng.randrange(0, 17), 16)
                    for d, v in product(frames, ys)}
        laws = (a, b)
        eta = [{v: sum(p[d]*k[d][v] for d in frames) for v in ys} for p in laws]
        sub = [{v: sum(p[d]*restrict[d, v] for d in frames) for v in ys} for p in laws]
        m = [sum(c.values()) for c in sub]
        asymmetric += m[0] != m[1]
        delta = tv(*eta)
        actual = sum(abs(sub[0][v]-sub[1][v]) for v in ys)
        weighted = sum(abs(m[0]*eta[0][v]-m[1]*eta[1][v]) for v in ys)
        error = sum(abs(c[v]-t*p[v]) for c, t, p in zip(sub, m, eta) for v in ys)
        assert delta*sum(m)/2 <= weighted <= actual+error
        # Joint L1 on the event bit and the chamber letter is twice this error.
        whole = sum(abs((c[v] if r else p[v]-c[v])-(t if r else 1-t)*p[v])
                    for c, t, p in zip(sub, m, eta) for r, v in product(BITS, ys))
        assert whole == 2*error
        V = sum((a[d]-b[d])*(a[e]-b[e])*min(restrict[d, v], restrict[e, v])
                for d, e, v in product(frames, frames, ys))
        threshold = F()
        for v in ys:
            nodes = sorted({F()} | {restrict[d, v] for d in frames})
            for l, r in zip(nodes, nodes[1:]):
                threshold += (r-l)*sum(a[d]-b[d] for d in frames if restrict[d, v] >= r)**2
        assert V == threshold >= 0
        for L in (F(1, 8), F(1, 2), F(1), F(3, 2), F(5)):
            paid = sum(p[d]*restrict[d, v] for p, q in zip(laws, eta)
                       for d, v in product(frames, ys) if k[d][v] > L*q[v])
            assert max(F(), actual-paid)**2 <= 2*L*V
            checks += 1
    for δ, r, U in product((F(1, 64), F(1, 4), F(1)), (1, 3, 100), (2**14, 2**20)):
        s = δ*U/512
        assert δ*r/4*(U-s)-9*s-4 > 16*δ*r*U/128
        counts += 1
    assert asymmetric > 0
    return checks, asymmetric, counts


def horizontal():
    # True positive p(s,b,d1,d2,f,y) with y independent of (d2,f) given (s,b,d1).
    rng = Random(220194)
    units = rows = 0
    for _ in range(20):
        base = normalize({x: rng.randrange(1, 100) for x in product(BITS, repeat=5)})
        t = {key: normalize({y: rng.randrange(1, 25) for y in BITS}) for key in product(BITS, repeat=3)}
        p = {x+(y,): a*t[x[:3]][y] for x, a in base.items() for y in BITS}

        @lru_cache(None)
        def pm(indices):
            return group(p, lambda x: tuple(x[i] for i in indices))

        scores = defaultdict(F)
        for x, prob in p.items():
            def val(idx):
                return pm(tuple(idx))[tuple(x[i] for i in idx)]

            def cond(idx, on):
                return val(idx+on)/val(on)

            def info(idx, other, on):
                return cond(idx, on+other)/cond(idx, on)

            S, B, a, b, f, y = ((i,) for i in range(6))
            M = a+b
            J = info(M, B, S)
            J1 = info(a, B, S)
            J2 = info(b, B, S)
            L = cond(M, S)/(cond(a, S)*cond(b, S))
            h2, g = cond(y, S+B+b)/val(y), cond(y, S+B)/val(y)
            lhs = info(a, b, S+B+y)
            assert cond(y, S+B+a) == cond(y, S+B+M)
            assert lhs == J*L*g/(J1*J2*h2)
            Jnew = info(M, B, S+f)
            assert Jnew == J*info(M, f, S+B)/info(M, f, S)
            for k, z in enumerate((J, J1, J2, L, lhs, g, Jnew, info(M, f, S+B))):
                scores[k] += prob/z
            rows += 1
        assert all(v == 1 for v in scores.values())
        units += len(scores)
    return rows, units


def local_bayes():
    # m -> (a1,a2) -> (v1,v2) -> b, positive and non-product.
    rng = Random(19425)
    vals = tuple(product(BITS, repeat=2))
    count = 0
    for _ in range(8):
        pma = normalize({(m, a): rng.randrange(1, 21) for m, a in product(BITS, vals)})
        k = {(j, a): normalize({v: rng.randrange(1, 21) for v in BITS})
             for j, a in product(BITS, BITS)}
        b_v = {v: normalize({b: rng.randrange(1, 31) for b in BITS}) for v in vals}
        q = [normalize({v: rng.randrange(1, 21) for v in BITS}) for _ in BITS]
        kv = {(a, v): prod(k[j, a[j]][v[j]] for j in BITS) for a, v in product(vals, repeat=2)}
        p = {(m, a, v, b): pma[m, a]*kv[a, v]*b_v[v][b]
             for m, a, v, b in product(BITS, vals, vals, BITS)}
        marg = lambda ids: group(p, lambda x: tuple(x[i] for i in ids))
        pm, pv, pb = (group(p, lambda x: x[j]) for j in (0, 2, 3))
        pmv, pmb = marg((0, 2)), marg((0, 3))
        units = [F(), F(), F()]
        for (m, a, v, b), w in p.items():
            qv = prod(q[j][v[j]] for j in BITS)
            local = kv[a, v]/qv
            J = pmb[m, b]/(pb[b]*pm[m])
            factors = (pmb[m, b]*pv[v]/(pb[b]*pmv[m, v]), pmv[m, v]/(pm[m]*kv[a, v]), qv/pv[v])
            assert local*prod(factors) == J
            for j, ratio in enumerate(factors):
                units[j] += w*ratio
            count += 1
        assert units == [1, 1, 1]
    return count


def count_bands():
    cases = 0
    for m in range(2, 10):
        for failed in product(range(m+1), repeat=2):
            a, b = failed
            pairs = comb(a, 2)*comb(b, 2)
            assert (pairs == 0) == (min(a, b) <= 1)
        for j in range(1, 10):
            p = F(j, 9)**4
            dist = [comb(m, k)*p**k*(1-p)**(m-k) for k in range(m+1)]
            assert sum(dist) == 1
            mu = sum(k*x for k, x in enumerate(dist))
            var = sum(x*(k-mu)**2 for k, x in enumerate(dist))
            assert mu == m*p and var == mu*(1-p)
            low = sum(dist[:2])
            if mu >= 2:
                assert (2*low-low*low)*mu <= 8
            cases += 1
    selections = 0
    for p, j in product(range(1, 41), range(65)):
        q = F(j, 64)
        theta = 1-(1-q)**p
        assert (1-theta)*(1+p*q) <= 1
        assert theta == sum(comb(p, r)*q**r*(1-q)**(p-r) for r in range(1, p+1))
        if theta <= F(1, 2):
            assert p*q <= 2*theta and (p*q)**4 <= 16*theta**4
        selections += 1
    return cases, selections


def face_graph():
    # Open time, periodic space. Distinct cut choices per half-band.
    tests = visits = broken = 0
    for h in (1, 2, 3):
        gap = 2*h+2
        starts = (2, 2+gap, 10+2*gap, 10+3*gap)
        nt = 12+4*gap
        edges = {}
        sites = list(product(range(nt), range(28), BITS, BITS))

        def nxt(z, j):
            s = list(z)
            s[j] = (s[j]+1) % (nt, 28, 2, 2)[j]
            return tuple(s)

        for z, j in product(sites, range(4)):
            if j != 0 or z[0]+1 < nt:
                edges[z, j] = (z, nxt(z, j))
        faces = []
        for z, (j, k) in product(sites, combinations(range(4), 2)):
            if (z, j) in edges:
                faces.append(((z, j), (nxt(z, j), k), (nxt(z, k), j), (z, k)))

        def components(frozen):
            nonlocal visits
            visits += len(faces)
            parent = {e: e for e in edges if e not in frozen}

            def root(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            for f in faces:
                ids = [root(e) for e in f if e in parent]
                for e in ids[1:]:
                    parent[e] = ids[0]
            return {e: root(e) for e in parent}

        for shift in (0, 17):
            pos = {z: (z[0], (z[1]-shift) % 28) for z in sites}

            @lru_cache(None)
            def wall(axis, z, lo, hi):
                return {e for e, (p, q) in edges.items() if pos[p][axis] == pos[q][axis] == z
                        and lo <= pos[p][1-axis] <= hi and lo <= pos[q][1-axis] <= hi}

            def rect(t0, t1):
                return (wall(0, t0, 1, 26) | wall(0, t1, 1, 26)
                        | wall(1, 1, t0, t1) | wall(1, 26, t0, t1))

            frame = rect(1, nt-2)
            room = wall(0, 6+2*gap, 12, 15)
            mid = []
            S = set()
            caps = set()
            for t in starts:
                H = [wall(0, t+j*h, 1, 26) for j in range(3)]
                C = [{e for e in x if any(pos[z][1] <= 10 or pos[z][1] >= 17 for z in edges[e])}
                     for x in H]
                S |= set.union(*C)
                caps |= (H[0]-C[0]) | (H[2]-C[2])
                mid.append(H[1]-C[1])
            B = (wall(1, 1, 2, starts[-1]+2*h) | wall(1, 26, 2, starts[-1]+2*h))-S
            near, far = mid[1] | mid[2], mid[0] | mid[3]
            M = near | far
            for pins, other in ((S | B | far, frame), (S | B | near, far)):
                g = components(pins)
                assert not {g[e] for e in room} & {g[e] for e in other if e in g}
            for swap, skew in product(BITS, repeat=2):
                A, vs, R = set(), [], S | caps
                for j, t0 in enumerate(starts):
                    for top in BITS:
                        t = t0+top*h
                        for side in BITS:
                            x = ((4, 8), (19, 23))[side][top ^ swap ^ side ^ (j % 2)]
                            d1, d2 = ((2, 1) if side else (1, 2)) if skew else (1, 1)
                            D = wall(0, t, x-d1, x+d2) | wall(0, t+h, x-d1, x+d2)
                            assert D <= R
                            A |= (wall(1, x-d1, t, t+h) | wall(1, x+d2, t, t+h))-D
                            vs.append(wall(1, x, t, t+h)-D)
                V = set.union(*vs)
                assert len(vs) == 16 and len(V) == sum(map(len, vs)) and not V & (R | M | A | B)
                g = components(R | V)
                assert not {g[e] for e in M} & {g[e] for e in B}
                g = components(R | M | A)
                parts = [{g[e] for e in cut} for cut in vs]
                assert all(not x & y for x, y in combinations(parts, 2))
                assert all(not x & {g[e] for e in B} for x in parts)
                # Deliberately drop the full end caps while preserving all public ends.
                g = components(S | V)
                broken += bool({g[e] for e in M} & {g[e] for e in B})
                tests += 1
    assert broken == tests == 24
    return tests, broken, visits


def transfer():
    rng = Random(320194)
    paths = list(product(BITS, repeat=5))
    states = list(product(BITS, repeat=3))
    G = lambda x: (x[0], x[2], x[4])
    end = lambda x: (x[0], x[4])
    records = moments = maxes = discrepancy = 0
    for _ in range(6):
        T = [[[rng.randrange(1, 15) for _ in BITS] for _ in BITS] for _ in range(4)]
        wt = {x: prod(T[i][x[i]][x[i+1]] for i in range(4)) for x in paths}
        block = {}
        for l, r in ((0, 2), (2, 4)):
            block[l] = [[sum(T[l][a][v]*T[l+1][v][b] for v in BITS) for b in BITS] for a in BITS]
        Z = group(wt, end)
        K = {z: F(block[0][z[0]][z[1]]*block[2][z[1]][z[2]], Z[z[0], z[2]]) for z in states}
        rows = [normalize({a: rng.randrange(1, 21) for a in product(BITS, repeat=2)}) for _ in BITS]
        p, q = [{x: F(wt[x], Z[end(x)])*r[end(x)] for x in paths} for r in rows]
        assert p != q and sum(p.values()) == sum(q.values()) == 1
        pg, qg = group(p, G), group(q, G)
        qmid = group(q, lambda y: y[2])
        by_g = defaultdict(F)
        by_both = defaultdict(F)
        by_full = defaultdict(F)
        max_tail = defaultdict(F)

        def inverse(mat, x, x1, y, y1):
            return F(mat[x][y1]*mat[y][x1], mat[x][x1]*mat[y][y1])

        for x, y in product(paths, repeat=2):
            a, b = G(x), G(y)
            mass = p[x]*q[y]
            jl, jr = [inverse(block[j], x[j], x[j+2], y[j], y[j+2]) for j in (0, 2)]
            central = jl*jr
            assert central == K[a[0], b[1], a[2]] * K[b[0], a[1], b[2]] / (K[a]*K[b])
            by_g[a, -1, -1] += mass*central
            for left, right in product((0, 1), (2, 3)):
                lo = inverse(T[left], x[left], x[left+1], y[left], y[left+1])
                hi = inverse(T[right], x[right], x[right+1], y[right], y[right+1])
                xx = x[:left+1]+y[left+1:right+1]+x[right+1:]
                yy = y[:left+1]+x[left+1:right+1]+y[right+1:]
                assert lo*hi == F(wt[xx]*wt[yy], wt[x]*wt[y])
                by_both[a, b, left, right] += mass*lo*hi
                by_g[a, left, right] += mass*lo*hi
                if (left, right) == (0, 2):
                    by_full[x] += q[y]*lo*hi
                # Select the left subinterval before revealing its interior.
                # Select the right one afterwards using the revealed left endpoint.
                if left == (a[0]^b[2]) and right == 2+(x[1]^y[1]):
                    for t in (F(1, 2), F(2), F(8), F(32)):
                        if max(central, lo*jr, lo*hi) >= t:
                            max_tail[a, t] += mass
                records += 1
        for (a, b, l, r), value in by_both.items():
            assert value == pg[a]*qg[b]*prod(inverse(block[i], a[i//2], a[i//2+1],
                                                     b[i//2], b[i//2+1]) for i in (0, 2))
            moments += 1
        for (a, _, _), value in by_g.items():
            assert value == pg[a]*qmid[a[1]]/K[a]
            moments += 1
        for a, t in product(states, (F(1, 2), F(2), F(8), F(32))):
            assert max_tail[a, t]*t <= pg[a]*qmid[a[1]]/K[a]
            maxes += 1
        discrepancy += sum(by_full[x] != qmid[x[2]]/K[G(x)] for x in paths)
        assert sum(by_g[a, -1, -1] for a in states) == 1
    assert discrepancy > 0
    return records, moments, maxes, discrepancy


def cut_masks():
    # For each interior point, failure, a strong prefix or a strong suffix.
    coverage = tilts = edges = directions = bounds = extreme = 0
    for n in range(2, 11):
        for orient in product((-1, 0, 1), repeat=n-1):
            p = max([0]+[i for i, o in enumerate(orient, 1) if o == -1])
            q = min([n]+[i for i, o in enumerate(orient, 1) if o == 1])
            assert max(0, q-p-1) <= orient.count(0)
            assert all(not orient[i-1] for i in range(p+1, q))
            coverage += 1
    rng = Random(350194)
    n = 4
    knots = list(range(1, n))
    paths = list(product(BITS, repeat=n+1))
    masks = [(0,)+x+(0,) for x in product(BITS, repeat=n-1)]
    cuts = {m: tuple(j for j in range(n) if m[j] != m[j+1]) for m in masks}
    assert len(set(cuts.values())) == len(masks) and all(len(c) % 2 == 0 for c in cuts.values())
    # One private bit per interval. All four initial edge kernels are squares.
    for run in range(2):
        base = {(i, a, b): rng.randrange(2, 6) + (1+run*7)*(a == b)
                for i in range(n) for a, b in product(BITS, repeat=2)}
        private = {}
        for key, v in base.items():
            r = rng.randrange(1, v*v)
            private[key] = (r, v*v-r)
        wt = {x: prod(base[i, x[i], x[i+1]]**2 for i in range(n)) for x in paths}
        end = lambda x: (x[0], x[-1])
        Z = group(wt, end)
        pp, qq = [normalize({a: rng.randrange(1, 20) for a in Z}) for _ in BITS]
        p = {x: pp[end(x)]*F(wt[x], Z[end(x)]) for x in paths}
        q = {x: qq[end(x)]*F(wt[x], Z[end(x)]) for x in paths}
        g = lambda i, x: (i, end(x), x[i])
        pg, qv = {}, {}
        for i in knots:
            pg.update(group(p, lambda x: g(i, x)))
            qv.update(group(q, lambda x: (i, x[i])))
        test = defaultdict(F)
        by_first = defaultdict(F)
        weights = (0, F(1, 5), F(1, 5), F(3, 5), 0)
        threshold = F(6, 5)
        rho = F(3, 5)
        bad = {x: sum(weights[i] for i in knots if
                      pg[g(i, x)] < threshold*pp[end(x)]*qv[i, x[i]]) for x in paths}
        eps = sum(p[x]*bad[x] for x in paths)
        accepted_volume = F()

        @lru_cache(None)
        def selection(x, y):
            return normalize({m: 2+len(cuts[m])+sum(i*m[i]*(x[i] == y[i-1]) for i in knots)
                              for m in masks})

        for x, y in product(paths, repeat=2):
            mass = p[x]*q[y]
            lam = [F(base[i, x[i], y[i+1]]*base[i, y[i], x[i+1]],
                     base[i, x[i], x[i+1]]*base[i, y[i], y[i+1]]) for i in range(n)]
            # Keep the two original private bits. Test each of the endpoint-only
            # exchanges even at the two physical ends, as local scores only.
            for i, side in product(range(n), BITS):
                def local(z, alt, bit):
                    return private[i, z[i] if side else alt[i], alt[i+1] if side else z[i+1]][bit]
                old = {(u, v): local(x, x, u)*local(y, y, v) for u, v in product(BITS, repeat=2)}
                assert sum(prob*F(local(x, y, u)*local(y, x, v), old[u, v])
                           for (u, v), prob in normalize(old).items()) == lam[i]**2
                directions += 1
            for a in (F(1, 3), F(3), F(9)):
                H = [i for i in range(n) if sum(lam[:i+1]) <= a or sum(lam[i:]) <= a]
                assert sum(lam[i] for i in H) <= 2*a
                assert 2*sum(lam[i]**2 for i in H) <= 8*a*a
                tilt = {i: lam[i]**2/(8*a*a) for i in H}
                assert sum(tilt.values()) <= F(1, 2)
                assert prod(1+v for v in tilt.values())-1 <= 1
                assert sum(prod(tilt[i] for i in c) for c in cuts.values()
                           if c and set(c) <= set(H)) <= 1
                tilts += 1
            for m, c in cuts.items():
                xx, yy = (tuple(y1 if i else x1 for i, x1, y1 in zip(m, u, v))
                          for u, v in ((x, y), (y, x)))
                ratio = F(wt[xx]*wt[yy], wt[x]*wt[y])
                assert ratio == prod(lam[i]**2 for i in c)
                # On a changed seam keep the original private bits. Sum all four pairs.
                for i in c:
                    w = lambda z, bit: private[i, z[i], z[i+1]][bit]
                    old = {(u, v): w(x, u)*w(y, v) for u, v in product(BITS, repeat=2)}
                    assert sum(mass0 * F(w(xx, u)*w(yy, v), old[u, v])
                               for (u, v), mass0 in normalize(old).items()) == lam[i]**2
                fw = selection(x, y)[m]
                reverse = selection(xx, yy)[m]
                actual = ratio*reverse/fw
                volume = sum(weights[i]*m[i] for i in knots)
                accepted_volume += mass*fw*min(1, actual)*volume
                for i in knots:
                    if m[i]:
                        test[g(i, x)] += mass*fw*actual
                if volume >= rho:
                    by_first[x] += q[y]*fw*actual
                edges += 1
        for key, val in test.items():
            i, ends, v = key
            assert 0 < val <= pp[ends]*qv[i, v]
            bounds += 1
            extreme += val < pp[ends]*qv[i, v]
        assert sum(p[x] for x in paths if bad[x] > rho/2) <= 2*eps/rho
        assert sum(p[x]*by_first[x] for x in paths if bad[x] <= rho/2) <= 2/(rho*threshold)
        assert 0 < accepted_volume <= eps + 1/threshold
    assert extreme > 0
    return coverage, tilts, edges, directions, bounds, extreme


def permutation_tests():
    rng = Random(380194)
    labels = list(product(BITS, repeat=2))
    rows = fixed = groups = strict = 0
    for n, seed in product((2, 3, 4), range(2)):
        perms = [x for x in permutations(range(n)) if x[0] != 0]
        inv = {p: tuple(p.index(j) for j in range(n)) for p in perms}
        short = normalize({x: rng.randrange(1, 10) for x in BITS})
        k = {x: normalize({v: rng.randrange(1, 21) for v in BITS}) for x in BITS}
        mid = {v: sum(short[x]*k[x][v] for x in BITS) for v in BITS}
        high = defaultdict(F)
        prob = defaultdict(F)
        by_slot = defaultdict(F)

        @lru_cache(None)
        def selector(a, v):
            return normalize({p: 1+sum((j+1)**2*(a[j] == v[p[j]]) for j in range(n))
                              + int(v[p[0]] == seed) for p in perms})

        for states in product(labels, repeat=n):
            a, v = zip(*states)
            mass = prod(short[z]*k[z][j] for z, j in states[1:])
            score = prod(k[z][j] for z, j in states)
            for p in perms:
                vout = tuple(v[j] for j in p)
                new = prod(k[z][j] for z, j in zip(a, vout))
                forward, backward = selector(a, v)[p], selector(a, vout)[inv[p]]
                ratio = new*backward/(score*forward)
                key = states[0]
                high[key, p] += mass*new/score
                by_slot[key, inv[p][0]] += mass*forward*ratio
                prob[key] += mass*forward*min(F(1), ratio)
                rows += 1
        for a, v in labels:
            target = mid[v]/k[a][v]
            for p in perms:
                assert high[(a, v), p] == target
                fixed += 1
            for j in range(1, n):
                assert by_slot[(a, v), j] <= target
                strict += by_slot[(a, v), j] < target
                groups += 1
            assert prob[a, v] <= sum(by_slot[(a, v), j] for j in range(1, n)) <= (n-1)*target
    assert strict > 0
    return rows, fixed, groups, strict


def proposal_test():
    # Each root has one interior private bit. Four possible joint private states.
    vals = list(product(BITS, repeat=2))
    rng = Random(380195)
    cases = 0
    for _ in range(10):
        w = {(a, v, x): rng.randrange(1, 20) for a, v, x in product(BITS, repeat=3)}
        den = {(a, v): sum(w[a, v, x] for x in BITS) for a, v in vals}
        for a, v in product(vals, vals):
            u = v[::-1]
            direct = {x: prod(w[aa, vv, xx] for aa, vv, xx in zip(a, v, x)) for x in vals}
            cross = {y: prod(w[aa, uu, yy] for aa, uu, yy in zip(a, u, y)) for y in vals}
            Z = sum(direct.values())
            ZZ = sum(cross.values())
            assert ZZ == prod(den[aa, uu] for aa, uu in zip(a, u))
            forward = {x: normalize({y: rng.randrange(1, 50) for y in vals}) for x in vals}
            backward = {y: normalize({x: rng.randrange(1, 50) for x in vals}) for y in vals}
            expectation = truncated = F(0)
            for x, y in product(vals, repeat=2):
                ratio = (cross[y]*backward[y][x])/(direct[x]*forward[x][y])
                expectation += direct[x]*forward[x][y]*ratio/Z
                truncated += direct[x]*forward[x][y]*min(1, ratio)/Z
                cases += 1
            assert truncated <= expectation == F(ZZ, Z)
    return cases


def counterexamples():
    masks = sharp = codes = 0
    for q in (2, 3, 4, 7):
        L = lambda a, v: F(q-1, q)*(a == v) + F(1, q*q)
        assert all(sum(L(a, v) for v in range(q))/q == F(1, q) for a in range(q))
        R = {(i, v): sum(L(i, a)*L(a, v) for a in range(q)) for i, v in product(range(q), repeat=2)}
        budget = normalize({i: 1+i for i in range(q)})
        assert all(sum(R[i, v] for i in range(q)) == 1 for v in range(q))
        for i, a, v in product(range(q), repeat=3):
            mixture = sum(budget[j]*R[j, v] for j in range(q))
            assert L(a, v)/mixture <= L(a, v)/R[i, v]/budget[i]
            d = F(q-1, q)
            assert R[i, v] == d*d*(i == v)+(1-d*d)/q
            assert 1 <= L(i, i)/R[i, i] <= 1/d
            codes += 1
        total = F()
        for a, v in product(range(q), repeat=2):
            z = L(a, v)*q
            assert (v != a) or z == q-1+F(1, q)
            total += L(a, v)/q/z
            masks += 1
        assert total == 1
        for n in range(2, 8):
            xi = F(1, (q+1)**2)
            # Reverse selection is based on the actual post-swap state.
            if n <= 5:
                calc = F()
                for suffix in product(range(q), repeat=n-1):
                    good = sum(v == 0 for v in suffix)
                    for j in range(n-1):
                        vj = suffix[j]
                        matches = 1+good-(vj == 0)
                        forward = xi/(n-1)+(1-xi)*(F(vj == 0, good) if good else F(1, n-1))
                        reverse = xi/(n-1)+(1-xi)/matches
                        assert forward > 0
                        # Integrate out the short end of the selected other root.
                        acc = sum(L(b, vj)/q * (L(0, vj)*L(b, 0))/(L(0, 0)*L(b, vj))
                                  for b in range(q))
                        calc += acc*forward*(reverse/forward)*L(0, 0)*q / q**(n-2)
                        sharp += 1
                assert calc == xi+(1-xi)*q*(1-F(q-1, q)**(n-1))
            exact = xi+(1-xi)*(n-1)*sum(comb(n-2, k)*F((q-1)**(n-2-k), (k+1)*q**(n-2))
                                         for k in range(n-1))
            assert exact == xi+(1-xi)*q*(1-F(q-1, q)**(n-1))
            assert exact <= n-1
    vectors = [(1, -1, 0), (1, 0, -1), (0, 1, -1), (1, 1, 1)]
    rows = [[F(x, 6) for x in u]+[F(-x, 6) for x in u] for u in vectors]
    assert all(sum(v) == 0 and min(v) > -F(1, 3) for v in rows)
    norm = lambda k: sum(abs(sum(v[i]*v[j] for v in rows[:k]))
                         for i, j in product(range(6), repeat=2))
    assert norm(3) == F(12, 9) > norm(4) == 1
    for q in (2, 4, 10, 20):
        assert q**2*F(1, q**2) == 1
        assert q**2*F(1, q) == q and F(q**2, q**4) == F(1, q**2)
        assert q**q*F(q, q**q) == q and q**q*F(q, q**q)**2 == F(q*q, q**q) <= 1
    return masks, sharp, codes, norm(3), norm(4)


def physical():
    v = [1/math.tanh(math.pi*j/32) for j in (1, 3)]
    upper = 4*math.prod(v)/sum(v)**2
    assert 0 < upper**3 < upper < 1
    iso = []
    elongated = []
    for n in (8, 32, 128, 512, 2048):
        iso.append(2*n*math.asinh(math.sin(math.pi/n)))
        elongated.append(2*n*math.asinh(math.sin(math.pi/(n*n))))
        if n >= 32:
            assert 4*math.sin(math.pi/n)**2 < 1/math.log(n)
    assert iso == sorted(iso) and abs(iso[-1]-2*math.pi) < 1e-5
    assert elongated == sorted(elongated, reverse=True) and elongated[-1] < .004
    assert 4*math.pi < 32 and F(4, 3)**3 == F(64, 27)
    assert 2-40*F(1, 20) == 0
    counts = 0
    for a, b, p, q in product(range(1, 8), range(1, 8), range(1, 5), range(1, 5)):
        k = lambda j: p*a**j+q*b**j
        assert k(1)*k(3)-k(2)**2 == p*q*a*b*(a-b)**2
        counts += 1
    return f'U(1) {upper:.6f}, {upper**3:.6f}, Maxwell {iso[-1]:.7f}, {elongated[-1]:.7f}, positive heat {counts}'


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    print('ES5–7 open paths, odd pairs', long_column())
    print('ES8–13 basis and geometry checks, recurrence steps', geometry_bounds())
    print('ES15–19 threshold tests, product trial cells', chamber_scores())
    print('ES21–23 exact rows, normalized factors', horizontal())
    print('ES24 full and broken layouts, face visits', face_graph())
    print('ES25–27b Bayes rows, count and candidate distributions', local_bayes(), count_bands())
    print('ES27c–f restricted kernels, unequal masses, count thresholds', restricted_event())
    print('ES29–33 seam ratios, moments, maximal tails, full-root discrepancy', transfer())
    print('ES35a–e, 40a–c covers, tilts, masks, raw sides, anchored bounds, strict', cut_masks())
    print('ES36–40 adaptive edges, fixed permutations, receiver groups, strict bounds', permutation_tests())
    print('ES37 private proposal transitions', proposal_test())
    print('ES27g, 43–44 cells, reverse choices, label mixtures, unweighted norms', counterexamples())
    print(physical())
    if args.lean:
        lean()
    print('ES OK')
