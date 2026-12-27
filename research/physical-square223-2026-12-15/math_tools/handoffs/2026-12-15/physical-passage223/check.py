"""DPP223. Deterministic finite tests, no production sample or network."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import asinh, comb, exp, log, log1p, pi, prod, sin, sqrt
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
C = Counter()
ONE = F(1)
ZERO = F(0)
rng = Random(22320261227)


def lean():
    base = HERE.parents[3] / 'VerifiedCore'
    version = (base / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((base / '.lake/packages').glob('*/.lake/build/lib/lean'))
    assert any((p / 'Mathlib').is_dir() for p in libs)
    f = HERE / 'Audit.lean'
    code = f.read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe|partial)\b', code)
    defs = re.findall(r'^theorem (\w+)', code, re.M)
    audits = re.findall(r'^#print axioms Passage223\.(\w+)', code, re.M)
    assert defs and len(defs) == len(set(defs)) and sorted(defs) == sorted(audits)
    result = subprocess.run(['elan', 'run', version, 'lean', '-j2', '-DwarningAsError=true', str(f)],
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(result.stdout, end='')
    result.check_returncode()
    got = re.findall(r"'Passage223\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    got += [(s, '') for s in re.findall(r"'Passage223\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(s for s, _ in got) == sorted(defs)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in got)
    print(version, len(got), 'finite theorems, warning and axiom audit passed')


def tr(a):
    return tuple(zip(*a))


def mm(a, b):
    bt = tr(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in bt) for row in a)


def mp(a, n):
    b = tuple(tuple(int(i == j) for i in range(len(a))) for j in range(len(a)))
    for _ in range(n):
        b = mm(b, a)
    return b


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def up_cbrt(q):
    """Strict rational upper approximation within 2**-70."""
    d = 1 << 70
    num = (q.numerator*d**3)//q.denominator
    lo, hi = 0, 1 << (1+num.bit_length()//3)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**3 <= num:
            lo = mid
        else:
            hi = mid
    assert lo**3 <= num < hi**3
    return F(hi, d)


D = range(3)
EDGES = tuple(product(D, repeat=2))
BASIS = tuple(product(D, repeat=2))
ARMS = (((12, 5, 1), (5, 7, 3), (1, 3, 11)),
        ((6, 1, 1), (1, 11, 7), (1, 7, 6)))


def tensor(a):
    return tuple(tuple(a[i][j]*a[u][v] for j, v in BASIS) for i, u in BASIS)


S = tuple(tuple(sum(v) for v in zip(a, b))
          for a, b in zip(*(tensor(m) for m in ARMS)))


def chain(cs):
    out = {(i, i): mp(ARMS[0], 0) for i in range(len(cs)+1)}
    for i, c in enumerate(cs):
        for l in range(i+1):
            out[l, i+1] = mm(out[l, i], ARMS[c])
    return out


def crossed(x, y, m):
    return m[x[0]][y[1]]*m[x[1]][y[0]]


def weight(x, y, m):
    return m[x[0]][y[0]]*m[x[1]][y[1]]


def full_record(cs, half):
    """Ordinary circle with a positive arm of length len(cs) <= half."""
    h = len(cs)
    mats = chain(cs)
    a = mats[0, h]
    sh, tail, ret = mp(S, half), mp(S, half-h), mp(S, 2*half-h)
    hidden = tuple(tuple(sum(a[u][v]*ret[3*j+v][3*i+u] for u, v in BASIS)
                         for j in D) for i in D)
    z = sum(a[i][j]*hidden[i][j] for i, j in EDGES)
    zz = mm(tensor(a), tail)
    assert trace(mm(zz, sh)) == z
    dcz = sum(F(zz[i][j]*sh[i][i]*sh[j][j], sh[j][i]) for i, j in product(range(9), repeat=2))
    dc = dcz/z
    for (l, r), m in mats.items():
        if l == r:
            continue
        hk = mm(mm(tr(mats[0, l]), hidden), tr(mats[r, h]))
        p = {(i, j): F(m[i][j]*hk[i][j], z) for i, j in EDGES}
        assert sum(p.values()) == 1
        left = [sum(p[i, j] for j in D) for i in D]
        right = [sum(p[i, j] for i in D) for j in D]
        lik = {(i, j): p[i, j]/(left[i]*right[j]) for i, j in EDGES}
        m43, m1, mret, wrong, eta, direct = [ZERO]*6
        odds, rows = {}, Counter()
        for e, f in product(EDGES, repeat=2):
            x, y = (e[0], f[0]), (e[1], f[1])
            u = p[e]*p[f]
            rm = F(crossed(x, y, m), weight(x, y, m))
            rh = F(crossed(x, y, hk), weight(x, y, hk))
            assert u*rm*rh == p[x[0], y[1]]*p[x[1], y[0]]
            m43 += u*up_cbrt(rh**4)
            m1 += u*rm
            mret += u*rh
            odds[e, f] = rm
            rows[e] += p[f]*(rm >= 1)
            wrong += u*(rm >= 1)
            eta += u*min(1, rm)
            direct += u*rm*rh
            C['pair entries'] += 1
        assert m43**3 <= dc**2 and m1 == mret and direct == 1
        assert 0 <= wrong <= eta <= 1 and (eta-wrong)**4 <= dc**2*wrong
        for threshold in (F(2, 3), ONE, F(3, 2), F(2), F(4)):
            low = {e for e in EDGES if lik[e] <= threshold}
            q = sum(p[e] for e in low)
            assert q**4 <= 2*threshold**2*wrong
            assert max(0, eta-q*q)**4 <= 2*dc**2/threshold
            high = sum(p[e]*p[f]*odds[e, f] for e, f in product(EDGES, repeat=2) if e not in low)
            assert high**4*threshold <= dc**2
            for t in (ZERO, F(1, 8), F(1, 3), F(1, 2), ONE):
                mass = sum(p[e] for e in low if rows[e] <= t)
                assert mass**3 <= 2*threshold**2*t
                C['root tails'] += 1
        C['segments'] += 1
    return mats, hidden, z, dcz, dc


def finite_trees(cs, mats, hidden, z, dc):
    """Ordered adaptive cuts, first bad label, unordered conflict and bridge relabeling."""
    h = len(cs)
    assert h == 3

    @lru_cache(None)
    def tab(l, r, x, y):
        a = weight(x, y, mats[l, r])
        b = crossed(x, y, mats[l, r])
        return a, b, F(a-b, a+b), min(ONE, F(b, a))

    def t(x, i, j):
        return tab(i, j, x[i], x[j])

    def schedule(x, ordered):
        cut = 1 + (x[0][0] % 2 if ordered else sum(x[0]) % 2)
        sets = [[(0, h)], [(0, cut), (cut, h)]]
        tri = [(0, cut, h)]
        # Only the already exposed cut decides whether to continue.
        if (x[cut][0] != 0 if ordered else sum(x[cut]) % 3 != 1):
            sets.append([(u, u+1) for u in range(h)])
            tri.append((1, 2, 3) if cut == 1 else (0, 1, 2))
        return sets, tri

    bad, eta, dord, dun, b1, b2, bquad, bfail = [ZERO]*8
    by_end, by_end_z, hit = Counter(), Counter(), Counter()
    for x in product(BASIS, repeat=h+1):
        full = [t(x, i, i+1) for i in range(h)]
        u = prod(v[0] for v in full)
        root = x[0], x[-1]
        hd = weight(*root, hidden)
        hx = crossed(*root, hidden)
        prob = F(hd*u, z*z)
        bp = F(hd*prod(v[0]+v[1] for v in full), (1<<h)*z*z)
        rd = t(x, 0, h)
        eta += prob*rd[3]
        bad += prob*(rd[2] <= 0)
        for ordered in (True, False):
            sets, tri = schedule(x, ordered)
            signs = [prod(t(x, *ij)[2] for ij in cur) for cur in sets]
            crossing = signs[0] == 0 or any(v*signs[0] <= 0 for v in signs[1:])
            first = len(sets)-1
            same = ONE
            gate = ZERO
            for j, (l, c, r) in enumerate(tri):
                a, b, s, _ = t(x, l, c)
                e, f, g, _ = t(x, c, r)
                same *= F(a*e, a*e+b*f)
                vp = t(x, l, r)
                q = (1-vp[2]*s*g)/2
                parity = sum(prod(parts) for mask in product((0, 1), repeat=3) if sum(mask)%2
                             for parts in [[vp[mask[0]], (a, b)[mask[1]], (e, f)[mask[2]]]])
                assert q == F(parity, (vp[0]+vp[1])*(a+b)*(e+f))
                gate = max(gate, q)
                C['triangle coins'] += 1
            if crossing:
                assert gate >= F(1, 2)
            if ordered:
                for j, cur in enumerate(sets):
                    if any(t(x, *ij)[2] <= 0 for ij in cur):
                        first = j
                        break
                stop = ONE-prod(ONE-t(x, *ij)[3] for ij in sets[first])
                dord += prob*stop
                by_end[root] += u*stop
                by_end_z[root] += u
                hit[root] += u*(1-same*prod(F(t(x, *ij)[0], sum(t(x, *ij)[:2])) for ij in sets[-1]))
            else:
                cost = ONE if crossing else min(ONE, sum(1-abs(t(x, *ij)[2]) for ij in sets[-1]))
                dun += prob*cost
                b1 += bp*cost
                b2 += F((hd+hx)*u, 2*z*z)*cost
                bquad += bp*(signs[0]**2-signs[-1]**2+
                             sum((p-q)**2 for p, q in zip(signs, signs[1:])))
                bfail += bp*crossing
            C['adaptive histories'] += 1
    assert bad <= dord <= eta and (eta-dord)**4 <= dc**2*dord
    assert b1 == b2 and bquad == 0 and bfail <= eta
    assert b1 <= 2*eta and eta <= 2*b1
    assert max(0, eta-dun)**4 <= dc**2*dun
    for root, den in by_end_z.items():
        a, b, _, r = tab(0, h, *root)
        assert den == a and by_end[root] <= den*r
        assert hit[root]**2 <= 2*b*b
        C['ordered terminal checks'] += 1


def circles():
    assert mm(*ARMS) != mm(*ARMS[::-1])
    for h, half in ((3, 3), (2, 4), (4, 4)):
        den = d2 = 0
        for cs in product((0, 1), repeat=h):
            mats, hidden, z, dcw, dc = full_record(cs, half)
            den += z
            d2 += dcw
            if (h, half) == (3, 3):
                finite_trees(cs, mats, hidden, z, dc)
            C['complete records'] += 1
        assert den == trace(mp(S, 2*half)) and d2 == trace(mp(S, half))**2
        print('circle, positive arm and radius', h, half, 'trace budget', float(d2/den))


def gate_checks():
    # Actual finite thresholds. The upper stage has length 64 * 4**j.
    for N in (1, 5, 8, 5000, 10**8):
        size = 64
        while exp(-size/32)*N > 1:
            size *= 4
        for i in range(65):
            q = F(i, 64)
            cost, hit, m = ONE, q, 64
            while m <= size:
                k = m//4 + int(sqrt(m))
                p, s = q.numerator, q.denominator
                raw = sum(comb(m, l)*p**l*(s-p)**(m-l) for l in range(k, m+1))
                cost += m*hit
                hit *= F(raw, s**m)
                m *= 4
            if q <= F(1, 8):
                assert hit*N <= q
            if q >= F(1, 2):
                assert hit >= F(3, 8)
            assert hit <= q and cost <= 50000*(1+size*hit)
            C['integer binomial gates'] += 1
    # Repeated independent comparisons can give many false positives.
    for n in (10, 32, 100, 512):
        eps = 1/(n*n+1)
        raw = 2*eps*(1-eps)
        assert -n**3*log1p(-raw) > n
        C['repetition controls'] += 1


def graph_checks():
    # Weights on a sparse low table, with fractional vertex retention.
    d = 3
    edges = EDGES
    mat = ((2, 17, 8), (5, 2, 3), (11, 6, 5))
    wmat = ((1, 3, 5), (2, 2, 1), (5, 1, 6))
    p = {e: F(wmat[e[0]][e[1]], sum(map(sum, wmat))) for e in edges}
    lik = {e: p[e]/(sum(p[f] for f in edges if f[0] == e[0])*
                      sum(p[f] for f in edges if f[1] == e[1])) for e in edges}
    W = {(x, y): int(mat[x[0]][y[1]]*mat[y[0]][x[1]] >=
                     mat[x[0]][x[1]]*mat[y[0]][y[1]]) for x, y in product(edges, repeat=2)}
    c = F(3, 8)
    for b in (F(4, 5), ONE, F(3, 2), F(3)):
        for r in range(4):
            for marks in combinations_with_replacement(edges, r):
                w = {e: p[e]*(lik[e] <= b)*prod(1-c*W[e, f] for f in marks) for e in edges}
                deg = {e: sum(w[f]*W[e, f] for f in edges) for e in edges}
                assert sum(w.values())**4 <= 2*b**2*sum(w[e]*deg[e] for e in edges)
                for delta in (F(1, 5), F(1, 2), F(3, 4)):
                    tau = delta**3/(2*b*b)
                    assert sum(w[e] for e in edges if deg[e] < tau) <= delta
                    for e in edges:
                        new = sum(w[f]*(1-c*W[e, f]) for f in edges)
                        assert new == sum(w.values())-c*deg[e]
                        if deg[e] >= tau:
                            assert new <= sum(w.values())-c*tau
                    C['weighted graph bounds'] += 1
    # Exhaustive three-root trials with all random thinnings; unmatched
    # vertices of every maximal matching are independent.
    for xs in product(edges, repeat=d):
        pairs = tuple(combinations(range(d), 2))
        for flags in product((0, 1), repeat=3):
            active = {e for e, bit in zip(pairs, flags) if bit and W[xs[e[0]], xs[e[1]]]}
            for order in permutations(active):
                free = set(range(d))
                for i, j in order:
                    if {i, j} <= free:
                        free -= {i, j}
                assert all(e not in active for e in combinations(sorted(free), 2))
                C['maximal matchings'] += 1
    # Keep the actual greedy order and the separately chosen set of
    # representatives. Check each extraction step in the thinned graph.
    population = [e for e in edges for _ in range(wmat[e[0]][e[1]])]
    for trial in range(96):
        n = 48
        xs = [rng.choice(population) for _ in range(n)]
        links = [e for e in combinations(range(n), 2)
                 if W[xs[e[0]], xs[e[1]]] and rng.randrange(8) < 3]
        rng.shuffle(links)
        free = set(range(n))
        for i, j in links:
            if i in free and j in free:
                free -= {i, j}
        b = (ONE, F(3, 2), F(3))[trial % 3]
        delta = F(4, 5)
        tau = delta**3/(2*b*b)
        room = {i for i in free if lik[xs[i]] <= b}
        reps = []
        weights = {e: p[e]*(lik[e] <= b) for e in edges}
        while True:
            deg = {e: sum(weights[f]*W[e, f] for f in edges) for e in edges}
            u = next((j for j in sorted(room) if deg[xs[j]] >= tau), None)
            if u is None:
                break
            old = sum(weights.values())
            reps.append(u)
            room.remove(u)
            weights = {e: weights[e]*(1-c*W[e, xs[u]]) for e in edges}
            assert sum(weights.values()) <= old-c*tau
            C['graph selection steps'] += 1
        assert len(reps)*c*tau <= 1
        assert sum(weights[e] for e in edges if deg[e] < tau) <= delta
        assert all(tuple(sorted((i, j))) not in links for i in room for j in reps)
        C['thinned graphs'] += 1


def group_checks():
    for n in range(2, 6):
        G = list(permutations(range(n)))
        inv = {g: tuple(g.index(i) for i in range(n)) for g in G}
        for _ in range(400):
            a, b = [{g: rng.randrange(1, 6) for g in G} for _ in range(2)]
            g = rng.choice(G)
            a[g] += rng.randrange(1, 120)*len(G)
            b[inv[g]] += rng.randrange(1, 120)*len(G)
            at, bt = sum(a.values()), sum(b.values())
            h = sum(a[t]*b[inv[t]] for t in G)
            # c = 5/2 and c = 1+1.414214 both satisfy c(c-2) >= 1.
            for c in (F(5, 2), F(2414214, 10**6)):
                lin = lambda x, z: max(0, z-c*(z-x))
                assert h*lin(h, at*bt) <= sum(a[t]*b[inv[t]]*lin(a[t], at)*lin(b[inv[t]], bt)
                                              for t in G)
                C['group relabel splits'] += 1
            # A label may mean a distinguished row or an unordered subset.
            for tag in ((0,), tuple(range(0, n, 2))):
                apply = lambda g, tag: tuple(sorted(g[i] for i in tag))
                def residual(v, tag):
                    buckets = Counter()
                    for t in G:
                        buckets[apply(t, tag)] += v[t]
                    return {t: max(0, v[t]-sum(v.values())+buckets[apply(t, tag)]) for t in G}
                ra = residual(a, tag)
                rb = {apply(t, tag): None for t in G}
                for jt in rb:
                    rb[jt] = residual(b, jt)
                wrong = sum(a[t]*b[u] for t, u in product(G, repeat=2)
                            if apply(u, apply(t, tag)) != tag)
                assert max(0, h-wrong) <= sum(ra[t]*rb[apply(t, tag)][inv[t]] for t in G)
                C['tagged group comparisons'] += 1


def quaternion():
    # Signed units 1,i,j,k with integer Wilson face weights 4,1,2.
    Q = (1, 2, 3, 4, -1, -2, -3, -4)
    def mul(a, b):
        u, v = abs(a), abs(b)
        sign = 1 if a*b > 0 else -1
        if min(u, v) == 1:
            return sign*max(u, v)
        if u == v:
            return -sign
        return sign*(9-u-v)*(1 if (v-u)%3 == 1 else -1)
    inv = lambda a: a if abs(a) == 1 else -a
    face = lambda a: 4 if a == 1 else (1 if a == -1 else 2)
    assert mul(2, 3) == -mul(3, 2) == 4
    assert all(mul(mul(a, b), c) == mul(a, mul(b, c)) for a, b, c in product(Q, repeat=3))
    for s, t in ((1, 1), (2, 3), (4, -2)):
        r = {g: face(mul(g, inv(s))) for g in Q}
        z = sum(r.values())
        second = lambda a, b, g: face(mul(mul(mul(a, t), inv(b)), inv(g)))
        base = {(a, b): sum(r[g]*second(a, b, g) for g in Q) for a, b in product(Q, repeat=2)}
        acc = {(a, b): sum(F(r[g], z)*F(second(a, b, g), 4) for g in Q)
               for a, b in product(Q, repeat=2)}
        for x1, x2, y1, y2 in product(Q, repeat=4):
            p = base[x1, y1]*base[x2, y2]
            q = base[x1, y2]*base[x2, y1]
            u = acc[x1, y1]*acc[x2, y2]
            v = acc[x1, y2]*acc[x2, y1]
            assert v/(u+v) == F(q, p+q) and 2/(u+v) <= 2/u
            C['quaternion seam races'] += 1
        # With full reflecting rows fixed, two positive halves are i.i.d.
        for a, b in product(Q, repeat=2):
            w = {g: r[g]*second(a, b, g) for g in Q}
            v = {g: F(w[g], sum(w.values())) for g in Q}
            v0 = sum(v[g]*F(4, second(a, b, g)) for g in Q)
            assert v0 == 1/acc[a, b]
            assert v0*v0 == sum(v[g]*v[h]*F(16, second(a, b, g)*second(a, b, h))
                                for g, h in product(Q, repeat=2))
            C['mirror seam identities'] += 1


def local_charts():
    # A separate exact spherical example, K = 4 + dot, on S^3.
    # The 8 signed basis vectors integrate its two-step product exactly.
    v = [tuple(F(s*(i == j)) for i in range(4)) for j in range(4) for s in (1, -1)]
    core = lambda x, y: 4+sum(a*b for a, b in zip(x, y))
    squared = lambda x, y: sum(core(x, z)*core(z, y) for z in v)/8
    def bias(x, y, a, b, K):
        u = K(x, a)*K(y, b)
        t = K(x, b)*K(y, a)
        return (u-t)/(u+t)
    base, b, br = v[0], v[2], v[3]
    y = (ZERO, F(3, 5), F(4, 5), ZERO)
    yr = tuple(-u for u in y)
    s_right = bias(y, yr, b, br, core)
    assert 0 < s_right < 1
    for j in range(-128, 129):
        x = F(j, 1024)
        z = F(1, 4)-3*x/4
        assert 1-x*x-z*z > 0
        # The first component sqrt(1-x^2-z^2) drops out against all
        # three pairs of end directions. Verify the cancellation.
        for first in (ONE, ZERO):
            a = (first, x, z, ZERO)
            assert bias(a, base, b, br, squared) == x/64
            assert bias(a, base, y, yr, core) == F(1, 20)
        C['spherical chart entries'] += 1
    # Check the stopping information accounting for an adaptive, capped
    # sign test. The KL identity holds after division by the log odds.
    for length in (1, 5, 24, 51):
        for t in (F(1, 128), F(7, 64), F(1, 3), F(31, 64)):
            p = (1+t)/2
            law = {0: ONE}
            spent = mean = tail = ZERO
            for j in range(length):
                nxt = Counter()
                for score, w in law.items():
                    spent += w
                    for step, q in ((1, p), (-1, 1-p)):
                        if abs(score+step) >= 3 or j+1 == length:
                            mean += w*q*(score+step)
                            tail += w*q
                        else:
                            nxt[score+step] += w*q
                law = nxt
            assert tail == 1 and mean == spent*t
            assert 0 < log(float(p/(1-p))) <= 4*t
            C['stopped coin identities'] += 1
    # The right-to-left routing example after DPP31.
    for j in (8, 30, 127, 300):
        eps = F(1, j*j)
        k1 = tuple(tuple((1 if a == b else 3)*(a == i) + eps
                         for a, b in product(range(2), repeat=2)) for i in range(2))
        k2 = tuple(tuple((b == i)+eps for i in range(2)) for a, b in product(range(2), repeat=2))
        end = mm(k1, k2)
        assert end[0][1]*end[1][0] > end[0][0]*end[1][1]
        den = end[0][0]*end[1][1]
        direct_middle = (k1[0][0]*k2[0][0]*k1[1][3]*k2[3][1])/den
        assert direct_middle >= 1-12*eps
        C['hidden route controls'] += 1


def controls():
    for k in (16, 64, 256, 1024, 4096):
        for L in (1, 16, 256, 4096):
            E = 2*k*asinh(sin(pi/(k*L)))
            assert 0 < L*E <= 2*pi+1e-12 and abs(L*E-2*pi) <= 25/(k*L)**2
            C['finite dispersions'] += 1
        beta = log(k)
        assert 4*sin(pi/k)**2*beta < 1 and abs(8*sin(pi/4)**2-4) < 1.e-12
    print('Maxwell unit square / tube length 4096', 2*k*asinh(sin(pi/k)), E)


if __name__ == '__main__':
    assert __debug__, 'The assertions are part of the audit'
    assert sys.argv[1:] in ([], ['--lean'])
    circles()
    gate_checks()
    graph_checks()
    group_checks()
    quaternion()
    local_charts()
    controls()
    print(dict(C))
    if '--lean' in sys.argv:
        lean()
