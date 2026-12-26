"""NS214. Exact local certificates and finite controls. No sampling from a physics limit."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import log, sqrt
from pathlib import Path
import os
import random
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    checked = re.findall(r"'Spine214\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checked += [(name, '') for name in re.findall(
        r"'Spine214\.(\w+)' does not depend on any axioms", proc.stdout)]
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(names) == len(set(names)) and len(names) == 131
    assert sorted(name for name, _ in checked) == sorted(names)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in checked)
    print('Lean verified with names and standard axiom sets', len(names))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def mul(a, b, *rest):
    v = (a[0]*b[0]-dot(a[1:], b[1:]),) + tuple(
        a[0]*x+b[0]*y+z for x, y, z in zip(b[1:], a[1:], cross(a[1:], b[1:])))
    return mul(v, *rest) if rest else v


def inv(a):
    return (a[0],)+tuple(-x for x in a[1:])


def rat(a):
    n = dot(a, a)
    return (Q(1-n, 1+n),)+tuple(Q(2*x, 1+n) for x in a)


def flip(d, a, b):
    v = cross(a[1:], b[1:])
    scale = 2*dot(d[1:], v) / dot(v, v)
    return (d[0],)+tuple(x-scale*y for x, y in zip(d[1:], v))


ONE = rat((0, 0, 0))
FACES = ((0, 1, 3, 2), (0, 2, 6, 4), (0, 4, 5, 1),
         (1, 3, 7, 5), (2, 6, 7, 3), (4, 5, 7, 6))


def cycle(vertices):
    return tuple(zip(vertices, vertices[1:]+vertices[:1]))


def chair(i, j):
    # Cancel the unique common edge as an unoriented boundary chain.
    a = {tuple(sorted(e)) for e in cycle(FACES[i])}
    b = {tuple(sorted(e)) for e in cycle(FACES[j])}
    assert len(a & b) == 1
    edges = a ^ b
    path = [min(min(e) for e in edges)]
    while edges:
        e = min(e for e in edges if path[-1] in e)
        path.append(e[0]+e[1]-path[-1])
        edges.remove(e)
    assert path[-1] == path[0] and len(set(path)) == 6
    assert Counter(a ^ b for a, b in cycle(tuple(path[:-1]))) == {1: 2, 2: 2, 4: 2}
    return tuple(path[:-1])


def geometric_chairs(a, b, c, p, q, r):
    raw = {(0, 1): ONE, (0, 2): ONE, (0, 4): ONE,
           (1, 3): ONE, (2, 6): ONE, (4, 5): ONE,
           (2, 3): inv(a), (4, 6): inv(b), (1, 5): inv(c),
           (3, 7): p, (6, 7): q, (5, 7): r}

    def loop(vertices):
        return mul(*(raw[v, w] if v < w else inv(raw[w, v]) for v, w in cycle(vertices)))

    d, e, f = mul(p, inv(r), c), mul(q, inv(p), a), mul(r, inv(q), b)
    assert f == mul(c, inv(d), a, inv(e), b)
    assert [loop(v) for v in FACES] == [a, b, c, d, e, f]
    values = {(0, 1): mul(a, b)[0], (1, 2): mul(b, c)[0], (0, 2): mul(c, a)[0],
              (0, 3): dot(d, a), (2, 3): dot(d, c), (0, 4): dot(e, a),
              (1, 4): dot(e, b), (1, 5): dot(f, b), (2, 5): dot(f, c),
              (3, 4): dot(f, mul(c, a, b)), (4, 5): dot(d, mul(a, b, c)),
              (3, 5): dot(e, mul(b, c, a))}
    counts = Counter()
    for ij, v in values.items():
        word = chair(*ij)
        assert loop(word)[0] == v
        counts.update(tuple(sorted(e)) for e in cycle(word))
    assert counts == {u: 6 for u in raw}
    assert mul(d, a, e, inv(a))[0] == values[3, 4]
    assert dot(d, mul(a, inv(e), c)) == values[1, 5]


def eight_choices(a, b, c, d, e):
    for t, i, j in product((0, 1), repeat=3):
        x = flip(d, a, c) if i else d
        y = flip(e, a, b) if j else e
        u, v, w = a, b, c
        if t:
            x, y, u, v, w = map(inv, (x, y, u, v, w))
        assert dot(x, u) == dot(d, a) and dot(x, w) == dot(d, c)
        assert dot(y, u) == dot(e, a) and dot(y, v) == dot(e, b)
        assert mul(u, v)[0] == mul(a, b)[0]
        yield mul(x, u, y, inv(u))[0]


def cube_tests():
    witness = [(1, 1, 0), (0, -1, -1), (1, -1, 0), (2, -2, -1), (0, -2, 1)]
    w = list(eight_choices(*map(rat, witness)))
    print('cube eight top values', *w)
    assert [135*x for x in w] == [117, 27, 115, 29, 69, 75, 99, 45]
    rng = random.Random(21403)
    count, refl = 0, 0
    for _ in range(96):
        a, b, c, p, q, r = (rat(tuple(rng.randrange(-80, 81) for _ in range(3))) for _ in range(6))
        geometric_chairs(a, b, c, p, q, r)
        count += 12
        if dot(cross(a[1:], b[1:]), c[1:]):
            v = list(eight_choices(a, b, c, p, q))
            assert v.count(v[0]) == 1
            refl += 7
    print('rational cube words / alternative sign choices', count, refl)


def jacobian():
    # 6 outward curls, with opposite pairs (01),(23),(45). F5 = -sum_{i<5} Fi.
    prime = 65537
    vec = [tuple(pow(i, -1, prime) for i in range(1+3*j, 4+3*j)) for j in range(5)]
    vec.append(tuple(-sum(row[j] for row in vec) for j in range(3)))
    rows = []
    for i, j in combinations(range(6), 2):
        if i//2 == j//2:
            continue
        u = tuple(x+y for x, y in zip(vec[i], vec[j]))
        rows.append([(int(t in (i, j))-int(5 in (i, j)))*x for t in range(5) for x in u])
    b = [[v % prime for v in row] for row in rows]
    pivots, det = [], 1
    for j in range(15):
        i = len(pivots)
        k = next((k for k in range(i, 12) if b[k][j]), None)
        if k is None:
            continue
        pivots.append(j)
        if k != i:
            b[i], b[k] = b[k], b[i]
            det = -det
        pivot = b[i][j]
        det = det*pivot % prime
        invp = pow(pivot, -1, prime)
        for s in range(i+1, 12):
            ratio = b[s][j]*invp % prime
            b[s] = [(x-ratio*y) % prime for x, y in zip(b[s], b[i])]
    assert pivots == list(range(11))+[12] and det % prime == 33687
    print('curl pivots (0-based) / determinant mod 65537', pivots, det % prime)
    # Independent rank check of the 6 x 12 face-edge curls modulo this prime.
    edge = sorted({tuple(sorted(e)) for f in FACES for e in cycle(f)})
    m = np.array([[sum((v, w) == e for v, w in cycle(f))-sum((w, v) == e for v, w in cycle(f))
                   for e in edge] for f in FACES], dtype=np.int64)
    m[3:] *= -1
    assert np.all(m.sum(axis=0) == 0)
    assert any(round(np.linalg.det(m[:5, list(js)])) in (-1, 1) for js in combinations(range(12), 5))


def partitions(prefix=(0,)):
    if len(prefix) == 8:
        yield prefix
    else:
        for j in range(max(prefix)+2):
            yield from partitions(prefix+(j,))


def star():
    # An incident face is a pair of rays from different coordinate directions.
    pairs = [frozenset((i, j)) for i, j in combinations(range(6), 2) if i//2 != j//2]
    edges = [(i, j) for i, j in combinations(range(12), 2)
             if len(pairs[i] & pairs[j]) == 1 and len({v//2 for v in pairs[i] | pairs[j]}) == 3]
    assert len(pairs) == 12 and len(edges) == 24
    assert all(sum(i in e for e in edges) == 4 for i in range(12))
    assert any(all(pair in edges for pair in combinations(t, 2))
               for t in combinations(range(12), 3))
    seen = {0}
    for _ in range(12):
        seen = seen | {j for i in seen for e in edges if i in e for j in e}
    assert len(seen) == 12
    orbit = set()
    for pi in permutations(range(3)):
        for shifts in product(range(2), repeat=3):
            def act(f):
                return frozenset((2*pi[v//2]+((v & 1) ^ shifts[v//2])) for v in f)
            ids = [pairs.index(act(f)) for f in pairs]
            assert {tuple(sorted((ids[i], ids[j]))) for i, j in edges} == set(edges)
            orbit.add(tuple(sorted(ids[i] for i in edges[0])))
    assert orbit == set(edges)
    # Extract each of the 24 pure translations by signed sums.
    signs = np.array(list(product((-1, 1), repeat=12)), dtype=np.int64)
    chars = np.stack([signs[:, i]*signs[:, j] for i, j in edges], axis=1)
    assert np.array_equal(chars.T @ (chars-1), (1 << 12)*np.eye(24, dtype=np.int64))
    # A set of sphere-vector signs giving constant products is global.
    assert np.sum(np.all(chars == 1, axis=1)) == 2
    assert not np.any(np.all(chars == -1, axis=1))
    links = [(i, j) for i, j in combinations(range(8), 2) if (i ^ j) in (1, 2, 4)]
    counts, lower = Counter(), {}
    for p in partitions():
        j = 1+max(p)
        counts[j] += 1
        if j > 1:
            cuts = sum(p[x] != p[y] for x, y in links)
            assert 2*cuts >= 3*j
            assert 3*(j-1)+2*(12-cuts) < 24
            lower[j] = min(cuts, lower.get(j, 12))
    assert sum(counts.values()) == 4140
    print('star symmetries, translations, cube partitions, minimum cuts', 48, len(chars),
          sum(counts.values()), *lower.values())


def normalize(a):
    return a/np.linalg.norm(a)


def solve_slice(probes, target):
    # Floating-point diagnostics, never used as exact rank evidence.
    basis = np.stack(probes)
    _, sv, vh = np.linalg.svd(basis, full_matrices=True)
    assert sv[-1] > 1.e-8
    root = np.linalg.lstsq(basis, target, rcond=None)[0]
    gap = 1.-np.dot(root, root)
    if gap < 0:
        return ()
    return root+sqrt(gap)*vh[3], root-sqrt(gap)*vh[3]


def sparse_rows():
    rng = np.random.default_rng(21405)
    tested, nwrong, maxbranches = 0, 0, 0
    gap, error = 1., 0.
    for size in range(1, 7):
        for _ in range(15):
            b = normalize(rng.normal(size=4))
            branches = [(b, True)]
            for i in range(size):
                a, c, d, e = (normalize(rng.normal(size=4)) for _ in range(4))
                true_e = np.array([dot(e, p) for p in (a, b, mul(b, c, a))])
                true_d = np.array([dot(d, p) for p in (a, c, mul(a, inv(e), c))])
                roots = []
                for b0, ok in branches:
                    for e0 in solve_slice([a, b0, mul(b0, c, a)], true_e):
                        for d0 in solve_slice([a, c, mul(a, inv(e0), c)], true_d):
                            ok0 = ok and np.linalg.norm(e0-e) < 1.e-5 and np.linalg.norm(d0-d) < 1.e-5
                            roots.append((d0, ok0))
                            if ok0:
                                error = max(error, np.linalg.norm(d0-d))
                            else:
                                gap = min(gap, np.linalg.norm(d0-d))
                                nwrong += 1
                assert sum(ok for _, ok in roots) == 1
                assert len(roots) <= 4*len(branches)
                b, branches = d, roots
                tested += 1
                maxbranches = max(maxbranches, len(roots))
            matches = [ok for v, ok in branches if np.linalg.norm(v-b) < 1.e-5]
            assert matches == [True]
    assert gap > 1.e-5 and error < 1.e-5
    print('six-read prefix cells / wrong branches / largest list / min gap / error',
          tested, nwrong, maxbranches, f'{gap:.3g}', f'{error:.3g}')


def gf2(rows):
    pivots = {}
    for x in rows:
        while x:
            j = x.bit_length()-1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def strip(s, y, z, periodic=False):
    dims = (s+int(not periodic), y, z)
    nodes = list(product(*(range(n) for n in dims)))

    def at(v, a):
        w = list(v)
        w[a] = (w[a]+1) % dims[a]
        return tuple(w)

    edges = {(v, a): j for j, (v, a) in enumerate(
        (v, a) for v in nodes for a in range(3) if periodic or a or v[0] != s)}

    def unit(v, a):
        return 1 << edges[v, a]

    def face(v, a, b):
        return unit(v, a) ^ unit(at(v, a), b) ^ unit(at(v, b), a) ^ unit(v, b)

    faces = [face(v, a, b) for v in nodes for a, b in combinations(range(3), 2)
             if periodic or a or v[0] != s]
    ev = len(edges)
    assert len(faces) == (3*s+int(not periodic))*y*z
    assert ev == (3*s+2*int(not periodic))*y*z
    right = 1 << ev
    r = gf2(faces)
    free_gauge = len(nodes)-1
    assert ev-free_gauge-r == 2+int(periodic)
    # A common face sign can be negative for the even periods tested here.
    assert gf2([v ^ right for v in faces]) == r
    same = [v ^ faces[0] for v in faces[1:]]
    assert ev-free_gauge-gf2(same) == 3+int(periodic)
    if not periodic:
        rim = [unit(v, a) for v in nodes if v[0] in (0, s) for a in (1, 2)]
        base = (s-1)*y*z
        assert ev-base-gf2(same+rim) == 1
        segment = sum(unit((j, 0, 0), 0) for j in range(s))
        assert ev-base-gf2(same+rim+[segment]) == 0
    # Every transverse period has the same parity on every section under a flat cochain.
    wraps = [[sum(unit((j, t if a == 1 else 0, t if a == 2 else 0), a)
                  for t in range(dims[a])) for j in range(s)] for a in (1, 2)]
    assert gf2(faces+[g ^ w[0] for w in wraps for g in w]) == r
    assert gf2(faces+[w[0] for w in wraps]) == r+2
    return ev


def cells():
    sizes = [(s, y, z) for s in (4, 6, 8) for y in (4, 6) for z in (4, 8)]
    n = sum(strip(*shape, closed) for shape in sizes for closed in (False, True))
    print('open & periodic centre tests / edges', 2*len(sizes), n)
    layouts = 0
    for k in (8, 16, 24, 32, 40, 64, 80, 128, 256, 512, 1024):
        # k is steps per unit length, including rounded layouts in the next loop.
        for nsteps in (k, k+2):
            i, j = (nsteps+2)//4, (3*nsteps+2)//4
            lengths = (i, j-i, 2*nsteps-j, 6*nsteps)
            assert i < j < 2*nsteps-j and sum(lengths) == 8*nsteps
            for m in (4, 13, 36, 81, 159):
                def bulk(x):
                    return max(0, (x-24)//(m+24))*m
                volume = sum(lengths)*8*nsteps*32*nsteps
                private = sum(bulk(x) for x in lengths)*bulk(8*nsteps)*bulk(32*nsteps)
                count = 6*private + 12*(volume-private)
                assert 6*volume <= count <= 12*volume and bulk(m+48) == m
                layouts += 1
    print('cover counts', layouts)


def check_lean_tables():
    # The same integer minor is compiled with an explicit right inverse in Lean.
    import ast
    content = Path(__file__).with_name('Audit.lean').read_text()

    def parse(name):
        m = re.search(r'def '+name+r' : List \(List ℕ\) :=\s*(\[\[.*?\]\])', content, re.S)
        assert m is not None
        return np.array(ast.literal_eval(m[1]), dtype=np.int64)
    m, z = parse('curlMinor'), parse('inverseColumns')
    p = 65537
    v = np.array([pow(j, -1, p) for j in range(1, 16)], dtype=np.int64).reshape(5, 3)
    b = np.vstack((np.eye(5, dtype=np.int64), -np.ones((1, 5), dtype=np.int64)))
    curls = np.stack([b[i]+b[j] for i, j in combinations(range(6), 2) if i//2 != j//2])
    mat = (curls[:, :, None]*(curls @ v)[:, None, :]).reshape(12, 15)
    assert np.array_equal(m, mat[:, list(range(11))+[12]] % p)
    assert np.array_equal(m @ z.T % p, np.eye(12, dtype=np.int64))
    assert not re.search(r'\b(?:sorry|admit|axiom|native_decide)\b', content)
    print('Lean certificate matched entries', m.size)


def margins(rows, keys):
    out = Counter()
    for row, w in rows.items():
        out[tuple(row[k] for k in keys)] += w
    return out


def projected(row, keys):
    return tuple(row[k] for k in keys)


def ratio_table(rows, x, y, f):
    groups = [f+x+y, f, f+x, f+y]
    tables = [margins(rows, indices) for indices in groups]
    q = {}
    for row in rows:
        a, b, c, d = [table[projected(row, ids)] for ids, table in zip(groups, tables)]
        q[row] = Q(a*b, c*d)
    return q


def likelihood_tests():
    rng = random.Random(21406)
    count = 0
    for _ in range(40):
        rows = {bits: rng.randrange(1, 300)
                for bits in product(range(3), range(3), range(3), range(2), range(2))}
        # Coordinates F, L0, R0, DL, DR.
        pre = ratio_table(rows, (1,), (2,), (0, 3, 4))
        post = ratio_table(rows, (1, 3), (2, 4), (0,))
        left = ratio_table(rows, (3,), (2, 4), (0,))
        right = ratio_table(rows, (1,), (4,), (0, 3))
        assert all(pre[q]*left[q]*right[q] == post[q] for q in rows)
        h = ratio_table(rows, (1,), (2,), (0, 3))
        j = ratio_table(rows, (1,), (2,), (0,))
        def cond(x):
            table_h = margins(rows, (3,)+x)
            table = margins(rows, x)
            return {q: Q(table_h[projected(q, (3,)+x)], table[projected(q, x)]) for q in rows}
        a, b, c, d = [cond(keys) for keys in [(0,), (0, 1, 2), (0, 1), (0, 2)]]
        assert all(h[q]*c[q]*d[q] == j[q]*a[q]*b[q] for q in rows)
        count += len(rows)
    print('exact raw and extra public label identities', count)
    center_count = 0
    for _ in range(16):
        # (W,H,g,x,y,S_L,S_R). g represents common transverse centre.
        tab = {(w, h, x, y, t): rng.randrange(1, 500)
               for w, h, x, y, t in product(range(2), range(4), range(3), range(5), range(2))}
        rows = {(w, h, g, x, y, u, v): tab[w, h, x, y, u ^ v]
                for w, h, g, x, y, u, v in product(range(2), range(4), range(4),
                                                    range(3), range(5), range(2), range(2))}
        raw = ratio_table(rows, (3, 5), (4, 6), (0, 1, 2))
        observed = ratio_table(rows, (1, 3), (1, 4), (0,))
        corrected = ratio_table(rows, (3,), (4,), (0, 1))
        wcounts = margins(rows, (0,))
        hcounts = margins(rows, (0, 1))
        for row in rows:
            w, h, g, x, y, u, v = row
            p_t = Q(tab[w, h, x, y, u ^ v], tab[w, h, x, y, 0]+tab[w, h, x, y, 1])
            p_h = Q(hcounts[w, h], wcounts[w,])
            assert raw[row] == observed[row]*2*p_t*p_h
            assert raw[row] == corrected[row]*2*p_t
            center_count += 1
        for w in range(2):
            p = [Q(hcounts[w, h], wcounts[w,]) for h in range(4)]
            assert sum(a/a for a in p) == 4
    print('actual centre compensation rows', center_count)


def normalize_q(table):
    total = sum(table.values())
    return {k: Q(v, total) for k, v in table.items()}


def steps():
    # Two completions from a positive asymmetric table. Each has a three-letter prefix.
    rng = random.Random(21407)
    n = 0
    for _ in range(22):
        p = normalize_q({q: rng.randrange(1, 40) for q in product(range(3), range(2), range(3), range(3))})
        r = margins(p, (3,))
        for y0, y1 in product(range(3), repeat=2):
            rows = {(i, x, y, z): p[x, y, z, j] / (2*r[j,])
                    for i, j in enumerate((y0, y1))
                    for x, y, z in product(range(3), range(2), range(3))}
            assert sum(rows.values()) == 1
            paid = 0
            for index in range(1, 4):
                addr = tuple(range(1, index))
                pre = margins(rows, addr)
                joint = margins(rows, (0,)+addr)
                plus = margins(rows, (0,)+addr+(index,))
                for key, val in pre.items():
                    t = joint[(1,)+key]/val
                    assert 0 < t < 1
                    for x in range(2 if index == 2 else 3):
                        p0, p1 = [plus[(i,)+key+(x,)] / joint[(i,)+key] for i in (0, 1)]
                        w = (1-t)*p0+t*p1
                        inc = t*t*(1-t)**2*(p1-p0)**2/w
                        assert w*(t*p1/w-t)**2 == inc
                        assert float(inc) <= float(t*(1-t))*(sqrt(p0)-sqrt(p1))**2+2.e-15
                        paid += val*inc
                        n += 1
            final = margins(rows, (1, 2, 3))
            quote = sum(v*(rows[(1,)+key]/v-Q(1, 2))**2 for key, v in final.items())
            assert paid == quote <= Q(1, 4)
    print('finite two-completion posterior increments', n)


def local():
    rng = np.random.default_rng(21408)
    checked = 0
    for _ in range(360):
        # Common finite base in S^3. Bins are arbitrary, not replaced by independent probes.
        u = rng.normal(size=(128, 4))
        u /= np.linalg.norm(u, axis=1)[:, None]
        k = rng.integers(2, 12)
        tag = np.minimum(k-1, ((u[:, 0]+1)*.5*k).astype(int))
        h0 = 4*rng.normal(size=4)
        h1 = h0+rng.normal(size=4)
        x = np.stack([u@h for h in (h0, h1)])
        mask = rng.random(size=(2, len(u))) > rng.uniform(0, .8)
        assert np.all(mask.any(axis=1))
        weights = mask*np.exp(x)
        z = weights.sum(axis=1)
        prob = weights/z[:, None]
        proxy = np.stack([np.bincount(tag, weights=w, minlength=k) for w in prob])
        hs = np.sum((np.sqrt(proxy[0])-np.sqrt(proxy[1]))**2)
        joint = mask.all(axis=0)
        aff = np.sum(np.exp(x.mean(axis=0))[joint])/sqrt(z[0]*z[1])
        cost = 2-2*aff
        assert abs(cost-np.sum((np.sqrt(prob[0])-np.sqrt(prob[1]))**2)) < 4.e-15
        bound = 2
        if joint.any():
            loss = prob[:, ~joint].sum()
            bound = min(2., 2*loss+np.ptp((x[0]-x[1])[joint])**2/16)
        assert hs <= cost+4.e-15 and cost <= bound+4.e-15
        checked += 1
    print('finite tilts, masks and local overlap bounds', checked)



def cycle_centers():
    counts = 0
    for r in range(2, 10):
        labels = list(product((1, -1), repeat=r))
        table = Counter(tuple(g[j-1]*g[j] for j in range(r)) for g in labels)
        assert set(table.values()) == {2}
        assert set(table) == {v for v in labels if np.prod(v) == 1}
        for j in range(r):
            assert len({v[:j]+v[j+1:] for v in table}) == 2**(r-1)
        counts += len(labels)

    rng = random.Random(21409)
    n = 0
    for _ in range(12):
        # The right report decodes both relative periods, X only the first.
        # Given both h's the left semantics may still depend on the second.
        tab = {(a, b, x, y, t): rng.randrange(1, 300)
               for a, b, x, y, t in product(range(4), range(4), range(3), range(2), range(2))}
        rows = {(a, b, x, y, u, v, z): tab[a, b, x, y, u ^ v ^ z]
                for a, b, x, y, u, v, z in product(range(4), range(4), range(3), range(2),
                                                     range(2), range(2), range(2))}
        raw = ratio_table(rows, (2, 4), (3, 5, 6), (0, 1))
        observed = ratio_table(rows, (0, 2), (0, 1, 3), ())
        compensated = ratio_table(rows, (2,), (3,), (0, 1))
        common = ratio_table(rows, (0, 2), (0, 1), ())
        for row in rows:
            a, b, x, y, u, v, z = row
            p = Q(tab[a, b, x, y, u ^ v ^ z], tab[a, b, x, y, 0]+tab[a, b, x, y, 1])
            assert raw[row] == compensated[row]*2*p
            assert raw[row]*common[row] == observed[row]*2*p
            n += 1
    print('cycle gauge patterns / three-interval exact odds', counts, n)


def sphere(n):
    angle = np.pi*np.arange(1, n+1)/(n+1)
    x = np.cos(angle)
    return x, 2*np.sin(angle)**2/(n+1), angle


def entropy(a, weights):
    return np.sum(weights*np.sum(a*np.log(a.sum(axis=0)/a), axis=0))


def one_edge():
    # Axial mixtures on S^3. Haar projects to 2*sqrt(1-x^2)/pi.
    # The second-kind Chebyshev polynomials diagonalize its radial Laplacian.
    rng = np.random.default_rng(21410)
    x, weights, phi = sphere(164)
    m = 100
    d = np.arange(m+1)[:, None]
    angle = (d+1)*phi
    modes = np.sin(angle)/np.sin(phi)
    derivatives = (x*np.sin(angle)-(d+1)*np.sin(phi)*np.cos(angle))/np.sin(phi)**3
    times, quadrature = np.polynomial.legendre.leggauss(42)
    times, quadrature = (1+times)*.5, quadrature*.5
    assert np.max(abs((modes*weights) @ modes.T - np.eye(m+1))) < 2.e-13
    maximum, defects, count = 0., 0., 0
    for _ in range(16):
        b = rng.uniform(.06, .95)
        r = rng.uniform(-b, b, size=(2, 4))
        w = rng.uniform(.1, 1., size=(2, 4))
        w /= w.sum()
        p = np.exp(r[:, :, None]*x)
        p /= (p @ weights)[:, :, None]
        a = (w[:, :, None]*p).sum(axis=1)
        coefficients = (a*weights) @ modes.T
        assert np.allclose(coefficients[:, 0], w.sum(axis=1))
        # Both the projected conditional density and its s=1 image.
        mm = int(np.ceil(32*(1+b+log(2))))
        assert mm <= m
        am = coefficients[:, :mm+1] @ modes[:mm+1]
        assert np.max(abs(am/a-1)) < 2.**-12
        modes1 = np.exp(-d*(d+2))*modes
        p1 = coefficients @ modes1
        p1m = coefficients[:, :mm+1] @ modes1[:mm+1]
        heat = entropy(p1, weights)-entropy(a, weights)
        approx = entropy(p1m, weights)-entropy(am, weights)
        assert abs(heat-approx) < 2.e-12
        # Recover the force projection by integrating the heat score independently.
        integrated = 0.
        for t, q in zip(times, quadrature):
            c = coefficients*np.exp((-t*d*(d+2)).T)
            pt = c @ modes
            grad = c @ derivatives
            gap = grad/pt-grad.sum(axis=0)/pt.sum(axis=0)
            integrated += q*np.sum(weights*(1-x*x)*np.sum(pt*gap**2, axis=0))
        maximum = max(maximum, abs(heat-integrated))
        assert abs(heat-integrated) < 2.e-12
        mass = a.sum(axis=0)
        theta = np.sum(weights*a[1])
        post = a[1]/mass-theta
        increment = np.sum(weights*mass*post**2)
        last = -1.
        for ell in (0, 1, 2, 3, 4, 8, 16, 24):
            basis = modes[:ell+1]
            gram = (basis*(weights*mass)) @ basis.T
            co = basis @ (weights*(a[1]-theta*mass))
            sol = np.linalg.solve(gram, co)
            lower = np.dot(co, sol)
            residual = np.sum(weights*mass*(post-sol @ basis)**2)
            defects = max(defects, abs(increment-lower-residual))
            assert lower+1.e-13 >= last
            assert abs(increment-lower-residual) < 1.e-12
            last = lower
            count += 1
    print('axial S3 projections / heat and variational errors', count, f'{maximum:.3g}', f'{defects:.3g}')


def radial():
    x, weights, _ = sphere(180)
    def logz(s):
        return log(np.dot(np.exp(s*x), weights))

    rng = np.random.default_rng(21411)
    n = 0
    for r in [0., 1.e-4, .1, .5, 1., 2., 4., 7., 12., 24., 40., 80.]:
        raw = weights*np.exp(r*x)
        p = raw/raw.sum()
        mean = p @ x
        var = p @ (x-mean)**2
        assert -1.e-12 <= mean <= min(r, 1)+1.e-12
        assert var <= 5/(1+r)**2
        assert var*r*r <= 1.5
        for _ in range(70):
            s, z, t = rng.uniform(0, 70), rng.uniform(-1, 1), rng.uniform(0, 1)
            b = .5*sqrt(r*r+s*s+2*r*s*z)
            h = 2-2*np.exp(logz(b)-.5*(logz(r)+logz(s)))
            radial_loss = min((r-s)**2/4, 1.25*log((1+r)/(1+s))**2)
            angular_loss = min(r*s/4, r*s/(r+s))*2*(1-z)
            direct = (r*r+s*s-2*r*s*z)/4
            assert -1.e-10 <= h <= min(2, direct, radial_loss+angular_loss)+1.e-10
            # Exact scalar minimizer in the generator bound, plus a random likelihood ratio.
            for u in [t/(1-t), np.exp(rng.uniform(-28, 28))]:
                m = (1-t)*u+t
                ratio = 2*t*(1-t)*sqrt(u)/m
                assert ratio <= sqrt(t*(1-t))+1.e-14
                lhs = (1-t)*u*log(u)-m*log(m)
                upper = sqrt(t*(1-t))*(sqrt(u)-1)**2
                assert lhs <= upper + 1.e-13*(u+1)
            n += 1
    print('radial-angular overlap tests / scalar JS comparisons', n, 2*n)



def true_prefix():
    rng = random.Random(21412)
    cases = steps_checked = terms = zero = 0
    for rep in range(20):
        p = normalize_q({key: rng.randrange(1, 50) if rep % 2 == 0 or rng.random() > .25 else 0
                         for key in product(range(2), range(3), range(2), range(4))})
        p = {k: v for k, v in p.items() if v}
        g, v = margins(p, (0, 1, 2)), margins(p, (3,))
        odds = {x+(y,): p.get(x+(y,), Q(0))/(a*b)
                for x, a in g.items() for (y,), b in v.items()}
        zero += sum(r == 0 for r in odds.values())
        # The harmonic-mean loss sees two opponents and one chosen left report.
        vq = loss = Q(0)
        for x, a in g.items():
            for ((y,), b), ((z,), c) in product(v.items(), repeat=2):
                r, u = odds[x+(y,)], odds[x+(z,)]
                if not r+u:
                    continue
                w = a*b*c
                vq += w*(r+u)/2*(r/(r+u)-Q(1, 2))**2
                loss += w*2*r*u/(r+u)
                terms += 1
        assert loss == 1-4*vq
        for a in [Q(1, 4), Q(1, 2), Q(1), Q(3, 2), Q(4), Q(28)]:
            mass = sum(w for row, w in p.items() if odds[row] <= a)
            assert mass**2/a <= loss <= 2*mass+2/a
            cases += 1
        cache = []
        for j in range(3):
            addr = tuple(range(j))
            cache.append((margins(p, addr+(3,)), margins(p, addr),
                          margins(p, addr+(3, j)), margins(p, addr+(j,))))
        for c in (Q(1, 4), Q(1), Q(13), Q(101)):
            lhs = sum(w*odds[k]/(c+odds[k]) for k, w in p.items()) - 1/(1+c)
            rhs, htotal = Q(0), 0.
            for j, (f, g0, f1, g1) in enumerate(cache):
                for addr, w in f.items():
                    key, y = addr[:-1], addr[-1]
                    prior = w/(g0[key]*v[y,])
                    b = c/prior
                    inc, h, mart = Q(0), 0., 0.
                    for t in range(3 if j == 1 else 2):
                        x, z = f1[addr+(t,)]/w, g1[key+(t,)]/g0[key]
                        if x+b*z == 0:
                            continue
                        charge = b*b*(x-z)**2/((1+b)**2*(x+b*z))
                        assert (x*x/(x+b*z)-x/(1+b)
                                == b*(x-z)/(1+b)**2+charge)
                        assert float(charge) <= (sqrt(x)-sqrt(z))**2+1.e-14
                        inc += charge
                        h += (sqrt(x)-sqrt(z))**2
                        if x > 0:
                            mart += float(x)*np.exp(min(log(x/z), 3)/3)
                        steps_checked += 1
                    assert mart <= 1+49*h+2.e-14
                    rhs += w*inc
                    htotal += float(w)*h
            assert rhs == lhs and float(rhs) <= htotal+1.e-13
        # Predictable vs observed threshold crossings.
        for ratio in [Q(3, 2), Q(2), Q(5), Q(10)]:
            seen = 0
            probs = Counter()
            for row, w in p.items():
                total = 0
                seen_here = False
                for j, (f, g0, f1, g1) in enumerate(cache):
                    key, y = row[:j], row[-1]
                    addr = key+(y,)
                    for t in range(3 if j == 1 else 2):
                        x, z = f1[addr+(t,)]/f[addr], g1[key+(t,)]/g0[key]
                        if x > ratio*z:
                            total += x
                            seen_here |= t == row[j]
                probs[total] += w
                seen += w*seen_here
            for a in [Q(1, 10), Q(2, 5), Q(9, 10), Q(5, 4)]:
                y = sum(w for f, w in probs.items() if f > a)
                assert seen <= y+a and y <= (1+1/a)*seen
    print('true prefix charges / zero entries / two-opponent terms / tail bounds',
          steps_checked, zero, terms, cases)


def mixture_tail():
    x, w, _ = sphere(200)
    rng = np.random.default_rng(21413)
    checked = 0
    for _ in range(100):
        h = rng.uniform(-30, 30, size=(2, 5))
        f = np.exp(h[:, :, None]*x)
        f /= (f @ w)[:, :, None]
        mix = rng.uniform(.1, 1., size=5)
        mix /= sum(mix)
        a, b = mix @ f
        H = w @ (np.sqrt(a)-np.sqrt(b))**2
        r, s = abs(h)
        d = np.minimum((h[0]-h[1])**2, np.log((1+r)/(1+s))**2+
                       r*s/(r+s)*(np.sign(h[0])-np.sign(h[1]))**2)
        avg = mix @ np.minimum(1, d)
        assert H <= 2*avg+1.e-14
        kl = (f[0]*np.log(f[0]/f[1])) @ w
        for R in [1., 4., 9.]:
            cap = 5*R*np.exp(2*sqrt(R))
            assert np.all(kl[d <= R] <= cap*np.minimum(1, d[d <= R])+1.e-11)
            for T in [4., 10., 20., 40.]:
                tail = (a*(a > np.exp(T)*b)) @ w
                upper = 2*np.sum(mix[d > R])+2*cap*avg/(T-3)
                assert tail <= upper+1.e-12
                checked += 1
    print('one-record radial and directional tail tests', checked)


def positive_table():
    # Small Hopf product tables independently check all low-degree monomials.
    from math import factorial
    tested = 0
    for degree in (3, 6, 9):
        t, wx = np.polynomial.legendre.leggauss(degree+1)
        v = 2*np.pi*np.arange(degree+1)/(degree+1)
        x, v, z = np.meshgrid((1+t)/2, v, v, indexing='ij')
        grid = np.array([np.sqrt(x)*np.cos(v), np.sqrt(x)*np.sin(v),
                         np.sqrt(1-x)*np.cos(z), np.sqrt(1-x)*np.sin(z)])
        for idx in product(range(degree+1), repeat=4):
            if sum(idx) > degree:
                continue
            ans = 0.
            if not any(i % 2 for i in idx):
                ans = 1/factorial(1+sum(idx)//2)
                for i in idx:
                    ans *= factorial(i)/(4**(i//2)*factorial(i//2))
            powers = np.array(idx)[:, None, None, None]
            val = .5*(wx @ np.prod(grid**powers, axis=0).mean(axis=(1, 2)))
            assert abs(val-ans) < 2.e-14
            tested += 1
    # Positive Fejer products. Integrate on the zonal axis at a high resolution.
    rng = np.random.default_rng(21414)
    rows = 0
    for s in (1., 2., 4., 8.):
        powers = 2**np.arange(1, int(np.ceil(np.log2(8*np.pi*s)))+1)
        mult = np.ceil(8*np.pi*s/powers).astype(int)
        deg = int(mult @ (powers-1))
        assert mult @ (powers*powers) < 768*np.pi**2*s*s
        ang = np.linspace(0, np.pi, 32769)
        def product_at(v):
            q = powers[:, None]
            f = np.sinc(q*v/(2*np.pi))/np.sinc(v/(2*np.pi))
            return np.prod(f**(2*mult[:, None]), axis=0)
        k = product_at(ang)
        assert np.min(k[ang <= 1/(64*np.pi*s)]) >= .5
        tail = ang >= 1/s
        assert np.max(k[tail]-np.exp(-2*s*ang[tail])) < 1.e-14
        # Axisymmetric measure and the degree-(2m+d_s) exact positive formula.
        b = s-1
        m = int(np.ceil(32*(1+b+log(2))))
        x, w, phi = sphere(deg+2*m+1)
        y, wy, _ = sphere(2*(deg+2*m+1)+4)
        mass = w @ product_at(phi)
        assert abs(mass-2*np.mean(k*np.sin(ang)**2)*len(ang)/(len(ang)-1)) < 5.e-13
        D = (w*np.exp(b*phi)) @ product_at(phi)/mass
        assert D >= 1-1.e-13
        for _ in range(8):
            h = rng.uniform(-b, b, size=(2, 3))
            coeff = rng.uniform(.01, 1., size=h.shape)
            coeff /= coeff.sum()
            def energy(abscissa, weights):
                p = np.exp(h[:, :, None]*abscissa)
                p /= (p @ weights)[:, :, None]
                A = (p*coeff[:, :, None]).sum(axis=1)
                total = A.sum(axis=0)
                delta = A[1]-coeff[1].sum()*total
                return sqrt(weights @ (delta**2/total))
            left, right = energy(x, w), energy(y, wy)
            assert max(left, right) <= D*min(left, right)+1.e-11
            rows += 1
    print('exact Hopf moments (numeric comparison) / Fejer axial sums', tested, rows)



def gaussian_local():
    rng = np.random.default_rng(21415)
    count = 0
    for beta in (.0, .25, 1., 2., 6., 24., 60., 140.):
        b = 1+beta
        for _ in range(40):
            points = rng.normal(size=(34, 4))
            points /= np.linalg.norm(points, axis=1, keepdims=True)
            v, u = points[:6], points[6:]
            h = beta*v.sum(axis=0)
            shift = (6*beta+b)*v[0]
            signal = (h+b*u-shift)/sqrt(b)
            y = rng.normal(size=4)
            lhs = u @ h - ((y-signal)**2).sum(axis=1)*.5
            rhs = u @ (shift+sqrt(b)*y)
            assert np.ptp(lhs-rhs) < 3.e-11
            aa = b*(1-u @ v.T)
            assert np.all((signal**2).sum(axis=1) <= 24*aa.sum(axis=1)+196*aa[:, 0]+1.e-11)
            count += len(u)
    print('S3 Gaussian cancellation and guide bounds', count)


def gaussian_cross():
    # Binary spins conditioned on correlated fields, not SU(2) samples.
    # The direct channel mutual information is recomputed by 2D Gaussian quadrature.
    gh, wx = np.polynomial.hermite.hermgauss(72)
    gh *= sqrt(2)
    wx /= sqrt(np.pi)
    nodes, wg = np.polynomial.legendre.leggauss(16)
    nodes, wg = (nodes+1)*.5, wg*.5
    base = wx[:, None]*wx[None, :]
    errors, tested = 0., 0
    spin = np.array([-1., 1.])
    for k in range(4):
        b = 1+.10*k
        field = np.array([-.18, .22])*(1+.18*k)
        h = np.exp(field[:, None]*spin)
        h /= h.sum(axis=1)[:, None]
        joint = np.array([[.45, .05], [.12, .38]])
        p = (joint[:, None, :, None]*h[:, :, None, None]*h[None, None, :, :]).reshape(4, 4)
        obs = h.T @ joint @ h
        raw = np.sum(obs*np.log(obs/(obs.sum(axis=1)[:, None]*obs.sum(axis=0))))
        x = ((field[:, None]+b*spin)/sqrt(b)).ravel()
        def channel(t):
            return np.exp(sqrt(t)*gh[:, None]*x-t*(x*x)/2)
        end = channel(1)
        dens = end @ p @ end.T
        left = end @ p.sum(axis=1)
        right = end @ p.sum(axis=0)
        info = np.sum(base*dens*np.log(dens/(left[:, None]*right)))
        assert info >= raw-1.e-11
        # NS65. In the outer endpoint chain, condition on either or both real spins.
        def conditioned(a, c):
            value = 0.
            for i, j in product(range(1+a), range(1+c)):
                q = p.copy()
                if a:
                    q[1-i::2, :] = 0
                if c:
                    q[:, 1-j::2] = 0
                mass = q.sum()
                q /= mass
                prod = (end @ q.sum(axis=1))[:, None]*(end @ q.sum(axis=0))
                pq = end @ q @ end.T
                value += mass*np.sum(base*pq*np.log(pq/prod))
            return value
        exact = info-conditioned(1, 0)-conditioned(0, 1)+conditioned(1, 1)
        assert abs(exact-raw) < 2.e-9
        integrated = 0.
        for t, wt in zip(nodes, wg):
            first = channel(t)
            for s, ws in zip(nodes, wg):
                second = channel(s)
                z = first @ p @ second.T
                mx = (first*x) @ p @ second.T/z
                my = first @ p @ (second*x).T/z
                cross = (first*x) @ p @ (second*x).T/z
                cov = cross-mx*my
                integrated += wt*ws*.5*np.sum(base*z*cov**2)
                tested += 1
        errors = max(errors, abs(info-integrated))
        assert abs(info-integrated) < 2.e-8
    print('Gaussian pair covariance vs direct information / max error', tested, f'{errors:.3g}')



def local_frame():
    rng = np.random.default_rng(21416)
    count, worst = 0, 0.
    for _ in range(128):
        r = rng.normal(size=(11, 4))
        r /= np.linalg.norm(r, axis=1, keepdims=True)
        h, g, p, q = [tuple(x) for x in r[:4]]
        u = [tuple(x) for x in r[4:]]
        def coords(a, b, edges):
            frame = [ONE, a, b, mul(a, b)]
            v = edges[0]
            gram = np.array([[float(mul(c, inv(d))[0]) for d in frame] for c in frame])
            rhs = np.array([[float(mul(e, inv(v), inv(c))[0])
                            for e in edges] for c in frame])
            projections = np.linalg.solve(np.linalg.cholesky(gram), rhs)
            assert np.max(abs(projections.T @ projections-np.array(edges) @ np.array(edges).T)) < 5.e-10
            return projections
        x = coords(p, q, u)
        y = coords(mul(h, p, inv(h)), mul(h, q, inv(h)), [mul(h, e, inv(g)) for e in u])
        err = np.max(abs(x-y))
        worst = max(worst, err)
        assert err < 5.e-10
        count += x.size
    print('closed local frame coordinates / gauge change max error', count, f'{worst:.3g}')


def powers():
    n = 0
    for k, b in product([2, 3, 4, 16, 95, 1024, 1 << 20, 1 << 31],
                        [0., 1., 3., 6., 12., 24., 60., 180.]):
        m = int(np.ceil(32*(1+b+log(k))))
        dim = (m+1)*(m+2)*(2*m+3)//6
        from math import comb
        assert dim == comb(m+3, 3)+comb(m+2, 3)
        assert log(1+dim)+8*b-m <= -12*log(k)
        rho = 1/(8*(1+b))
        d = int(np.ceil(2/rho*(log(2)+4*log(8/rho)+4*log(k))))
        assert log(2)+4*log((1+np.exp(-rho/2))/(1-np.exp(-rho/2)))-rho*d/2 <= -4*log(k)
        n += 1
    print('truncation budgets', n)


def main():
    jacobian()
    check_lean_tables()
    cube_tests()
    star()
    sparse_rows()
    cells()
    likelihood_tests()
    steps()
    local()
    cycle_centers()
    one_edge()
    radial()
    powers()
    true_prefix()
    mixture_tail()
    positive_table()
    gaussian_local()
    gaussian_cross()
    local_frame()
    if sys.argv[1:] == ['--lean']:
        lean()
    elif sys.argv[1:]:
        raise SystemExit('usage: python3 -IB check.py [--lean]')


if __name__ == '__main__':
    main()
