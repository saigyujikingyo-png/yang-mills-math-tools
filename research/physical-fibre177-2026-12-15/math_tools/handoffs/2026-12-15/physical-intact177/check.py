"""Finite deterministic checks for XI1–107. No sampling or file generation."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
I = np.array([1., 0., 0., 0.])
CONJ = np.array([1, -1, -1, -1])
C2 = 2**20


def close(a, b, tol=2.e-11):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def docs():
    s = (HERE / "README.md").read_text()
    assert list(map(int, re.findall(r"\\tag\{XI(\d+)\}", s))) == list(range(1, 108))
    for x, y in ((r"\[", r"\]"), (r"\(", r"\)"), ("{", "}"),
                 (r"\begin{", r"\end{")):
        assert s.count(x) == s.count(y), (x, y, s.count(x), s.count(y))
    links = re.findall(r"\]\(([^()\s]+\.(?:md|lean|py))\)", s)
    for name in links:
        assert (HERE / name).is_file(), name
    print(f"XI1–107   consecutive tags, balanced braces, {len(links)} links OK")


def shift(v, a, n=1):
    return (*v[:a], v[a]+n, *v[a+1:])


def loop(p):
    v, a, b = p
    return ((v, a), (shift(v, a), b), (shift(v, b), a), (v, b))


def neighbors(e):
    v, a = e
    for b in range(4):
        if b != a:
            for u in (v, shift(v, b, -1)):
                yield (u, min(a, b), max(a, b))


def fill(e):
    v, a = e
    u = v
    faces = []
    for b in reversed(range(a+1, 4)):
        for _ in range(v[b]):
            u = shift(u, b, -1)
            faces.append((u, a, b))
    return faces


def block(s, widths):
    transverse = list(product(*(range(r) for r in widths)))
    A = sum(any(z[a] in (0, widths[a]-1) for a in range(3))
            for z in transverse)
    active = {((j, *z), 0) for j in range(s) for z in transverse}
    active |= {((j, *z), a) for j in range(1, s) for z in transverse
               for a in range(1, 4) if z[a-1]+1 < widths[a-1]}
    around = {p for e in active for p in neighbors(e)}
    internal = {p for p in around if set(loop(p)) <= active}
    crossing = around-internal
    return A, active, internal, crossing


def geometry():
    count = pairs = tested = 0
    for widths in product(range(1, 5), repeat=3):
        r = max(widths)
        for s in sorted({r, r+1, 2*r}):
            A, active, internal, crossing = block(s, widths)
            V = math.prod(widths)
            assert V <= r*A and A <= 6*r*r and len(crossing) <= 108*s*A
            table = Counter({p: 2 for p in crossing})
            filled = {e: fill(e) for e in active}
            for e, tiles in filled.items():
                assert len(tiles) <= 3*r and len(set(neighbors(e))) == 6
                for p in tiles:
                    for v, a in loop(p):
                        for u in (v, shift(v, a)):
                            assert 0 <= u[0] <= s
                            assert all(0 <= u[a] < widths[a-1] for a in (1, 2, 3))
                tested += 1
            for p in crossing:
                for e in set(loop(p)) & active:
                    table.update({q: 64*len(filled[e]) for q in filled[e]})
            assert sum(table.values()) <= C2*s*A*r*r
            assert max(table.values()) <= C2*s*A*r*r
            moved = {(shift(v, 0, s+1), a, b) for v, a, b in table}
            assert not set(table) & moved
            assert not (internal | crossing) & moved
            pairs += len(crossing)
            count += 1
    assert 108*(2+4*64*9) < C2 and 108*4*8*(22/7)**2 < C2
    print(f"XI3–9   {count} boxes, {tested} tree fillings, {pairs} crossing faces OK")


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return np.array([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e])


def inv(x):
    return x*CONJ


def unit(n):
    q = np.array([math.sin(n*(i+2)/13+i) for i in range(4)])
    return q/np.linalg.norm(q)


def hol(u, p):
    a, b, c, d = (u[e] for e in loop(p))
    return mul(mul(a, b), inv(mul(d, c)))


def tree(u, s, widths):
    root = (0, 0, 0)
    A = [I]
    for j in range(s):
        A.append(mul(A[-1], u[((j, *root), 0)]))
    R = {}
    for j in range(s+1):
        for z in product(*(range(n) for n in widths)):
            v = (j, *root)
            w = A[j]
            for a in (1, 2, 3):
                for _ in range(z[a-1]):
                    w = mul(w, u[v, a])
                    v = shift(v, a)
            R[v] = w
    return A, R


def frames(u, edges, R):
    return {(v, a): mul(mul(R[v], u[v, a]), inv(R[shift(v, a)])) for v, a in edges}


def turn(u, s, widths, edges, phi, axis):
    A, R = tree(u, s, widths)
    h = [math.cos(phi*j/s)*I + math.sin(phi*j/s)*axis for j in range(s+1)]
    g = {v: mul(mul(inv(r), h[v[0]]), r) for v, r in R.items()}
    changed = u.copy()
    for v, a in edges:
        changed[v, a] = mul(mul(g[v], u[v, a]), inv(g[shift(v, a)]))
    return changed, A, R, h, g


def general_quaternion():
    cases = cycles = 0
    for s, widths in ((1, (1, 1, 1)), (2, (2, 1, 1)), (4, (3, 2, 1)),
                      (4, (2, 2, 2)), (5, (3, 3, 3))):
        A0, active, inside, outside = block(s, widths)
        total = {e for p in inside | outside for e in loop(p)}
        u = {e: unit(i+7) for i, e in enumerate(sorted(total))}
        axis = np.array([0., 2/3, -1/3, 2/3])
        for phi in (.11, 1.3, 2.94, math.pi):
            v, A, R, h, g = turn(u, s, widths, active, phi, axis)
            w, Anew, Rnew, _, _ = turn(v, s, widths, active, -phi, axis)
            close(list(w.values()), list(u.values()))
            close(Anew, [mul(inv(x), y) for x, y in zip(h, A)])
            close(Anew[-1], mul(A[-1], inv(g[(s, 0, 0, 0)])))
            f, fnew = frames(u, active, R), frames(v, active, Rnew)
            close(list(f.values()), list(fnew.values()))
            for p in inside:
                close(hol(u, p)[0], hol(v, p)[0])
            for e in active:
                tiles = fill(e)
                dist2 = sum((I-f[e])**2)
                cost = 2*len(tiles)*sum(1-hol(u, p)[0] for p in tiles)
                assert dist2 <= cost+1.e-10
                assert sum((v[e]-u[e])**2) <= 8*dist2+2*(math.pi/s)**2+1.e-10
                cycles += 1
            for p in outside:
                d2 = sum(sum((v[e]-u[e])**2) for e in loop(p) if e in active)
                assert 1-hol(v, p)[0] <= 2*(1-hol(u, p)[0])+4*d2+1.e-10
            # The chord frame is invertible, including non-tree axial edges.
            for z, a in active:
                close(mul(mul(inv(R[z]), f[z, a]), R[shift(z, a)]), u[z, a])
            cases += 1
    # A separate check of three independent parallel-transported local faces.
    widths = (2, 1, 1)
    _, active, interior, boundary = block(6, widths)
    total = {e for p in interior | boundary for e in loop(p)}
    u = {e: unit(i+197) for i, e in enumerate(sorted(total))}
    A, _ = tree(u, 6, widths)
    l = [mul(mul(A[j], hol(u, ((j, 0, 0, 0), 0, 1))), inv(A[j]))
         for j in (0, 1, 2)]
    xyz = np.array(l)[:, 1:]
    assert abs(np.linalg.det(xyz)) > 1.e-5
    a, b, c = (v[0] for v in l)
    x, y, z = xyz
    close(mul(mul(l[0], l[1]), l[2])[0], a*b*c-a*y@z-b*x@z-c*x@y-np.linalg.det(xyz))
    for q in (unit(29), unit(47), unit(194)):
        rot = np.array([mul(mul(q, np.r_[0., e]), inv(q))[1:] for e in np.eye(3)]).T
        dots = xyz@rot@xyz.T
        close(np.linalg.inv(xyz)@dots@np.linalg.inv(xyz).T, rot)
        close(np.linalg.det(rot), 1.)
    print(f"XI5–10,23   {cases} smooth twists, {cycles} quaternion edges, local frames OK")


def q8_tables():
    basis = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    ix = {tuple(row): j for j, row in enumerate(basis)}
    t = [[ix[tuple(mul(x, y))] for y in basis] for x in basis]
    bar = [ix[tuple(inv(x))] for x in basis]
    return t, bar, [int(x[0]) for x in basis]


def integral():
    # In Q8 every h has the cube root h^(-1). This models the group
    # change of variables and conditioning only. The continuous metric
    # estimate is checked separately above, along a shortest S^3 arc.
    t, bar, real = q8_tables()
    def m(*word):
        a = 0
        for v in word:
            a = t[a][v]
        return a
    def compose(p, u):
        a, b, c, d = (u[e] for e in loop(p))
        return m(a, b, bar[c], bar[d])
    s, widths = 3, (2, 1, 1)
    _, active, internal, crossing = block(s, widths)
    edges = sorted({e for p in internal | crossing for e in loop(p)})
    prefixes = [(0, *p) for p in product(range(8), repeat=s)]
    def move(a, h):
        return tuple(m(*([h]*j), q) for j, q in enumerate(a))
    for h in range(8):
        assert set(move(a, h) for a in prefixes) == set(prefixes)
    blocks = []
    updates = 0
    for seed in range(1, 7):
        # Fix all external edges, all transverse trees and every chord.
        fixed = {e: (3*i*i+seed*i+seed**2+2) % 8 for i, e in enumerate(edges)}
        state = {}
        weight = {}
        inner = set()
        for a in prefixes:
            R = {(j, z, 0, 0): (a[j] if not z else m(a[j], fixed[((j, 0, 0, 0), 1)]))
                 for j in range(4) for z in range(2)}
            u = fixed.copy()
            for j in range(3):
                for z in (0, 1):
                    v = (j, z, 0, 0)
                    chord = 0 if not z else (3*j+seed*seed+1) % 8
                    u[v, 0] = m(bar[R[v]], chord, R[shift(v, 0)])
            inner.add(tuple(real[compose(p, u)] for p in sorted(internal)))
            weight[a] = 2**sum(1+real[compose(p, u)] for p in crossing)
            state[a] = u, R
        assert len(inner) == 1
        sums = [0]*8
        min_mass = 0
        for a in prefixes:
            u, R = state[a]
            sums[a[-1]] += weight[a]
            assert {move(a, h)[-1] for h in range(8)} == set(range(8))
            for h in range(8):
                g = {v: m(bar[x], *([bar[h]]*v[0]), x) for v, x in R.items()}
                mu = state[move(a, h)][0]
                for v, k in active:
                    assert m(g[v], u[v, k], bar[g[shift(v, k)]]) == mu[v, k]
                updates += 1
            min_mass += min(weight[move(a, h)] for h in range(8))
        mass = sum(weight.values())
        assert 8*min(sums) >= min_mass and sum(sums) == mass
        for h in range(8):
            for x in range(8):
                moved = sum(weight[move(a, h)] for a in prefixes if move(a, h)[-1] == x)
                assert moved == sums[x]
        blocks.append(([F(x, mass) for x in sums], F(min_mass, mass)))
    def conv(p, q):
        out = [F()]*8
        for i, j in product(range(8), repeat=2):
            out[t[i][j]] += p[i]*q[j]
        return out
    checked = 0
    for i, j, k in product(range(len(blocks)), repeat=3):
        p, a = blocks[i]
        q, b = blocks[j]
        r, c = blocks[k]
        u = conv(conv(p, q), [r[bar[x]] for x in range(8)])
        d = (1-a)*(1-b)*(1-c)
        assert sum(u) == 1 and min(u)*8 >= 1-d
        assert max(abs(8*x-1) for x in u) <= 8*max(p)*(1-b)*(1-c)
        f = [F(2*x-7, 3) for x in range(8)]
        assert sum(x*y for x, y in zip(f, u))**2 <= d*sum(x*x*y for x, y in zip(f, u))
        checked += 1
    print(f"XI11–17,26   {updates} Q8 changes, {checked} exact noncommutative products OK")


def rank2(words):
    pivots = {}
    for x in words:
        while x:
            key = x.bit_length()
            if key in pivots:
                x ^= pivots[key]
            else:
                pivots[key] = x
                break
    return len(pivots)


def topology():
    ngraphs = 0
    for L, r, h in product((8, 12), (2, 3), (1, 2)):
        for directions in (1, 2, 3):
            def move(v, a):
                return (*v[:a], (v[a]+1) % L, *v[a+1:])
            vertices, edges, faces = set(), set(), set()
            for d in range(directions):
                lengths = [r, r, r, h]
                lengths[d] = L
                box = set(product(*(range(z) for z in lengths)))
                vertices |= box
                for v in box:
                    axes = [a for a in range(4) if move(v, a) in box]
                    edges.update((v, a) for a in axes)
                    for a, b in combinations(axes, 2):
                        faces.add(((v, a), (move(v, a), b), (move(v, b), a), (v, b)))
            index = {e: j for j, e in enumerate(sorted(edges))}
            face_rows = [sum(1 << index[e] for e in f) for f in faces]
            assert len(edges)-len(vertices)+1-rank2(face_rows) == directions
            for d in range(directions):
                sheet = sum(1 << index[v, a] for v, a in edges if a == d and v[d] == L//2)
                assert all((f & sheet).bit_count() % 2 == 0 for f in face_rows)
                for u in range(directions):
                    base = sum(1 << index[v, a] for v, a in edges
                               if a == u and sum(v)-v[u] == 0)
                    assert (base & sheet).bit_count() == int(u == d)
                sheet2 = sum(1 << index[v, a] for v, a in edges
                             if a == d and v[d] == L//2+1)
                boundary = sum(1 << index[v, a] for v, a in edges
                               if (v[d] == L//2+1) != (move(v, a)[d] == L//2+1))
                assert sheet ^ sheet2 == boundary
            ngraphs += 1
    print(f"XI19–25   {ngraphs} periodic grids, mod-two ranks and independent cuts OK")


def reflection():
    cases = 0
    for d, b in product((2, 3, 4), (0, 1, 3)):
        # A real kernel with exact cyclic spatial symmetry, and a band
        # insertion left nonsymmetric for b > 0.
        v = np.roll(np.eye(d), 1, axis=0)
        t = .71*np.eye(d)+.29*np.ones((d, d))/d
        idx = np.arange(1, d*d+1).reshape(d, d)
        q = np.cos(.7*idx)*np.linalg.matrix_power(t, b)
        L = 48
        R = L-2*b
        def p(m):
            return np.linalg.matrix_power(t, m)
        def c(j):
            return np.trace(q@p(j)@q.T@p(R-j))
        for a in range(d):
            v0 = np.linalg.matrix_power(v, a)
            val = abs(np.trace(q@p(R//2)@v0@q@v0.T@p(R//2)))
            assert val <= c(R//2)+1.e-12
            for j in range(1, R):
                assert c(R//2) <= (c(j)+c(R-j))/2 + 1.e-12
                cases += 1
    # A product of bad-event indicators verifies the worst joint tail
    # and the tilted estimate even under an arbitrarily selected loss.
    tilts = 0
    for k, n in product(range(1, 12), (1, 3, 6)):
        s = np.arange(k+1)
        p = math.exp(-2*n)
        law = np.array([math.comb(k, j)*p**j*(1-p)**(k-j) for j in s])
        close(law.sum(), 1.)
        assert math.log(law@np.exp(n*s)) <= k*math.exp(-n)+1.e-12
        for alpha in (0., .3, 1.1, 3., 10.):
            density = np.exp(alpha*s)
            density /= law@density
            cost = math.log(float(max(density)))
            assert (law*density)@s/k <= cost/(k*n)+math.exp(-n)/n+1.e-12
            tilts += 1
    # Time grids in the two opposite orientations are checked separately.
    grids = 0
    for L in (128, 192, 320, 1024):
        for b in range(L//32+1):
            R = L-2*b
            for side in (0, 1):
                seen = set(range(-1, b+2))
                for j in range(L//4, L//3+1, b+4):
                    h = b+(R-j if side else j)
                    sl = set(range(h-1, h+b+2))
                    assert not sl & seen and max(sl) < L-1
                    seen |= sl
                grids += 1
    print(f"XI27–33   {cases} reflected comparisons, {tilts} tilts, {grids} grids OK")


def orbits():
    # Explicit three-bit actions. One 12-letter example per v, one
    # regular orbit and trivial actions, with independently repeated blocks.
    def dot(x, y):
        return (x & y).bit_count() % 2
    count = 0
    for v in range(1, 8):
        for small, reg, single in product(range(4), range(4), (0, 1, 7)):
            if small+reg+single == 0:
                continue
            types = [[x for x in range(8) if not dot(x, a)]
                     for a in range(1, 8) if dot(v, a)]
            types.append([0, v])
            types = types*small+[[0]]*reg+[list(range(8))]*single
            m = small+reg
            sizes = [8//len(u) for u in types]
            M = sum(sizes)
            assert len(types) == M-7*m
            for x in range(1, 8):
                assert sum(q for q, u in zip(sizes, types) if x in u) == M-8*m
                moved = sum(x not in u for u in types)
                assert moved <= 4*m and 4*moved <= 3*M-20*m
                loss = F(M-len(types)-moved, M)
                assert loss >= max(F(3*m, M), F(12*m, M)-F(3, 4))
                if x == v and not single and (not reg or not small):
                    assert loss == max(F(3*m, M), F(12*m, M)-F(3, 4))
            # Unequal orbit posteriors. Check the actual fine and coarse
            # conditional collision formulas by explicitly expanding labels.
            p = [F(j+1, len(types)*(len(types)+1)//2) for j in range(len(types))]
            for x in (0, v):
                h = [1 if x in u else 2 for u in types]
                fine = [mass*c/q for c, q, mass in zip(h, sizes, p) for _ in range(q//c)]
                assert sum(fine) == 1
                assert sum(y*y for y in fine) == sum(c*mass**2/q for c, q, mass in zip(h, sizes, p))
                assert sum(y*y for y in fine) <= sum(c*mass/q for c, q, mass in zip(h, sizes, p))
            count += 1
    # Nontrivial semidefinite endpoint tables, without a Markov assumption.
    npsd = 0
    for n, d in product(range(2, 15), range(1, 9)):
        rows = [[(i*i+5*j+i*j+7) % 12+1 for j in range(d)] for i in range(n)]
        grams = [[sum(x*y for x, y in zip(u, v)) for v in rows] for u in rows]
        for k in range(1, n+1):
            diag = sum(grams[j][j] for j in range(k))
            assert k*diag >= sum(sum(x[:k]) for x in grams[:k])
            npsd += 1
    print(f"XI35–45,65–66   {count} orbit tables, {npsd} positive subblocks OK")


def kron(seq):
    out = np.ones((1, 1))
    for t in seq:
        out = np.kron(out, t)
    return out


def closure():
    traces = cuts = powers = 0
    for n, q in product((2, 3), (1, 2, 3)):
        states = list(product(range(n), repeat=q))
        next_state = [states.index(y[1:]+y[:1]) for y in states]
        # If x are the last cuts and y the first, connect x_l to y_{l+1}.
        cycle = np.eye(n**q)[next_state].T
        mix = np.ones((n, n))/n
        mask = np.diag([1.]+[0.]*(n-1))
        for a in (.02, .12, .45):
            t = a*np.eye(n)+(1-a)*mix
            s = mask+(np.eye(n)-mask)/8
            k = s@t@s
            roots, vecs = np.linalg.eigh(k)
            kap, principal = roots[-1], vecs[:, -1]
            if principal.sum() < 0:
                principal *= -1
            assert kap >= .25 and roots[-2] <= kap/2
            for gaps in product((1, 3), repeat=q):
                link = [np.linalg.matrix_power(t, g) for g in gaps]
                links = kron(link)@cycle
                direct = np.array([[math.prod(link[j][x[j], y[(j+1) % q]]
                                              for j in range(q)) for y in states] for x in states])
                close(links, direct)
                rr = kron([mask]*q)
                closed = rr@links@rr
                tr = math.prod(np.trace(mask@g@mask) for g in link)
                close(np.linalg.svd(closed, compute_uv=False).sum(), tr)
                for steps in (1, 2, 5):
                    ordinary = np.linalg.matrix_power(t, sum(gaps)+steps*q)
                    close(np.trace(np.linalg.matrix_power(kron([t]*q), steps)@links),
                          np.trace(ordinary))
                    traces += 1
                    center = kron([k/kap]*q)
                    phi = kron([principal[:, None]]*q)[:, 0]
                    b = np.sin(.8+np.arange(len(states))[:, None]*1.5
                               +np.arange(len(states))[None, :]*.7)
                    prob = center*phi[:, None]*phi[None, :]
                    close(prob.sum(), 1.)
                    b -= np.sum(b*prob)
                    var = np.sum(b*b*prob)
                    for angle in (-1/64, 0., 1/64):
                        op = center*np.exp(angle*b-17*angle**2*var)
                        assert np.linalg.norm(op, 2) <= 1+1.e-12
                        val = np.trace(np.linalg.matrix_power(op, steps)@closed)
                        assert abs(val) <= tr+1.e-12
                        cuts += 1
                    if steps == 2 and n == 2 and q <= 2:
                        # Direct sum in the order of the physical circle.
                        c = 0.
                        tilt = np.exp(angle*b-17*angle**2*var)
                        for i, j, w in product(range(len(states)), repeat=3):
                            if any(states[i]) or any(states[w]):
                                continue
                            u = math.prod(t[x, y]*t[y, z]*(1. if not y else 1/64)
                                          for x, y, z in zip(states[i], states[j], states[w]))
                            c += u*direct[w, i]*tilt[i, j]*tilt[j, w]
                        close(c, kap**(steps*q)*val)
                        powers += 1
    # No large q multiplier is lost when each restricted heat trace
    # is bounded by exp(c g)*(1+ell^-2).
    for ell in (10, 100, 1000, 10000):
        q = math.floor(ell**(1/3))
        assert q*math.log1p(ell**-2) < 1
    print(f"XI46–54   {traces} tensor closures, {cuts} tilts, {powers} direct circle sums OK")


def arrays():
    count = 0
    for n in (2, 3, 4):
        for m in range(1, 8):
            p = np.arange(1, n+1, dtype=float)
            p /= p.sum()
            params = np.arange(1, n+1)/(n+1)
            rows = []
            for x in params:
                rows.append([x**k*(1-x)**(m-k) for k in range(m+1)])
            rows = np.asarray(rows)
            multiplicity = np.array([math.comb(m, k) for k in range(m+1)])
            close(rows@multiplicity, 1.)
            mix = p@rows
            post = p[:, None]*rows/mix[None, :]
            close(post.sum(axis=0), 1.)
            col = np.sum(post**2*mix*multiplicity)
            expected = sum(p[j]*sum(rows[j]*post[j]*multiplicity) for j in range(n))
            close(col, expected)
            bound = 0.
            for j, k in combinations(range(n), 2):
                x, y = params[j], params[k]
                aff = math.sqrt(x*y)+math.sqrt((1-x)*(1-y))
                row_aff = np.sqrt(rows[j]*rows[k])@multiplicity
                close(row_aff, aff**m)
                assert 2*(1-row_aff) >= (1-math.exp(-1))*min(1, m*2*(1-aff))-1.e-12
                bound += 2*math.sqrt(p[j]*p[k])*row_aff
                count += 1
            assert 1-col <= bound+1.e-12
    # Grid splits and all ratio exponents quoted under XI64.
    grids = 0
    for length, q, a in product((512, 1032, 2048), range(1, 24), range(1, 4)):
        axis = [j*(2*(length//(2*q))) for j in range(q)]
        assert len(set(axis)) == q
        gaps = [u-l for l, u in zip(axis, axis[1:]+[length])]
        assert min(gaps)*2*q >= length
        assert sum(q**j for j in range(1, a+1)) <= a*q**a
        grids += 1
    for delta in (F(1, 100), F(1, 6), F(1, 4)):
        r = F(1, 3)-delta
        assert r+1 < F(4, 3)
        assert r+1-F(4, 3) < 0
        assert -r/2 == -F(1, 6)+delta/2
    assert F(2, 3)+F(2, 3) == F(4, 3)
    assert F(2, 3)+1 == F(5, 3)
    assert 1+F(1, 3) == F(4, 3)
    assert 1+1-2*F(4, 3) < 0
    print(f"XI55–69   {count} product affinities, {grids} time grids, exact exponents OK")


def controls():
    n = 0
    for i in range(1, 30):
        p = F(1, i+1)
        # Only the rare common flag gives perfect normalized correlation.
        assert p/p == 1 and p < 1
        for x, y in combinations(range(1, 8), 2):
            q = 1-p
            u = p*x+q*y
            assert u*(p*x**3+q*y**3)-(p*x*x+q*y*y)**2 == p*q*x*y*(x-y)**2
            assert p*x*x+q*y*y-u*u == p*q*(x-y)**2
            n += 1
    assert F(2, 4)-1 == -F(1, 2)
    assert F(4, 3)**3 == F(64, 27)
    # Two long-edge limits, a fixed thermal length, a two-rate diffusion.
    for L in (128, 1024, 4096, 32768):
        en = 2*math.asinh(math.sin(math.pi/L))
        assert abs(L*en-2*math.pi) < 25/L**2
        assert 4*math.sin(math.pi/L)**2*math.log(L) < 2/L
        # a_lat=1.  Compare the two limits of Y*E and the thermal thickness.
        assert 2*math.pi-.01 < L*en < 2*math.pi
        assert 0 < 8*en < 16*math.pi/L
        assert F(8, L) == F(1, L//8) and F(8, L) < F(1, 10)
        for v in (0., .1, 1., 2.):
            weights = np.array([.2, .8])*np.exp(-2*v*np.array([1., 3.]))
            u = weights/weights.sum()
            assert u[0] > 0 and u[1] > 0
            mean = u[0]+3*u[1]
            close(-2*(u[0]+9*u[1]-mean**2), -8*u[0]*u[1])
    print(f"XI70–73   {n} exact two-root checks, Haar, flux and UV controls OK")


def seam():
    cols = seams = 0
    basis = np.eye(4, dtype=int)
    axes = list(basis) + [basis[i]+sgn*basis[j]
                          for i, j in combinations(range(4), 2) for sgn in (1, -1)]
    assert len(axes) == 16
    for d, a in product(range(4), range(1, 4)):
        for transverse in combinations(axes, a):
            e = np.array(transverse)
            for selected in combinations([i for i in range(4) if i != d], a):
                mat = e[:, list(selected)]
                n = abs(round(np.linalg.det(mat)))
                if not n:
                    continue
                assert n in (1, 2)
                dual = np.zeros((4, a), dtype=int)
                dual[list(selected)] = np.rint(n*np.linalg.inv(mat)).astype(int)
                assert np.array_equal(e@dual, n*np.eye(a, dtype=int))
                assert not dual[d].any()
                L = 1024
                for q in (2, 5, 11, 25):
                    h = 2*(L//(2*n*q))*dual
                    assert not np.any(h % 2)
                    loc = np.array([j*(e@h) for j in range(q)]) % L
                    assert all(len(set(loc[:, l, l])) == q for l in range(a))
                    assert min(np.diag(e@h))*2*q >= L
                cols += 1
                break
    for n in (2, 4, 6):
        b = np.roll(np.eye(n), n//2, axis=0)
        m = np.ones((n, n))/n
        for alpha in (.1, .3, .92):
            t = alpha*np.eye(n)+(1-alpha)*m
            close(t@b, b@t)
            for mask in range(1, 2**n):
                r = np.diag([(mask >> j) & 1 for j in range(n)])
                g = r@t@t@b@r
                v = np.linalg.svd(g, compute_uv=False).sum()
                z = np.trace(r@t@t@r)
                assert v <= z+1.e-12
                close(np.linalg.norm(r@t)*np.linalg.norm(t@b@r), z)
                if not np.array_equal(r@b, b@r):
                    assert v < z-1.e-12
                seams += 1
    print(f"XI74–77   {cols} independent grids, {seams} twisted closures OK")


def overlaps():
    tables = events = 0
    for a, b, offset in product(range(2, 7), range(2, 7), range(6)):
        vals = np.array([[((i+1)*(j+2)+offset+i*i+j) % 7
                          for j in range(b)] for i in range(a)], dtype=float)
        if np.any(vals.sum(axis=0) == 0) or np.any(vals.sum(axis=1) == 0):
            continue
        r = vals/vals.sum()
        p, q = r.sum(axis=1), r.sum(axis=0)
        weight = np.minimum(r/p[:, None], r/q[None, :])
        close(weight, r/np.maximum(p[:, None], q[None, :]))
        g = (r*weight).sum(axis=1)/p
        dd = 0.
        for i, j in product(range(a), range(b)):
            sd, se = np.zeros_like(r), np.zeros_like(r)
            sd[i] = r[i]/p[i]
            se[:, j] = r[:, j]/q[j]
            dist = np.abs(sd-se).sum()/2
            close(1-dist, weight[i, j])
            dd += r[i, j]*dist
            events += 1
        close(p@g, 1-dd)
        for prob in (r/p[:, None], r/q[None, :]):
            positive = r > 0
            cost = -np.log(prob[positive])
            for k in (1, 2, 4, 8):
                val = (r[positive]*weight[positive])@(cost+math.log(k))
                assert val <= 1/math.e+math.log(k)+1.e-12
                keep = weight[positive] >= 1/k
                assert r[positive]@(keep*cost) <= math.log(k)+1.e-12
        close(np.sum(r*weight), (r*weight).sum(axis=1).sum())
        tables += 1
    print(f"XI78–85,93,95–97   {tables} contingency tables, {events} exact-kernel overlaps OK")


def packing():
    graphs = blocks = 0
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        weights = [F((i*i+2)%7+1, 8) for i in range(n)]
        rates = [F(2*i+1, n*n) for i in range(n)]
        for mask in range(1 << len(edges)):
            pairs = [e for i, e in enumerate(edges) if (mask >> i) & 1]
            near = [{i} for i in range(n)]
            for i, j in pairs:
                near[i].add(j)
                near[j].add(i)
            independent = [v for v in range(1, 1 << n)
                           if all(not ((v >> i) & (v >> j) & 1) for i, j in pairs)]
            alpha = max(v.bit_count() for v in independent)
            best = max(sum(weights[i] for i in range(n) if (v >> i) & 1)
                       for v in independent)
            mass = [sum(rates[j] for j in nei) for nei in near]
            race = sum(weights[i]*rates[i]/mass[i] for i in range(n))
            empirical = sum(weights[i]*rates[i]*min(F(1), 1/(n*mass[i])) for i in range(n))
            assert n*empirical <= race <= best
            assert sum(len(x) for x in near) == n+2*len(pairs) >= n+2*(n-alpha)
            assert alpha >= sum(F(1, len(x)) for x in near)
            graphs += 1
    for n in range(4, 16):
        x = np.arange(n)
        pts = np.sin(x*.7)
        dist = np.abs(pts[:, None]-pts[None, :])
        tr = np.arange(1, n*n+1).reshape(n, n) % (n+1) + 1.
        w = tr@tr.T
        w /= w.sum()
        p = w.sum(axis=1)
        for eta in (.15, .51, .91):
            centers = []
            for i in x:
                if all(dist[i, j] >= eta for j in centers):
                    centers.append(i)
            knots = sorted(set([eta/8, eta/4]+[v for i in centers for v in dist[i]
                                              if eta/8 < v < eta/4]))
            avg = 0.
            for lo, hi in zip(knots, knots[1:]):
                parts = [dist[i] < (lo+hi)/2 for i in centers]
                assert max(sum(parts)) == 1
                loss = sum(w[u][:, ~u].sum() for u in parts)
                avg += (hi-lo)*loss
                diag = sum((p[u].sum()-w[u][:, ~u].sum())/u.sum() for u in parts)
                assert np.trace(w)+1.e-12 >= diag
                assert diag+loss+np.abs(p-1/n).sum()+1.e-12 >= len(parts)/n
                blocks += 1
            assert avg <= (dist*w).sum()+1.e-12
    for q in (1, 2, 4, 8):
        assert q*(q-1) >= 2*(q-1)
    for x in range(4, 68, 4):
        sizes = [1]*(x//2)+[2]*(x//4)
        tr = sum(F(k, x*k) for k in sizes)
        count = sum(F(k*k, x) for k in sizes)
        assert tr == F(3, 4) and count == F(3, 2)
        assert sum(sizes) == x
    print(f"XI86–92,94,98–104   {graphs} exact neighbor graphs, {blocks} Gram partitions OK")


def common_grid():
    bases = tables = 0
    for a in (2, 3):
        units = np.eye(a, dtype=int)
        axes = np.array([units[i]+sign*units[j]
                         for i, j in combinations(range(a), 2) for sign in (-1, 1)])
        subsets = range(len(axes))
        bs = [ix for ix in combinations(subsets, a)
              if abs(round(np.linalg.det(axes[list(ix)]))) in (1, 2)]
        h = max(len(ix) for k in range(1, len(axes)+1)
                for ix in combinations(subsets, k) if np.linalg.matrix_rank(axes[list(ix)]) < a)
        assert len(axes) == 2*(len(axes)-h)
        for weights in product((0, 1, 2), repeat=len(axes)):
            g = max(min(weights[i] for i in ix) for ix in bs)
            assert (len(axes)-h)*(2-g) <= sum(2-z for z in weights)
            tables += 1
        for q in (3, 5, 9):
            slots = np.array(list(product(range(q), repeat=a)))
            pos = 2*np.rint(1024*slots/(2*q))
            for ix in bs:
                m = axes[list(ix)]
                assert len(set(map(tuple, (slots@m.T) % q))) == q**a
                assert np.max(abs(pos@m.T-1024*(slots@m.T)/q)) <= 2+1.e-12
                bases += 1
    print(f"XI105–107   {bases} odd-grid reorderings, {tables} weighted basis tables OK")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("The local Mathlib cache is required for --lean")
    source = HERE / "Audit.lean"
    code = source.read_text()
    assert not re.search(r"\b(?:sorry|admit|axiom|unsafe)\b", code)
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    claims = set(re.findall(r"^theorem (\w+)", code, re.M))
    used = dict(re.findall(r"'Intact177\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout))
    for name in re.findall(r"'Intact177\.(\w+)' does not depend on any axioms", result.stdout):
        used[name] = ""
    assert set(used) == claims and len(claims) == 100
    assert all(not names or set(names.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for names in used.values())
    print(f"Lean 4.32.0   {len(claims)} finite proofs, warnings fatal, standard axioms only OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions require ordinary Python without -O")
    docs()
    geometry()
    general_quaternion()
    integral()
    topology()
    reflection()
    orbits()
    closure()
    arrays()
    controls()
    seam()
    overlaps()
    packing()
    common_grid()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
