"""Exact finite tests for neutral annular observations. No Wilson sampling."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import asinh, cos, floor, fsum, isqrt, log, pi, prod, sin, tanh
import os
from pathlib import Path
import random
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def rational(x):
    if type(x) not in (int, str, F):
        raise ValueError("Numbers must be integers or rational strings")
    return F(x)


def probability(row):
    row = tuple(map(rational, row))
    if not row or min(row) < 0 or sum(row) <= 0:
        raise ValueError("Nonnegative entries and positive row sum required")
    return tuple(x/sum(row) for x in row)


def root_bounds(x, bits=112):
    if x < 0:
        raise ValueError("Negative radicand")
    v, w = isqrt(x.numerator), isqrt(x.denominator)
    if v*v == x.numerator and w*w == x.denominator:
        return F(v, w), F(v, w)
    scale = 1 << bits
    lo = isqrt((x.numerator*scale*scale)//x.denominator)
    return F(lo, scale), F(lo+1, scale)


def hellinger_bounds(p, q):
    # Squared distance with range [0,2]. Equalities at rational roots are exact.
    ab = [root_bounds(a*b) for a, b in zip(p, q, strict=True)]
    return max(0, 2-2*sum(b for _, b in ab)), 2-2*sum(a for a, _ in ab)


def panel_mass(obj):
    tab = [tuple(map(rational, z)) for z in obj["table"]]
    laws = [probability(row) for row in tab]
    p = probability(map(sum, tab))
    d2 = rational(obj["radius2"])
    x, tau = rational(obj["X"]), rational(obj["tau"])
    if not 0 < d2 < 2 or x <= 0 or not 0 < tau < 1:
        raise ValueError("Use 0 < radius2 < 2, X > 0, 0 < tau < 1")
    w0, w1 = [], []
    for a in laws:
        intervals = [hellinger_bounds(a, b) for b in laws]
        w0.append(sum(z for z, (_, r) in zip(p, intervals) if r <= d2))
        w1.append(sum(z for z, (l, _) in zip(p, intervals) if l <= d2))
    def degree(w):
        return max(1, floor(x*w/(1-tau)**2))
    def alpha(mass):
        return sum(t/degree(w) for t, w in zip(p, mass))
    return {"mass_lower": w0, "mass_upper": w1,
            "alpha_lower": alpha(w1), "alpha_upper": alpha(w0)}


def shell_table(obj):
    # Records encode one common condition and the two observation letters.
    data = defaultdict(lambda: defaultdict(F))
    k = rational(obj["kappa"])
    if k < 1:
        raise ValueError("Use kappa >= 1")
    for m, s, t, z in obj["rows"]:
        v = rational(z)
        if v < 0:
            raise ValueError("Negative weights are invalid")
        if v:
            data[m][s, t] += v
    count = sum(sum(row.values()) for row in data.values())
    if not count:
        raise ValueError("Positive total weight required")
    out = {name: F(0) for name in ("theta", "tail", "lambda_tail", "singular")}
    for row in data.values():
        mass = sum(row.values())
        p = {z: w/mass for z, w in row.items()}
        a, b = defaultdict(F), defaultdict(F)
        for (s, t), w in p.items():
            a[s] += w
            b[t] += w
        for (s, t), w in p.items():
            scale = mass/count
            lam = w/(a[s]*b[t])
            out["lambda_tail"] += scale*w*(lam > k)
            inverse, diag = F(0), F(0)
            for (u, v), y in p.items():
                xy = p.get((u, t), 0)*p.get((s, v), 0)
                out["theta"] += scale*max(F(0), w*y-k*xy)
                out["tail"] += scale*w*y*(w*y > k*xy)
                if xy:
                    assert w*y/xy == lam*(y/(a[u]*b[v]))/(
                        (p[u, t]/(a[u]*b[t]))*(p[s, v]/(a[s]*b[v])))
                else:
                    out["singular"] += scale*w*y
                inverse += lam*xy/w
                diag += y*p.get((s, v), 0)/(a[s]*b[v])
            assert inverse <= 1 and diag == 1
            if len(p) == len(a)*len(b):
                assert inverse == 1
    assert 0 <= out["singular"] <= out["theta"] <= out["tail"] <= 1
    return out


def envelope(obj):
    # The first two indices on each side are the two meridian signs of
    # sample 1. The last two are the signs of sample 2.
    z = [list(map(rational, row)) for row in obj["Z"]]
    if len(z) != 4 or any(len(row) != 4 or min(row) <= 0 for row in z):
        raise ValueError("Z must be a strictly positive four-by-four array")
    idx = list(product(range(2), range(2), range(2, 4), range(2, 4)))
    ratios = [z[i][j]*z[k][l]/(z[i][l]*z[k][j]) for i, j, k, l in idx]
    out = {"min": min(ratios), "max": max(ratios)}
    if "left" not in obj and "right" not in obj:
        return out
    a, b = (list(map(rational, obj[name])) for name in ("left", "right"))
    if len(a) != 4 or len(b) != 4 or min(a+b) <= 0:
        raise ValueError("left and right each require four positive factors")
    def block(r, s):
        return sum(a[i]*z[i][j]*b[j] for i in range(r, r+2) for j in range(s, s+2))
    direct = block(0, 0)*block(2, 2)/(block(0, 2)*block(2, 0))
    weights = probability(a[i]*b[l]*z[i][l]*a[k]*b[j]*z[k][j] for i, j, k, l in idx)
    assert direct == sum(p*q for p, q in zip(weights, ratios))
    assert min(ratios) <= direct <= max(ratios)
    out["direct"] = direct
    return out


def envelope_cases():
    rng = random.Random(411)
    for _ in range(20):
        z = [[F(rng.randint(1, 19), rng.randint(1, 8)) for _ in range(4)] for _ in range(4)]
        a, b = [[rng.randint(1, 9) for _ in range(4)] for _ in range(2)]
        val = envelope({"Z": z, "left": a, "right": b})
        for i, j in product(range(2), repeat=2):
            new = [[z[s ^ i][t ^ j] for t in range(4)] for s in range(4)]
            assert envelope({"Z": new, "left": [a[s ^ i] for s in range(4)],
                             "right": [b[t ^ j] for t in range(4)]}) == val
    def test_example(a):
        return envelope({"Z": [[7 if i == j == 0 else 1 for i in range(4)]
                                for j in range(4)], "left": a, "right": [1]*4})
    one = test_example([1, 1, 1, 1])
    four = test_example([4, 1, 1, 1])
    assert one["min"] == four["min"] == 1 and one["max"] == four["max"] == 7
    assert one["direct"] == F(5, 2) and four["direct"] == F(17, 5)
    print("Annulus    all 16 lifted ratios, positive exterior factors and reference flips")


def gf2rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length()-1
            if i in pivots:
                row ^= pivots[i]
            else:
                pivots[i] = row
                break
    return len(pivots)


def product_complex(links, cores, n=3):
    # Base graph times a periodic y,z grid. At the ends of an open strip
    # the radial links are present while the tangential torus is omitted.
    edges, faces = set(), []
    def edge(a, b):
        e = tuple(sorted((a, b)))
        edges.add(e)
        return e
    def face(a, b, c, d):
        faces.append([edge(a, b), edge(b, c), edge(c, d), edge(d, a)])
    for y, z in product(range(n), repeat=2):
        u, v = (y+1) % n, (z+1) % n
        for a in cores:
            face((a, y, z), (a, u, z), (a, u, v), (a, y, v))
        for a, b in links:
            edge((a, y, z), (b, y, z))
            if a in cores and b in cores:
                for i, j in ((u, z), (y, v)):
                    face((a, y, z), (b, y, z), (b, i, j), (a, i, j))
    return edges, faces


def betti(graph, frozen=None):
    edges, faces = graph
    verts = set(v for e in edges for v in e)
    fixed = set() if frozen is None else frozen[0]
    fixed_verts = set(v for e in fixed for v in e)
    active = {e: 1 << i for i, e in enumerate(sorted(edges-fixed))}
    masks = [sum(active.get(e, 0) for e in f) for f in faces]
    sites = {v: 0 for v in verts-fixed_verts}
    for (a, b), mask in active.items():
        if a in sites:
            sites[a] ^= mask
        if b in sites:
            sites[b] ^= mask
    assert all((s & f).bit_count() % 2 == 0 for s in sites.values() for f in masks)
    return len(active)-gf2rank(masks)-gf2rank(sites.values())


def topology():
    # Unequal perimeter lengths are immaterial. Each radial corridor has
    # two interior transverse layers, excluding the contact edges.
    for b in (1, 2, 3):
        r = 2*b
        left = list(range(2*r))
        right = list(range(2*r, 4*r+2))
        def cycle(v):
            return list(zip(v, v[1:]+v[:1]))
        paths = [[left[2*i], 100+2*i, 101+2*i, right[2*i]] for i in range(r)]
        links = [e for path in paths for e in zip(path, path[1:])]
        core = {v for path in paths for v in path[1:-1]}
        m = product_complex(links, core)
        assert betti(m) == 2*r
        for shell in (left, right):
            only = product_complex(cycle(shell), set(shell))
            joined = product_complex(cycle(shell)+links, set(shell)|core)
            assert betti(only) == 3 and betti(joined) == 3
            assert betti(joined, m) == r
        joint = product_complex(cycle(left)+cycle(right)+links, set(left+right)|core)
        assert betti(joint) == r+3
        first = product_complex([e for j in range(b) for e in
                                 ((3*j, 3*j+1), (3*j+1, 3*j+2))], set(range(3*b)))
        assert betti(first) == 2*b
        assert 2**(2*r-2)*2**(2*r) == 2**(8*b-2)
        assert 16*2**(2*b)*2**(2*r) == 2**(6*b+4)
    for length in range(128, 1050, 8):
        a, c = 9*length//32, 11*length//32
        assert length//4 < a < c < 3*length//8 and c-a >= 3
        for sign in (-1, 1):
            assert all(0 < (3*length//4+sign*k) % length < length//2
                       for k in range(a, c+1))
    print("Topology   GF(2) ranks on both shells, contacts and strips for b=1,2,3")


def quaternion(a, b):
    w, x, y, z = a
    r, s, t, u = b
    return (w*r-x*s-y*t-z*u, w*s+x*r+y*u-z*t,
            w*t+y*r+z*s-x*u, w*u+z*r+x*t-y*s)


def inv(a):
    return (a[0], *(-x for x in a[1:]))


def word(*qs):
    out = (1, 0, 0, 0)
    for q in qs:
        out = quaternion(out, q)
    return out


def frames():
    axes = [tuple(F(j == i)*F(4, 5) if j else F(3, 5) for j in range(4))
            for i in range(1, 4)]
    g, h = axes[:2]
    e = word(*axes)
    left = [word(g, u, inv(g)) for u in axes]
    right = [word(h, u, inv(h)) for u in axes]
    f = word(g, e, inv(h))
    assert word(e, inv(e)) == (1, 0, 0, 0)
    assert word(*axes)[0] == word(*left)[0] != word(*axes[::-1])[0]
    assert word(*axes)[0] == F(3, 5)**3-F(4, 5)**3
    for i, j in product(range(3), repeat=2):
        x = word(axes[i], e, axes[j], inv(e))[0]
        assert x == word(left[i], f, right[j], inv(f))[0]
        assert x == word(left[i], tuple(-v for v in f), right[j],
                         tuple(-v for v in inv(f)))[0]
        assert word(axes[i], axes[j])[0] == F(9, 25)-F(16, 25)*(i == j)
    print("Frames     exact unit quaternions, oriented triples, nine transport entries")


def conditioning_case(seed):
    rng = random.Random(seed)
    # m is one missing condition bit. s,t each encode a visible bit and a lift.
    # A strictly positive U,X -- S -- T -- V,Y chain is built at fixed m.
    bits, symbols = range(2), range(4)
    pc = [F(2, 5), F(3, 5)]
    def raw(n):
        return probability(rng.randint(1, 9) for _ in range(n))
    base = [raw(16) for _ in bits]
    left, right = [[raw(4) for _ in range(8)] for _ in bits]
    d = {}
    for c, s, t, u, v, x, y in product(bits, symbols, symbols, bits, bits, bits, bits):
        d[c, s, t, u, v, x, y] = pc[c]*base[c][4*s+t]*left[4*c+s][2*u+x]*right[4*c+t][2*v+y]
    assert sum(d.values()) == 1
    def project(positions, coarse=False):
        mass = defaultdict(F)
        for z, val in d.items():
            a = tuple(z[i]//2 if coarse and i in (1, 2) else z[i] for i in positions)
            mass[a] += val
        return mass
    cs, ct, cst = (project(k) for k in ((0, 1), (0, 2), (0, 1, 2)))
    s0, t0, st0 = (project(k, True) for k in ((1,), (2,), (1, 2)))
    cv, csv, ctu = (project(k) for k in ((0, 4), (0, 1, 4), (0, 2, 3)))
    rest = (0, 3, 4)
    h, hs, ht, hst, hx, hy, hxy = [project(rest+k) for k in
                                    ((), (1,), (2,), (1, 2), (5,), (6,), (5, 6))]
    aavg = bavg = raavg = mean = F(0)
    rowtilt = defaultdict(F)
    rhs = F(0)
    for (c, s, t, u, v, x, y), prob in d.items():
        i, j = s//2, t//2
        z = (c, u, v)
        lh = hst[z+(s, t)]*h[z]/(hs[z+(s,)]*ht[z+(t,)])
        lm = cst[c, s, t]*pc[c]/(cs[c, s]*ct[c, t])
        lc = st0[i, j]/(s0[i,]*t0[j,])
        rv = (cv[c, v]/pc[c])/(csv[c, s, v]/cs[c, s])
        ru = (h[z]/cv[c, v])/(ctu[c, t, u]/ct[c, t])
        assert lh == lm*rv*ru
        a = pc[c]/(cs[c, s]/s0[i,])*rv
        b = 1/(ct[c, t]/t0[j,])*ru
        assert lh/lc == cst[c, s, t]/st0[i, j]*a*b <= a*b
        r = hxy[z+(x, y)]*h[z]/(hx[z+(x,)]*hy[z+(y,)])
        tilt = r/lh
        rowtilt[z+(s,)] += prob*tilt
        aavg += prob*a
        bavg += prob*b
        raavg += prob*tilt*a
        mean += prob*r/lc
        rhs += prob*root_bounds(r/lc)[1]
    assert rowtilt == hs
    assert aavg == raavg == 2 and bavg == 4
    assert rhs**2 <= raavg*bavg and mean > 0
    return mean


def pressure():
    for seed in (181, 588, 913, 1701):
        conditioning_case(seed)
    for n in (2, 19, 10**60):
        q = probability([1, n, 0])
        for row in ([1, 1, 1], [n, 1, 0], [0, 0, n], [1, n, 2]):
            pi = probability(row)
            assert sum(t*(v/t) for t, v in zip(q, pi) if t) <= 1
            for scale in (1, 2, 5, 10, 10**20):
                assert sum(t for t, v in zip(q, pi) if v > scale*t) <= F(1, scale)
        assert sum(x for x in q if x and x < F(1, n+1)) == 0
    # A single shared bit can carry divergent odds after all local
    # observations become constant. Conditioning can exhibit the same failure.
    for n in (8, 31, 101, 1009):
        rows = [[c, i, j, n if i ^ j == c else 1]
                for c, i, j in product(range(2), repeat=3)]
        raw = shell_table({"kappa": n, "rows": rows})
        blind = shell_table({"kappa": n, "rows": [[0, *r[1:]] for r in rows]})
        erased = shell_table({"kappa": n, "rows": [[c, 0, 0, z] for c, _, _, z in rows]})
        assert raw["tail"] == F(n*n, 2*(n+1)**2)
        assert raw["theta"] == F(n*n-n, 2*(n+1)**2)
        assert blind["tail"] == erased["tail"] == 0
        assert raw["lambda_tail"] == 0
    common = shell_table({"kappa": 1000, "rows": [[0, 1, 1, 1], [0, 0, 0, 1]]})
    assert common["singular"] == common["theta"] == F(1, 2)
    # A likelihood ratio tending up under a joint law tends down under the
    # corresponding product. The exchange denominator then pays twice.
    for n in (4, 8, 16, 32, 64):
        p_diag = F(n-1, n)
        q_diag = F(1, n)
        hi, lo = p_diag/q_diag, (1-p_diag)/(1-q_diag)
        for eps, bound in ((F(1, 2), F(3, 4)), (F(1), F(n, 2)),
                           (F(1, n), F(n+1)), (F(1, n*n), F(2))):
            q_upper = q_diag*(hi > eps)+(1-q_diag)*(lo > eps)
            p_lower = p_diag*(hi <= bound)+(1-p_diag)*(lo <= bound)
            assert q_upper <= p_lower/eps+1/bound
        assert (hi/lo)**2/n**2 >= (n-2)**2
    # An exact key split. The one-half mass is 1/m, the conditional
    # posterior gain is n. Changing m,n leaves the folded factorization intact.
    for m, n in ((1, 13), (13, 1), (3, 5), (4, 4)):
        x = m*n
        tab = [[int(i == j) for j in range(m)] for i in range(m)]
        out = panel_mass({"table": tab, "radius2": "1/64", "tau": "1/1000", "X": x})
        assert out["mass_lower"] == out["mass_upper"] == [F(1, m)]*m
        assert out["alpha_lower"] == out["alpha_upper"] == F(1, n)
        law = defaultdict(F)
        for i, j, key in product(range(m), range(n), range(n)):
            law[i, key, (key+j) % n] += F(1, m*n*n)
        assert set(law.values()) == {F(1, m*n*n)}
        for i, k, l in law:
            assert sum(law[i, k, b] for b in range(n))/law[i, k, l] == n
            assert law[i, k, l]*m == F(1, n)**2
    assert hellinger_bounds([F(1, 9), F(8, 9)], [F(4, 9), F(5, 9)])[0] > F(1, 9)
    print("Lifts      exact two-sided tilts, crossed-bit obstruction, folded key splits")


def support_graph():
    # Exhaust all 3x3 supports, all deterministic midpoint laws with
    # positive edge weights in {1,2}, including non-cliques.
    loc = list(product(range(3), repeat=2))
    cases = 0
    for z in product(range(3), repeat=len(loc)):
        total = sum(z)
        if not total:
            continue
        rows, cols = [0]*3, [0]*3
        edge = [(i, j, k) for (i, j), k in zip(loc, z) if k]
        for i, j, _ in edge:
            rows[i] += 1
            cols[j] += 1
        one = sum(k*l for i, j, k in edge for a, b, l in edge if (i == a) ^ (j == b))
        cap = sum(k*(6-6//max(rows[i], cols[j])) for i, j, k in edge)
        assert 6*one <= total*cap
        cases += 1
    assert cases == 3**9-1
    for i in range(9):
        p = F(i, 8)
        assert 1-2*p+2*p**2 >= F(1, 2)
    assert F(2, 3)*F(1, 4)-F(1, 3)/2 == F(1, 4)-F(3, 2)*F(1, 6) == 0
    for sizes in product((1, 2, 4, 8), repeat=3):
        for weights in product(range(1, 5), repeat=3):
            q = probability(weights)
            sq = sum(v*v/s for v, s in zip(q, sizes))
            occupied = sum(v/s for v, s in zip(q, sizes))
            assert F(1, sum(sizes)) <= sq
            assert sum(v*(1-v) for v in q) <= max(sizes)*(occupied-sq)
            assert min(F(1, s)-F(1, s+1) for s in sizes) >= F(1, 72)
    print(f"Support    {cases} paired tables, clique costs and 4096 weighted orbit laws")


def threshold_gap(groups, weights):
    # The same marginal on both sides. The second pair shares a condition.
    def win(left, right):
        return sum(p*q for i, p in left for j, q in right if i+j > 0)
    h = [sum((p for i, p in g if i > 0), F(0)) for g in groups]
    assert sum(weights) == 1 and all(sum(p for _, p in g) == 1 for g in groups)
    same = sum(w*win(g, g) for w, g in zip(weights, groups))
    free = sum(w*v*win(g, j) for w, g in zip(weights, groups)
               for v, j in zip(weights, groups))
    grid = sorted({F(0), F(1), *h})
    defect = F(0)
    for a, b in zip(grid, grid[1:]):
        g = sum((w for w, v in zip(weights, h) if v <= a), F(0))
        defect += ((b-g)**3-(a-g)**3)/3
    own = sum(v*w*(1-w) for v, w in zip(weights, h))
    across = sum(v*w*abs(i-j) for i, v in zip(h, weights)
                 for j, w in zip(h, weights))/2
    assert own+across == F(1, 3)-defect
    assert same-free <= own+across
    return 1+free-same


def threshold_cases():
    rng = random.Random(181)
    for _ in range(24):
        n = rng.randint(1, 5)
        groups = [list(zip(range(-3, 4), probability(rng.randint(1, 12) for _ in range(7))))
                  for _ in range(n)]
        threshold_gap(groups, probability(rng.randint(1, 11) for _ in range(n)))
    for n in (1, 2, 8, 16, 64):
        groups = []
        for i in range(n):
            h = F(2*i+1, 2*n)
            k = 2*(n-i)
            groups.append([(k, h), (1-k, 1-h)])
        gap = threshold_gap(groups, [F(1, n)]*n)
        assert gap == F(2, 3)+F(1, 12*n*n)+F(2*n*n+1, 12*n**3)
    print("Threshold  conditional double sampling, sharp 2/3 comparison and its remainder")


def controls():
    v1, v3 = [1/tanh(pi*s/32) for s in (1, 3)]
    for colors in (1, 3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**colors < 1
    assert F(4, 3)**3 == F(64, 27)
    for n in (64, 256, 512):
        eg, pred = [], []
        for ratio in (1, 2, 8, 32, 128):
            d = 4*sin(pi/(n*ratio))**2
            eg.append(2*n*asinh(sin(pi/(n*ratio))))
            den = fsum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
            pred.append(2/d/den)
        assert 2*eg[0] < 4*pi < 32 and eg[-1] < 1/16
        assert all(a > b for a, b in zip(eg, eg[1:]))
        assert all(a < b for a, b in zip(pred, pred[1:]))
        assert pred[0] <= 2/3 and 1-1/4096 < pred[-1] < 1
    assert 2-40*F(1, 20) == 0
    for t in (F(1, 4), F(3, 7), F(4, 5)):
        assert (1+3*t)*(1+3*t**3)-(1+3*t*t)**2 == 3*t*(1-t)**2 > 0
        for n in range(1, 7):
            z = c = F(0)
            for spin in product((-1, 1), repeat=n+1):
                v = prod(1+t*i*j for i, j in zip(spin, spin[1:]))
                z += v
                c += v*spin[0]*spin[-1]
            assert c/z == t**n > t**(n+1)
    assert abs(8*sin(pi/4)**2-4) < 1e-14
    assert all(4*sin(pi/n)**2 < 1/log(n) for n in (64, 1024, 8192))
    for a, b, u, v in product(range(1, 5), repeat=4):
        assert (a+b)*(a*u*u+b*v*v)-(a*u+b*v)**2 == a*b*(u-v)**2
    print("Controls   U(1), Maxwell aspect ratios, thermal traces, Ising, bare scale")


def audit():
    doc = (ROOT/"README.md").read_text()
    tags = [int(s) for s in re.findall(r"\\tag\{NZ(\d+)\}", doc)]
    assert tags == list(range(1, 37)), tags
    extra = re.findall(r"\\tag\{NZ(\d+[a-z]+)\}", doc)
    assert extra == (["11"+c for c in "abc"] + ["24"+c for c in "abc"]
                     + ["29"+c for c in "abcde"] + ["32"+c for c in "abcde"])
    assert doc.count(r"\(") == doc.count(r"\)") and doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for u in links:
        assert (ROOT/u.split("#")[0]).is_file(), u
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    calls = re.findall(r"^#print axioms Centre181\.(\w+)", src, re.MULTILINE)
    assert names == calls and len(names) == len(set(names)) > 0
    print(f"Audit      {len(tags)+len(extra)} tagged formulas, {len(links)} links, {len(names)} proofs")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Read-only Mathlib cache not present")
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Centre181\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Centre181\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0  {len(deps)} declarations, no warnings, dependencies checked")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lean", action="store_true")
    opts = ap.add_mutually_exclusive_group()
    opts.add_argument("--panel", metavar="FILE", help="Panel law, - for stdin")
    opts.add_argument("--shell", metavar="FILE", help="Conditional shell table, - for stdin")
    opts.add_argument("--envelope", metavar="FILE", help="Meridian lift table, - for stdin")
    args = ap.parse_args()
    path = args.panel or args.shell or args.envelope
    if path:
        obj = json.loads(sys.stdin.read() if path == "-" else Path(path).read_text())
        report = panel_mass if args.panel else shell_table if args.shell else envelope
        print(json.dumps(report(obj), default=str))
        if not args.lean:
            return
    names = audit()
    topology()
    frames()
    envelope_cases()
    pressure()
    support_graph()
    threshold_cases()
    controls()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()
