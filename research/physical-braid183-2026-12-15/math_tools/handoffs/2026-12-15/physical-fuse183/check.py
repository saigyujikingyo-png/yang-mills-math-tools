"""Finite controls for fused Wilson cuts. No updates of fields or files."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import asinh, cos, fsum, isqrt, log, pi, prod, sin, tanh
import os
from pathlib import Path
import random
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
RNG = random.Random(183)
THRESHOLDS = (Q(1, 4), Q(3, 2), Q(3), Q(6))


def exact(x):
    if type(x) not in (int, str, Q):
        raise ValueError("Use integers or rational strings")
    return Q(x)


def probabilities(rows, *, full=False):
    if not rows or not rows[0] or any(len(r) != len(rows[0]) for r in rows):
        raise ValueError("Need a nonempty rectangular table")
    a = tuple(tuple(map(exact, row)) for row in rows)
    z = sum(map(sum, a))
    if z <= 0 or min(map(min, a)) < 0 or (full and min(map(min, a)) <= 0):
        raise ValueError("Check positivity of joint weights")
    return tuple(tuple(t/z for t in row) for row in a)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v, strict=True))


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def transpose(a):
    return tuple(zip(*a, strict=True))


def matmul(a, b):
    cols = transpose(b)
    return tuple(tuple(dot(x, y) for y in cols) for x in a)


def power(a, n):
    b = tuple(tuple(Q(i == j) for i in range(len(a))) for j in range(len(a)))
    for _ in range(n):
        b = matmul(b, a)
    return b


def shifted(a, s):
    return [[t-s*(i == j) for j, t in enumerate(row)] for i, row in enumerate(a)]


def inertia_positive(a):
    """Number of strictly positive eigenvalues by rational symmetric elimination."""
    a = [list(map(exact, row)) for row in a]
    count = 0
    while a:
        m = len(a)
        i = next((k for k in range(m) if a[k][k]), None)
        if i is not None:
            w = a[i][i]
            count += w > 0
            keep = [k for k in range(m) if k != i]
            a = [[a[r][s]-a[r][i]*a[i][s]/w for s in keep] for r in keep]
            continue
        pair = next(((r, s) for r, s in combinations(range(m), 2) if a[r][s]), None)
        if pair is None:
            break
        i, j = pair
        count += 1
        keep = [k for k in range(m) if k not in pair]
        w = a[i][j]
        a = [[a[r][s]-(a[r][i]*a[j][s]+a[r][j]*a[i][s])/w
              for s in keep] for r in keep]
    return count


def sqrt_lower(x, q):
    return Q(isqrt(x.numerator*q*q//x.denominator), q)


def spectrum(data):
    p = probabilities(data["table"])
    X, bits = exact(data["X"]), data.get("bits", 48)
    if X <= 0 or type(bits) is not int or bits not in range(2, 513):
        raise ValueError("Need X > 0 and 2 <= bits <= 512")
    q = 1 << bits
    r = tuple(tuple(sqrt_lower(t, q) for t in row) for row in p)
    return root_counts(r, X, q, THRESHOLDS)


def root_counts(r, X, q, thresholds):
    if len(r) > len(r[0]):
        r = transpose(r)
    err = 2*X*Q(isqrt(len(r)*len(r[0])-1)+1, q)
    b = matmul(r, transpose(r))
    b = [[X*x for x in row] for row in b]
    tails = [(inertia_positive(shifted(b, t+err)), inertia_positive(shifted(b, t-err)))
             for t in thresholds]
    tails.append((0, 0))
    bounds = {str(1 << i): (max(0, a-d), b0-c)
              for i, ((a, b0), (c, d)) in enumerate(zip(tails, tails[1:]))}
    return {"error_X_Gram": err, "tails": tails[:-1], "counts": bounds}


def character(chi, v):
    return (-1)**((chi & v).bit_count() % 2)


def posterior(weights):
    if not isinstance(weights, (tuple, list)) or len(weights) != 8:
        raise ValueError("Give eight weights")
    row = probabilities([weights])[0]
    rho = {c: sum(w*character(c, v) for v, w in enumerate(row)) for c in range(1, 8)}
    group = tuple(h for h in range(8)
                  if all(character(c, h) > 0 or 2*abs(rho[c]) <= 1 for c in rho))
    dist = min(sum(abs(p-Q((v ^ g) in group, len(group)))
                   for v, p in enumerate(row))/2 for g in range(8))
    return {"rho": rho, "stabilizer": group, "distance": dist}


def twists(data):
    """Enclose seven odd spectra. Invert the incidence matrix after rounding."""
    a = [[[exact(t) for t in cell] for cell in row] for row in data["weights"]]
    if any(len(c) != 8 or min(c) < 0 for row in a for c in row):
        raise ValueError("Give nonnegative weights for the eight relative twists")
    raw = [[sum(c) for c in row] for row in a]
    neutral = spectrum({**data, "table": raw})
    X, q, total = exact(data["X"]), 1 << data.get("bits", 48), sum(map(sum, raw))
    result = {"neutral": neutral["counts"], "odd": {}, "odd_rank": {}}
    for chi in range(1, 8):
        def odd_root(c):
            u = sum(x for v, x in enumerate(c) if character(chi, v) > 0)
            return (sqrt_lower(2*u/total, q)-sqrt_lower(2*(sum(c)-u)/total, q))/2
        b = tuple(tuple(odd_root(c) for c in row) for row in a)
        s = root_counts(b, X, q, THRESHOLDS[:3])
        result["odd"][chi] = s["counts"]
        result["odd_rank"][chi] = s["tails"][0]
    if any(x != y for row in result["odd"].values() for x, y in row.values()):
        return result
    M = result["odd"]
    planes = {c: row["1"][0] for c, row in M.items()}
    lines = {}
    for v in range(1, 8):
        lines[v] = sum((3*int(character(c, v) > 0)-1)*Q(row["2"][0], 6)
                       for c, row in M.items())
    result["estimates"] = {
        "full": neutral["counts"]["1"],
        "planes_by_character": planes,
        "lines_by_generator": lines,
        "zero": sum(Q(row["4"][0], 7) for row in M.values())}
    return result


def positive_part(x):
    return max(Q(0), x)


def compare_table(data):
    rows = tuple(map(tuple, data["rows"]))
    first, second = [probabilities(data[k]) for k in ("first", "second")]
    margins = tuple(map(sum, first))
    if (len(rows) != len(first) or len(set(rows)) != len(rows)
            or any(len(t) != 2 for t in rows)
            or tuple(map(sum, second)) != margins or min(margins) <= 0):
        raise ValueError("Give distinct pairs W and two tables with identical positive W margins")

    def endpoints(p, side):
        col = list(map(sum, transpose(p)))
        index = [row[side] for row in rows]
        grouped = {a: tuple(map(sum, transpose([r for x, r in zip(index, p, strict=True)
                                                 if x == a]))) for a in set(index)}
        out = []
        for x, mass in zip(index, margins, strict=True):
            g = grouped[x]
            out.append([mass*sum(b*h/z for b, h, z in zip(g, r, col, strict=True) if z)
                        /sum(g) for r in p])
        assert tuple(map(sum, out)) == tuple(map(sum, transpose(out))) == margins
        return out

    a, b = endpoints(first, 0), endpoints(second, 1)
    return sum(abs(x-y) for r, s in zip(a, b, strict=True) for x, y in zip(r, s, strict=True))/2


def panel_test(data):
    p = probabilities(data["table"], full=True)
    rows, cols = tuple(map(tuple, data["rows"])), tuple(map(tuple, data["columns"]))
    k, l, w = map(exact, data["levels"])
    if (min(k, l, w) < 1 or len(rows) != len(p) or len(cols) != len(p[0])
            or len(rows) != len(set(rows)) or len(cols) != len(set(cols))
            or any(len(z) != 2 or any(type(i) is not int for i in z) for z in rows+cols)):
        raise ValueError("Give unique integer pairs for both indices and three levels >= 1")
    margins = defaultdict(Q), defaultdict(Q)
    for x, r in enumerate(rows):
        for y, c in enumerate(cols):
            for i in (0, 1):
                margins[i][r[i], c[i]] += p[x][y]
    totals = [Q(0) for _ in range(4)]
    for x, u, y, v in product(range(len(rows)), range(len(rows)),
                               range(len(cols)), range(len(cols))):
        z = p[x][y]*p[u][v]
        D = z/(p[x][v]*p[u][y])
        d = []
        for i, m in enumerate(margins):
            a, b = rows[x][i], rows[u][i]
            c, e = cols[y][i], cols[v][i]
            d.append(m[a, c]*m[b, e]/(m[a, e]*m[b, c]))
        excess = D/d[0]/d[1]
        tests = [positive_part(1-threshold/ratio) for threshold, ratio in
                 ((k*l*w, D), (k, d[0]), (l, d[1]), (w, excess))]
        assert tests[0] <= sum(tests[1:])
        for i, t in enumerate(tests):
            totals[i] += z*t
    return dict(zip(("fused", "first", "second", "excess"), totals, strict=True))


def path(L, corners):
    out = [tuple(k % L for k in corners[0])]
    for (a, b), (c, d) in zip(corners, corners[1:]):
        assert (a == c) != (b == d)
        n = abs(a-c)+abs(b-d)
        out.extend(((a+k*((c-a)//n)) % L, (b+k*((d-b)//n)) % L)
                   for k in range(1, n+1))
    return out


def two_caps(L):
    assert L % 32 == 0
    h = L//32
    def scaled(points):
        return path(L, [(a*h, b*h) for a, b in points])

    # All coordinates in this function are (x,t).
    top = (scaled([(3, 9), (13, 9)]), scaled([(13, 9), (13, 11), (35, 11), (35, 9)]))
    low = (scaled([(19, -9), (29, -9)]),
           scaled([(29, -9), (29, -11), (51, -11), (51, -9)]))
    for (a, b), x in zip((top, low), (8*h, 24*h), strict=True):
        assert set(a) & set(b) == {a[0], a[-1]} and b[-1] == a[0] and b[0] == a[-1]
        for side, u, r in ((a, x, 9*h), (b, (x+16*h) % L, 11*h)):
            dist = lambda z: min(z % L, (-z) % L)
            assert all(max(dist(i-u), dist(t)) == r for i, t in side)
    c, d = tuple(a+b[1:] for a, b in (top, low))
    assert len(c) == len(d) == 36*h+1
    assert min(min((s-t) % L, (t-s) % L) for _, t in c for _, s in d) == 10*h
    return c, d


def diagonal(L, s, a):
    out = [(0, a)]
    for k in range(L):
        out += [((k+1) % L, (a-s*k) % L), ((k+1) % L, (a-s*(k+1)) % L)]
    return out


def crossed_edges(L, curve):
    """Dual edges in positive t or x direction, with signed intersection numbers."""
    assert curve[0] == curve[-1] and len(set(curve)) == len(curve)-1
    crossed = {}
    for (a, b), (c, d) in zip(curve, curve[1:]):
        dx, dt = (c-a+1) % L-1, (d-b+1) % L-1
        assert abs(dx)+abs(dt) == 1
        if dx:
            edge = (a if dx > 0 else c, (b-1) % L, 1)
            crossed[edge] = dx
        else:
            edge = ((a-1) % L, b if dt > 0 else d, 0)
            crossed[edge] = -dt
    assert len(crossed) == len(curve)-1
    return crossed


def dual_components(L, cuts, n, normal=None):
    """Remove the cuts or reglue n sheets across one of them."""
    graph = defaultdict(set)
    defect = defaultdict(list)
    for x, t, a in product(range(L), range(L), range(2)):
        y, s = (x+(a == 0)) % L, (t+(a == 1)) % L
        h = sum(cut.get((x, t, a), 0) for cut in cuts)
        if normal is None and h:
            continue
        if normal is not None:
            straight = normal[a]*int((y, s)[a] == 0)
            defect[x, t].append(((y, s), h-straight))
        for j in range(n):
            u, v = (x, t, j), (y, s, (j+h) % n)
            graph[u].add(v)
            graph[v].add(u)
    # Exact change of the lift, checked on every dual edge.
    if normal is not None:
        potential = {(0, 0): 0}
        stack = [(0, 0)]
        while stack:
            v = stack.pop()
            for w, shift in defect[v]:
                if w not in potential:
                    stack.append(w)
                    potential[w] = potential[v]+shift
                assert potential[w] == potential[v]+shift
        assert len(potential) == L**2
    left = set(product(range(L), range(L), range(n)))
    sizes = []
    while left:
        stack, count = [left.pop()], 0
        while stack:
            v = stack.pop()
            count += 1
            for w in graph[v]:
                if w in left:
                    left.remove(w)
                    stack.append(w)
        sizes.append(count)
    return sorted(sizes)


def rank2(rows):
    pivot = {}
    for row in rows:
        while row:
            col = row.bit_length()
            if col not in pivot:
                pivot[col] = row
                break
            row ^= pivot[col]
    return len(pivot)


def homology(periods, arc=False):
    vertices = tuple(product(*map(range, periods)))
    def step(x, i):
        if arc and i == 0 and x[i] == periods[i]-1:
            return None
        z = list(x)
        z[i] = (z[i]+1) % periods[i]
        return tuple(z)
    edges = {(x, i): j for j, (x, i) in enumerate(
        (x, i) for x in vertices for i in range(3) if step(x, i) is not None)}
    rows = []
    for x in vertices:
        for i, j in combinations(range(3), 2):
            a, b = step(x, i), step(x, j)
            if a is not None and b is not None:
                rows.append(sum(1 << edges[key] for key in ((x, i), (a, j), (b, i), (x, j))))
    return len(edges)-len(vertices)+1-rank2(rows)


def topology():
    counts = [0, 0, 0]
    for L in (32, 64):
        c0, c1 = two_caps(L)
        pairs = [(c0, c1, (0, 1))]
        pairs += [(diagonal(L, s, 0), diagonal(L, s, L//2), (s, 1)) for s in (-1, 1)]
        for c, d, norm in pairs:
            assert not set(c) & set(d)
            x, y = (crossed_edges(L, e) for e in (c, d))
            assert not x.keys() & y.keys()
            assert len(dual_components(L, (x, y), 1)) == 2
            counts[0] += 1
            for e in (x, y):
                for n in (2, 3, 5):
                    assert dual_components(L, (e,), n, norm) == [n*L*L]
                    counts[1] += 1
            for a in (False, True):
                assert homology((len(c)-1, 3, 4), a) == 3-a
                counts[2] += 1
        h = L//32
        box = path(L, [(h*a, h*b) for a, b in ((-1, -9), (17, -9), (17, 9),
                                                         (-1, 9), (-1, -9))])
        for n in (2, 3, 5):
            assert dual_components(L, (crossed_edges(L, box),), n, (0, 0)) == [L*L]*n
    directions = set()
    for i, j, s in product(range(4), range(4), (-1, 0, 1)):
        if i == j or (s and j < i):
            continue
        directions.add(tuple(int(i == k)+s*int(j == k) for k in range(4)))
        remaining = [k for k in range(4) if k not in (i, j)]
        image = {((v[j]-s*v[i]) % 2, *(v[k] for k in remaining))
                 for v in product(range(2), repeat=4)}
        assert len(image) == 8
    assert len(directions) == 16
    print(f"Geometry  {counts[0]} pairs, {counts[1]} connected covers, 6 null controls, "
          f"{counts[2]} ranks and 16 normals")


def cyclic_checks():
    # U and V are the two oriented, generally unequal, strictly positive corridors.
    for j in range(40):
        a, b = 2+j % 3, 2+(j//3) % 3
        f = tuple(tuple(Q(RNG.randint(1, 11)) for _ in range(b)) for _ in range(a))
        g = tuple(tuple(Q(RNG.randint(1, 11)) for _ in range(a)) for _ in range(b))
        u = tuple(tuple(t*t for t in row) for row in f)
        v = tuple(tuple(t*t for t in row) for row in g)
        h = tuple(tuple(f[i][k]*g[k][i] for k in range(b)) for i in range(a))
        ts, st = matmul(u, v), matmul(v, u)
        gram = matmul(h, transpose(h))
        assert tr(gram) == tr(ts) > 0
        for n in (2, 3, 4, 5):
            assert tr(power(gram, n)) <= tr(power(ts, n)) == tr(power(st, n))
        if j < 8:
            # Read every ordering of the three cuts, before multiplying matrices.
            n = 3
            left = right = mixed = Q(0)
            for x in product(range(a), repeat=n):
                for y in product(range(b), repeat=n):
                    l = prod(u[x[k]][y[k]]*v[y[k]][x[k-1]] for k in range(n))
                    r = prod(u[x[k-1]][y[k]]*v[y[k]][x[k]] for k in range(n))
                    m = prod(h[x[k]][y[k]]*h[x[k-1]][y[k]] for k in range(n))
                    assert m*m == l*r and 2*m <= l+r
                    left += l
                    right += r
                    mixed += m
            assert left == right == tr(power(ts, n))
            assert mixed == tr(power(gram, n))
    print("Covers    160 rational trace comparisons, 8 direct six-factor sums")


def exchange_checks():
    for count in range(60):
        a, b = 2+count % 3, 2+(count//3) % 3
        h = tuple(tuple(RNG.randint(1, 9) for _ in range(b)) for _ in range(a))
        # Weights proportional to fourth powers permit an exact quarter moment.
        p = tuple(tuple(x**4 for x in row) for row in h)
        r = tuple(map(sum, p))
        z = sum(r)
        gram = matmul(tuple(tuple(t*t for t in row) for row in h),
                      transpose(tuple(tuple(t*t for t in row) for row in h)))
        total = half = Q(0)
        for x, u in product(range(a), repeat=2):
            f = sum(h[x][j]**3*h[u][j] for j in range(b))
            g = sum(h[u][j]**3*h[x][j] for j in range(b))
            assert f*f <= r[x]*gram[x][u] and g*g <= r[u]*gram[x][u]
            assert (f*g)**2 <= r[x]*r[u]*gram[x][u]**2
            total += f*g
            half += gram[x][u]**2
        assert half == tr(power(gram, 2))
        thresholds = (1, 2, 5)
        losses = [Q(0) for _ in thresholds]
        verification = [0, 0]
        for i, u, j, v in product(range(a), range(a), range(b), range(b)):
            d, c = h[i][j]*h[u][v], h[i][v]*h[u][j]
            for t, k in enumerate(thresholds):
                losses[t] += min(d**4, k**4*c**4)
            verification[0] += d**3*c
            verification[1] += d*d*c*c
        assert verification == [total, half]
        assert half <= total <= z**2
        assert all(cost <= k*total for cost, k in zip(losses, thresholds, strict=True))
    print("Exchange  60 positive tables, 180 quarter-power thresholds")


def orbit_checks():
    # Hidden bits on the two sheets are first averaged jointly and then forgotten.
    for g, _ in product((2, 4, 8), range(12)):
        u = [[[Q(RNG.randint(1, 9)) for _ in range(g)] for _ in range(2)] for _ in range(3)]
        v = [[[Q(RNG.randint(1, 9)) for _ in range(g)] for _ in range(3)] for _ in range(2)]
        for a, b in product(range(3), range(2)):
            x = [u[a][b][j]*v[b][a][j] for j in range(g)]
            weight = sum(t*t for t in x)/g
            assert weight == sum(x[r ^ s]**2 for r, s in product(range(g), repeat=2))/g**2
            assert weight*g <= sum(x)**2 <= g**2*weight
            # Incorrectly using two independent relative twists loses this product.
            if u[a][b] == v[b][a] and len(set(x)) > 1:
                assert weight != sum(t**2 for t in u[a][b])*sum(t**2 for t in v[b][a])/g**2
    example = (Q(1), Q(4))
    assert dot(example, example)/2 == Q(17, 2) != (sum(example)/2)**2 == Q(25, 4)
    print("Center    216 gluing entries and a strict independent-twist control")


def open_checks():
    for m, _ in product(range(2, 6), range(12)):
        # Non-identical positive wave functions on either side of a cut.
        a = [[Q(RNG.randint(1, 8)) for _ in range(6)] for _ in range(m)]
        b = [[Q(RNG.randint(1, 8)) for _ in range(6)] for _ in range(m)]
        for i, j in product(range(m), repeat=2):
            left = sum((a[i][x]*b[j][x])**2 for x in range(6))
            right = sum((a[j][x]*b[i][x])**2 for x in range(6))
            aff = sum(a[i][x]*b[i][x]*a[j][x]*b[j][x] for x in range(6))
            assert aff**2 <= left*right <= (left**2+right**2)/2
        # The two cuts can use different rows. Check Bayes and the product affinity.
        p = [[Q(x*x, sum(t*t for t in row)) for x in row] for row in a]
        q = [[Q(x*x, sum(t*t for t in row)) for x in row] for row in b]
        miss = Q(1)-sum(max(p[i][x]*q[i][y] for i in range(m))
                        for x, y in product(range(6), repeat=2))/m
        bound = sum((dot(a[i], a[j])**2/(dot(a[i], a[i])*dot(a[j], a[j]))
                     + dot(b[i], b[j])**2/(dot(b[i], b[i])*dot(b[j], b[j])))/(2*m)
                    for i, j in combinations(range(m), 2))
        assert 0 <= miss <= bound
    print("Open cut  48 two-ended affinity and classification tests")


def spectrum_checks():
    assert inertia_positive([[0, 3, 1], [3, 0, 2], [1, 2, 0]]) == 1
    assert inertia_positive([[0, 4, 0], [4, 0, 0], [0, 0, 0]]) == 1
    for k in (1, 2, 3, 4):
        dims = [1, 2, 4, 8]*k
        X = sum(dims)
        m = len(dims)
        p = [[Q(t*(i == j), X) for j in range(m)] for i, t in enumerate(dims)]
        expected = {str(1 << j): (k, k) for j in range(4)}
        for eta in (Q(0), Q(1, X**4)):
            q = [[(1-eta)*x+eta/Q(m*m) for x in row] for row in p]
            assert spectrum({"table": q, "X": X})["counts"] == expected
            # A fixed private noise on the second sheet gives an isometric embedding.
            wider = [[x*u for x in row for u in (Q(3, 7), Q(4, 7))] for row in q]
            assert spectrum({"table": wider, "X": X})["counts"] == expected
    boundary = spectrum({"table": [[1, 0], [0, 3]], "X": 1})
    assert boundary["tails"][0] == (1, 2)
    print("Spectrum  16 exact count certificates, one boundary interval, two pivot controls")


def panel_checks():
    for b in range(20):
        obj = {"rows": list(product(range(2), repeat=2)),
               "columns": list(product(range(2), repeat=2)),
               "table": [[RNG.randint(1, 10) for _ in range(4)] for _ in range(4)],
               "levels": [1, 1+b % 2, 1+b % 3]}
        r = panel_test(obj)
        assert r["fused"] <= r["first"]+r["second"]+r["excess"]
    for m in (3, 4):
        labels = list(product(range(m), repeat=2))
        p = [[(m-1)**2 if (a+b-c-d) % m == 0 else 1 for c, d in labels]
             for a, b in labels]
        obj = {"rows": labels, "columns": labels, "table": p, "levels": [1, 1, 1]}
        r = panel_test(obj)
        assert r["first"] == r["second"] == 0 < r["excess"] == r["fused"]
    for m in (3, 4, 8, 16, 32, 64, 256, 4096):
        v = Q((m-2)**2, 4*(m-1)**2)
        h = {t: 1+(m-1)*v**t for t in (1, 2, 3)}
        X = h[1]**2/h[2]
        assert Q(1, 4) <= X/m <= 1
        assert X*(h[1]*h[3]/h[2]**2-1) < 80
        assert 1-3/Q(m) <= Q(m-1, m)**3 < 1
    print("Panels    20 split tests, 2 positive examples and 8 spectral checks")


def hashes():
    tests = 0
    for n, B in product((2, 3, 4, 5), (2, 3)):
        for _ in range(4):
            raw = [Q(RNG.randint(1, 8)) for _ in range(n)]
            p = [x/sum(raw) for x in raw]
            z = Q(3, n*2)
            a = [x if x <= z else Q(0) for x in p]
            mean = sum(a)/B
            value = trace = Q(0)
            tangent = [Q(RNG.randint(-4, 4)) for _ in range(n)]
            for c in product(range(B), repeat=n):
                value += sum((sum(x for x, i in zip(a, c, strict=True) if i == j)-mean)**2
                             for j in range(B))
                trace += B*sum(sum(x for x, i in zip(tangent, c, strict=True) if i == j)**2
                               for j in range(B))
            assert trace/B**n == sum(tangent)**2+(B-1)*dot(tangent, tangent)
            assert value/B**n == (1-Q(1, B))*dot(a, a) <= z
            tests += 1
    print(f"Privacy   {tests} finite partitions with all independent colorings")


def controls():
    v1, v3 = (1/tanh(pi*s/32) for s in (1, 3))
    t = 4*v1*v3/(v1+v3)**2
    assert 0 < t**3 < t < 1 and Q(4, 3)**3 == Q(64, 27)
    for n in (64, 128, 512):
        modes = []
        for stretch in (1, 2, 4, 16, 128):
            k = pi/(stretch*n)
            d = 4*sin(k)**2
            den = fsum((1+cos(pi*i/2))/(d+4*sin(pi*i/n)**2) for i in range(n))
            modes.append((2*n*asinh(sin(k)), 2/(d*den)))
        assert 2*modes[0][0] < 4*pi < 32 and modes[0][1] <= 2/3
        assert modes[-1][0] < 1/16 and 1-Q(1, 4096) < modes[-1][1] < 1
        assert all(x > y and a < b for (x, a), (y, b) in zip(modes, modes[1:]))
    assert 2-40*Q(1, 20) == 0
    for r in (Q(1, 5), Q(1, 2), Q(7, 8)):
        assert (1+3*r)*(1+3*r**3)-(1+3*r*r)**2 == 3*r*(1-r)**2 > 0
        for n in range(1, 8):
            states = tuple(product((-1, 1), repeat=n+1))
            weights = [prod(1+r*x*y for x, y in zip(s, s[1:])) for s in states]
            assert sum(w*s[0]*s[-1] for w, s in zip(weights, states, strict=True))/sum(weights) == r**n
    assert all(4*sin(pi/n)**2 < 1/log(n) for n in (64, 128, 8192))
    assert abs(8*sin(pi/4)**2-4) < 1e-14
    for a, b, x, y in product(range(1, 5), repeat=4):
        assert (a+b)*(a*x*x+b*y*y)-(a*x+b*y)**2 == a*b*(x-y)**2
    print("Controls  U(1), three colors, two limit orders, conformal, Ising and UV")


def polynomials(*, odd=False):
    sizes = (1, 2, 4) if odd else (1, 2, 4, 8)
    def times_line(p, a, b):
        return [a*x+b*y for x, y in zip(p+[Q(0)], [Q(0)]+p, strict=True)]
    def evaluate(p, s):
        return sum(x*s**j for j, x in enumerate(p))
    def derivative(p, s):
        return sum(j*x*s**(j-1) for j, x in enumerate(p) if j)
    H = {}
    for r in sizes:
        p = [Q(1)]
        slope = Q(1, r)
        for h in sizes:
            if r == h:
                continue
            slope += Q(2, r-h)
            for _ in range(2):
                p = times_line(p, Q(-h, r-h), Q(1, r-h))
        H[r] = [Q(0)]+times_line(p, Q(1, r)+slope, -slope/r)
    correction = [Q(i == 1)-sum(h*H[h][i] for h in sizes) for i in range(2*len(sizes)+1)]
    assert correction[-1] == (Q(35, 144) if odd else Q(155, 25088))
    out = {}
    for r, p in H.items():
        c = Q(0) if odd else -p[-1]/correction[-1]
        q = [x+c*y for x, y in zip(p, correction, strict=True)]
        assert q[0] == 0 and (odd or q[-1] == 0)
        for s in sizes:
            assert evaluate(q, s) == evaluate(p, s) == int(r == s)
            assert derivative(p, s) == 0 and derivative(q, s) == c
        out[str(r)] = q[1:] if odd else q[1:-1]
    return out


def moment_checks():
    pp = polynomials()
    for j in range(1, 8):
        mult = (j, j+1, j+2, j+3)
        x = [sum(n*r**d for r, n in zip((1, 2, 4, 8), mult, strict=True)) for d in range(1, 8)]
        assert tuple(dot(v, x) for v in pp.values()) == mult
    for n in range(2, 8):
        h = ((Q(2), Q(1)), (Q(3), Q(2)))
        gram = matmul(h, transpose(h))
        z = tr(gram)
        v = Q(0)
        for i, j in product(product(range(2), repeat=n), repeat=2):
            v += prod(h[i[k]][j[k]]*h[i[k]][j[k-1]] for k in range(n))
        assert v/z**n == tr(power(gram, n))/z**n
    print("Cycles    4 degree-seven polynomials, 7 profiles and 6 cyclic exchanges")


def twist_checks():
    # Every stabilizer occurs once. Perturb its exact table, then change lifts.
    V = tuple(range(8))
    planes = [tuple(v for v in V if character(c, v) > 0) for c in V[1:]]
    lines = [(0, v) for v in V[1:]]
    groups = [(0,)] + lines + planes + [V]
    assert len(set(groups)) == 16
    assert all(all(x ^ y in k for x, y in product(k, repeat=2)) for k in groups)
    X = sum(8//len(k) for k in groups)
    odd_poly = polynomials(odd=True)
    for c in V[1:]:
        vals = [4//len(k) for k in groups if all(character(c, v) == 1 for v in k)]
        powers = [sum(t**n for t in vals) for n in range(1, 7)]
        assert tuple(dot(p, powers) for p in odd_poly.values()) == (1, 3, 1)
    def sample(gs, perturb, flip):
        left = [RNG.randrange(8) if flip else 0 for _ in gs]
        right = [RNG.randrange(8) if flip else 0 for _ in gs]
        return [[[Q(8*int(i == j and v ^ left[i] ^ right[j] in k), len(k)**2)+perturb
                  for v in V] for j in range(len(gs))] for i, k in enumerate(gs)]
    for noise, flip in ((Q(0), False), (Q(1, 2**30), True)):
        z = twists({"X": X, "weights": sample(groups, noise, flip)})
        assert set(z["odd_rank"].values()) == {(5, 5)}
        out = z["estimates"]
        assert out["full"] == (1, 1) and out["zero"] == 1
        assert set(out["planes_by_character"].values()) == {1}
        assert set(out["lines_by_generator"].values()) == {1}
    # Two different actions give exactly the same neutral table.
    first = sample([lines[0], planes[1]], Q(1, 256), False)
    second = sample([lines[1], planes[0]], Q(1, 256), False)
    assert [[sum(c) for c in row] for row in first] == [[sum(c) for c in row] for row in second]
    a, b = (twists({"X": 6, "weights": t}) for t in (first, second))
    assert a["neutral"] == b["neutral"] and a["odd"] != b["odd"]
    for i, action in enumerate((a, b)):
        assert action["estimates"]["lines_by_generator"][i+1] == 1
        assert action["estimates"]["planes_by_character"][2-i] == 1
    # Signed roots of conditional two-by-two tables, with no division by a zero cell.
    h = ((Q(7, 5), Q(1, 5)), (Q(7, 13), Q(17, 13)))
    j = ((Q(1, 5), Q(7, 5)), (Q(17, 13), Q(7, 13)))
    assert all(h[i][r]**2+j[i][r]**2 == 2 for i, r in product(range(2), repeat=2))
    e = [[(h[i][r]+j[i][r])/2 for r in range(2)] for i in range(2)]
    o = [[(h[i][r]-j[i][r])/2 for r in range(2)] for i in range(2)]
    block = [[(e[i][r]+s*t*o[i][r])/2 for r, t in product(range(2), (-1, 1))]
             for i, s in product(range(2), (-1, 1))]
    def moment(matrix, n):
        return tr(power(matmul(matrix, transpose(matrix)), n))
    for n in range(1, 7):
        assert moment(block, n) == moment(e, n)+moment(o, n)
        value = sum(prod(o[i[k]][j0[k]]*o[i[k]][j0[k-1]] for k in range(n))
                    for i, j0 in product(product(range(2), repeat=n), repeat=2))
        assert value == moment(o, n)
    for i, k in enumerate(planes):
        for j, l in enumerate(planes):
            assert len(set(k).intersection(l))-1 == 1+2*int(i == j)
    print("Twists    16 stabilizers, 2 lift choices, a neutral ambiguity and 6 odd cycles")


def posterior_checks():
    groups = [(0,), tuple(range(8))]
    for c in range(1, 8):
        groups.append((0, c))
        groups.append(tuple(v for v in range(8) if character(c, v) > 0))
    trials = 0
    for k in groups:
        for u, v in product(range(8), repeat=2):
            a = [Q((t ^ u) in k, len(k)) for t in range(8)]
            b = [Q((t ^ v) in k, len(k)) for t in range(8)]
            z = [sum(a[h]*b[h ^ t] for h in range(8)) for t in range(8)]
            assert z == [Q((t ^ u ^ v) in k, len(k)) for t in range(8)]
            w = [(Q(7)*x+Q(1, 8))/8 for x in z]
            r = posterior(w)
            assert r["stabilizer"] == k and r["distance"] <= Q(1, 8)
            assert all(abs(r["rho"][c]) == Q(7, 8)*all(character(c, h) > 0 for h in k)
                       for c in range(1, 8))
            trials += 1
    for _ in range(40):
        p = [Q(RNG.randint(0, 13), 13) for _ in range(3)]
        fail = sum(prod(q if x else 1-q for x, q in zip(z, p, strict=True))
                   for z in product((0, 1), repeat=3) if sum(z) >= 2)
        assert fail <= sum(x*y for x, y in combinations(p, 2)) <= dot(p, p)
    # A common error on all three votes has the original order of magnitude.
    assert Q(1, 10) > 3*Q(1, 10)**2
    print(f"Posterior {trials} coset convolutions, 40 votes and a dependent control")


def compare_checks():
    for _ in range(12):
        h = [[RNG.randint(1, 10) for _ in range(2)] for _ in range(3)]
        p, q = list(map(sum, h)), list(map(sum, transpose(h)))
        expected = 1-sum(Q(h[i][j]**2, max(p[i], q[j]))
                         for i, j in product(range(3), range(2)))/sum(p)
        roots = list(product(range(3), range(2), range(2), range(2)))
        # A_d and B_d share only i. B_d also retains the other report's private bit.
        data = {"rows": [[2*i+u, 2*j+v] for i, j, u, v in roots],
                "first": [[h[i][j]*int(b == 2*i+v) for b in range(6)] for i, j, u, v in roots],
                "second": [[h[i][j]*int(b == 2*j+u) for b in range(4)] for i, j, u, v in roots]}
        assert compare_table(data) == expected
    rows = list(product(range(2), repeat=2))
    correct = [[Q(1, 16) for _ in rows] for _ in rows]
    wrong = [[Q(y == v, 8) for _, y in rows] for _, v in rows]
    assert sum(abs(x-y) for r, s in zip(correct, wrong, strict=True)
               for x, y in zip(r, s, strict=True))/2 == Q(1, 2)
    print("Compare   12 intersecting reports and a spurious correlation control")


def audit():
    doc = (ROOT/"README.md").read_text()
    tags = re.findall(r"\\tag\{NF(\d+[a-z]?)\}", doc)
    expected = [str(i) for i in range(1, 57)]
    expected[40:40] = ["40"+ch for ch in "abcdefghijklmn"]
    assert tags == expected, tags
    assert doc.count(r"\(") == doc.count(r"\)") and doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for u in links:
        assert (ROOT/u.split("#")[0]).is_file(), u
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    calls = re.findall(r"^#print axioms Fuse183\.(\w+)", src, re.M)
    assert names == calls and len(names) == len(set(names)) > 0
    print(f"Audit     {len(tags)} equations, {len(links)} local links, {len(names)} proofs")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("The local Mathlib cache is missing")
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Fuse183\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps += [(name, "") for name in re.findall(
        r"'Fuse183\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not x or set(x.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, x in deps)
    print(f"Lean 4.32 {len(deps)} declarations with checked dependencies, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Assertions need to be enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lean", action="store_true")
    tests = ap.add_mutually_exclusive_group()
    tests.add_argument("--spectrum", metavar="FILE", help="Enclose the four spectral counts")
    tests.add_argument("--twists", metavar="FILE", help="Enclose the seven odd spectra")
    tests.add_argument("--posterior", metavar="FILE", help="Read a stabilizer from eight weights")
    tests.add_argument("--compare", metavar="FILE", help="Compare two orbit resampling laws")
    tests.add_argument("--panels", metavar="FILE", help="Measure the three split terms")
    tests.add_argument("--coefficients", action="store_true", help="Print the degree-seven rules")
    tests.add_argument("--odd-coefficients", action="store_true", help="Print the six-copy rules")
    args = ap.parse_args()
    filename = args.spectrum or args.panels or args.twists or args.posterior or args.compare
    if filename or args.coefficients or args.odd_coefficients:
        if filename:
            data = json.loads(sys.stdin.read() if filename == "-" else Path(filename).read_text())
            if args.compare:
                read = compare_table
            elif args.posterior:
                read = posterior
            elif args.twists:
                read = twists
            else:
                read = spectrum if args.spectrum else panel_test
            result = read(data)
        else:
            result = polynomials(odd=args.odd_coefficients)
        print(json.dumps(result, default=str))
        if not args.lean:
            return
    names = audit()
    topology()
    cyclic_checks()
    exchange_checks()
    orbit_checks()
    open_checks()
    spectrum_checks()
    panel_checks()
    hashes()
    moment_checks()
    twist_checks()
    posterior_checks()
    compare_checks()
    controls()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()

