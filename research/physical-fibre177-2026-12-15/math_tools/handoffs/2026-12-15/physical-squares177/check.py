"""NQ1–103. Deterministic finite checks and exact bounds on a supplied static table."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
import json
from math import asinh, comb, cos, exp, log, pi, sin, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
AXES = range(4)
WORDS = tuple(product(range(2), repeat=4))
ONE = Q(1)
ZERO = Q(0)


def near(x, y, tolerance=2e-11):
    assert abs(x-y) <= tolerance * (1+abs(x)+abs(y)), (x, y)


def dot(a, b):
    return sum((u*v for u, v in zip(a, b, strict=True)), ZERO)


def apply(p, v):
    return tuple(dot(row, v) for row in p)


def matmul(a, b):
    bt = tuple(zip(*b, strict=True))
    return tuple(tuple(dot(row, col) for col in bt) for row in a)


def mix(p, a, b):
    return tuple(tuple(p*x+(1-p)*y for x, y in zip(u, v, strict=True))
                 for u, v in zip(a, b, strict=True))


def ident(n):
    return tuple(tuple(Q(i == j) for j in range(n)) for i in range(n))


def projection(weights, blocks):
    groups = defaultdict(Q)
    for mass, block in zip(weights, blocks, strict=True):
        groups[block] += mass
    return tuple(tuple(w/groups[key] if col == key else ZERO
                       for w, col in zip(weights, blocks, strict=True)) for key in blocks)


def reversible(p, w):
    assert all(min(row) >= 0 and sum(row) == 1 for row in p)
    assert all(w[i]*p[i][j] == w[j]*p[j][i] for i, j in combinations(range(len(w)), 2))


def distance(u, v):
    return sum(x != y for x, y in zip(u, v, strict=True))


def changed(u, v):
    return tuple(i for i in AXES if u[i] != v[i])


def hinge(u, v, w):
    d = tuple(sorted((distance(u, v), distance(u, w), distance(v, w))))
    return d in ((1, 2, 2), (2, 2, 2))


def maximal_cliques(graph):
    """Bron–Kerbosch with pivoting. The vertices of graph have no self loops."""
    def search(clique, candidates, excluded):
        if not candidates:
            if not excluded:
                yield tuple(sorted(clique))
            return
        if not excluded and all(len(graph[x] & candidates) == len(candidates)-1
                                for x in candidates):
            yield tuple(sorted(clique | candidates))
            return
        pivot = max(sorted(candidates | excluded), key=lambda x: len(candidates & graph[x]))
        for x in sorted(candidates-graph[pivot]):
            yield from search(clique | {x}, candidates & graph[x], excluded & graph[x])
            candidates.remove(x)
            excluded.add(x)
    yield from search(set(), set(graph), set())


def solve(a, b):
    """Solve a square rational system. Singular systems are not used as certificates."""
    n = len(b)
    mat = [list(map(Q, row))+[Q(bb)] for row, bb in zip(a, b, strict=True)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if mat[i][j]), None)
        if pivot is None:
            return None
        mat[pivot], mat[j] = mat[j], mat[pivot]
        v = mat[j][j]
        mat[j] = [t/v for t in mat[j]]
        for i in range(n):
            if i != j and mat[i][j]:
                m = mat[i][j]
                mat[i] = [x-m*y for x, y in zip(mat[i], mat[j], strict=True)]
    return tuple(row[-1] for row in mat)


@lru_cache(maxsize=8192)
def ball_weights(d):
    """A clique center minimizing worst squared distance, for small cliques.

    If p is supported on T, Dp=e on T, Dp<=e everywhere and p>=0,
    the barycentre has radius squared e and attains the variance bound.
    This routine does not solve the full conditional table problem.
    """
    n = len(d)
    if n > 8:
        return None
    for k in range(n, 0, -1):
        for active in combinations(range(n), k):
            a = [[d[i][j] for j in active]+[-1] for i in active]+[[1]*k+[0]]
            sol = solve(a, [0]*k+[1])
            if sol is None or min(sol[:-1]) < 0:
                continue
            weights = [ZERO]*n
            for i, mass in zip(active, sol[:-1], strict=True):
                weights[i] = mass
            costs = apply(d, weights)
            if max(costs) <= sol[-1]:
                assert sum(weights) == 1 and dot(weights, costs) == sol[-1]
                return tuple(weights)
    raise AssertionError("no certified center on a small clique")


def centers(clique, weights):
    values = [defaultdict(Q) for _ in AXES]
    for y, p in zip(clique, weights, strict=True):
        for i in AXES:
            values[i][y[i]] += p
    assert all(sum(v.values()) == 1 and min(v.values()) >= 0 for v in values)
    return values


def costs(clique, cen):
    c = [sum(x*x for x in group.values()) for group in cen]
    return {y:tuple(ONE+c[i]-2*cen[i].get(y[i], ZERO) for i in AXES) for y in clique}


def allowed(u, v, edges):
    return all(e is None or u[i] == v[i] or tuple(sorted((u[i], v[i]))) in e
               for i, e in enumerate(edges))


def table_problem(pi_table, edges, k):
    """Lower and upper bounds on NQ12. Every computation uses fractions."""
    assert k in (3, 4, 5)
    n_cliques = 0
    primal = [ZERO]*4
    alt = [ZERO]*4
    candidates = [tuple(i for i in AXES if m & (1 << i)) for m in range(1, 16)]
    dual = {(kind, axes): ZERO for kind in range(4) for axes in candidates}
    for row in pi_table.values():
        graph = {u:{v for v in row if u != v and distance(u, v) < k
                    and allowed(u, v, edges)} for u in row}
        all_cliques = list(maximal_cliques(graph))
        n_cliques += len(all_cliques)
        deg = Counter(y for clique in all_cliques for y in clique)
        assert set(deg) == set(row)
        value = {cl:Q(sum(distance(u, v) for u, v in combinations(cl, 2))*2,
                      len(cl)**2) for cl in all_cliques}
        high_variance = max(value.values())
        chosen = [cl for cl in all_cliques if value[cl] == high_variance]
        preferred = Counter(y for cl in chosen for y in cl)
        for cl in chosen:
            ms = [row[y]/preferred[y] for y in cl]
            t = sum(ms)
            for i, group in enumerate(centers(cl, [v/t for v in ms])):
                alt[i] += t*(1-sum(x*x for x in group.values()))
        # Any word outside these cliques is a separate singleton in this primal.
        high = {y:defaultdict(Q) for y in row}
        for clique in all_cliques:
            assert all(y in graph[x] for x, y in combinations(clique, 2))
            masses = [row[y]/deg[y] for y in clique]
            t = sum(masses)
            cen = centers(clique, [mass/t for mass in masses])
            for i, group in enumerate(cen):
                primal[i] += t*(1-sum(x*x for x in group.values()))
            uniform = [{j:ONE/len(group) for j in group} for group in cen]
            flat = centers(clique, [ONE/len(clique)]*len(clique))
            if len(clique) <= 8:
                a = tuple(tuple(distance(y, z) for z in clique) for y in clique)
                bary = centers(clique, ball_weights(a))
            else:
                bary = uniform
            for kind, center in enumerate((cen, uniform, flat, bary)):
                for y, cost in costs(clique, center).items():
                    for axes in candidates:
                        key = kind, axes
                        value = sum(cost[i] for i in axes)/len(axes)
                        if value > high[y][key]:
                            high[y][key] = value
        for y, weight in row.items():
            for key, value in high[y].items():
                dual[key] += weight*value
    best = min(dual, key=dual.get)
    lower, upper = max(min(primal), min(alt)), dual[best]
    assert 0 <= lower <= upper <= 2
    names = ("split", "axis-uniform", "word-uniform", "ball-or-axis-uniform")
    return {"k": k, "cliques": n_cliques, "lower": str(lower), "upper": str(upper),
            "center": names[best[0]], "axes": best[1]}


def witness_costs(pi_table, edges):
    """Construct covers for NQ24–25. It suffices to cover the possible witnesses."""
    types = Counter()
    results = [ZERO]*3
    for row in pi_table.values():
        graph = {u:{v for v in row if u != v and allowed(u, v, edges)} for u in row}
        base = []
        long = []
        for u, v in combinations(sorted(row), 2):
            if v not in graph[u]:
                continue
            d = distance(u, v)
            if d >= 3:
                long.append((u, v))
                types[str(d)] += 1
            if d <= 2:
                for z in sorted(graph[u] & graph[v]):
                    if v < z and hinge(u, v, z):
                        key = "".join(map(str, sorted([d, distance(u, z), distance(v, z)])))
                        types[key] += 1
                        base.append((u, v, z))
        assert len(set(tuple(sorted(c)) for c in base)) == len(base)
        for idx, family in enumerate([base, base+[a for a in long if distance(*a) == 3],
                                      base+long]):
            # Fractional cover through residual costs and an exact feasible support.
            h = {y:ZERO for y in row}
            for c in sorted(family, key=lambda t: (min(row[y] for y in t), t)):
                gap = ONE-sum(h[y] for y in c)
                if gap > 0:
                    h[min(c, key=lambda y:(row[y], y))] += gap
            assert all(sum(h[y] for y in c) >= 1 for c in family)
            results[idx] += sum(row[y]*h[y] for y in row)
    return {"counts":dict(sorted(types.items())), "cover_triangles":str(results[0]),
            "cover_through_three":str(results[1]), "cover_all":str(results[2])}


def parse_table(data):
    if not isinstance(data, dict) or not data.get("rows") or set(data)-{"rows", "edges"}:
        raise ValueError("Expected rows and optionally edges")
    if not isinstance(data["rows"], list):
        raise ValueError("Expected a list of rows")
    weights = defaultdict(Counter)
    total = 0
    for row in data["rows"]:
        if (not isinstance(row, list) or len(row) != 6 or
                any(type(k) is not int for k in row) or row[-1] <= 0):
            raise ValueError("Each row must contain five integers and a positive integer count")
        z, *word, count = row
        weights[z][tuple(word)] += count
        total += count
    pi_table = {z:{y:Q(n, total) for y, n in row.items()} for z, row in weights.items()}
    raw = data.get("edges", [None]*4)
    if not isinstance(raw, list) or len(raw) != 4:
        raise ValueError("Expected four edge sets")
    edges = []
    for axis in raw:
        if axis is None:
            edges.append(None)
            continue
        if (not isinstance(axis, list) or
            any(not isinstance(e, list) or len(e) != 2 or
                any(type(j) is not int for j in e) for e in axis)):
            raise ValueError("Each edge must be a pair of integers")
        edges.append({tuple(sorted(e)) for e in axis})
    return pi_table, edges


def static_certificate(data, distance_only=False):
    pi_table, edges = parse_table(data)
    if distance_only:
        return {"ordinary":ordinary_distances(pi_table)}
    return {"bounds":[table_problem(pi_table, edges, k) for k in (3, 4, 5)],
            "witnesses":witness_costs(pi_table, edges),
            "ordinary":ordinary_distances(pi_table)}


def root_gaps():
    count = 0
    for n in (2, 3, 4, 6, 8, 16, 32):
        for l in range(1, 17):
            weights = tuple(Q(j+l, 36+8*l) for j in range(1, 9))
            roots = tuple(Q(j, 9) for j in range(1, 9))
            gaps = tuple(x-x**n for x in roots)
            assert all(0 <= gap**n <= x**n*(1-x**n)
                       for x, gap in zip(roots, gaps, strict=True))
            assert dot(weights, gaps)**n <= dot(weights, [x**n*(1-x**n) for x in roots])
            count += 1
    print(f"NQ5–9     {count} weighted integer-root inequalities")


def certificate_checks():
    pair = {"rows":[[0, *x, 1] for x in ((0, 0, 0, 0), (1, 1, 0, 0))]}
    four = {"rows":[[0, *x, 1] for x in ((0, 0, 0, 0), (1, 1, 1, 1))]}
    pair_res = static_certificate(pair)
    assert all(c["lower"] == c["upper"] == "0" for c in pair_res["bounds"])
    four_res = static_certificate(four)
    assert [c["upper"] for c in four_res["bounds"]] == ["0", "0", "1/2"]
    assert four_res["witnesses"]["counts"] == {"4":1}
    base = [dict.fromkeys(WORDS, Q(1, 16))]
    for i, expected in enumerate(("3/8", "1/2", "1/2"), 3):
        a = table_problem({0:base[0]}, [None]*4, i)
        assert a["lower"] == a["upper"] == expected, a
    # A hard conditioning report distinguishes configurations with identical soft rows.
    conditioned = {"rows":[[int(x[0]), *x, 1] for x in WORDS]}
    assert table_problem(*parse_table(conditioned), 5)["upper"] == "0"
    table = {"rows":[[0, 1, 2, 3, 4, 10], [0, 4, 7, 8, 1, 5],
                     [0, 4, 7, 8, 1, 5]], "edges":[[], None, None, None]}
    assert table_problem(*parse_table(table), 5)["upper"] == "0"
    tests = 0
    for alphabet, number in [(2, 7), (3, 8), (5, 9)]:
        for seed in range(9):
            raw = [[j % 2, *((j*j+(i+1)*j+seed*(i+2)) % alphabet for i in AXES),
                    1+(5*j+3*seed) % 7] for j in range(number)]
            rows = parse_table({"rows":raw})[0]
            edges = [None]*4
            observed = witness_costs(rows, edges)
            expected = Counter()
            for row in rows.values():
                for x, y in combinations(row, 2):
                    if distance(x, y) >= 3:
                        expected[str(distance(x, y))] += 1
                for triple in combinations(row, 3):
                    if hinge(*triple):
                        expected["".join(map(str, sorted(distance(u, v)
                                   for u, v in combinations(triple, 2))))] += 1
            assert observed["counts"] == expected
            for k in (3, 4, 5):
                ans = table_problem(rows, edges, k)
                assert Q(ans["lower"]) <= Q(ans["upper"])
                tests += 1
    # Explicit ternary and binary triangle controls in every ordering.
    for tri, label in [(((0, 0, 0, 0), (1, 1, 0, 0), (1, 2, 0, 0)), "122"),
                       (((0, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0)), "222")]:
        assert witness_costs({0:dict.fromkeys(tri, Q(1, 3))}, [None]*4)["counts"] == {label:1}
    print(f"NQ10–18   {tests} rational primal/dual tables + subcube and pinning controls")



def binary_exhaustion():
    n = 16
    size = 1 << n
    total = [0]*size
    long = [0]*size
    hinges = [0]*size
    diam = [0]*size
    for x, y in combinations(range(n), 2):
        mask = (1 << x) + (1 << y)
        d = (x ^ y).bit_count()
        total[mask] = 2*d
        long[mask] = 2*int(d >= 3)
        diam[mask] = d
    for x, y, z in combinations(range(n), 3):
        supports = [x ^ y, x ^ z, y ^ z]
        if hinge(WORDS[x], WORDS[y], WORDS[z]):
            assert [a.bit_count() for a in supports] == [2, 2, 2]
            assert (supports[0] | supports[1]).bit_count() == 3
            hinges[(1 << x)+(1 << y)+(1 << z)] = 6
    for j in range(n):
        for mask in range(size):
            if mask & (1 << j):
                v = mask ^ (1 << j)
                total[mask] += total[v]
                long[mask] += long[v]
                hinges[mask] += hinges[v]
                diam[mask] = max(diam[mask], diam[v])
    largest = [0]*5
    max_energy = [ZERO]*5
    for mask in range(1, size):
        m = mask.bit_count()
        a, b, e = long[mask], hinges[mask], total[mask]
        assert max(0, e-m*m)**2 <= 2*b*m + 21*a*m*m
        assert e <= m*m or a or b
        d = diam[mask]
        largest[d] = max(largest[d], m)
        max_energy[d] = max(max_energy[d], Q(e, m*m))
        if d <= 2:
            assert 2*e <= 3*m*m and m <= 5
        if d <= 3:
            assert m <= 8
    assert largest == [1, 2, 5, 8, 16]
    assert max_energy[2:] == [Q(3, 2), Q(2), Q(2)]
    graph = {x:{y for y in WORDS if 0 < distance(x, y) <= 2} for x in WORDS}
    counts = Counter()
    for cl in maximal_cliques(graph):
        vary = sum(len({v[i] for v in cl}) > 1 for i in AXES)
        counts[len(cl), vary] += 1
        if vary == 4:
            assert any(all(distance(c, a) <= 1 for a in cl) for c in WORDS)
    assert counts == {(4, 2):24, (4, 3):16, (5, 4):16}
    print(f"NQ19–27   all {size-1} nonempty binary supports + {sum(counts.values())} maximal diameter-two cliques")


def ternary_exhaustion():
    words = tuple(product(range(3), repeat=4))
    d = {(x, y):distance(x, y) for x in words for y in words}
    counts = Counter()
    for x, y, z in combinations(words, 3):
        sides = tuple(sorted([d[x, y], d[y, z], d[x, z]]))
        if sides[-1] <= 2 and sum(sides) >= 5:
            counts[sides] += 1
            assert sides in [(1, 2, 2), (2, 2, 2)]
            if sides[0] == 1:
                assert any(len({x[i], y[i], z[i]}) == 3 for i in AXES)
    assert counts[1, 2, 2] and counts[2, 2, 2]
    # Nonuniform positive integer measures on ternary supports.
    seed_count = 0
    for seed in range(100):
        subs = {words[(seed+7*j+13*j*j) % 81]:1+(seed+11*j) % 6 for j in range(8)}
        m = sum(subs.values())
        e = sum(subs[x]*subs[y]*d[x, y] for x, y in product(subs, repeat=2))
        a = sum(subs[x]*subs[y] for x, y in product(subs, repeat=2) if d[x, y] >= 3)
        b = sum(6*subs[x]*subs[y]*subs[z] for x, y, z in combinations(subs, 3)
                if hinge(x, y, z))
        assert max(0, e-m*m)**2 <= 2*b*m + 21*a*m*m
        for x, y in combinations(subs, 2):
            assert 2*e <= sum((2*d[x, z]+2*d[y, z]-d[x, y])*subs[z]*m
                              for z in subs)
        seed_count += 1
    for q in range(2, 7):
        base = [(0, 0, 0, 0), (1, 1, 0, 0)]
        # Normalize any diameter-two pair to the common edge of this link.
        link = [x for x in product(range(q), repeat=4)
                if all(distance(x, y) <= 2 for y in base)]
        graph = {x:{y for y in link if 0 < distance(x, y) <= 2} for x in link}
        best = max(map(len, maximal_cliques(graph)))
        assert best == max(q*q, 4*q-3)
        lines = Counter(tuple((x[j]-x[0]) % q for j in (1, 2, 3))
                        for x in product(range(q), repeat=4))
        assert len(lines) == q**3 and set(lines.values()) == {q}
    print(f"NQ20–27   {comb(81,3)} ternary triples, {dict(counts)}; {seed_count} weighted midpoint tests")


def boundary_fourth():
    checked = 0
    for q in (2, 4, 6):
        margins = [Counter() for _ in AXES]
        changed_mass = [ZERO]*4
        for ranks in product(range(q), repeat=4):
            active = set(sorted(AXES, key=lambda i:ranks[i])[-2:]) if len(set(ranks)) == 4 else set()
            for i in active:
                changed_mass[i] += Q(1, 2*q**4)
            for v in WORDS:
                for bits in product(range(2), repeat=len(active)):
                    out = [sum(v) % 2]*4
                    for i, b in zip(sorted(active), bits, strict=True):
                        out[i] = b
                    for i in AXES:
                        margins[i][ranks[i], v[i], out[i]] += 4 // (1 << len(active))
                    checked += 1
        assert all(len(row) == q*4 and len(set(row.values())) == 1 for row in margins)
        assert set(changed_mass) == {Q(6*comb(q, 4), q**4)}
    print(f"NQ28      {checked} weighted assignments attaining the finite rectangle bound")


def actual_paths():
    w = [Q(i, 10) for i in range(1, 5)]
    p = projection(w, (0, 0, 1, 1))
    q = projection(w, (0, 1, 0, 1))
    assert matmul(p, q) != matmul(q, p)
    r = mix(Q(1, 5), ident(4), mix(Q(2, 3), p, q))
    r2 = matmul(r, r)
    reversible(r, w)
    reversible(r2, w)
    funcs = tuple(tuple(Q(x) for x in a) for a in WORDS)
    steps = [{x:apply(t, x) for x in funcs} for t in (ident(4), r, r2)]
    def product3(a, b, c):
        return sum(u*x*y*z for u, x, y, z in zip(w, a, b, c, strict=True))
    count = 0
    for f, g, h in product(funcs, repeat=3):
        j = product3(steps[1][f], steps[1][g], steps[1][h])
        l = product3(steps[2][f], g, steps[2][h])
        assert l >= j*j
        for i, k in ((1, 1), (0, 1), (1, 2)):
            old = product3(steps[i][f], g, steps[k][h])
            assert l >= old**4
        count += 1
    # The observed two-state chain need not be Markov.
    co = projection(w, (0, 0, 1, 1))
    assert matmul(matmul(co, r2), co) != matmul(matmul(co, r), matmul(co, matmul(r, co)))
    for m in (1, 2, 3):
        inj = sum(len(set(c)) == m for c in product(range(3), repeat=m))
        assert Q(inj, 3**m) >= Q(2, 9)
    print(f"NQ29–34   {count} rational cuboids, joint and unequal lags, non-Markov quotient")


def chebyshev():
    poly = [[1], [-1, 2]]
    for n in range(1, 64):
        p = [0]*(n+2)
        for i, c in enumerate(poly[n]):
            p[i] -= 2*c
            p[i+1] += 4*c
        for i, c in enumerate(poly[n-1]):
            p[i] -= c
        poly.append(p)
    counter = 0
    for n in range(1, 65):
        w = [comb(2*n, n+r)*(1 if r == 0 else 2) for r in range(n+1)]
        assert sum(w) == 4**n and 2*sum(j*j*b for j, b in enumerate(w)) == n*4**n
        dst = [0]*(n+1)
        for l, mass in enumerate(w):
            for j, coeff in enumerate(poly[l]):
                dst[j] += mass*coeff
            assert sum(abs(k) for k in dst) <= 7**l*4**n
            assert 2*(l+1)**2*sum(w[l+1:]) <= n*4**n
            # l1 coefficient bound for the bivariate approximant.
            assert sum(abs(k) for k in dst)**2 <= 7**(2*l)*4**(2*n)
            counter += 1
        assert dst == [0]*n+[4**n]
    print(f"NQ35–38   {counter} exact truncated polynomials, including bivariate coefficient bounds")


def empirical_product():
    data = {"rows":[[0, *v, i+1] for i, v in enumerate(WORDS[::3][:5])]}
    pi_table, edges = parse_table(data)
    k = 3
    points = tuple(pi_table[0])
    weights = tuple(pi_table[0].values())
    projected = projection(weights, (0, 1, 0, 0, 1))
    q = mix(Q(3, 7), projected, projection(weights, (0,)*5))
    reversible(q, weights)
    q2 = matmul(q, q)
    graph = {u:{v for v in points if 0 < distance(u, v) < k} for u in points}
    cliques = list(maximal_cliques(graph))
    p = [sum(weights[i]*q2[i][j] for i, j in product(range(5), repeat=2)
             if points[i][a] != points[j][a]) for a in AXES]
    violation = sum(weights[i]*q2[i][j] for i, j in product(range(5), repeat=2)
                    if distance(points[i], points[j]) >= k)
    for r in (2, 3, 4):
        empirical = [ZERO]*4
        kept = [ZERO]*4
        bad = ZERO
        allocated = [defaultdict(Q) for _ in cliques]
        for sample in product(range(5), repeat=r):
            probability = ZERO
            for i, w in enumerate(weights):
                for j in sample:
                    w *= q[i][j]
                probability += w
            counts = Counter(points[j] for j in sample)
            costs_i = [1-sum(Q(n, r)**2 for n in Counter(points[j][a] for j in sample).values())
                       for a in AXES]
            for a in AXES:
                empirical[a] += probability*costs_i[a]
            selected = next((j for j, cl in enumerate(cliques) if set(counts) <= set(cl)), None)
            if selected is None:
                bad += probability
                for u, mass in counts.items():
                    j = next(i for i, cl in enumerate(cliques) if u in cl)
                    allocated[j][u] += probability*Q(mass, r)
            else:
                for u, mass in counts.items():
                    allocated[selected][u] += probability*Q(mass, r)
                for a in AXES:
                    kept[a] += probability*costs_i[a]
        assert bad <= comb(r, 2)*violation
        assert all(sum(row[u] for row in allocated) == pi_table[0][u] for u in points)
        merged = [ZERO]*4
        for row in allocated:
            mass = sum(row.values())
            if not mass:
                continue
            for i in AXES:
                marg = Counter()
                for v, w in row.items():
                    marg[v[i]] += w
                merged[i] += mass-sum(x*x for x in marg.values())/mass
        for a in AXES:
            assert empirical[a] == Q(r-1, r)*p[a]
            assert kept[a] <= merged[a] and empirical[a] <= merged[a]+bad
    print("NQ15,41   775 empirical words split and merged with exact one-point law")



def wedge_and_shell():
    grams = 0
    shells = 0
    for seed in range(1, 25):
        denominator = sum(1+(seed*i+3*i*i) % 11 for i in range(8))
        weights = [Q(1+(seed*i+3*i*i) % 11, denominator) for i in range(8)]
        names = tuple((i+seed*i*i) % 5 for i in range(8))
        labels = sorted(set(names))
        assert len(labels) >= 2
        p = {a:sum(w for i, w in enumerate(weights) if names[i] == a) for a in labels}
        for k in range(2, 7):
            blocks = tuple((i*i+3*seed*i) % k for i in range(8))
            f = projection(weights, blocks)
            reversible(f, weights)
            assert matmul(f, f) == f
            observed = {(a, b):sum(weights[i]*f[i][j]
                        for i in range(8) if names[i] == a
                        for j in range(8) if names[j] == b)
                        for a, b in product(labels, repeat=2)}
            trace = sum(observed[a, a] for a in labels)
            lower = trace**2-sum(x*x for x in observed.values())
            wedge = ZERO
            measured = ZERO
            for a, b in combinations(labels, 2):
                wedge += 2*(observed[a, a]*observed[b, b]-observed[a, b]*observed[b, a])
                for i in range(8):
                    if names[i] != a:
                        continue
                    for j in range(8):
                        if names[j] != b:
                            continue
                        for l in range(8):
                            if names[l] != a:
                                continue
                            for m in range(8):
                                if names[m] == b:
                                    measured += 2*weights[i]*weights[j]*(f[i][l]*f[j][m]-f[i][m]*f[j][l])
            assert measured == wedge == lower >= trace**2-max(p.values())
            grams += 1
        # A discrete total value is used here only for the conditional Gram calculation.
        mass = defaultdict(Q)
        atoms = defaultdict(lambda: defaultdict(Q))
        u = defaultdict(lambda: defaultdict(Q))
        for i, w in enumerate(weights):
            u[names[i]][i % 3] += w
        for i, j in product(range(8), repeat=2):
            total = i % 3+j % 3
            mass[total] += weights[i]*weights[j]
            if names[i] != names[j]:
                atoms[total][tuple(sorted([names[i], names[j]]))] += weights[i]*weights[j]
        for total in mass:
            for a, b in combinations(labels, 2):
                assert atoms[total][a, b] == 2*sum(u[a][s]*u[b][total-s] for s in range(3))
        # For each shell, projection onto the span of a normalized sign column
        # per group gives a nondiagonal conditional compression.
        ranks = {}
        observed = ZERO
        for total in mass:
            groups = defaultdict(list)
            for key, value in atoms[total].items():
                if value:
                    groups[(sum(key)+total) % 3].append(value/mass[total])
            ranks[total] = len(groups)
            for weights_group in groups.values():
                observed += mass[total]*sum(x*x for x in weights_group)/sum(weights_group)
        for r in range(5):
            dr = sum(sum(sorted(row.values(), reverse=True)[:r]) for row in atoms.values())
            gt = sum(p0 for t, p0 in mass.items() if ranks[t] > r)
            for theta in (Q(1, 17), Q(1, 6), Q(2, 3)):
                assert gt >= (observed-theta)/(1-theta)-dr
                shells += 1
    angles = [(Q(m*m-k*k, m*m+k*k), Q(2*m*k, m*m+k*k))
              for m in range(2, 11) for k in range(m+1)]
    for (u, v), (c, s) in product(angles, repeat=2):
        assert u*u+v*v == c*c+s*s == 1
        assert abs(c*u+s*v) >= abs(u)-abs(s)
        assert (c*u+s*v)**2 >= u*u-2*abs(s)
    for x, y in combinations([Q(j, 11) for j in range(12)], 2):
        for m in range(1, 12):
            p, r = Q(2, 5), Q(9, 10)
            assert (y**m-x**m)*p + x**m*r == p*y**m+(r-p)*x**m
    print(f"NQ47–59   {grams} nonuniform exterior squares, {shells} conditional ranks, {len(angles)**2} projections")


def flux_and_resets():
    # The nonzero physical block of the full flux transfer is determined by P.
    # Work directly on the rational n by n block for all integer powers.
    powers = 0
    for n, root in ((4, 2), (16, 4)):
        volume = 16
        a, c = Q(1, volume*root), Q(1, volume*n**4)
        physical = tuple(tuple(Q(i == j)+a*int((i+n//2) % n == j)+c/n
                                for j in range(n)) for i in range(n))
        cur = ident(n)
        for j in range(1, 3*volume+1):
            cur = matmul(cur, physical)
            trace = sum(row[i] for i, row in enumerate(cur))
            assert trace == ((1+a+c)**j+(n//2-1)*(1+a)**j+(n//2)*(1-a)**j)
            assert trace == n*cur[0][0]
            assert all(x > 0 for row in cur for x in row)
            if j == volume:
                assert 0 <= 1-physical[0][0]**volume/cur[0][0] <= Q(2, n)
            powers += 1
    # A small directed graph with four independent straight loops and one extra
    # parallel edge checks exact conditioning at fixed divergence and fixed pins.
    for n in (2, 3):
        counts = defaultdict(Counter)
        for x in product(range(n), repeat=6):
            q = (x[4]-x[5]) % n
            pinned = x[4]
            counts[q, pinned][x[:4]] += 1
        assert all(len(row) == n**4 and set(row.values()) == {1} for row in counts.values())

    uniform = [Q(1, 16)]*16
    distributions = Counter()
    projected = {}
    paths = 0
    for rule in range(4):
        for h in AXES:
            def key(x):
                parity = sum(x[j] for j in AXES if j != h) % 2
                return ((x[h], parity), (x[h],), (parity,), ())[rule]
            refresh = projection(uniform, tuple(map(key, WORDS)))
            reversible(refresh, uniform)
            assert matmul(refresh, refresh) == refresh
            for x, row in zip(WORDS, refresh, strict=True):
                for y, mass in zip(WORDS, row, strict=True):
                    if mass:
                        changes = set(changed(x, y))
                        for mask in range(1, 16):
                            if all(i in changes for i in AXES if mask & (1 << i)):
                                distributions[rule, mask] += mass/64
            kernel = mix(Q(7, 8), mix(Q(1, 3), ident(16), refresh),
                         projection(uniform, [0]*16))
            assert min(min(z) for z in kernel) > 0
            assert matmul(kernel, kernel) == mix(Q(49, 64), mix(Q(1, 9), ident(16), refresh),
                                              projection(uniform, [0]*16))
            for i, j in combinations(AXES, 2):
                # Exact lumpability onto the visible pair and equality of its kernel.
                table = {}
                for x, row in zip(WORDS, kernel, strict=True):
                    target = Counter()
                    for y, entry in zip(WORDS, row, strict=True):
                        target[y[i], y[j]] += entry
                    old = table.setdefault((x[i], x[j]), target)
                    assert old == target
                old = projected.setdefault((rule//2, h, i, j), table)
                assert old == table
                for a, b, c in product(table, repeat=3):
                    assert Q(1, 4)*old[a][b]*old[b][c] == Q(1, 4)*table[a][b]*table[b][c]
                    paths += 1
            if rule == 0:
                for i, j, k in [tuple(x for x in AXES if x != h)]:
                    indices = {word:j for j, word in enumerate(WORDS)}
                    x = (0, 0, 0, 0)
                    y = tuple(int(l in (i, j)) for l in AXES)
                    z = tuple(int(l in (i, k)) for l in AXES)
                    assert set(changed(y, z)) == {j, k}
                    assert refresh[indices[x]][indices[y]]*refresh[indices[y]][indices[z]] == Q(1, 16)
    targets = [(Q(3, 8), Q(1, 8), 0, 0),
               (Q(3, 8), Q(1, 8), Q(1, 32), 0),
               (Q(1, 2), Q(1, 4), Q(3, 32), 0),
               (Q(1, 2), Q(1, 4), Q(1, 8), Q(1, 16))]
    for rule, target in enumerate(targets):
        for mask in range(1, 16):
            assert distributions[rule, mask] == target[mask.bit_count()-1]
    for l in range(3, 14):
        for x in product(range(2), repeat=l):
            diff = sum((x[(i+1) % l]-x[i])**2 for i in range(l))
            assert max(x)*l <= 2*sum(x)+2*l*l*diff
    print(f"NQ60–65   {powers} physical powers, {paths} matched pair words, all 60 overlap entries")


def quat(q, p):
    a, b, c, d = q
    w, x, y, z = p
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y, a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def conj(q):
    a, b, c, d = q
    return a, -b, -c, -d


def wilson_grid():
    # Quaternion entries have common denominator 5. Every raw face is read once.
    L = 8
    points = list(product(range(L), repeat=4))
    edges = [(x, i) for x in points for i in AXES]
    def shift(x, i):
        return tuple((v+int(k == i)) % L for k, v in enumerate(x))
    def value(x, i):
        j = (sum((k+3)*(v+1)**2 for k, v in enumerate(x))+5*i+2*x[i]) % 3
        sign = 1-2*((sum(x)+i) % 2)
        return tuple([3]+[4*sign*int(k == j) for k in range(3)])
    fields = {e:value(*e) for e in edges}
    # M(a,b)=(b,a+b), using 00,01,10,11.
    def axis_color(e):
        x, i = e
        a = (0, 3, 1, 2)[i]
        for j in AXES:
            if x[j] % 2:
                a ^= i ^ j
        return a
    cells = [((x, i), (shift(x, i), j), (shift(x, j), i), (x, j))
             for x in points for i, j in combinations(AXES, 2)]
    hits = Counter()
    for cell in cells:
        assert len({axis_color(e) for e in cell}) == 4
        hits.update(cell)
    assert len(hits) == 4*L**4 and set(hits.values()) == {6}
    assert set(Counter(axis_color(e) for e in edges).values()) == {L**4}
    def score(data):
        s = 0
        for cell in cells:
            a, b, c, d = (data[e] for e in cell)
            s += 625-quat(quat(a, b), conj(quat(d, c)))[0]
        return s
    initial = score(fields)
    assert initial > 0 and len(cells) == 6*L**4
    for i in range(3):
        perm = list(AXES)
        perm[i], perm[i+1] = perm[i+1], perm[i]
        transformed = {(tuple(x[j] for j in perm), perm[k]):v for (x, k), v in fields.items()}
        assert score(transformed) == initial
    origin = tuple(0 for _ in AXES)
    g = (0, 1, 0, 0)
    transformed = {}
    for (x, i), v in fields.items():
        if x == origin:
            v = quat(g, v)
        if shift(x, i) == origin:
            v = quat(v, conj(g))
        transformed[x, i] = v
    assert score(transformed) == initial
    print(f"NQ2,47    {len(cells)} exact SU(2) faces, {len(edges)} six-staple counts, S4 generators and one gauge move")


def controls():
    a, b = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for cols in (1, 3):
        assert 0 < (4*a*b/(a+b)**2)**cols < 1
    assert Q(4, 3)**3 == Q(64, 27)
    samples = 0
    for n in (8, 16, 32, 64, 128, 256):
        for ratio in (1, 2, 4, 8, 16):
            N = n*ratio
            d = 4*sin(pi/N)**2
            r = (2/d)/sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
            assert 0 < r < 1 and 1-r*r <= 8/ratio**2
            if ratio == 1:
                assert r <= 2/3
            energy = 2*n*asinh(sin(pi/N))
            assert energy < 2*pi/ratio and 2*energy < 32
            assert abs(energy-2*pi/ratio) < 24/(ratio**3*n**2)
            assert abs(2*n*n*d-8*pi*pi/ratio**2) < 300/(ratio**4*n**2)
            samples += 1
    assert 2-40*Q(1, 20) == 0
    for i in range(1, 16):
        r = Q(i, 16)
        assert (1+3*r)*(1+3*r**3)-(1+3*r**2)**2 == 3*r*(1-r)**2 > 0
    for beta in (0.11, 0.25, 0.6):
        x = exp(beta)
        y = exp(-beta)
        plus, minus = 1., 0.
        for n in range(1, 41):
            plus, minus = x*plus+y*minus, y*plus+x*minus
            near((plus-minus)/(plus+minus), tanh(beta)**n)
    for L in (64, 128, 256, 512):
        assert 4*sin(pi/L)**2 < 1/log(L)
    for i in range(1, 11):
        a, b, u, v = Q(1, i+1), Q(i, 12), Q(1, 11), Q(i+1, 10)
        assert (a+b)*(a*u**2+b*v**2)-(a*u+b*v)**2 == a*b*(u-v)**2 > 0
    print(f"NQ66–69   magnetic deficit, {samples} Maxwell shapes, 15 thermal and 120 Ising checks, UV mixtures")




def path_transfer():
    """Exact finite test with a hidden state and two noncommuting reversible kernels."""
    w = tuple(Q(i, 10) for i in range(1, 5))
    a = projection(w, (0, 0, 1, 1))
    b = projection(w, (0, 1, 0, 1))
    mean = projection(w, (0,)*4)
    p = mix(Q(1, 15), mix(Q(1, 3), ident(4), a), mean)
    t = mix(Q(1, 3), ident(4), b)
    for m in (p, t):
        reversible(m, w)
    assert matmul(p, t) != matmul(t, p)
    p2 = matmul(p, p)
    funcs = tuple(tuple(Q(x) for x in a) for a in WORDS)
    smooth = {f:apply(p, f) for f in funcs}
    def path(k, seq):
        g = seq[-1]
        for f in seq[-2::-1]:
            g = tuple(x*y for x, y in zip(f, apply(k, g), strict=True))
        return dot(w, g)
    def deviation(k, g):
        return sum(w[i]*k[i][j]*(g[i]-g[j])**2 for i, j in product(AXES, repeat=2))
    counter = 0
    d = {f:deviation(t, smooth[f]) for f in funcs}
    for f, g in product(funcs, repeat=2):
        lhs = path(t, (f, g))**2
        diff = max(ZERO, lhs-path(p, (g, f)))
        assert diff*diff <= d[f]
        for z in (Q(1, 8), Q(1, 4)):
            use = tuple(v < 2*z for v in smooth[f])
            q = sum(w[i]*f[i] for i in AXES if use[i])
            assert q <= 2*z
        counter += 1
    triplets = (funcs[3], funcs[5], funcs[6], funcs[-1])
    good = 0
    for l in range(2, 6):
        for factors in product(triplets, repeat=l):
            delta = Q(1, 12)
            area = tuple(min(smooth[f][a] for f in factors) >= delta for a in AXES)
            mass = dot(w, area)
            delta2 = sum(deviation(k, smooth[f]) for k, f in zip(
                (ident(4), t, matmul(t,t), matmul(matmul(t,t),t),
                 matmul(matmul(t,t),matmul(t,t))), factors))
            bound = path(t, factors)-2*l*delta-delta2/delta**2
            assert mass >= bound
            good += int(bound > 0)
            z = smooth[factors[-1]]
            prev = dot(w, tuple(z[i]*area[i] for i in AXES))
            assert prev >= mass*delta
            for f in factors[-2:0:-1]:
                z = apply(p, tuple(x*y for x, y in zip(f, apply(p, z), strict=True)))
                new = dot(w, tuple(z[i]*area[i] for i in AXES))
                assert new >= delta**2*prev**2
                prev = new
            v = path(p2, factors)
            r = 2**(l-2)
            assert v >= delta*prev >= delta**(3*r-1)*mass**r
            counter += 1
    assert good > 0
    print(f"NQ70–79   {counter} rational transport and ordered-path tests, {good} positive common-set bounds")


def orbit_four(a, b):
    return Q(9, 4)-max(ZERO, Q(3, 2)-3*a-2*b, a+2*b-Q(3, 2))**2/3


def orbit_three(a, b):
    """Exact F3 in the form u - v/sqrt(3)."""
    if 16*b*b <= 3*(1-a)**2:
        return 2*a+4*b-a*a/2-8*b*b/3, 4*a*b
    assert a < 1
    return 3*a/2+4*b-8*b*b/(3*(1-a)), ZERO


def algebraic_le(u, v, r):
    """Whether u - v/sqrt(3) <= r for v >= 0."""
    assert v >= 0
    return u <= r or 3*(u-r)**2 <= v*v


def algebraic_ge(u, v, r):
    assert v >= 0
    return u >= r and 3*(u-r)**2 >= v*v


def orbit_certificate(data):
    """Input masses are exact counts from a block law, not raw row-distance estimates."""
    if (not isinstance(data, dict) or set(data)-{"singletons", "blocks"} or
            not isinstance(data.get("blocks"), list)):
        raise ValueError("Expected a list of blocks and an optional singleton count")
    singles = data.get("singletons", 0)
    if type(singles) is not int or singles < 0:
        raise ValueError("Expected a nonnegative integer singleton count")
    total, u, v, h = singles, ZERO, ZERO, ZERO
    for counts in data["blocks"]:
        if (not isinstance(counts, list) or len(counts) != 3 or
                any(type(k) is not int or k < 0 for k in counts) or not sum(counts)):
            raise ValueError("A block has three nonnegative integer counts, with positive sum")
        n = sum(counts)
        a, b = Q(counts[1], n), Q(counts[2], n)
        x, y = orbit_three(a, b)
        u, v, h = u+n*x, v+n*y, h+n*orbit_four(a, b)
        total += n
    if not total:
        raise ValueError("The full count must be positive")
    u, v, h = u/total, v/total, h/total
    assert algebraic_le(u, v, h) and algebraic_ge(u, v, ZERO)
    return {"H3":{"u":str(u), "v":str(v), "formula":"u - v / sqrt(3)"},
            "H4":str(h), "H3_le_one":algebraic_le(u, v, ONE), "H4_le_one":h <= ONE}


def orbit_table():
    # The simultaneous complement quotient is represented by v_3 = 0.
    labels = tuple(product(range(8), range(16)))
    def typ(t):
        return min(t.bit_count(), 4-t.bit_count())
    def word(v, t):
        return tuple((v ^ (15 if t & (1 << i) else 0)) & (15 ^ (1 << i)) for i in AXES)
    letters = {y:word(*y) for y in labels}
    assert len(set(letters.values())) == 128
    def coarse(letter, i):
        return min(letter, letter ^ (15 ^ (1 << i)))
    def frozen(v):
        return tuple(coarse(j, i) for i, j in enumerate(letters[v]))
    sizes = Counter()
    for v, t in labels:
        kind = typ(t)
        bit = lambda x, i: (x >> i) & 1
        # Ideal O12 row TV for the two coordinate swaps in O17.
        s = bit(t, 0) ^ bit(t, 1)
        left = bit(v, 0) ^ bit(v, 1)
        right = bit(v, 2) ^ bit(v, 3)
        direct = (left, right ^ bit(t, 2) ^ bit(t, 3))
        swapped = (right, left ^ bit(t, 0) ^ bit(t, 1))
        sizes[kind, 0] += 1
        sizes[kind, 1] += s
        sizes[kind, 2] += int(direct != swapped)
        # Ordinary v. a disjoint diagonal after the cross-center averages.
        ordinary = letters[v, t][0]
        assert (bit(ordinary, 1) ^ bit(ordinary, 2), bit(ordinary, 3)) == (
            bit(v, 1) ^ bit(v, 2), bit(v, 3) ^ bit(t, 0))
        for j in range(16):
            assert word(v ^ 15, t ^ 15) == letters[v, t]
            assert word(v ^ j, t) == tuple(
                u ^ (j & (15 ^ (1 << i))) for i, u in enumerate(letters[v, t]))
    for k in range(3):
        n = sizes[k, 0]
        s, t = Q(sizes[k, 1], n), Q(sizes[k, 2], n)
        a = 2*t-1
        b = 3*s/2-3*a/4
        assert (n, a, b) == ((16, 64, 48)[k], int(k == 1), int(k == 2))
    ds = {(u, v):distance(letters[u], letters[v]) for u, v in product(labels, repeat=2)}
    assert all(frozen(u) == frozen(v) for u, v in combinations(labels, 2) if ds[u, v] < 3)
    checked = Counter()
    for k in (3, 4):
        graph = {u:{v for v in labels if 0 < ds[u, v] < k} for u in labels}
        for cid, cl in enumerate(maximal_cliques(graph)):
            assert all(ds[u, v] < k for u, v in combinations(cl, 2))
            assert all(u in cl or any(ds[u, v] >= k for v in cl) for u in labels)
            classes = {v for v, _ in cl}
            checked[k, len(classes)] += 1
            if len(classes) == 1:
                assert len(cl) <= (5 if k == 3 else 8)
                assert all(ds[u,v] == (u[1] ^ v[1]).bit_count()
                           for u, v in combinations(cl, 2))
            else:
                assert k == 4 and len(classes) == 2 and len(cl) == 16
                r, s = classes
                assert typ(r ^ s) == 1
                assert sorted(len({letters[y][i] for y in cl}) for i in AXES) == [1,4,4,4]
            # Check an asymmetric positive integer measure on every maximal clique.
            weights = {p:1+(cid+5*p[0]+3*p[1]) % 11 for p in cl}
            n = sum(weights.values())
            a = Q(sum(w for p, w in weights.items() if typ(p[1]) == 1), n)
            b = Q(sum(w for p, w in weights.items() if typ(p[1]) == 2), n)
            e = Q(sum(weights[u]*weights[v]*ds[u,v] for u,v in product(cl, repeat=2)), n*n)
            if k == 3:
                x, y = orbit_three(a, b)
                assert algebraic_ge(x, y, e) and algebraic_le(x, y, Q(3,2))
            else:
                assert e <= orbit_four(a, b) <= Q(9,4)
    assert checked == {(3,1):448, (4,1):1984, (4,2):32}, checked
    triples = 0
    quads = 0
    for i in range(13):
        for j in range(13-i):
            a, b = Q(i,12), Q(j,12)
            x, y = orbit_three(a, b)
            h = orbit_four(a, b)
            assert algebraic_le(x, y, h)
            for w in (Q(k,12) for k in range(i,13-j)):
                if w == 1:
                    test = 2*a-a*a/2
                elif w == 0:
                    test = 4*b-8*b*b/3
                else:
                    test = 2*a+4*b-a*a/(2*w)-8*b*b/(3*(1-w))
                assert algebraic_ge(x, y, test)
                # NQ85 attaining families; all noncentral points in each family
                # have mutual distance two, and the endpoint types are exact.
                seen = Counter()
                obj = ZERO
                for mass, m, outer in [(w,a,(1,2,4,8)), (1-w,b,(3,5,9))]:
                    if mass == 0:
                        continue
                    law = {0:mass-m, **{l:m/len(outer) for l in outer}}
                    for l, z in law.items():
                        seen[typ(l)] += z
                    for l, l2 in product(law, repeat=2):
                        d = ds[(0,l),(0,l2)]
                        assert d <= 2
                        obj += d*law[l]*law[l2]/mass
                assert obj == test and seen[1] == a and seen[2] == b
                triples += 1
            z = (max(a+2*b,min(3*a+2*b, Q(3,2)))-a-2*b)/2
            amounts = (1-a-b,a-z,b,z)
            assert min(amounts) >= 0 and sum(amounts) == 1
            # Freeze row 0. Axis averaging then restores the three type orbits.
            law = {(v,t):amounts[t.bit_count()]/(2*comb(3,t.bit_count()))
                   for v in (0,1) for t in range(0,16,2)}
            assert sum(law.values()) == 1
            assert sum(w for (_,t),w in law.items() if typ(t)==1) == a
            assert sum(w for (_,t),w in law.items() if typ(t)==2) == b
            assert all(ds[x1,x2] <= 3 for x1,x2 in combinations(law,2))
            assert sum(m*law[q]*ds[p,q] for p,m in law.items() for q in law) == h
            quads += 1
    assert orbit_certificate({"blocks":[[1,0,0]]})["H3_le_one"]
    assert orbit_certificate({"blocks":[[0,4,0]],"singletons":2})["H3_le_one"]
    assert orbit_certificate({"blocks":[[1,1,0]],"singletons":1})["H4"] == "3/2"
    print(f"NQ80–93   {len(labels)} words, {sum(checked.values())} maximal cliques,"
          f" {triples} split and {quads} frozen-row laws, exact orbit decoding")



def slab_classes(joint):
    """Weighted edge cover and metric rounding from a finite two-slab law."""
    a = defaultdict(lambda: defaultdict(int))
    for (x, y), n in joint.items():
        a[x][y] += n
    w = {x:sum(row.values()) for x, row in a.items()}
    total = sum(w.values())
    row = {x:{y:Q(n, w[x]) for y, n in b.items()} for x, b in a.items()}
    def tv(x, y):
        return sum(abs(row[x].get(t, ZERO)-row[y].get(t, ZERO))
                   for t in row[x].keys() | row[y].keys())/2
    residual = dict(w)
    spent = 0
    bad = []
    for x, y in combinations(sorted(a), 2):
        if Q(1, 4) < tv(x, y) < Q(3, 4):
            bad.append((x, y))
            debit = min(residual[x], residual[y])
            residual[x] -= debit
            residual[y] -= debit
            spent += debit
    assert all(not min(residual[x], residual[y]) for x, y in bad)
    deleted = sum(w[x] for x in w if residual[x] == 0)
    assert deleted <= 2*spent
    classes = {}
    reps = []
    for x in sorted(w):
        if residual[x] == 0:
            classes[x] = -1
            continue
        old = next((c for c, u in enumerate(reps) if tv(x, u) <= Q(1, 4)), None)
        if old is None:
            old = len(reps)
            reps.append(x)
        classes[x] = old
    for x, y in combinations(reps, 2):
        assert tv(x, y) >= Q(3, 4)
    return classes, {"nonempty_inputs":len(a), "midrange_pairs":len(bad),
                     "deleted_mass":str(Q(deleted,total)), "retained_classes":len(reps)}


def slab_certificate(data, distance_only=False):
    if not isinstance(data, dict) or set(data) != {"rows"} or not isinstance(data["rows"], list):
        raise ValueError("Supply a nonempty list of slab rows")
    if not data["rows"]:
        raise ValueError("Empty slab law")
    pairs = [Counter() for _ in AXES]
    for row in data["rows"]:
        if (not isinstance(row, list) or len(row) != 10 or
                any(type(k) is not int for k in row) or row[-1] <= 0):
            raise ValueError("Each row needs z, four I and four J symbols, and a positive integer count")
        for i in AXES:
            pairs[i][row[1+i], row[5+i]] += row[-1]
    classes, summary = zip(*(slab_classes(p) for p in pairs), strict=True)
    counts = Counter()
    for z, *xy, n in data["rows"]:
        counts[(z, *(classes[i][xy[i]] for i in AXES))] += n
    rows = [[*t, n] for t, n in sorted(counts.items())]
    return {"axes":summary, "decoded":{"rows":rows},
            "report":static_certificate({"rows":rows}, distance_only)}


def slab_checks():
    # NQ94 with a genuinely dependent finite triple (I,J,rest), nonuniform at every step.
    checks = 0
    for seed in range(1,9):
        triples = list(product(range(2), range(3), range(2)))
        n = [1+(seed*j+3*j*j) % 13 for j in range(len(triples))]
        weights = tuple(Q(k,sum(n)) for k in n)
        x = projection(weights, [i for i, _, _ in triples])
        y = projection(weights, [j for _, j, _ in triples])
        scan = matmul(x,y)
        for l, (i1, _, _) in enumerate(triples):
            pi1 = sum(p for (i,_,_), p in zip(triples,weights,strict=True) if i == i1)
            for r, (_, j1, _) in enumerate(triples):
                pj1 = sum(p for (_,j,_), p in zip(triples,weights,strict=True) if j == j1)
                p12 = sum(p for (i,j,_), p in zip(triples,weights,strict=True)
                          if i == i1 and j == j1)
                assert scan[l][r]*pi1*pj1 == weights[r]*p12
                checks += 1
    # Close and distant ties at the two thresholds are kept. A small outlier
    # overlaps both large classes and must be covered without merging them.
    for n in range(1,41):
        law = {(0,0):8*n,(1,0):6*n,(1,1):2*n,(2,1):8*n,(3,0):1,(3,1):1}
        a, stat = slab_classes(law)
        assert a[3] == -1 and a[0] == a[1] != a[2] and a[2] != -1
        assert Q(stat["deleted_mass"]) == Q(2,24*n+2)
    sig = {"rows":[[0,*v,*v,i+1] for i,v in enumerate(WORDS[::3])]}
    result = slab_certificate(sig)
    assert result["decoded"] == {"rows":[[0,*v,i+1] for i,v in enumerate(WORDS[::3])]}
    assert result["report"] == static_certificate(result["decoded"])
    assert slab_certificate(sig, True)["report"] == {"ordinary":result["report"]["ordinary"]}
    for seed in range(24):
        d = {(k,j):1+(k*j+seed+5*j+3*k) % (seed+3)
             for k in range(6) for j in range(4)}
        cls, s = slab_classes(d)
        def tv(i,j):
            a = sum(d[i,t] for t in AXES)
            b = sum(d[j,t] for t in AXES)
            return sum(abs(Q(d[i,t],a)-Q(d[j,t],b)) for t in AXES)/2
        kept = [v for v in cls if cls[v] != -1]
        for x,y in combinations(kept,2):
            assert tv(x,y) <= Q(1,4) if cls[x] == cls[y] else tv(x,y) >= Q(3,4)
    print(f"NQ94–99   {checks} conditional density entries, 64 rounding tests and one joint slab table")



def ordinary_distances(pi_table):
    full = Counter()
    for row in pi_table.values():
        full.update(row)
    pairs = {}
    for i,j in combinations(AXES, 2):
        a,b,c = Counter(),Counter(),Counter()
        for y,w in full.items():
            a[y[i]] += w
            b[y[j]] += w
            c[y[i],y[j]] += w
        pairs[str(i)+str(j)] = 1-sum(w*w/max(a[l],b[r]) for (l,r),w in c.items())
    return {"pair_tv":{k:str(v) for k,v in pairs.items()},
            "mean_tv":str(sum(pairs.values())/6)}


def mixed_axes():
    for d in range(5):
        h = comb(d,3)
        assert d*(4-d) >= 2*d-3*h and 2*d*(4-d) >= 3*(d-h)
        assert d*(4-d) >= d-4*(d==4)
    count = 0
    for t in range(12):
        ys = WORDS[::2] if t % 2 else WORDS[1::2]
        a = [1+(j*j+2*j*t)%13 for j in range(8)]
        w = [Q(n,sum(a)) for n in a]
        projections = [projection(w,[v[i] for v in ys]) for i in AXES]
        rho = {0:dict(zip(ys,w,strict=True))}
        result = ordinary_distances(rho)
        D = Q(result["mean_tv"])
        for i,j in combinations(AXES,2):
            d = sum(w[l]*abs(projections[i][l][r]-projections[j][l][r])
                    for l,r in product(range(8),repeat=2))/2
            assert d == Q(result["pair_tv"][str(i)+str(j)])
        for m in range(1,8):
            k = projection(w,[(l*t+l*l)%m for l in range(8)])
            law = Counter()
            for l,r in product(range(8),repeat=2):
                law[distance(ys[l],ys[r])] += w[l]*k[l][r]
            p = sum(d*w0 for d,w0 in law.items())/4
            u = sum(comb(d,3)*w0 for d,w0 in law.items())/4
            assert sum(d*(4-d)*w0 for d,w0 in law.items()) <= 12*D
            assert u >= max(2*p/3-D,p-2*D) and law[4] >= p-3*D
            count += 1
    print(f"NQ100–103 {count} mixed endpoint laws and 72 ordinary TV identities")


def audit():
    raw = (ROOT/"README.md").read_text()
    tags = [int(x) for x in re.findall(r"\\tag\{NQ(\d+)\}", raw)]
    assert tags == list(range(1, 104)), tags
    assert raw.count(r"\[") == raw.count(r"\]")
    assert raw.count(r"\(") == raw.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", raw)
    for link in links:
        assert (ROOT/link.split("#")[0]).is_file(), link
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|sorry|admit|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    printed = re.findall(r"^#print axioms Squares177\.(\w+)", src, re.MULTILINE)
    assert names == printed and len(names) == len(set(names)) > 0
    print(f"NQ1–103    {len(links)} local links, {len(names)} named Lean declarations")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Read-only Mathlib cache not found")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Squares177\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Squares177\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0 {len(deps)} finite scalar and sum proofs, warnings as errors, axiom lists checked")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="Run the read-only Lean proof check")
    parser.add_argument("--distance-only", action="store_true",
                        help="Only compute NQ100 from --slabs or --table, without enumerating cliques")
    files = parser.add_mutually_exclusive_group()
    files.add_argument("--slabs", metavar="FILE", help="Round physical two-slab tables and bound the joint law")
    files.add_argument("--orbits", metavar="FILE", help="Compute the two exact orbit bounds from a JSON block table")
    files.add_argument("--table", metavar="FILE", help="Certify a finite JSON table. Use - for standard input")
    args = parser.parse_args()
    if args.distance_only and not (args.slabs or args.table):
        parser.error("--distance-only requires --slabs or --table")
    supplied = args.table or args.orbits or args.slabs
    if supplied:
        data = json.loads(sys.stdin.read() if supplied == "-" else Path(supplied).read_text())
        if args.orbits:
            report = orbit_certificate(data)
        elif args.slabs:
            report = slab_certificate(data, args.distance_only)
        else:
            report = static_certificate(data, args.distance_only)
        print(json.dumps(report, indent=2))
        if not args.lean:
            return
    else:
        for test in (wilson_grid, root_gaps, certificate_checks, empirical_product, binary_exhaustion,
                     ternary_exhaustion, boundary_fourth, actual_paths, chebyshev, wedge_and_shell,
                     flux_and_resets, controls, path_transfer, orbit_table, slab_checks, mixed_axes):
            test()
    names = audit()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()

