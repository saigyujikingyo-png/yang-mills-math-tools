"""Finite rational checks for the single-slice neutral tests. No field generation."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import asinh, cos, fsum, log, pi, prod, sin, tanh
import os
from pathlib import Path
import random
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
RNG = random.Random(182)
NAMES = ("neutral", "first", "second", "both")


def rat(x):
    if type(x) not in (F, int, str):
        raise ValueError("Use integers or rational strings")
    return F(x)


def normalized(values):
    a = tuple(map(rat, values))
    z = sum(a)
    if not a or min(a) < 0 or z <= 0:
        raise ValueError("Weights must be nonnegative with positive total")
    return tuple(x/z for x in a)


def read_table(rows):
    n = len(rows)
    if not n or any(len(row) != n for row in rows):
        raise ValueError("A nonempty square joint table is required")
    flat = normalized(x for row in rows for x in row)
    p = tuple(flat[i*n:(i+1)*n] for i in range(n))
    nu = tuple(map(sum, p))
    if nu != tuple(map(sum, zip(*p))) or min(nu) <= 0:
        raise ValueError("Equal, strictly positive marginals are required")
    return p, nu


def characters(obj):
    p, nu = read_table(obj["table"])
    B = 2*rat(obj["X"])
    if B <= 0:
        raise ValueError("X must be positive")
    identity = tuple(range(len(nu)))
    x, y = (tuple(obj.get(k, identity)) for k in ("flip1", "flip2"))
    for a in (x, y):
        if tuple(sorted(a)) != identity or any(a[a[i]] != i for i in identity):
            raise ValueError("Each flip must be an involution")
        if any(p[a[i]][a[j]] != p[i][j] for i in identity for j in identity):
            raise ValueError("Apply each flip simultaneously in the two slots")
    if any(x[y[i]] != y[x[i]] for i in identity):
        raise ValueError("The two flips must commute")
    permutations = identity, x, y, tuple(x[y[i]] for i in identity)
    out = {}
    for chi, name in enumerate(NAMES):
        score = norm = F(0)
        for i, j in product(identity, repeat=2):
            w = nu[i]*nu[j]
            k = sum((-1)**((chi & h).bit_count()) * p[a[i]][j]
                    for h, a in enumerate(permutations))/(4*w)
            val = max(-B, min(B, k))
            score += w*(2*val*k-val*val)
            norm += w*k*k
        assert 0 <= score <= norm
        out[name] = score
    assert max(out.values()) == out["neutral"]
    return out


def marks(obj):
    """Compute inputs to NR25g for a user-specified pair of event families."""
    p, nu = read_table(obj["table"])
    n = len(nu)
    X, sigma, gamma = (rat(obj[k]) for k in ("X", "sigma", "gamma"))
    if not (X > 0 and 0 < sigma <= gamma <= 1):
        raise ValueError("Need X positive and 0 < sigma <= gamma <= 1")

    def family(key):
        a = obj[key]
        flat = [i for group in a for i in group]
        if not a or not all(a) or len(set(flat)) != len(flat) or any(
                type(i) is not int or i not in range(n) for i in flat):
            raise ValueError("Each family must be nonempty with disjoint nonempty index sets")
        return tuple(map(tuple, a))

    fine, broad = family("fine"), family("coarse")
    h = tuple(obj["group"])
    if len(h) != len(fine) or any(type(i) is not int or i not in range(len(broad)) for i in h):
        raise ValueError("Need one valid coarse group for each fine label")

    def pair(a, b):
        return sum(p[i][j] for i in a for j in b)

    diag = [X*pair(d, d)/sigma**2 for d in fine]
    paired = [X*pair(d, broad[k])/(sigma*gamma) for d, k in zip(fine, h, strict=True)]
    wrong = sum(pair(d, e) for i, d in enumerate(fine) for j, e in enumerate(fine) if i != j)
    wrong_group = sum(pair(d, e) for d, k in zip(fine, h, strict=True)
                      for j, e in enumerate(broad) if j != k)
    return {"count": len(fine), "max_group": max(h.count(i) for i in set(h)),
            "min_diag_scaled": min(diag), "max_diag_scaled": max(diag),
            "min_paired_scaled": min(paired), "wrong": wrong, "wrong_group": wrong_group,
            "w": 1/X+wrong+wrong_group}


def score_demo():
    data = {"X": 8, "table": [[int(i == j) for j in range(8)] for i in range(8)],
            "flip1": [i ^ 1 for i in range(8)], "flip2": [i ^ 2 for i in range(8)]}
    assert characters(data) == dict.fromkeys(NAMES, F(2))
    example = {"X": 8, "table": [[1, 0], [0, 1]]}
    assert characters(example) == dict(zip(NAMES, map(F, (2, 0, 0, 0))))
    example = {"X": 2, "table": [[999, 0], [0, 1]]}
    assert characters(example)["neutral"] == 1+F(8, 1000)-F(16, 10**6)


def matrix_add(v, w, x, y):
    return [[x*a+y*b for a, b in zip(r, s, strict=True)]
            for r, s in zip(v, w, strict=True)]


def norm_sq(k, nu):
    return sum(x*y*a*a for x, row in zip(nu, k) for y, a in zip(nu, row))


def mixture(p, channels):
    return [[sum(w*f[i]*f[j] for w, f in zip(p, channels, strict=True))
             for j in range(len(channels[0]))] for i in range(len(channels[0]))]


def equivariant_channels():
    for case in range(48):
        blocks = 1 + case % 3
        base = 1 + case % 2
        p = normalized(RNG.randint(1, 12) for _ in range(blocks))
        rows = [normalized(RNG.randint(1, 17) for _ in range(4*base)) for _ in p]
        nu = tuple(a/4 for a in p for _ in range(4))
        r = range(4*base)
        labels = range(4*blocks)
        channel = [[row[i ^ h] for i in r] for row in rows for h in range(4)]
        joint = mixture(nu, channel)
        obs = tuple(map(sum, joint))
        data = {"X": 128, "table": joint, "flip1": [i ^ 1 for i in r],
                "flip2": [i ^ 2 for i in r]}
        # The posterior Gram matrix in the orthonormal character basis.
        gains = characters(data)
        for h, name in enumerate(NAMES):
            signed = [[sum(channel[4*j+l][i]*(-1)**((h & l).bit_count())
                           for l in range(4))/4 for i in r] for j in range(blocks)]
            gram = [[sum(row[i]*col[i]/obs[i] for i in r)
                     for col in signed] for row in signed]
            assert gains[name] == norm_sq(gram, p) <= blocks
        raw = sum(joint[i][j]**2/(obs[i]*obs[j]) for i in r for j in r)
        assert sum(gains.values()) == raw
        # A different marginal as well as a different joint law.
        d = F(1, 81+case)
        extra = normalized(1+i//4 for i in r)
        other = [[((1-d)*joint[i][j]+d*extra[i]*extra[j]) for j in r] for i in r]
        eps = sum(abs(joint[i][j]-other[i][j]) for i in r for j in r)
        B = 8
        a = characters(dict(data, X=4))
        b = characters(dict(data, X=4, table=other))
        assert max(abs(a[k]-b[k]) for k in NAMES) <= 4*B*eps+(B*eps)**2
        # The cap costs at most the number of rare labels.
        assert all(gains[k]-a[k] <= sum(nu[y] < F(1, B) for y in labels) for k in NAMES)
    print("Characters  48 equivariant channels, Gram identities, clipping, changing marginals")


def masses(p, labels):
    x = defaultdict(F)
    for v, q in zip(labels, p, strict=True):
        x[v] += q
    return x


def finite_projection(p, x, a):
    px, pa = masses(p, x), masses(p, a)
    pairs = masses(p, list(zip(x, a)))
    r = range(len(p))
    P = [[F(x[i] == x[j])/px[x[i]] for j in r] for i in r]
    K = [[sum(pairs[t, a[i]]*pairs[t, a[j]]/px[t] for t in px)/(pa[a[i]]*pa[a[j]])
          for j in r] for i in r]
    n = norm_sq(K, p)
    trace = sum(w*K[i][i] for i, w in enumerate(p))
    assert n <= trace <= len(px) and trace**2 <= len(px)*n
    col = sum(pairs[t, b]**2/pa[b] for t in px for b in pa)
    assert min(px.values())*trace <= col <= max(px.values())*trace
    assert 1-col <= max(px.values())*(len(px)-n)
    return P, K


def projection_cases():
    partitions = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)]
    count = 0
    for weights in ((1, 1, 1), (1, 2, 7), (1, 6, 4)):
        p = normalized(weights)
        computed = {(x, a): finite_projection(p, x, a) for x, a in product(partitions, repeat=2)}
        for x, y, a in product(partitions, repeat=3):
            P, K = computed[x, a]
            Q, L = computed[y, a]
            d2 = norm_sq(matrix_add(P, Q, 1, -1), p)
            e2 = norm_sq(matrix_add(K, L, 1, -1), p)
            avg = matrix_add(P, Q, F(1, 2), F(1, 2))
            ca = matrix_add(K, L, F(1, 2), F(1, 2))
            residual = norm_sq(matrix_add(avg, ca, 1, -1), p)
            defect = F(len(set(x))+len(set(y)), 2)-(norm_sq(K, p)+norm_sq(L, p))/2
            assert defect == d2/4+residual-e2/4
            px, py, pairs = masses(p, x), masses(p, y), masses(p, list(zip(x, y)))
            tv = 1-sum(z*z/max(px[i], py[j]) for (i, j), z in pairs.items())
            assert tv <= max(*px.values(), *py.values())*d2
            count += 1
    print(f"Projection  {count} weighted triples, split defect, collision bounds, resampling TV")


def binary_rank(rows):
    pivot = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivot:
                pivot[k] = x
                break
            x ^= pivot[k]
    return len(pivot)


def strip_topology(n, h, oblique):
    nodes = {p for p in product(range(n), repeat=3) if (p[0]+oblique*p[1]) % n <= h}

    def step(p, i):
        return tuple((x+int(j == i)) % n for j, x in enumerate(p))

    edges = {(p, i): 0 for p in nodes for i in range(3) if step(p, i) in nodes}
    edges = {e: 1 << k for k, e in enumerate(edges)}
    coboundary = dict.fromkeys(nodes, 0)
    cuts = [0]*3
    for (p, i), e in edges.items():
        coboundary[p] ^= e
        coboundary[step(p, i)] ^= e
        if p[i] == n-1:
            cuts[i] ^= e
    faces = []
    for p in nodes:
        for i, j in combinations(range(3), 2):
            side = [(p, i), (p, j), (step(p, i), j), (step(p, j), i)]
            if all(e in edges for e in side):
                faces.append(sum(edges[e] for e in side))
    assert all((f & c).bit_count() % 2 == 0 for c in cuts for f in faces)
    graph = list(coboundary.values())
    rank = binary_rank(graph)
    assert rank == len(nodes)-1
    dim = 3 if h == n-1 else 2
    assert len(edges)-rank-binary_rank(faces) == dim
    assert binary_rank(graph+cuts)-rank == dim
    if h < n-1:
        # On a tilted strip the first two ambient cuts have the same restriction.
        assert binary_rank(graph+[cuts[0] ^ (oblique*cuts[1])]) == rank


def topology():
    for n in (6, 8, 10):
        for h in (2, n//2, n-1):
            for oblique in (0, 1):
                strip_topology(n, h, oblique)
    for b in range(1, 17):
        n = 64*b
        # Slot starts and widths are in units of one lattice edge.
        intervals = [set(range(8*j, 8*j+5)) for j in range(2*b)]
        assert len(set.union(*intervals)) == 2*b*5
        assert max(set.union(*intervals)) < n//2
    for n in (64, 128, 192):
        a = {x for x in range(n//2+1) if min((3*n//4-x) % n, (x-3*n//4) % n) >= 9*n//32}
        assert min(a) == n//32 and max(a) == 15*n//32
        assert a.isdisjoint({(x+n//2) % n for x in a})
    print("Geometry    18 straight or oblique complexes, ambient cuts, 16 slot layouts, annuli")


def cluster_examples():
    for n in range(2, 12):
        for k in range(1, n+1):
            # Output a uniformly selected k-set containing the (uniform) true label.
            p = F(k-1, n-1)
            diag, off = F(1, k), p/k
            assert diag+(n-1)*off == 1
            assert n*(diag*diag+(n-1)*off*off) == 1+F((n-k)**2, k*k*(n-1))
            if n <= 6:
                sets = list(combinations(range(n), k))
                law = [normalized(int(i in a) for a in sets) for i in range(n)]
                score = characters({"X": n, "table": mixture([F(1, n)]*n, law)})
                assert score["neutral"] == n*(diag*diag+(n-1)*off*off)
    for k in range(2, 9):
        # Slice-wise independent erasure of both end bits loses a real channel.
        matched = [[int(i == j) for i in range(k)] for j in range(k)]
        lost = [[1]*k for _ in range(k)]
        assert characters({"X": k, "table": matched})["neutral"] == k
        assert characters({"X": k, "table": lost})["neutral"] == 1
    print("Examples    65 subset channels, 20 full enumeration tests and independent erasure")


def two_level_examples():
    for m in (2, 4, 6, 8, 12, 16):
        for sigma, gamma in ((F(1, 8), F(1, 2)), (F(1, 32), F(1, 4))):
            rows = [[F(0)]*(m+m//2+1) for _ in range(m)]
            for i in range(m):
                rows[i][i], rows[i][m+i//2], rows[i][-1] = sigma, gamma, 1-sigma-gamma
            p = [F(1, m)]*m
            table = mixture(p, rows)
            query = {"X": m, "table": table, "sigma": sigma, "gamma": gamma,
                     "fine": [[i] for i in range(m)], "group": [i//2 for i in range(m)],
                     "coarse": [[m+i] for i in range(m//2)]}
            out = marks(query)
            assert out == {"count": m, "max_group": 2, "min_diag_scaled": 1,
                           "max_diag_scaled": 1, "min_paired_scaled": 1, "wrong": 0,
                           "wrong_group": 0, "w": F(1, m)}
            expected = 1+(m//2-1)*(sigma+gamma)**2+(m//2)*sigma**2
            assert characters(query)["neutral"] == expected
            if m >= 4:
                # Reassigning one tag to a wrong group is detected.
                h = query["group"]
                h[0] = 1
                test = marks(query)
                assert test["min_paired_scaled"] == 0 and test["wrong_group"] == sigma*gamma/m
                h[0] = 0
            # A full-support perturbation replaces singular event pairs.
            eps = F(1, 50*m)
            marginal = tuple(map(sum, table))
            noisy = matrix_add(table, mixture([1], [marginal]), 1-eps, eps)
            observed = marks(dict(query, table=noisy))
            assert observed["w"] <= F(1, m)+2*eps
            assert observed["min_paired_scaled"] >= 1-eps
    for n in range(2, 9):
        for _ in range(20):
            d = normalized(RNG.randint(1, 9) for _ in range(n))
            z = sum(d)-max(d)
            assert z*z <= sum(a*b for i, a in enumerate(d) for j, b in enumerate(d) if i != j)
            assert sum(x*x for x in d)-max(d)**2 <= max(d)*z
    print("Marks       12 two-level channels, grouped errors, 140 off-diagonal bounds")


def residual_columns():
    axes = range(4)
    pairs = tuple(combinations(axes, 2))
    counts = defaultdict(int)
    for v in product((0, 1), repeat=4):
        for noise in product((0, 1), repeat=6):
            ordinary = [{h: v[h] for h in axes if h != i} for i in axes]
            for idx, (i, j) in enumerate(pairs):
                outside = {h: v[h] for h in axes if h not in (i, j)}
                inner = v[i] ^ v[j] ^ noise[idx]
                assert all(outside[k] == ordinary[i][k] == ordinary[j][k] for k in outside)
                for k in outside:
                    ell = next(h for h in outside if h != k)
                    counts[idx, k, ordinary[k][i] ^ ordinary[k][j], ordinary[k][ell], inner] += 1
    assert len(counts) == 6*2*4*2 and set(counts.values()) == {128}
    print("Residual    1024 joint rows, 12 exterior comparisons, one independent interior bit")


def column_variances():
    for n in range(2, 8):
        for _ in range(8):
            p, q = (normalized(RNG.randint(1, 9) for _ in range(n)) for _ in range(2))
            z = [[F(RNG.randint(-9, 9), 9) for _ in range(n)] for _ in range(n)]
            a = [sum(q[j]*z[i][j] for j in range(n)) for i in range(n)]
            b = [sum(p[i]*z[i][j] for i in range(n)) for j in range(n)]
            mean = sum(x*y for x, y in zip(p, a))
            assert mean == sum(x*y for x, y in zip(q, b))
            avar = sum(x*(y-mean)**2 for x, y in zip(p, a))
            bvar = sum(x*(y-mean)**2 for x, y in zip(q, b))
            def avg(f):
                return sum(p[i]*q[j]*f(i, j) for i, j in product(range(n), repeat=2))
            var = avg(lambda i, j: (z[i][j]-mean)**2)
            left = avg(lambda i, j: (z[i][j]-a[i])**2)
            right = avg(lambda i, j: (z[i][j]-b[j])**2)
            both = avg(lambda i, j: (a[i]-b[j])**2)
            assert var == left+avar == right+bvar
            assert both == avar+bvar and var <= 2*(left+both)
            assert both <= 2*(left+right)
    print("Columns     48 independent pairs with a shared target, conditional variances")


def heat_projections():
    # A real rank-n projection (I,Q; Q^T,I)/2 with diagonal 1/2.
    for n in range(2, 9):
        for _ in range(4):
            v = [RNG.randint(1, 7) for _ in range(n)]
            q = [[int(i == j)-F(2*x*y, sum(z*z for z in v)) for j, y in enumerate(v)]
                 for i, x in enumerate(v)]
            K = [[(F(i == j) if i//n == j//n else q[i % n][j % n])/2
                  for j in range(2*n)] for i in range(2*n)]
            indices = range(2*n)
            assert all(sum(K[i][l]*K[l][j] for l in indices) == K[i][j]
                       for i, j in product(indices, repeat=2))
            same = [K[i][j] for i, j in product(indices, repeat=2) if i % n == j % n]
            leakage = n-sum(x*x for x in same)
            loss = n-sum(same)/2
            neg = sum(max(0, -x) for x in same)
            assert 0 <= loss <= leakage+neg
            assert neg**2 <= 4*n*sum(max(0, -x)**2 for x in same)
            assert all(max(0, -x)**2 <= (x-F(1, 2))**2 for x in same)
    print("Heat        28 signed projections, normalization, positive-kernel loss")


def affine_examples():
    for q in (2, 3, 5, 7, 11):
        n = q*q
        points = list(product(range(q), repeat=2))
        lines = {(a, b): {(x, (a*x+b) % q) for x in range(q)}
                 for a, b in product(range(q), repeat=2)}
        lines.update({(q, b): {(b, y) for y in range(q)} for b in range(q)})
        dist = best = total = dual = F(0)
        for s, t in product(lines, repeat=2):
            overlap = len(lines[s] & lines[t])
            weight = F(overlap, n*(q+1)**2)
            independent = F(1, len(lines)**2)
            dist += abs(weight-independent)
            total += weight
            best += F(bool(overlap), n*(q+1)**2)
            # Every posterior on a line is uniform. The test is their affinity.
            dual += (weight-independent)*F(overlap, q)
            if s[0] != t[0]:
                assert weight == independent and overlap == 1
        assert total == 1 and best == F(q, q+1)+F(1, q*(q+1))
        assert dist == F(2*(q-1), q*(q+1)) and dual == dist/2
        # Each row density is q times membership. Its 3/2 moment squared is q.
        bound = F(q, n)
        assert bound <= 2*dist+F(2, n)
        assert best**3 <= (q*bound)**2 and n == len(points)
    for _ in range(25):
        weights = normalized(RNG.randint(1, 12) for _ in range(4))
        channels = [normalized(RNG.randint(1, 11) for _ in range(5)) for _ in range(4)]
        joint = mixture(weights, channels)
        nu = tuple(map(sum, joint))
        # The positivity identity in NR34c with arbitrary rational feature columns.
        columns = [[F(RNG.randint(-9, 9), 9) for _ in nu] for _ in weights]
        direct = sum((joint[i][j]-nu[i]*nu[j])*sum(w*c[i]*c[j]
                     for w, c in zip(weights, columns)) for i, j in product(range(5), repeat=2))
        square = sum(w*z*sum((a-b)*v for a, b, v in zip(p, nu, c))**2
                     for w, p in zip(weights, channels) for z, c in zip(weights, columns))
        assert direct == square >= 0
        assert direct <= sum(abs(joint[i][j]-nu[i]*nu[j]) for i, j in product(range(5), repeat=2))
    print("Affinity    5 affine planes and 25 exact mixture-square identities")


def shell_cases():
    n = count = 0
    for _ in range(56):
        labels = range(RNG.randint(2, 5))
        rows = tuple(product(range(3), range(2), range(4), range(2)))
        weights = normalized(RNG.randint(1, 15) for _ in rows)
        p = dict(zip(rows, weights))
        outer = {(t, h): (t % 2, RNG.choice(labels)) for t in range(4) for h in range(2)}
        guess = {(s, k, v): RNG.choice(labels) for s, k, v in product(range(3), range(2), range(2))}
        P, ps, pt, lift, vy = (defaultdict(F) for _ in range(5))
        err = F(0)
        for (s, k, t, h), z in p.items():
            P[s, t] += z
            ps[s] += z
            pt[t] += z
            lift[t, h] += z
            v, y = outer[t, h]
            vy[v, y] += z
            err += z*(guess[s, k, v] != y)
        best = sum(max(vy[v, y] for y in labels) for v in range(2))
        for d in (F(1, 8), F(1, 2), F(2, 3), F(1)):
            fail = miss = F(0)
            for s, t in P:
                success = any(lift[t, h] >= d*pt[t] and guess[s, k, outer[t, h][0]] == outer[t, h][1]
                              for h, k in product(range(2), repeat=2))
                fail += P[s, t]*(not success)
                miss += ps[s]*pt[t]*success
            assert fail <= err + 2*d and d*miss <= 2*best
            for R in (F(1, 2), F(1), F(3, 2)):
                prob = sum(ps[s]*pt[t] for s, t in P if P[s, t] > R*ps[s]*pt[t])
                assert prob <= miss+fail/R
                count += 1
        n += 1
    print(f"Shell test  {n} positive tables and {count} lift thresholds")


def hidden_tables():
    for n in (2, 3, 4):
        M, delta, eta = n*n, F(1, n), F(1, n**6)
        visible = range(1, M)
        p, byv = defaultdict(F), defaultdict(F)
        error = total = F(0)
        for j, u, v, k, w in product(visible, (0, 1), range(M), visible, (0, 1)):
            a, b = (delta if u else 1-delta), (delta if w else 1-delta)
            clean = a*int(u == w)*(F(1, M-1) if u else int(k == j))/(M*(M-1))
            mixed = a*b/(M*(M-1)**2)
            z = (1-eta)*clean+eta*mixed
            y = v if w else (v+k) % M
            pred = v if u else (v+j) % M
            assert z > 0
            p[j, v, k] += z
            byv[v, y] += z
            error += z*(pred != y)
            total += z
        assert total == 1 and error <= eta
        assert M*sum(x*x for x in byv.values()) == F(2, n*(n+1))
        h = delta+eta*(1-delta)
        for (j, v, k), z in p.items():
            assert z*M*(M-1)**2 == h+(1-h)*(M-1)*int(j == k)
    for n in (4, 32, 256, 2048):
        M = n*n
        h = F(1, n)+F(1, n**6)*(1-F(1, n))
        ratio = ((1-h)*(M-1)+h)**2/(h*h)
        assert F(1, 4) < ratio/M**3 < 1
        assert (1-h)**2*(1-F(1, M-1)) >= 1-F(3, n)
    print("Hidden bit  3 strictly positive examples with full support, cubic scale")


def controls():
    a, b = (1/tanh(pi*s/32) for s in (1, 3))
    assert 0 < (4*a*b/(a+b)**2)**3 < 4*a*b/(a+b)**2 < 1
    assert F(4, 3)**3 == F(64, 27)
    for n in (64, 128, 512):
        energies, fractions = [], []
        for ratio in (1, 2, 4, 16, 128):
            d = 4*sin(pi/(n*ratio))**2
            den = fsum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
            energies.append(2*n*asinh(sin(pi/(n*ratio))))
            fractions.append(2/(den*d))
        assert 2*energies[0] < 4*pi < 32 and energies[-1] < 1/16
        assert all(x > y for x, y in zip(energies, energies[1:]))
        assert all(x < y for x, y in zip(fractions, fractions[1:]))
        assert fractions[0] <= 2/3 and 1-F(1, 4096) < fractions[-1] < 1
    assert 2-40*F(1, 20) == 0
    for r in (F(1, 5), F(1, 3), F(7, 8)):
        assert (1+3*r)*(1+3*r**3)-(1+3*r*r)**2 == 3*r*(1-r)**2 > 0
        for n in range(1, 8):
            den = num = F(0)
            for s in product((-1, 1), repeat=n+1):
                w = prod(1+r*v*y for v, y in zip(s, s[1:]))
                num += w*s[0]*s[-1]
                den += w
            assert num/den == r**n > r**(n+1)
    assert all(4*sin(pi/n)**2 < 1/log(n) for n in (64, 128, 8192))
    assert abs(8*sin(pi/4)**2-4) < 1e-14
    for u, v, p, q in product(range(1, 5), repeat=4):
        assert (p+q)*(p*u*u+q*v*v)-(p*u+q*v)**2 == p*q*(u-v)**2
    print("Controls    U(1), longitudinal limit, conformal, Ising, UV and two frequencies")


def audit():
    doc = (ROOT/"README.md").read_text()
    tags = [int(i) for i in re.findall(r"\\tag\{NR(\d+)\}", doc)]
    assert tags and tags == list(range(1, max(tags)+1)), tags
    extra = re.findall(r"\\tag\{NR(\d+[a-z]+)\}", doc)
    assert extra == (["25"+c for c in "abcdefgh"]+["28"+c for c in "abcdef"]
                     +["34"+c for c in "abcdef"]+["43a"])
    assert doc.count(r"\(") == doc.count(r"\)") and doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for u in links:
        assert (ROOT/u.split("#")[0]).is_file(), u
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    calls = re.findall(r"^#print axioms Neutral182\.(\w+)", src, re.M)
    assert names == calls and len(names) == len(set(names)) > 0
    print(f"Audit       {len(tags)+len(extra)} equations, {len(links)} local links, {len(names)} proofs")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("The Mathlib build cache is missing")
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Neutral182\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps += [(name, "") for name in re.findall(
        r"'Neutral182\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32   {len(deps)} declarations with checked dependencies, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lean", action="store_true")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--score", metavar="FILE", help="Joint table as JSON, use - for stdin")
    mode.add_argument("--marks", metavar="FILE", help="Two event families as JSON, use - for stdin")
    args = ap.parse_args()
    file = args.score or args.marks
    if file:
        data = json.loads(sys.stdin.read() if file == "-" else Path(file).read_text())
        print(json.dumps((marks if args.marks else characters)(data), default=str))
        if not args.lean:
            return
    names = audit()
    score_demo()
    topology()
    equivariant_channels()
    projection_cases()
    cluster_examples()
    two_level_examples()
    residual_columns()
    column_variances()
    heat_projections()
    affine_examples()
    shell_cases()
    hidden_tables()
    controls()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()
