#!/usr/bin/env python3
"""Finite checks and two rational table readers for Gauze185, NG1–43."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import asinh, cos, exp, isqrt, log, pi, sin, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def rational(x):
    if type(x) not in (int, str, Q):
        raise ValueError("Use integers or fraction strings for exact inputs")
    return Q(x)


def atom(x):
    if type(x) in (int, str):
        return x
    if isinstance(x, list):
        return tuple(atom(a) for a in x)
    raise ValueError("Reports must be strings, integers or nested lists")


def normalize(raw):
    z = sum(raw.values())
    if z <= 0 or any(w < 0 for w in raw.values()):
        raise ValueError("Expected nonnegative weights of positive total mass")
    return {k: Q(v) / z for k, v in raw.items() if v}


def push(law, fn):
    out = defaultdict(Q)
    for k, w in law.items():
        out[fn(k)] += w
    return dict(out)


def read_table(seq, *, conditional):
    rows = defaultdict(Q)
    fields = ("core", "left", "right") if conditional else ("left", "right")
    for row in seq:
        key = tuple(atom(row[k]) for k in fields)
        w = rational(row["mass"])
        if w < 0:
            raise ValueError("Negative entry")
        if not conditional and not all(isinstance(k, tuple) and len(k) == 4 for k in key):
            raise ValueError("Recovery expects four surface reports on each side")
        rows[key] += w
    return normalize(rows)


def tv(p, q):
    return sum(abs(p.get(i, 0) - q.get(i, 0)) for i in p.keys() | q.keys()) * Q(1, 2)


def conditionals(law):
    mar = push(law, lambda z: z[0])
    rows = {x: {} for x in mar}
    for (x, y), w in law.items():
        rows[x][y] = w / mar[x]
    return mar, rows


def cluster(pair):
    """NG33. Maximize remaining inner mass, remove the larger ball."""
    margin, q = conditionals(pair)
    dist = {(x, z): tv(q[x], q[z]) for x in q for z in q}
    left = {}
    pivot_mass = []
    while len(left) < len(q):
        small = {z: sum(w for x, w in margin.items() if x not in left and
                        dist[x, z] < Q(1, 8)) for z in q}
        center = max(small, key=small.__getitem__)
        assert small[center] > 0
        for x in q:
            if x not in left and dist[x, center] < Q(1, 4):
                left[x] = len(pivot_mass)
        pivot_mass.append(small[center])
    aux = push(pair, lambda ab: (ab[1], left[ab[0]]))
    _, cond = conditionals(aux)
    right = {y: max(row, key=row.__getitem__) for y, row in cond.items()}
    return left, right, pivot_mass


def recover(law, count):
    if count < 0:
        raise ValueError("Count must be nonnegative")
    maps = [cluster(push(law, lambda lr: (lr[0][k], lr[1][k]))) for k in range(4)]
    decoded = push(law, lambda lr: tuple(tuple(m[side][lr[side][k]]
                                                 for k, m in enumerate(maps))
                                          for side in (0, 1)))
    left = push(decoded, lambda lr: lr[0])
    selected = sorted(left.items(), key=lambda e: (-e[1], e[0]))
    return {"per_direction": [len(m[2]) for m in maps],
            "disagreement": str(sum(w for (x, y), w in decoded.items() if x != y)),
            "mass_in_first_n": str(sum(w for _, w in selected[:count])),
            "cells": [{"name": k, "mass": str(w)} for k, w in selected]}


def positive_index(mat):
    """Exact inertia by symmetric permutations and Schur elimination."""
    a = [[Q(x) for x in row] for row in mat]
    assert all(len(row) == len(a) for row in a)
    assert all(a[i][j] == a[j][i] for i in range(len(a)) for j in range(i))
    pos = 0
    while a:
        n = len(a)
        k = next((k for k in range(n) if a[k][k]), None)
        if k is None:
            # An off-diagonal 2x2 block [[0,b],[b,0]] has one positive root.
            ij = next(((i, j) for i in range(n) for j in range(i) if a[i][j]), None)
            if ij is None:
                break
            i, j = ij
            rest = [t for t in range(n) if t not in (i, j)]
            a = [[a[x][y]-(a[x][i]*a[j][y]+a[x][j]*a[i][y])/a[i][j]
                  for y in rest] for x in rest]
            pos += 1
        else:
            pos += int(a[k][k] > 0)
            rest = [i for i in range(n) if i != k]
            a = [[a[x][y] - a[x][k]*a[k][y]/a[k][k] for y in rest] for x in rest]
    return pos


def rank_and_trace(pair, cut2):
    """Normalized singular count above sqrt(cut2), and sum of all squares."""
    p = push(pair, lambda t: t[0])
    q = push(pair, lambda t: t[1])
    if len(p) > len(q):
        p, q = q, p
        pair = {(y, x): w for (x, y), w in pair.items()}
    gram = [[sum(Q(pair.get((x, y), 0))*pair.get((z, y), 0)/w for y, w in q.items())
             for z in p] for x in p]
    trace = sum(gram[i][i]/p[x] for i, x in enumerate(p))
    for i, x in enumerate(p):
        gram[i][i] -= cut2*p[x]
    return positive_index(gram), trace


def arm_stats(law, gamma):
    if not 0 < gamma < 1:
        raise ValueError("gamma must lie strictly between zero and one")
    cores = push(law, lambda z: z[0])
    rows = []
    for t, mass in cores.items():
        pair = {(x, y): w/mass for (c, x, y), w in law.items() if c == t}
        rank, trace = rank_and_trace(pair, (1-gamma)**2)
        assert 1 <= rank and rank*(1-gamma)**2 <= trace
        rows.append({"core": t, "mass": str(mass),
                     "rank": rank, "cycle_1": str(trace)})
    return rows


def geometry(s):
    """Integer lift. A sloped piece is x -> slope*x+intercept on [lo, hi]."""
    p = 2*s
    n = p+1
    h = 256
    mu = 64*h
    L = 8192*n**3 * mu
    a, e, d0 = L//64, 17*L//32, L//512
    idx = range(1, p+1)
    heights = [a-i*mu for i in idx]
    cols = [a+i*mu for i in idx]
    lines = [(1, n*i*mu) for i in idx] + [(-1, 2*a+4*n*n*i*mu) for i in idx]
    edits = defaultdict(list)
    cuts = [(t, a-d0, a+d0) for t in heights]
    for t in heights:
        xs = list(cols) + [(t-b)*k % L for k, b in lines]
        assert min(xs) > a-d0+8*h and max(xs) < a+d0-8*h
        assert len(set(xs)) == 3*p
        assert min(abs(x-y) for x, y in combinations(xs, 2)) >= mu//2
    for j, (k, b) in enumerate(lines):
        for x in cols:
            t = (k*x+b) % L
            edits[j].append((x, t))
    for i in range(p):
        for j in range(p, 2*p):
            for cycle in range(2):
                x = (lines[j][1]-lines[i][1]+cycle*L)//2
                t = x+lines[i][1]
                assert (t+x-lines[j][1]) % L == 0
                edits[i].append((x, t))
    pieces = [[(0, a-d0, 0, t), (a+d0, L, 0, t)] for t in heights]
    for j, (k, b) in enumerate(lines):
        start = 0
        path = []
        for x, t in sorted(edits[j]):
            assert (k*x+b-t) % L == 0 and x-2*h > start
            assert min(x, t, e-x, e-t) >= a-L//1024
            row = k*x+b
            path.extend([(start, x-2*h, k, b),
                         (x-2*h, x-h, 2*k, row-2*k*(x-h)),
                         (x+h, x+2*h, 2*k, row-2*k*(x+h))])
            start = x+2*h
            cuts.append((t, x-h, x+h))
        path.append((start, L, k, b))
        # Inserting the horizontal cuts restores a simple degree ±1 graph.
        for (l0, r0, k0, b0), (l1, r1, k1, b1) in zip(path, path[1:]):
            assert 0 <= l0 < r0 <= l1 < r1 <= L
            assert l1-r0 in (0, 2*h)
            assert k0*r0+b0 == k1*l1+b1
        assert path[-1][2]*L+path[-1][3]-path[0][3] == k*L
        pieces.append(path)
    assert len(cuts) == p+4*p*p
    assert min(abs(a[0]-b[0]) for a, b in combinations(cuts, 2)) >= mu//2
    assert all(0 < x < y < e and 0 < t < e and y-x < L//2 for t, x, y in cuts)
    assert min(abs(x-y) for x, y in combinations(cols, 2)) >= mu
    # A retained graph cannot approach a vertical arm.
    for path in pieces:
        for l, r, k, b in path:
            for x in cols:
                assert x <= l-h or x >= r+h
    checks = 0
    # Extend both domains by pad. If the two torus x coordinates are within
    # pad, the extra vertical discrepancy is at most 2*pad, plus staircase error.
    pad = h//16
    for first, second in combinations(pieces, 2):
        for (l, r, k, b), (l1, r1, k1, b1) in product(first, second):
            for shift in (-L, 0, L):
                u = max(l, l1+shift)-pad
                v = min(r, r1+shift)+pad
                if u > v:
                    continue
                dif = [(k-k1)*x+b-b1+k1*shift for x in (u, v)]
                # A linear function hits no multiple of L, even after thickening.
                assert (min(dif)-4*pad)//L == (max(dif)+4*pad)//L
                assert min(dif) % L > 4*pad
                checks += 1
    return len(cuts), checks


def quaternion(a, b):
    """Units ±1,±i,±j,±k encoded as sign*index with indices 1..4."""
    x, y = abs(a)-1, abs(b)-1
    sign = 1 if a*b > 0 else -1
    if x and y and (x == y or (x, y) in ((1, 3), (3, 2), (2, 1))):
        sign *= -1
    return sign*((x ^ y)+1)


def check_paths():
    dims = [geometry(s) for s in (2, 3, 4, 6)]
    print("Layout   ", sum(a for a, _ in dims), "horizontal cuts,",
          sum(b for _, b in dims), "periodic segment comparisons")
    group = tuple(k for k in range(-4, 5) if k)
    mul = quaternion
    inv = {a: next(b for b in group if mul(a, b) == 1) for a in group}
    assert all(mul(mul(a, b), c) == mul(a, mul(b, c)) for a, b, c in product(group, repeat=3))
    assert set(a for a in group if all(mul(a, v) == mul(v, a) for v in (2, 3))) == {-1, 1}
    checks = 0
    for base1, base2 in product(group, repeat=2):
        counts = defaultdict(int)
        for left, mid, right in product(group, repeat=3):
            x = mul(mul(left, base1), inv[mid])
            y = mul(mul(mid, base2), inv[right])
            prod_path = mul(x, y)
            counts[prod_path, mid, left] += 1
            assert prod_path == mul(mul(left, mul(base1, base2)), inv[right])
            for s, t in product((-1, 1), repeat=2):
                assert (mul(s, mul(prod_path, t)) == prod_path) == (s == t)
            checks += 1
        assert len(counts) == 8**3 and set(counts.values()) == {1}
    print("Gauges   ", checks, "Q8 transports with interior gauge and endpoint signs")


def sqrt_upper(q):
    assert q >= 0
    scale = 10**12
    z = isqrt(q.numerator*scale**2 // q.denominator)
    return Q(z + int(q*scale**2 != z*z), scale)


def check_weighted_cross():
    # Independent finite evaluations of the two contractions, using upward
    # rational enclosures of radicals. Rows observe a coarse or fine A.
    cases = 0
    for data in product((1, 2, 4), repeat=4):
        law = normalize(dict(zip(product(range(2), repeat=2), data)))
        p = push(law, lambda uv: uv[0])
        q = push(law, lambda uv: uv[1])
        for coarse in (False, True):
            r = {(x, y): Q(1) if coarse else w/(p[x]*q[y]) for (x, y), w in law.items()}
            # Average of two candidate column weights, first is the true one.
            b = {(x, y): (v+r[x, 1-y])/2 for (x, y), v in r.items()}
            assert all(sum(p[x]*b[x, y] for x in p) == 1 for y in q)
            for mask in (1, 2, 3, 6, 9, 11, 13, 15):
                rejected = lambda i, j: (mask >> (2*i+j)) & 1
                eps = sum(w*rejected(*xy) for xy, w in law.items())
                a1, a2 = Q(0), Q(0)
                for (x, y), w in law.items():
                    for i in p:
                        if not rejected(i, y):
                            continue
                        single = (w/p[x]) / (law[i, y]/p[i])
                        a1 += w*p[i]*sqrt_upper(b[x, y]/single)
                        for j in q:
                            if rejected(x, j):
                                double = w*law[i, j]/(law[x, j]*law[i, y])
                                a2 += w*law[i, j]*sqrt_upper(b[x, y]*b[i, j]/double)
                tol = Q(1, 10**10)
                assert a1*a1 <= eps+tol and a2 <= eps+tol
                cases += 1
    print("Exchange ", cases, "two-root and one-column weighted checks")


def check_ranks():
    assert positive_index([[0, 2, 0], [2, 0, 4], [0, 4, 0]]) == 1
    assert positive_index([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) == 1
    assert positive_index([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]) == 2
    ncheck = 0
    for a, b, c, d in product(range(4), repeat=4):
        if min(a+b, a+c, c+d, b+d) == 0:
            continue
        pair = normalize({(0, 0): a, (0, 1): b, (1, 0): c, (1, 1): d})
        nonconstant = Q((a*d-b*c)**2, (a+b)*(a+c)*(b+d)*(c+d))
        mismatch = Q(b+c, a+b+c+d)
        for cut in (Q(0), Q(1, 4), nonconstant, Q(1)):
            rank, trace = rank_and_trace(pair, cut)
            assert rank == (1 > cut) + int(nonconstant > cut)
            assert trace == 1+nonconstant
            ncheck += 1
        for gap in (Q(1, 2), Q(1, 10), Q(1, 100)):
            r, _ = rank_and_trace(pair, (1-gap)**2)
            px = push(pair, lambda z: z[0])
            miss = 1-sum(sorted(px.values(), reverse=True)[:r])
            assert miss <= mismatch/gap + mismatch/2
    example = [{"core": 0, "left": i, "right": j, "mass": 3 if i == j else 1}
               for i, j in product(range(2), repeat=2)]
    assert arm_stats(read_table(example, conditional=True), Q(1, 2)) == [
        {"core": 0, "mass": "1", "rank": 1, "cycle_1": "5/4"}]
    print("Ranks    ", ncheck, "exact inertia/trace tests including ties and zero entries")


def check_charge_incidence():
    # Six columns, two disjoint pairs moved by an involution, two fixed.
    # Every subset invariant under the involution (four rows, four orbits).
    choices = ((0, 1), (2, 3), (4,), (5,))
    examined = 0
    for flags in product(range(16), repeat=4):
        rows = [[x for j, orbit in enumerate(choices) if mask & (1 << j) for x in orbit]
                for mask in flags]
        n = sum(map(len, rows))
        r0 = sum(bool(r) for r in rows)
        good_cols = {x for x in range(4) if sum(x in r for r in rows) >= 2}
        movable = [sum(x < 4 for x in r) for r in rows]
        assert all(b % 2 == 0 for b in movable)
        assert sum(movable) >= 2*len(good_cols)
        surplus = [len(r)-1-b//2 for r, b in zip(rows, movable) if r]
        assert min(surplus, default=0) >= 0
        assert n == r0+sum(movable)//2+sum(surplus)
        irregular = sum(bool(r) and (len(r), b) not in ((1, 0), (2, 2))
                        for r, b in zip(rows, movable))
        assert n >= r0+len(good_cols)+irregular
        examined += 1
    print("Incidence", examined, "center-invariant supports including incomplete columns")


def canonical(v, d):
    return min(v, v ^ d)


def check_orbits():
    # Coordinates are bits. Opposite diagonal signs have the same reduction.
    dirs = (1, 2, 4, 8)
    vals = range(16)
    all_dirs = dirs+tuple(i ^ j for i, j in combinations(dirs, 2) for _ in range(2))
    assert len(all_dirs) == 16
    for d in all_dirs:
        assert len({canonical(v, d) for v in vals}) == 8
        for v, w in product(vals, repeat=2):
            assert (canonical(v, d) == canonical(w, d)) == ((v ^ w) in (0, d))
    checks = 0
    for i, j in combinations(dirs, 2):
        cells = {(canonical(v, i), canonical(v, j), canonical(v ^ (i*r), i ^ j),
                  canonical(v ^ (i*r), i ^ j)) for v, r in product(vals, range(2))}
        assert len({(a, b) for a, b, c, d in cells}) == 16
        assert len(cells) == 32
        for u, v in product(vals, repeat=2):
            if canonical(u, i) == canonical(v, i) and canonical(u, j) == canonical(v, j):
                assert u == v
        for solitary, free in product(range(4), repeat=2):
            X, m = solitary+8*free, free
            neutral = solitary+free
            raw = solitary+16*free
            assert neutral == X-7*m and raw == X+8*m
        # Enumerate all equivariant affine origins on the diagonal coset.
        offsets = {canonical(v, i ^ j) for v in vals}
        for offset in offsets:
            images = {v: canonical(v ^ offset, i ^ j) for v in vals}
            assert all(images[v ^ g] == canonical(images[v] ^ g, i ^ j)
                       for v, g in product(vals, repeat=2))
            assert all(canonical(images[v] ^ images[0], i ^ j) ==
                       canonical(v, i ^ j) for v in vals)
            checks += 1
    phase = lambda v, k: 1-2*((v & k).bit_count() % 2)
    for i, j in product(dirs, repeat=2):
        for a, b in product(vals, repeat=2):
            if (a & i) or (b & j):
                continue
            for v in vals:
                assert phase(v, a) == phase(canonical(v, i), a)
                assert phase(v, b) == phase(canonical(v, j), b)
                assert phase(v, a)*phase(v, a ^ b) == phase(v, b)
    print("Orbit    ", checks, "affine origins, 16 directions, all ordinary phase transfers")


def xor_all(rows):
    total = 0
    for row in rows:
        total ^= row
    return total


def binary_rank(rows):
    pivots = {}
    for x in rows:
        while x:
            p = x.bit_length()-1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return len(pivots)


def check_signs():
    # NG40b/g/h. Action on four longitudinal signs after transverse matching.
    patterns = {(x, t, x ^ t, x ^ t) for x, t in product(range(2), repeat=2)}
    assert len(patterns) == 4
    for a, b in combinations(range(4), 2):
        assert len({(v[a], v[b]) for v in patterns}) == (2 if a == 2 else 4)
    for w in product(range(2), repeat=4):
        a, b, c, d = w
        assert ((a ^ b ^ c) == 0) == (w[:3] in {v[:3] for v in patterns})
        assert (a ^ b == c == d) == (w in patterns)
    for chi in range(16):
        assert any((chi & d).bit_count() % 2 == 0 for d in (1, 2, 3))
    good = 0
    choices = {}
    for active in (0, 1):
        options = set()
        for bits in product(range(2), repeat=7):
            responses = {active & x for x in bits}
            if len(responses) == 1:
                y = next(iter(responses))
                assert y == active & xor_all(bits)
                options.add((xor_all(bits), y))
        choices[active] = sorted(options)
    for mask in product(range(2), repeat=4):
        projections = {tuple(a & b for a, b in zip(v, mask)) for v in patterns}
        for seq in product(*(choices[x] for x in mask)):
            delta, resp = zip(*seq)
            if delta[0] ^ delta[1] == delta[2] == delta[3]:
                assert resp in projections
                good += 1
        if not all(mask[:2]):
            for sign in (2, 3):
                triple = (0, 1, sign)
                assert len({tuple(v[i] for i in triple) for v in projections}) == (
                    1 << sum(mask[i] for i in triple))
            # With matched y,z periods every remaining candidate response
            # uses one global center, and at most one extra flip on E.
            possible = {tuple(a & b for a, b in zip(mask, word))
                        for word in product(range(2), repeat=4)}
            augmented = projections | {(a, b, c, d ^ mask[3])
                                         for a, b, c, d in projections}
            assert possible == augmented
            if not all(mask[2:]):
                assert possible == projections
            for a, b, c, d in augmented:
                assert (a, b, d) in {(x, y, w) for x, y, z, w in projections}
    # The odd-cardinality deduction fails with six bits, even with both
    # parity relations imposed on the sums of all longitudinal differences.
    fake = (0, 0, 1, 1)
    assert fake not in patterns and tuple(xor_all([x]*6) for x in fake) in patterns
    print("Signs    ", good, "consistent odd sums, all stabilizers and 16 characters")


def check_grid():
    # NG40m/n/r. Exact integer lifts, including rounding after every x step.
    q, b = 7, 3*512
    h, length = b//64, q*b
    assert 4*(b+h+4) < length and b+h+4 < 2*b
    idx = range(q)
    times = []
    steps = 0
    for g, i, j in product(range(2), idx, idx):
        base, x0 = i*b+g*b//2, j*b+g*b//3
        shift, other = (b//3, j) if not g else (2*b//3, (j+1) % q)
        assert (x0+shift-other*b-(1-g)*b//3) % length == 0
        high = (other+1)*b//512
        assert high*8 <= h*7 and 2*h < shift < b-2*h
        times.append(base+high)
        last = 0
        for x in range(b+1):
            u = abs(x-shift)
            rise = max(0, min(h, 2*h-u))*high//h
            assert abs(rise-last) <= 1
            for sign in (-1, 1):
                lo, hi = min(0, -sign*b)-2, max(0, -sign*b)+h+2
                assert lo <= min(last, rise)-sign*x <= max(last, rise)-sign*x <= hi
                assert lo <= -sign*b <= hi
            assert u > h or rise == high
            assert u < 2*h or rise == 0
            assert base <= base+rise < base+b//2
            steps += int(x > 0)+abs(rise-last)
            last = rise
        assert last == 0
    assert len(times) == len(set(times)) == 98
    assert min((x-y) % length for x in times for y in times if x != y) >= b//512

    # Every coarse edge is a separate formal bit. The two parity laws are
    # tested as identities of cochains, with no abelianization of holonomies.
    H = lambda i, j: 1 << ((i % q)*q+(j % q))
    P = lambda i, j: 1 << (q*q+(i % q)*q+(j % q))
    horiz = [xor_all(H(i, j) for j in idx) for i in idx]
    vert = [xor_all(P(i, j) for i in idx) for j in idx]
    diagonals = []
    for sign in (1, -1):
        wires = []
        for k in idx:
            wire = 0
            vertices = set()
            for j in idx:
                i = k+sign*j
                wire ^= H(i, j) ^ P(i-(sign < 0), j+1)
                vertices.update(((i % q, j), (i % q, (j+1) % q)))
            assert len(vertices) == wire.bit_count() == 2*q
            wires.append(wire)
        assert xor_all(wires) == xor_all(horiz+vert) == (1 << (2*q*q))-1
        diagonals.append(wires)
    families = (horiz, vert, *diagonals)
    assert binary_rank(sum((list(w) for w in families), [])) == 4*q-2
    cell = {(i, j): H(i, j) ^ P(i, j+1) ^ H(i+1, j) ^ P(i, j)
            for i, j in product(idx, repeat=2)}
    assert xor_all(cell.values()) == 0
    assert binary_rank(cell.values()) == q*q-1
    # NG40x. A dual path with two defects is invisible on the plus family
    # and reverses the minus family except for sheet 0.
    half = xor_all(H(i, 0) ^ P(3, i) for i in (1, 2, 3))
    assert {p for p, w in cell.items() if (w & half).bit_count() % 2} == {
        (0, 0), (3, 3)}
    assert [[(wire & half).bit_count() % 2 for wire in family]
            for family in diagonals] == [[0]*7, [0]+[1]*6]
    assert binary_rank([*cell.values(), horiz[0], vert[0]]) == q*q+1
    # On flat cochains, any closed run is determined by the two periods.
    for family, hom in zip(families, (horiz[0], vert[0],
                                      horiz[0] ^ vert[0], horiz[0] ^ vert[0])):
        assert binary_rank([*cell.values(), *(v ^ hom for v in family)]) == q*q-1

    # Every row or column admits the three-edge replacement on any cell.
    # Enumerate all locations and all even defect patterns on the 2x2 block.
    cases = 0
    for i, j in product(idx, repeat=2):
        assert (horiz[i] ^ cell[i, j]).bit_count() == q+2
        assert (vert[j] ^ cell[i, j]).bit_count() == q+2
        internal = (H(i+1, j), H(i+1, j+1), P(i, j+1), P(i+1, j+1))
        supp = xor_all(internal)
        hit = [{k for k, v in enumerate(wires) if v & supp} for wires in families]
        assert hit == [{(i+1) % q}, {(j+1) % q}, {(i-j) % q, (i-j+1) % q},
                       {(i+j+1) % q, (i+j+2) % q}]
        for bad, moved in product(idx, hit):
            assert len(set(idx)-moved-{bad, (bad+1) % q}) >= 3
        block = {((i+s) % q, (j+t) % q) for s, t in product(range(2), repeat=2)}
        possible = set()
        for mask in range(8):  # first three edges give a dual tree
            flip = xor_all(v for k, v in enumerate(internal[:3]) if mask & (1 << k))
            defects = frozenset(p for p, w in cell.items() if (w & flip).bit_count() % 2)
            assert defects <= block and len(defects) % 2 == 0
            possible.add(defects)
            cases += 1
        assert len(possible) == 8
    for mask in range(1 << q):
        bad = {k for k in idx if mask & (1 << k)}
        if all((x-y) % q in (1, q-1) for x, y in combinations(bad, 2)):
            assert any(bad <= {k, (k+1) % q} for k in idx)
    print("Grid     ", len(times), "cuts,", steps, "steps,", cases, "complete defect repairs")


def check_redraw():
    # NG40e/q/t. In one orbit the two sheet noises are independent at
    # first. Publishing a function of both can strongly correlate the two
    # failure events. The minorant uses their coarser common marginal.
    cases = 0
    strict = 0
    for n in (2, 3, 5, 8):
        for w in product(range(1, 4), repeat=min(4, n)):
            data = list(w)+[1]*max(n-4, 0)
            p = [Q(x, sum(data)) for x in data]
            e = 1-max(p)
            off = 2*sum(a*b for a, b in combinations(p, 2))
            assert e <= off == 1-sum(a*a for a in p)
    for scale in (2, 3, 4, 5):
        e = [Q(i*i, scale*scale) for i in range(scale//2+1)]
        weight = normalize({(i, j): (i+1)*(j+1)
                            for i, j in product(range(len(e)), repeat=2)})
        expected = sum(w*Q(i*j, scale**2) for (i, j), w in weight.items())
        bound = sum(w*min(e[i], e[j]) for (i, j), w in weight.items())
        assert bound <= expected
        for mask in range(16):
            draw = defaultdict(Q)
            for (i, j), w in weight.items():
                for a, b in product(range(2), repeat=2):
                    visible = (mask >> (2*a+b)) & 1
                    draw[i, j, visible, a, b] += (
                        w*(e[i] if a else 1-e[i])*(e[j] if b else 1-e[j]))
            redrawn = Q(0)
            base = Q(0)
            for i, j, c in product(range(len(e)), range(len(e)), range(2)):
                s = sum(draw[i, j, c, a, b] for a, b in product(range(2), repeat=2))
                if not s:
                    continue
                redrawn += (sum(draw[i, j, c, 1, b] for b in range(2)) *
                            sum(draw[i, j, c, a, 1] for a in range(2))/s)
                base += draw[i, j, c, 1, 1]
            assert max(redrawn, base) <= bound
            strict += redrawn > base
            cases += 1
    assert strict > 0
    for n in range(2, 20):
        # Independent binary erasures. Adaptive choice based on the
        # two neutral erasure flags reduces the error from 1/(2n) to 1/(2n²).
        p = Q(1, n)
        select = sum((p if x else 1-p)*(p if y else 1-p)*Q(min(x, y), 2)
                     for x, y in product(range(2), repeat=2))
        assert select == p*p/2 < p/2
    print("Redraw   ", cases, "joint refinements,", strict, "with positive induced excess")


def check_physical_overlap():
    # NG37a–g. Hamming weights give the projected sum's spectrum.
    for m, fixed in product(range(8), repeat=2):
        X = 8*m+fixed
        freq = defaultdict(int)
        for chi in range(15):
            freq[4-chi.bit_count()] += X-7*m if not chi else m
        assert [freq[j] for j in (4, 3, 2, 1)] == [X-7*m, 4*m, 6*m, 4*m]
        assert sum(freq.values()) == X+7*m
        assert sum(n*t for t, n in freq.items()) == 4*X
        assert sum(n*t*t for t, n in freq.items()) == 16*X-48*m
    # A four-point stabilizer in every block, while pair overlap is maximal.
    even = [w for w in range(1, 16) if w.bit_count() % 2 == 0]
    space = list(product(even, range(16)))
    directions = (1, 2, 4, 8)

    def letter(i, w, v):
        return w, min(v, v ^ i, v ^ w, v ^ i ^ w)

    def quotient(i, j, w, v):
        return min(letter(i, w, v), letter(i, w, v ^ j))

    allpairs = Q(0)
    for i in directions:
        states = {letter(i, *root) for root in space}
        assert len(states) == 28
        for w in even:
            assert sum(a == w for a, _ in states) == 4
        for u in range(16):
            if u in (0, i):
                continue
            assert sum(letter(i, a, b ^ u) == (a, b) for a, b in states) == 4
        for j in directions:
            law = push(normalize(dict.fromkeys(space, 1)),
                       lambda root: (letter(i, *root), letter(j, *root)))
            _, trace = rank_and_trace(law, Q(1, 2))
            if i != j:
                assert all(quotient(i, j, *r) == quotient(j, i, *r) for r in space)
                assert len({quotient(i, j, *r) for r in space}) == trace == 16
            else:
                assert trace == 28
            allpairs += trace
    assert allpairs == 16*28-48*3
    # The reciprocal comparison uses the actual marginalized probabilities.
    for weights in product(range(1, 4), repeat=4):
        pair = normalize(dict(zip(product(range(2), repeat=2), weights)))
        p = push(pair, lambda z: z[0])
        _, trace = rank_and_trace(pair, Q(1, 2))
        q, rows = conditionals({(b, a): v for (a, b), v in pair.items()})
        bayes = sum(q[b]*(1-max(rows[b].values())) for b in q)
        deficit = sum(q[b]*rows[b][a]*(1-rows[b][a])/p[a] for a in p for b in q)
        assert deficit == len(p)-trace
        assert min(p.values())*deficit/2 <= bayes <= max(p.values())*deficit
    print("Overlap   64 multiplicities, 16 projection pairs, 81 exact deficit comparisons")


def check_transfer():
    # NG40v. TV controls averaged conditional TV on the marginal minorant.
    laws = [normalize(dict(zip(product(range(2), repeat=2), w)))
            for w in product(range(3), repeat=4) if sum(w)]
    rows = [conditionals(pair) for pair in laws]
    tested = 0
    for i, j in combinations(range(len(laws)), 2):
        a, c = rows[i]
        b, d = rows[j]
        shared = sum(min(a[x], b[x])*tv(c[x], d[x]) for x in a.keys() & b.keys())
        assert shared <= tv(laws[i], laws[j])+tv(a, b)
        tested += 1
    print("Transfer ", tested, "posterior comparisons on intersecting support")


def check_recovery():
    # Independent encodings of a common index. A separate row is inserted to
    # disturb the nearest cluster without changing total variation by much.
    cases = 0
    for n in (2, 3, 5, 8):
        for noise in (Q(0), Q(1, 2000), Q(1, 1000), Q(1, 500)):
            for pivot in reversed(range(n)):
                law = defaultdict(Q)
                for j, k in product(range(n), range(2)):
                    x = (j, k)
                    y = (n-1-j, 1-k)
                    law[x, y] += (1-noise)*Q(1, 4*n)
                    law[x, (y[0], 1-y[1])] += (1-noise)*Q(1, 4*n)
                law[("mixed", 0), (n-1-pivot, 0)] += noise*Q(3, 4)
                law[("mixed", 0), (pivot, 1)] += noise*Q(1, 4)
                pair = normalize(law)
                left, right, _ = cluster(pair)
                chosen = {left[j, 0] for j in range(n)}
                assert len(chosen) == n
                for i in range(n):
                    assert left[i, 0] == left[i, 1] == right[n-1-i, 0] == right[n-1-i, 1]
                cases += 1
    example = [{"left": [0, 1, 2, 3], "right": [1, 1, 0, 0], "mass": 3},
               {"left": [1, 1, 3, 3], "right": [0, 1, 1, 0], "mass": 1}]
    ans = recover(read_table(example, conditional=False), 1)
    assert ans["per_direction"] == [2, 1, 2, 1]
    assert ans["mass_in_first_n"] == "3/4" and ans["disagreement"] == "0"
    # A low-weight outlier is a valid inner center for one good group, but a
    # separate bad center can steal just part of that group's close rows.
    pair = normalize({(0, 0): 750, (0, 1): 250, (1, 0): 24, (2, 0): 23, (2, 1): 1})
    left, _, _ = cluster(pair)
    assert left[0] == left[2] != left[1]  # strict radius 1/4
    print("Labels   ", cases, "finite noisy recovery problems and strict-radius boundary")


def check_old_mesh():
    # Every old observation leaves a d-element posterior. A deterministic
    # function channel to the old observation reaches the r/d order.
    for rows, d in product(range(1, 7), range(1, 6)):
        law = normalize({(i, (i, j)): 1 for i, j in product(range(rows), range(d))})
        m, trace = rank_and_trace(law, Q(1, 4*d))
        assert trace == m == rows
        assert m*d == len(push(law, lambda xy: xy[1]))
    for p in (2, 3, 5, 7):
        law = normalize({((x, y), (m, (y-m*x) % p)): 1
                         for x, y, m in product(range(p), repeat=3)})
        assert rank_and_trace(law, Q(1, p)) == (1, p)
        assert rank_and_trace(law, Q(1, 4*p)) == (1+p*(p-1), p)
        assert rank_and_trace(law, 0)[0] == 1+p*(p-1)
    print("Old mesh  30 deterministic list tables, 4 exact point-line spectra")


def check_physics():
    v = [1/tanh(pi*k/32) for k in (1, 3)]
    affinity = 4*v[0]*v[1]/sum(v)**2
    assert 0 < affinity**3 < affinity < 1
    flux = [Q(1, k)**3 for k in (1, 2, 3)]
    assert flux[0]*flux[2]/flux[1]**2 == Q(64, 27)

    def maxwell(n, ratio):
        t = sin(pi/(n*ratio))
        d = 4*t*t
        denom = sum((1+(1, 0, -1, 0)[j % 4])/(d+4*sin(pi*j/n)**2)
                    for j in range(n))
        return 2*n*asinh(t), (2/d)/denom
    for ratio in (1, 2, 4, 16, 128):
        conv = [maxwell(n, ratio) for n in (16, 64, 256, 1024)]
        assert all(u[0] < w[0] for u, w in zip(conv, conv[1:]))
        assert 0 <= 2*pi/ratio-conv[-1][0] < 3e-5
        assert all(0 < w[1] < 1 for w in conv)
        if ratio == 1:
            assert all(w[1] < 2/3 for w in conv)
        if ratio == 128:
            assert conv[-1][1] > 0.999
    assert 4*pi < 32
    assert 2 - 40*Q(1, 20) == 0
    for z in (Q(1, 10), Q(1, 2), Q(9, 10)):
        K = lambda s: 1+3*z**s
        assert K(1)*K(3) - K(2)**2 == 3*z*(1-z)**2 > 0
    for k in range(1, 10):
        assert Q(1, 2**(k+1)) < Q(1, 2**k)
        assert 0 < tanh(2)**(2*k) < tanh(2)**k
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    bare = [4*sin(pi/l)**2*log(l) for l in (16, 64, 256, 1024)]
    assert all(u > w for u, w in zip(bare, bare[1:]))
    for a, b, u, v in product((1, 2, 3), repeat=4):
        mass, extra = a*exp(-u), b*exp(-v)
        gap = (mass+extra)*(mass*u*u+extra*v*v) - (mass*u+extra*v)**2
        assert abs(gap - mass*extra*(u-v)**2) < 1e-12
    print("Controls  U(1), three colors, Maxwell, BZ/N=4, Ising, UV and two roots")


def check_readme():
    doc = (ROOT/"README.md").read_text()
    tags = re.findall(r"\\tag\{NG(\d+[a-z]*)\}", doc)
    expected = list(map(str, range(1, 44)))
    expected[40:40] = ["40"+c for c in "abcdefghijklmnopqrstuvwx"]
    expected[37:37] = ["37"+c for c in "abcdefg"]
    expected.insert(expected.index("40i")+1, "40ia")
    assert tags == expected, tags
    assert doc.count(r"\(") == doc.count(r"\)") and doc.count(r"\[") == doc.count(r"\]")
    for block in re.findall(r"\\\[(.*?)\\\]", doc, re.S):
        assert block.count(r"\begin{") == block.count(r"\end{")
        if r"\tag{" in block:
            assert r"\end{" not in block.split(r"\tag{")[1]
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for link in links:
        assert (ROOT/link.split("#")[0]).is_file(), link
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    printed = re.findall(r"^#print axioms Gauze185\.(\w+)", src, re.M)
    assert names == printed and len(names) == len(set(names)) > 0
    print(f"Audit     {len(tags)} equations, {len(links)} local links, {len(names)} proofs")
    return names


def run_lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Local Mathlib build not found")
    p = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                        "Audit.lean"], cwd=ROOT, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Gauze185\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps += [(n, "") for n in re.findall(
        r"'Gauze185\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, dep in deps)
    assert "warning:" not in p.stdout
    print(f"Lean 4.32 {len(deps)} declarations, checked dependencies, zero warnings")


def load_json(filename):
    return json.loads(sys.stdin.read() if filename == "-" else Path(filename).read_text())


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--table", metavar="FILE", help="Conditional edge or short-loop pairs")
    modes.add_argument("--recover", metavar="FILE", help="Pairs of four reconstructed reports")
    parser.add_argument("--gamma", default="1/20", help="Strict window width")
    parser.add_argument("--count", type=int, default=1, help="Number of retained joint labels")
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if args.table or args.recover:
        if args.lean:
            parser.error("--lean accompanies the self-test only")
        if args.table:
            answer = arm_stats(read_table(load_json(args.table), conditional=True), rational(args.gamma))
        else:
            answer = recover(read_table(load_json(args.recover), conditional=False), args.count)
        print(json.dumps(answer, indent=2, ensure_ascii=False))
        return
    names = check_readme()
    for check in (check_paths, check_weighted_cross, check_ranks, check_charge_incidence,
                  check_orbits, check_signs, check_grid, check_redraw, check_recovery,
                  check_old_mesh, check_physical_overlap, check_transfer, check_physics):
        check()
    if args.lean:
        run_lean(names)


if __name__ == "__main__":
    main()
