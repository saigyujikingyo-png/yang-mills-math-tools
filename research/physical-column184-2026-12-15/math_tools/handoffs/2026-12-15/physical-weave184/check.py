#!/usr/bin/env python3
"""Exact finite checks for WY1–43. Use --table or --spectrum with JSON or stdin."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import asinh, cos, pi, sin, sqrt
from pathlib import Path
from typing import NamedTuple
import json
import os
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def positive_index(matrix):
    """Inertia under exact symmetric congruence. Ignore null pivots."""
    a = [list(map(F, row)) for row in matrix]
    assert all(len(row) == len(a) for row in a)
    assert all(a[i][j] == a[j][i] for i, j in product(range(len(a)), repeat=2))
    pos = 0
    while a:
        n = len(a)
        pivot = next((i for i in range(n) if a[i][i]), None)
        if pivot is None:
            edge = next(((i, j) for i in range(n) for j in range(i) if a[i][j]), None)
            if edge is None:
                break
            i, j = edge
            # Replace e_i by e_i+e_j. The new diagonal is twice the off-diagonal.
            a[i] = [x+y for x, y in zip(a[i], a[j])]
            for row in a:
                row[i] += row[j]
            pivot = i
        a[0], a[pivot] = a[pivot], a[0]
        for row in a:
            row[0], row[pivot] = row[pivot], row[0]
        v = a[0][0]
        pos += int(v > 0)
        a = [[a[i][j]-a[i][0]*a[0][j]/v for j in range(1, n)] for i in range(1, n)]
    return pos


def rank_above(table, cut2):
    """Count singular values strictly above sqrt(cut2) for the normalized table."""
    assert len(table) and len(table[0]) and cut2 >= 0
    assert all(len(row) == len(table[0]) for row in table)
    assert all(x >= 0 for row in table for x in row)
    a = [list(map(F, row)) for row in table if sum(row)]
    assert a
    a = [col for col in zip(*a) if sum(col)]
    if len(a) > len(a[0]):
        a = list(zip(*a))
    p, q = tuple(map(sum, a)), tuple(map(sum, zip(*a)))
    return positive_index([
        [sum(x*y/z for x, y, z in zip(v, w, q)) - (cut2 * p[i] if i == j else 0)
         for j, w in enumerate(a)] for i, v in enumerate(a)])


def atom(x):
    if isinstance(x, list):
        return tuple(atom(v) for v in x)
    if not isinstance(x, (str, int)) or isinstance(x, bool):
        raise ValueError("Each report must be a string, an integer or a list of reports")
    return x


def rational(x):
    if not isinstance(x, (str, int, F)) or isinstance(x, bool):
        raise ValueError("Use rational strings or integers, never floating point input")
    return F(x)


class Row(NamedTuple):
    h0: object
    v0: object
    h1: object
    v1: object
    yp: object
    zp: object
    gaps: tuple
    l0: object
    l1: object
    w: object = None

    def y(self):
        return self.yp, tuple(a for a, _ in self.gaps)

    def z(self):
        return self.zp, tuple(b for _, b in self.gaps)

    def e(self, mask=None):
        if mask is None:
            return self.yp, self.zp, self.gaps
        return self.yp, self.zp, tuple(g for j, g in enumerate(self.gaps) if mask >> j & 1)

    def u0(self):
        return self.h0, self.v0

    def u1(self):
        return self.h1, self.v1


def normalize(data):
    assert data and all(x >= 0 for x in data.values())
    mass = sum(data.values())
    assert mass > 0
    return {k: F(x)/mass for k, x in data.items() if x}


def read_rows(data):
    result = defaultdict(F)
    for entry in data:
        row = Row(*(atom(entry[k]) for k in Row._fields[:-1]))
        if not isinstance(row.gaps, tuple) or not row.gaps or any(
            not isinstance(g, tuple) or len(g) != 2 for g in row.gaps
        ):
            raise ValueError("gaps must be a nonempty list of [y_piece,z_piece] pairs")
        mass = rational(entry["mass"])
        assert mass >= 0
        result[row] += mass
    assert len({len(x.gaps) for x in result}) == 1
    return normalize(result)


def marginal(rows, key):
    result = defaultdict(F)
    for x, prob in rows.items():
        result[key(x)] += prob
    return dict(result)


def augment(rows):
    joint = marginal(rows, lambda x: (x.l0, x.l1))
    base = marginal(rows, lambda x: x.l0)
    kernel = defaultdict(dict)
    for (a, b), prob in joint.items():
        kernel[a][b] = prob/base[a]
    result = defaultdict(F)
    for x, prob in rows.items():
        for b, w in kernel[x.l0].items():
            result[x._replace(w=b)] += prob*w
    assert sum(result.values()) == 1
    assert marginal(result, lambda x: x.w) == marginal(rows, lambda x: x.l1)
    return dict(result)


def expect(rows, f):
    return sum(prob*f(x) for x, prob in rows.items())


def channel(rows, left, right, condition, cut2=None):
    """Scores, true conditional TV averaged over fibres, and optional strict ranks."""
    l = marginal(rows, lambda x: (condition(x), left(x)))
    r = marginal(rows, lambda x: (condition(x), right(x)))
    m = marginal(rows, condition)
    joint = marginal(rows, lambda x: (condition(x), left(x), right(x)))
    score = {}
    for x in rows:
        z, a, b = condition(x), left(x), right(x)
        score[x] = joint[z, a, b]*m[z]/(l[z, a]*r[z, b])
    assert expect(rows, lambda x: 1/score[x]) <= 1
    tv = expect(rows, lambda x: max(F(0), 1-1/score[x]))
    rank = {}
    if cut2 is not None:
        la, rb = defaultdict(list), defaultdict(list)
        for z, a in l:
            la[z].append(a)
        for z, b in r:
            rb[z].append(b)
        for z in m:
            mat = [[joint.get((z, a, b), 0) for b in rb[z]] for a in la[z]]
            rank[z] = rank_above(mat, cut2)
        rank = {x: rank[condition(x)] for x in rows}
    return score, tv, rank


def inspect_web(raw, gamma):
    assert 0 < gamma < 1
    rows = augment(raw)
    cut2 = (1-gamma)**2
    q = len(next(iter(rows)).gaps)
    all_mask = 2**q-1
    m = channel(rows, lambda x: x.h0, lambda x: (x.z(), x.v0), Row.y)[0]
    h = channel(rows, lambda x: x.h0, lambda x: x.z(), Row.y)[0]
    v = channel(rows, lambda x: x.h0, lambda x: x.v0, Row.e, cut2)
    assert all(m[x] == h[x]*v[0][x] for x in rows)
    untagged = channel(rows, Row.u0, Row.u1, Row.e, cut2)
    full = lambda x: (x.e(), x.w)
    axis_t = channel(rows, lambda x: x.h0, lambda x: x.h1, full, cut2)[2]
    axis_x = channel(rows, lambda x: x.v0, lambda x: x.v1, full, cut2)[2]
    scores, tv, jump = {}, {}, dict.fromkeys(rows, F(1))
    for mask in range(1 << q):
        def info(x, a=mask):
            return x.e(a), x.w
        s, tv[mask], rank = channel(rows, Row.u0, Row.u1, info,
                                    cut2 if mask == all_mask else None)
        scores[mask] = s
        for x in rows:
            jump[x] *= s[x]**(-1 if (q-mask.bit_count()) % 2 else 1)
    n = []
    for j in range(q):
        before = all_mask ^ (1 << j)
        def gap(x, idx=j):
            return x.gaps[idx]
        def given(x, a=before):
            return x.e(a), x.w
        t = channel(rows, Row.u0, gap, lambda x: (given(x), x.u1()))[0]
        u = channel(rows, Row.u0, gap, given)[0]
        assert all(scores[all_mask][x]*u[x] == scores[before][x]*t[x] for x in rows)
        n.append(t)
    # Keep exact joint statistics. In particular, never multiply separate means.
    columns = ["M", "R", "exp_Delta", "N_min", "D_sharp", "Dt_sharp", "Dx_sharp",
               "D", "cross", "M_D_sharp", "M_D", "M_N_min"]
    def summary(x):
        low = min(t[x] for t in n)
        d = untagged[2][x]
        return (m[x], scores[all_mask][x], jump[x], low, rank[x], axis_t[x], axis_x[x],
                d, v[2][x], m[x]*rank[x], m[x]*d, m[x]*low)
    hist = marginal(rows, summary)
    return {"gamma": gamma, "tau": tv, "columns": columns, "hist": hist}


def encode(a):
    return {"gamma": str(a["gamma"]),
            "tau_by_mask": {str(k): str(v) for k, v in a["tau"].items()},
            "columns": ["probability"]+a["columns"],
            "joint": [[str(v)]+list(map(str, k)) for k, v in sorted(a["hist"].items())]}


def share_examples(r, s, q):
    rows = {}
    for u, j, k in product(range(r), range(s), range(s)):
        for pieces in product(range(s), repeat=q):
            p = sum(pieces)
            c = (u, (j+k) % s)
            row = Row((u, j), (u, k), (u, (j+p) % s), (u, (k-p) % s), 0, 0,
                      tuple((x, x) for x in pieces), c, c)
            rows[row] = 1
    return normalize(rows)


def check_web():
    for r, s, q in [(7, 1, 3), (1, 5, 2), (2, 3, 3), (3, 2, 4), (1, 2, 6)]:
        rows = share_examples(r, s, q)
        info = inspect_web(rows, F(1, 20))
        assert info["tau"] == {j: (1-F(1, s) if j == (1 << q)-1 else 0)
                               for j in range(1 << q)}
        assert info["hist"] == {(r, s, s, s, s, s, s, r*s*s, r, r*s,
                                (r*s)**2, r*s): 1}
        assert sum(F(row[0]) for row in encode(info)["joint"]) == 1
    # Every first row is readable, but without a piece the two sides cannot both read.
    rows = share_examples(1, 3, 3)
    joint = marginal(rows, lambda x: (x.h0, x.u1(), x.e(5), x.l0))
    marginal_key = marginal(rows, lambda x: (x.u1(), x.e(5), x.l0))
    assert all(3*v == marginal_key[key[1:]] for key, v in joint.items())
    # Nontrivial stochastic kernel. The re-sampled tag must differ from the old one.
    noisy = {}
    for bits in product(range(2), repeat=8):
        h0, v0, h1, v1, gy, gz, l0, l1 = bits
        x = Row(h0, v0, h1, v1, 0, 0, ((gy, gz),), l0, l1)
        noisy[x] = 1 + (1+sum(bits))**2 + 17*(h0 == l1) + 5*(v0 == l0)
    noisy = normalize(noisy)
    res = augment(noisy)
    assert expect(res, lambda x: int(x.w != x.l1)) > F(1, 4)
    assert channel(res, lambda x: x.h0, lambda x: x.w, lambda x: x.l0)[1] == 0
    assert channel(res, lambda x: x.h0, lambda x: x.l1, lambda x: x.l0)[1] > 0
    info = inspect_web(noisy, F(1, 4))
    assert sum(info["hist"].values()) == 1
    print("Web       q=1,2,3,4,6, exact conditional scores, ranks, full/noisy controls")


def check_spectrum():
    assert positive_index([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) == 1
    assert positive_index([[0, 0], [0, -7]]) == 0
    for p in (2, 3, 5, 7):
        pts = list(product(range(p), repeat=2))
        mat = [[int((y-m*x-b) % p == 0) for m, b in pts] for x, y in pts]
        assert all(sum(row) == p for row in mat)
        assert rank_above(mat, F(1, p)) == 1
        assert rank_above(mat, F(1, p)-F(1, 1000)) == 1+p*(p-1)
        assert rank_above(mat, 0) == 1+p*(p-1)
        assert rank_above(mat, 1) == 0
        # WY32 with B=p², D=p³, m=1/B. Strict root count includes the constant.
        m, d = F(1, p*p), p**3
        assert rank_above(mat, F(1, 16)/(m*d)) >= 1/(16*d*m*m)
    for den in (10, 1000, 100000):
        p, eta = F(1, den), F(1, den**2)
        mass = [p, 1-p]
        pair = [[(1-eta)*int(i == j)*mass[i]+eta*mass[i]*mass[j] for j in range(2)]
                for i in range(2)]
        tv = sum(abs(pair[i][j]-mass[i]*mass[j]) for i, j in product(range(2), repeat=2))/2
        assert tv == 2*p*(1-p)*(1-eta)
        assert rank_above(pair, (1-eta)**2) == 1
        assert rank_above(pair, (1-2*eta)**2) == 2
    assert rank_above([[0, 0, 0], [1, 0, 2], [1, 0, 2]], F(1, 2)) == 1
    print("Spectrum  exact inertia, affine incidence p=2,3,5,7, small-TV high-root controls")


def stairs(x, t, steps):
    chain = [(x, t)]
    for _ in range(steps):
        x += 1
        chain.append((x, t))
        t += 1
        chain.append((x, t))
    return chain


def residue(seq, n):
    return {(x % n, t % n) for x, t in seq}


def verify_loop(seq, n):
    assert all(abs(x-y)+abs(t-s) == 1 for (x, t), (y, s) in zip(seq, seq[1:]))
    assert (seq[-1][0]-seq[0][0], seq[-1][1]-seq[0][1]) == (n, n)
    assert len(residue(seq, n)) == len(seq)-1 == 2*n


def check_geometry():
    for n in (1024, 2048, 4096):
        e, a, delta, half = 17*n//32, n//64, n//256, n//2
        assert e < 2*(9*n//32)
        assert e + n//4 + n//8 + 4 < n
        assert a-delta-n//128 >= n//256
        ext = [set(), set()]
        rows, cols = [], []
        folds, chords = [], set()
        for i in range(2):
            t = a+i*half
            x = e-t
            for shift in (-delta, delta):
                rows.append(t+shift)
                cols.append(x+shift)
                ext[i] |= residue(((j, t+shift) for j in range(e, n+1)), n)
                ext[i] |= residue(((x+shift, j) for j in range(e, n+1)), n)
            for u, v in ext[i]:
                assert i*half+a-delta <= (v-u) % n <= (i+1)*half-a+delta
            first = stairs(0, t, x)
            second = stairs(x, 0, t)
            assert first[-1] == (x, e) and second[-1] == (e, t)
            chords |= set(first) | set(second)
            loop = first + [(x, j) for j in range(e+1, n+1)]
            loop += [(u, v+n) for u, v in second[1:]]
            loop += [(u, t+n) for u in range(e+1, n+1)]
            verify_loop(loop, n)
            assert all(i*half+a-1 <= (v-u) % n <= (i+1)*half-a for u, v in loop)
            folds.append(residue(loop, n))
            # Opposite winding. Lift from (e,t) to (1+e,t-1).
            opposite = [(j, t) for j in range(e, n+1)]
            def down_line(chain, length, height):
                start_x, start_y = chain[-1]
                for k in range(1, length+1):
                    xx, yy = chain[-1]
                    chain.append((xx+1, yy))
                    end_y = start_y-k*height//length
                    chain.extend((xx+1, j) for j in range(yy-1, end_y-1, -1))
                assert chain[-1] == (start_x+length, start_y-height)
            down_line(opposite, x, t)
            opposite.extend((n+x, j) for j in range(-1, e-n-1, -1))
            down_line(opposite, t, x)
            assert opposite[-1] == (n+e, t-n)
            verify_loop([(u, -v) for u, v in opposite], n)
            lo, hi = e+min(t, x), n+max(t, x)
            assert hi-lo == 31*n//32
            assert all(lo-34 <= u+v <= hi+34 for u, v in opposite)
            if n >= 4096:
                partner = residue(((u, -v) for u, v in stairs(0, -(hi+lo+n)//2, n)), n)
                assert not residue(opposite, n) & partner
        assert not folds[0] & folds[1] and not ext[0] & ext[1]
        assert not chords & ext[0] and not chords & ext[1]
        horizontal = residue(((u, v) for u in range(e, n+1) for v in rows[:2]), n)
        transverse = residue(((u, v) for u in cols for v in range(e+1)), n)
        assert not horizontal & transverse
        # Eight rows/columns, two interior pieces apiece, no exterior point in a gap.
        straight = ([(True, t) for t in rows]+[(False, x) for x in cols])
        for center in range(-n//256, n//256+1, n//512):
            width = n//2048 or 1
            low = center-width
            high = center+width
            assert -n//128 < low < high < n//128
            for is_row, pos in straight:
                count = 0
                for off in (0, half):
                    source = [(pos-j if is_row else j-pos) % n for j in range(e+1)]
                    hit = [j for j, u in enumerate(source) if (u-off-low) % n <= high-low]
                    assert len(hit) == high-low+1 and min(hit) > 0 and max(hit) < e
                    assert hit == list(range(min(hit), max(hit)+1))
                    count += 1
                assert count == 2
            assert all((v-u-low) % half > high-low for u, v in ext[0]|ext[1]|chords)
        # Exact complement-cell avoidance with even shifts for each raw wall gap.
        for j in range(8):
            start = ((j+1)*n//8+4) % n
            assert start % 2 == 0
            assert all((start+k-j*n//8) % n > n//8+1 for k in range(e+n//4+1))
        four_walls = [residue(stairs(0, j*n//32, n), n) for j in (-9, -7, 7, 9)]
        assert len(set().union(*four_walls)) == 8*n
        # The WY49a grid. All intersections, including the second on the torus,
        # must be strictly inside Q. A missed one would invalidate the argument.
        if n >= 2048:
            xi = n//1024
            lines = [residue(((j, t) for j in range(n)), n) for t in rows]
            lines += [residue(((x, j) for j in range(n)), n) for x in cols]
            offsets = (xi, 2*xi, -xi, -2*xi)
            lines += [residue(stairs(0, b, n), n) for b in offsets]
            lines += [residue(((u, -v) for u, v in stairs(0, -2*a-c, n)), n)
                      for c in offsets]
            for number, g in enumerate(lines):
                for previous, hline in enumerate(lines[:number]):
                    common = g & hline
                    if previous//4 == number//4:
                        assert not common
                    else:
                        assert common
                    assert all(a-delta-2*xi-1 <= min(u, v, e-u, e-v) for u, v in common)
                    if previous//4 == 2 and number//4 == 3:
                        for mid in (a, a+half):
                            assert any(abs(u-mid) <= 2*xi+1 and abs(v-mid) <= 2*xi+1
                                       for u, v in common)
            out = [set(), set()]
            for number, g in enumerate(lines):
                out[number % 4 // 2] |= {(u, v) for u, v in g if max(u, v) >= e or min(u, v) == 0}
            assert out[0] and out[1] and not out[0] & out[1]
        h = 23*n//32
        path = [(x, 0) for x in range(h+1)]
        path.extend((h, t) for t in range(1, h+1))
        path.extend(stairs(h, h, n-h)[1:])
        verify_loop(path, n)
        assert all(-h <= v-u <= 0 for u, v in path)
        border = 11*n//32
        assert all(max(abs(u-h//2), abs(v-h//2)) > border for u, v in residue(path, n))
        assert not residue(path, n) & residue(stairs(0, n//8, n), n)
    print("Geometry  L=1024,2048,4096, both windings, split pieces, slit and wall clearances")


def check_conditional():
    # A finite Markov interface with a noisy exterior predictor. Compare posteriors
    # before/after resampling and the exact numerator change in WY40–41.
    rows = normalize({(i, j, a, b): (5+i*j)*(1+3*int(i == a))*(1+2*int(j == b))
                      for i, j, a, b in product(range(3), repeat=4)})
    first = lambda x: x[0]
    last = lambda x: x[1]
    shell = channel(rows, first, last, lambda x: ())[0]
    interior = lambda x: x[2]
    exterior = lambda x: x[3]
    f = lambda x: (x[2]+x[3]) % 3
    outer = marginal(rows, exterior)
    hidden = marginal(rows, f)
    pair = marginal(rows, lambda x: (exterior(x), f(x)))
    resampled = {(x, c): w*pair[exterior(x), c]/outer[exterior(x)]
                 for x, w in rows.items() for c in hidden}
    assert marginal(resampled, lambda p: p[1]) == hidden
    independent = {(x, c): w/shell[x] for (x, c), w in resampled.items()}
    assert sum(independent.values()) == 1
    assert channel(independent, lambda p: interior(p[0]), lambda p: p[1], lambda p: ())[1] == 0
    inner = marginal(rows, interior)
    post1 = marginal(rows, lambda x: (interior(x), f(x)))
    post2 = marginal(resampled, lambda p: (interior(p[0]), p[1]))
    assert expect(resampled, lambda p:
                  post1[interior(p[0]), p[1]]/post2[interior(p[0]), p[1]]) == 1
    assert expect(resampled, lambda p: post2[interior(p[0]), p[1]]/(
        inner[interior(p[0])]*hidden[p[1]]*shell[p[0]])) == 1
    for threshold in (F(1, 2), F(1), F(3, 2), F(4)):
        def event(x, c):
            return post1[interior(x), c] > threshold*inner[interior(x)]*hidden[c]*shell[x]
        truth = expect(rows, lambda x: int(event(x, f(x))))
        alt = expect(resampled, lambda p: int(event(*p)))
        for eta in (F(1, 10), F(1, 3), F(2, 3)):
            bad = expect(rows, lambda x: int(pair[exterior(x), f(x)] < eta*outer[exterior(x)]))
            assert truth <= bad+alt/eta
    # Explicit conditional crossing kernel from the positive three-region weights.
    vals = list(product(range(2), repeat=4))
    corner = normalize({(u, b, d, v): (1+4*int(u == b))*(1+b+3*d+b*d)*
                        (1+2*int(v == d)) for u, b, d, v in vals})
    def transition(i, j):
        b = marginal(corner, lambda x: x[i])
        w = marginal(corner, lambda x: (x[i], x[j]))
        return [[w[u, v]/b[u] for v in range(2)] for u in range(2)]
    def multiply(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]
    assert transition(0, 3) == multiply(multiply(transition(0, 1), transition(1, 2)),
                                        transition(2, 3))
    print("Gluing    finite interface, noisy exterior lists, posterior transfer, corner weights")


def check_coloring():
    for r in (2, 3, 5):
        weights = (F(1, 7), F(2, 7), F(3, 7), F(0))
        m = sum(weights)
        v = F(0)
        for a, b, c, d in product(range(r), repeat=4):
            count = [F(0)]*r
            for w, x in zip(weights, (a+c, a+d, b+c, b+d)):
                count[x % r] += w
            v += sum((u-m/r)**2 for u in count)
        assert v/r**4 == (1-F(1, r))*sum(w*w for w in weights)
    for den in (2, 5, 8):
        p = [(i, j, den-i-j) for i in range(den+1) for j in range(den-i+1)]
        for a, b in product(p, repeat=2):
            v = sum(min(F(1, 3), F(i*j, den**2)) for i, j in zip(a, b))
            assert v*v <= F(1, 3)
    print("Colors    exhaustive row+column collisions and simultaneous-guess inequalities")


def check_physics():
    from math import tanh
    v = [1/tanh(pi*s/32) for s in (1, 3)]
    x = 4*v[0]*v[1]/sum(v)**2
    assert 0 < x**3 < x < 1
    assert F(1, 3**3)/F(1, 2**3)**2 == F(64, 27)
    def photon(n, aspect):
        angle = pi/(n*aspect)
        d = 4*sin(angle)**2
        energy = 2*n*asinh(sin(angle))
        ratio = (2/d)/sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
        return energy, ratio
    for n in (32, 64, 256, 4096):
        energy, ratio = photon(n, 1)
        assert ratio <= 2/3+1e-12 and 2*energy < 32
        assert abs(energy-2*pi) <= 22/n**2
    energies, ratios = zip(*(photon(4096, a) for a in (1, 2, 8, 32, 128)))
    assert all(a > b for a, b in zip(energies, energies[1:]))
    assert all(a < b for a, b in zip(ratios, ratios[1:]))
    assert ratios[-1] > .999 and energies[-1] < .05
    z = F(2, 5)
    k = lambda s: 1+3*z**s
    assert k(1)*k(3)-k(2)**2 == 3*z*(1-z)**2 > 0
    assert 2-40*F(1, 20) == 0
    assert 0 < tanh(1)**100 < tanh(1)**4 < 1
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    assert 4*sin(pi/4096)**2 < 1e-5
    print(f"Controls  compact 1/3 U(1) {x:.6f}/{x**3:.6f}, flux 64/27, "
          f"square/long photon ratios {ratios[0]:.6f}/{ratios[-1]:.6f}, CFT, Ising, UV")


def check_multicut():
    # Grouped gaps with an exact parity relation. Test every bipartition and
    # the order-free product of conditional densities, including nonuniform tilts.
    for q in (1, 2, 3, 4):
        n = q+2
        full = (1 << n)-1
        for tilted in (False, True):
            if tilted:
                rows = normalize({v: 1+sum((j+1)*x for j, x in enumerate(v))**2
                                  for v in product(range(2), repeat=n)})
            else:
                rows = normalize({v: 1 for v in product(range(2), repeat=n) if sum(v) % 2 == 0})
            def select(x, mask):
                return tuple(v for j, v in enumerate(x) if (mask >> j) & 1)
            pm = [marginal(rows, lambda x: select(x, mask)) for mask in range(full+1)]
            for x in rows:
                f = [p[select(x, mask)] for mask, p in enumerate(pm)]
                def lam(a, b, c):
                    assert not ((a & b) | (a & c) | (b & c))
                    return f[a | b | c]*f[c]/(f[a | c]*f[b | c])
                def dtc(indices):
                    result = F(1)
                    used = 0
                    rest = sum(1 << j for j in indices)
                    for i in indices:
                        bit = 1 << i
                        rest ^= bit
                        result *= lam(bit, rest, used)
                        used |= bit
                    return result
                d = dtc(range(n))
                assert d == dtc(range(n-1, -1, -1))
                formula = f[full]**(n-1)
                for i in range(n):
                    formula /= f[full ^ (1 << i)]
                assert d == formula
                alt = lam(1, 2, full ^ 3)*dtc(range(2, n))
                for i in range(2, n):
                    alt *= lam(1 << i, 3, full ^ 3 ^ (1 << i))
                assert d == alt
                if not tilted:
                    assert all(lam(a, full ^ a, 0) == 2 for a in range(1, full))
                    assert d == 2**(q+1)
    print("Multicut  all bipartitions through q=4, dual total correlation and chain identities")


def check_retained():
    # One directed circulation on a rectangle of states. Its stationary law has
    # two rare mismatches. The retained coordinate changes from edge to edge.
    vals = ((0, 0), (0, 1), (1, 1), (1, 0))
    for den in (40, 200, 2000):
        e = F(1, den)
        p = [(1-e)/2, e/2, (1-e)/2, e/2]
        drive = e/2
        flow = [[(p[i]-drive if i == j else drive if (j-i) % 4 == 1 else F(0))
                 for j in range(4)] for i in range(4)]
        assert list(map(sum, flow)) == list(map(sum, zip(*flow))) == p
        assert flow[0][1] > 0 and flow[1][0] == 0
        assert all(not flow[i][j] or vals[i][0] == vals[j][0] or vals[i][1] == vals[j][1]
                   for i, j in product(range(4), repeat=2))
        f = [1-2*x for x, _ in vals]
        phi = [(1-2*e)*(1-2*y) for _, y in vals]
        err = sum(z*(x-y)**2 for z, x, y in zip(p, f, phi))
        assert err == 1-(1-2*e)**2
        cost = sum(flow[i][j]*(f[i]-f[j])**2 for i, j in product(range(4), repeat=2))/2
        assert cost <= 2*err
        before = [[p[i] if i == j else F(0) for j in range(4)] for i in range(4)]
        for m in range(1, 9):
            after = [[sum(before[i][k]*flow[k][j]/p[k] for k in range(4))
                      for j in range(4)] for i in range(4)]
            miss = sum(after[i][j] for i, j in product(range(4), repeat=2)
                       if vals[i][0] != vals[j][0])
            tv = sum(abs(after[i][j]-p[i]*p[j]) for i, j in product(range(4), repeat=2))/2
            assert miss <= (m+1)*e and tv >= 1-(m+1)*e-F(1, 2)
            before = after
    print("Updates   nonreversible stationary circulation, switching retained arm, m=1..8")


def arm_stats(data, gamma, moment):
    assert 0 < gamma < 1 and moment >= 1
    weights = defaultdict(F)
    for r in data:
        w = rational(r["mass"])
        assert w >= 0
        weights[tuple(atom(r[k]) for k in ("core", "left", "right"))] += w
    rows = normalize(weights)
    result = []
    for core, probability in marginal(rows, lambda z: z[0]).items():
        left = list(dict.fromkeys(x for t, x, _ in rows if t == core))
        right = list(dict.fromkeys(y for t, _, y in rows if t == core))
        a = [[rows.get((core, x, y), F(0)) for y in right] for x in left]
        if len(a) > len(a[0]):
            a = list(zip(*a))
        p, q = tuple(map(sum, a)), tuple(map(sum, zip(*a)))
        # This rational two-step operator is similar to the normalized Gram.
        mat = [[sum(x*y/z for x, y, z in zip(v, w, q))/p[i]
                for w in a] for i, v in enumerate(a)]
        assert all(sum(row) == 1 for row in mat)
        def mmul(u, v):
            return [[sum(x*y for x, y in zip(row, col)) for col in zip(*v)] for row in u]
        power = [[F(i == j) for i in range(len(a))] for j in range(len(a))]
        n = moment
        while n:
            if n & 1:
                power = mmul(power, mat)
            n >>= 1
            if n:
                mat = mmul(mat, mat)
        trace = sum(row[i] for i, row in enumerate(power))
        rank = rank_above(a, (1-gamma)**2)
        assert trace >= rank*(1-gamma)**(2*moment)
        result.append({"core": core, "probability": str(probability),
                       "rank": rank, "cycle": str(trace)})
    return result


def check_cycles():
    data = [{"core": 0, "mass": 3 if i == j else 1, "left": i, "right": j}
            for i, j in product(range(2), repeat=2)]
    data.append({"core": 1, "mass": 2, "left": 0, "right": 1})
    for n in (1, 2, 3, 7, 16):
        first, second = arm_stats(data, F(3, 4), n)
        assert first["rank"] == 2 and F(first["cycle"]) == 1+F(1, 4)**n
        assert second["rank"] == 1 and second["cycle"] == "1"
        assert first["probability"] == "4/5" and second["probability"] == "1/5"
        # Enumerate true paired cyclic factors directly for short lengths.
        if n <= 3:
            value = F(0)
            for bits in product(range(2), repeat=2*n):
                term = F(1)
                for i in range(n):
                    x, y, yn = bits[2*i], bits[2*i+1], bits[(2*i+3) % (2*n)]
                    term *= F(3 if x == y else 1, 8)*F(3 if x == yn else 1, 2)
                value += term
            assert value == F(first["cycle"])
    print("Cycles    direct paired cyclic sums and exact Markov trace powers through m=16")


def check_readme():
    doc = (ROOT/"README.md").read_text()
    tags = re.findall(r"\\tag\{WY(\d+[a-z]?)\}", doc)
    expected = list(map(str, range(1, 53)))
    expected[49:49] = ["49"+c for c in "abcdefg"]
    assert tags == expected, tags
    assert doc.count(r"\(") == doc.count(r"\)") and doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for u in links:
        assert (ROOT/u.split("#")[0]).is_file(), u
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    calls = re.findall(r"^#print axioms Weave184\.(\w+)", src, re.M)
    assert names == calls and len(names) == len(set(names)) > 0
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
    deps = re.findall(r"'Weave184\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps += [(n, "") for n in re.findall(
        r"'Weave184\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print(f"Lean 4.32 {len(deps)} declarations, checked dependencies, zero warnings")


def load_json(filename):
    return json.loads(sys.stdin.read() if filename == "-" else Path(filename).read_text())


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--table", metavar="FILE", help="Joint finite report table")
    modes.add_argument("--arms", metavar="FILE", help="Conditional arm table")
    parser.add_argument("--moment", type=int, default=2, help="Conditional cycle length")
    modes.add_argument("--spectrum", metavar="FILE", help="Nonnegative rectangular matrix")
    parser.add_argument("--gamma", default="1/20", help="Near-one width, rational")
    parser.add_argument("--cut2", default="1/4", help="Squared strict singular threshold")
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if args.table or args.spectrum or args.arms:
        if args.lean:
            parser.error("--lean accompanies the self-test only")
        if args.arms:
            stats = arm_stats(load_json(args.arms), rational(args.gamma), args.moment)
            print(json.dumps(stats, indent=2))
        elif args.table:
            rows = read_rows(load_json(args.table))
            print(json.dumps(encode(inspect_web(rows, rational(args.gamma))), indent=2))
        else:
            matrix = [[rational(v) for v in row] for row in load_json(args.spectrum)]
            print(rank_above(matrix, rational(args.cut2)))
        return
    names = check_readme()
    for check in (check_geometry, check_web, check_conditional, check_coloring,
                  check_spectrum, check_multicut, check_retained, check_cycles, check_physics):
        check()
    if args.lean:
        run_lean(names)


if __name__ == "__main__":
    main()
