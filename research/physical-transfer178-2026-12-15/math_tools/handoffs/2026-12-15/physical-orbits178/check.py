"""NO1–52. Deterministic finite checks, plus a static two-label table bound."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import asinh, cos, pi, prod, sin, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
AX = (1, 2, 4, 8)
V = tuple(range(16))
PAIR = tuple(i ^ j for i, j in combinations(AX, 2))
EDGES = tuple(combinations(range(4), 2))
EVEN = (0,) + PAIR + (15,)
ZERO, ONE = Q(), Q(1)


def norm(data):
    if any(x < 0 for x in data) or not sum(data):
        raise ValueError("Nonnegative entries of positive total mass required")
    total = sum(data)
    return tuple(Q(x, total) for x in data)


def star_bound(table, *, details=False):
    if not table or not table[0] or any(len(row) != len(table[0]) for row in table):
        raise ValueError("Expected a nonempty rectangular matrix")
    if any(isinstance(x, (bool, float)) for row in table for x in row):
        raise ValueError("Use integers or rational strings")
    return sparse_bound({(i, j): Q(x) for i, row in enumerate(table)
                         for j, x in enumerate(row) if x}, details=details)


def sparse_bound(weights, *, details=False):
    r = {k: a for k, a in zip(weights, norm(list(weights.values())), strict=True) if a}
    p, q = Counter(), Counter()
    for (i, j), a in r.items():
        p[i] += a
        q[j] += a
    x = {(i, j): a / max(p[i], q[j]) for (i, j), a in r.items()}
    rows, cols = Counter(), Counter()
    by_row, by_col = defaultdict(list), defaultdict(list)
    for (i, j), a in x.items():
        rows[i] += a*a
        cols[j] += a*a
        by_row[i].append(a)
        by_col[j].append(a)
    d = 1 - sum(a*x[k] for k, a in r.items())
    theta = sum(a*x[k]*(1-x[k]) for k, a in r.items())
    b = sum(a*(1-2*x[i, j]+max(rows[i], cols[j])) for (i, j), a in r.items())
    assert ZERO <= b <= min(d+theta, 2*d-2*theta) <= 4*d/3
    scale2 = b + 1 - 2*d
    scale = (1-d)/scale2
    psi = d*(4-3*d)/(3-2*d)
    scaled = 1-(1-d)**2/scale2
    assert ZERO <= scaled <= min(psi, b)
    assert psi == 4*d/3 - d*d/(3*(3-2*d))
    # For every row and column project the common centre onto the affine
    # hyperplane of mass one, restricted to the positive support.
    def cost(row):
        return (1-scale*sum(row))**2 / len(row)
    rc = {i: scale*scale*rows[i]-cost(by_row[i]) for i in p}
    cc = {j: scale*scale*cols[j]-cost(by_col[j]) for j in q}
    cert = sum(a*(1-2*scale*x[i, j]+max(rc[i], cc[j])) for (i, j), a in r.items())
    # Two feasible primal decompositions using rows or columns alone.
    row_hit = sum(a*a/p[i] for (i, _), a in r.items())
    col_hit = sum(a*a/q[j] for (_, j), a in r.items())
    lower = 1-min(row_hit, col_hit)
    assert ZERO <= lower <= cert <= scaled
    if details:
        return dict(D_star=d, theta=theta, B_star=b, Psi=psi, B_scaled=scaled,
                    mixture_lower=lower, mixture_upper=cert)
    return d, theta, cert


def unmatched(v, n):
    return sum(p*q for i, p in enumerate(v) for j, q in enumerate(v)
               if (i // n == j // n) != (i % n == j % n))


@lru_cache(maxsize=2)
def covers(k):
    constraints = [([int(i == j) for i in range(6)], 0) for j in range(6)]
    for mask in (1, 2, 4, 8, 3, 5, 9):
        row = [((mask >> i) ^ (mask >> j)) & 1 for i, j in EDGES]
        constraints.append((row, 2 if mask.bit_count() == 2 else 2*k-5))
    result = set()
    for basis in combinations(constraints, 6):
        a = [list(map(Q, row+[rhs])) for row, rhs in basis]
        for i in range(6):
            pivot = next((j for j in range(i, 6) if a[j][i]), None)
            if pivot is None:
                break
            a[i], a[pivot] = a[pivot], a[i]
            a[i] = [x/a[i][i] for x in a[i]]
            for j in range(6):
                if i != j and a[j][i]:
                    a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i], strict=True)]
        else:
            v = tuple(row[-1] for row in a)
            if all(sum(x*y for x, y in zip(row, v, strict=True)) >= rhs for row, rhs in constraints):
                result.add(v)
    assert len(result) == {3: 16, 4: 34}[k]
    return tuple(sorted(result))


def cut_price(b, k):
    return min(Q(k-1), min(sum(x*y for x, y in zip(b, v, strict=True)) for v in covers(k)))


def square_certificate(data):
    if not isinstance(data, dict) or not isinstance(data.get("rows"), list):
        raise ValueError("Supply a rows array in the NQ table format")
    parts = defaultdict(Counter)
    for row in data["rows"]:
        if not isinstance(row, list) or len(row) != 6 or not all(type(x) is int for x in row):
            raise ValueError("Rows require z, four label indices and one integer count")
        z, *w, n = row
        if n < 0:
            raise ValueError("Negative count")
        if n:
            parts[z][tuple(w)] += n
    total = sum(sum(x.values()) for x in parts.values())
    if not total:
        raise ValueError("Empty table")
    pooled = Counter()
    for w in parts.values():
        pooled.update(w)

    def prices(weights):
        b = []
        for i, j in EDGES:
            pair = Counter()
            for y, n in weights.items():
                pair[y[i], y[j]] += n
            b.append(sparse_bound(pair)[2])
        return tuple(b)
    all_pairs = prices(pooled)
    labs = [(Q(sum(w.values()), total), prices(w)) for w in parts.values()]
    out = {"pair_order": ["01", "02", "03", "12", "13", "23"],
           "pooled_pair_upper": [str(x) for x in all_pairs]}
    for k in (3, 4):
        pooled_upper = cut_price(all_pairs, k)
        given_upper = sum(p*cut_price(b, k) for p, b in labs)
        out[f"k{k}"] = {"pooled_H_upper": str(pooled_upper),
                        "given_z_H_upper": str(given_upper),
                        "V_upper": str(min(pooled_upper, given_upper)/4)}
    return out


def verify_covers():
    for k in (3, 4):
        for c in covers(k):
            for mask in V:
                if mask.bit_count() < k:
                    assert sum(t for t, (i, j) in zip(c, EDGES, strict=True)
                               if ((mask >> i) ^ (mask >> j)) & 1) >= mask.bit_count()
        assert cut_price((Q(1, 12),)*6, k) == Q(6, 12*(5-k))
    rows = [[z, z, y, z, z, 1+y] for z, y in product((0, 1), repeat=2)]
    price = square_certificate({"rows": rows})
    for k in (3, 4):
        assert Q(price[f"k{k}"]["V_upper"]) >= Q(1, 9)
    codings = {"rows": [[x ^ y, x, x, y, y, 1] for x, y in product((0, 1), repeat=2)]}
    price = square_certificate(codings)
    for k in (3, 4):
        assert Q(price[f"k{k}"]["pooled_H_upper"]) == 1
        assert Q(price[f"k{k}"]["given_z_H_upper"]) == ZERO
    print("NO7a     16 and 34 cost vertices, all cuts and two pinned tables")


def matrices(vec, n):
    return [list(vec[k:k+n]) for k in range(0, len(vec), n)]


def pairs():
    cases = 0
    for m, n in ((2, 2), (2, 3), (3, 2)):
        vs = [norm([(a >> i) & 1 for i in range(m*n)]) for a in range(1, 1 << (m*n))]
        u = [unmatched(v, n) for v in vs]
        for a, b in combinations_with_replacement(range(len(vs)), 2):
            w = 1 + (a+b) % 5
            r = [x+w*y for x, y in zip(vs[a], vs[b], strict=True)]
            d, t, c = star_bound(matrices(r, n))
            assert (u[a]+w*u[b])/(1+w) <= c
            assert t <= d <= ONE
            cases += 1
    for h in range(2, 35):
        tab = [[0]*(h+1) for _ in range(h+1)]
        for i in range(1, h+1):
            tab[i][i], tab[i][0], tab[0][i] = h-1, 1, 1
        d, _, b = star_bound(tab)
        e = 2*Q(h-1, h+1)*Q(2, h+1)
        assert d == Q(3*(h-1), h*(h+1))
        assert e <= b and e/d == Q(4*h, 3*(h+1))
    for i, c3 in enumerate((0, 0, 0, 1, 4)):
        h = i*(4-i)
        assert h >= 2*i-3*c3 and 2*h >= 3*(i-c3) and h >= i-4*(i == 4)
    print(f"NO4–7    {cases} nonuniform mixtures, 33 limiting examples, 5 distances")


def dot(a, b):
    return (a & b).bit_count() % 2


def char(a, b):
    return 1-2*dot(a, b)


def extend(h, x):
    return h | frozenset(i ^ x for i in h)


def subspaces():
    spaces = {frozenset((0,))}
    for x in V:
        spaces |= {extend(h, x) for h in spaces}
    assert len(spaces) == 67
    return spaces


def dual(h):
    return tuple(x for x in V if all(not dot(x, y) for y in h))


def vertex_prices(h):
    sub = dual(h)
    weights = Counter(k.bit_count() for k in sub)
    g = Q(sum(k not in h for k in AX), 12)
    a = Q(weights[2]-3*weights[3], len(sub))
    b = Q(3*weights[3]-weights[1], len(sub))
    j3 = 5*g/4+a/12+b/8
    j4 = 9*g/4-a/4
    assert j3 >= 0 and j4 >= 0 and b >= -Q(1, 2)
    return j3, j4, b


def stabilizers():
    # Family by weight populations, with expected triple/quadruple column maxima.
    expected = {
        (0, 0, 0): ("S", 1, 0, 0),
        (3, 0, 1): ("A", 4, 1, 3),
        (0, 4, 0): ("B", 3, 2, 2),
        (0, 2, 2): ("bad211", 6, None, None),
        (0, 0, 4): ("bad1111", 1, None, None),
        (6, 4, 2): ("C", 6, 2, 3),
        (3, 6, 3): ("bad3", 4, None, None),
        (0, 12, 0): ("D", 1, 0, 3),
        (12, 12, 4): ("E", 1, 0, 3),
    }
    counts = Counter()
    spaces = subspaces()
    prices = {h: vertex_prices(h) for i in AX for h in spaces if i in h}
    bad_bounds = {"bad211": (ONE, 2), "bad1111": (Q(3, 2), 2), "bad3": (ZERO, Q(9, 4))}
    for d in range(4):
        choices = [[h for h in spaces if i in h and len(h) == (16 >> d)] for i in AX]
        for hs in product(*choices):
            if any(extend(hs[i], AX[j]) != extend(hs[j], AX[i])
                   for i, j in combinations(range(4), 2)):
                continue
            weights = tuple(sum(u.bit_count() == k for h in hs for u in dual(h))
                            for k in (1, 2, 3))
            typ, _, v3, v4 = expected[weights]
            counts[typ] += 1
            assert 3*weights[2] >= weights[0]
            assert (3*weights[2] > weights[0]) == (v3 is None)
            j3, j4, penalty = (sum(prices[h][k] for h in hs) for k in range(3))
            assert penalty >= 0 and (typ != "bad1111" or penalty == 6)
            if v3 is None:
                vv3, vv4 = bad_bounds[typ]
                assert vv3 <= j3 and vv4 <= j4
                continue
            assert Q(v3, 2) <= j3 and Q(v4, 2) <= j4
            pos = [tuple(min(x ^ y for y in h) for x in V) for h in hs]
            orbit = {tuple(p[x] for p in pos) for x in V}
            assert len(orbit) == (1 << (d+1) if d else 1)
            rel = {(i, j): extend(hs[i], AX[j]) for i, j in combinations(range(4), 2)}
            # Construct all pairwise-compatible words without assuming a common lift.
            aligned = {y for y in product(*(set(p) for p in pos))
                       if all((y[i] ^ y[j]) in a for (i, j), a in rel.items())}
            assert aligned == orbit
            cols = [sum(j not in h for h in hs) for j in AX]
            assert max(cols) == v4 and max([0]+[v for v in cols if v < 3]) == v3
            distance = lambda a, b: sum(x != y for x, y in zip(a, b, strict=True))
            edges = {(a, b) for a, b in product(orbit, repeat=2) if 0 < distance(a, b) < 4}
            assert all((x, z) not in edges for x, y in edges for w, z in edges if w == y)
            if d:
                assert all(x.bit_count() % 2 == 0 for x in set.intersection(*map(set, hs)))
            for k in (3, 4):
                largest = max([0]+[distance(a, b) for a, b in edges if distance(a, b) < k])
                assert largest == (v3 if k == 3 else v4)
    assert counts == {name: c for name, c, _, _ in expected.values()}, counts
    print(f"NO8–13   67 subspaces, {sum(counts.values())} compatible families, "
          f"{sum(c for k, c in counts.items() if not k.startswith('bad'))} surviving families")


def permute(v, perm):
    return sum(p for a, p in zip(AX, perm, strict=True) if a & v)


def finite_witness():
    # One representative per unordered bipartition of the four coordinates.
    blocks = tuple((a, a ^ 15) for a in range(1, 8))
    words = []
    for block in blocks:
        for s, t in product((0, 1), repeat=2):
            state = dict(zip(block, (s, t), strict=True))
            words.append(tuple(next((u, z) for u, z in state.items() if not u & i)
                               for i in AX))
    assert len(set(words)) == 28
    totals, moved, maxsum = [], 0, 0
    for i, j in combinations(range(4), 2):
        a = sorted({w[i] for w in words})
        b = sorted({w[j] for w in words})
        assert len(a) == len(b) == 14
        x = [[sum(w[i] == u and w[j] == v for w in words) for v in b] for u in a]
        d, _, _ = star_bound(x)
        totals.append(d)
        forget = lambda letter, z: (letter[0], letter[1] if not dot(letter[0], z) else None)
        qa, qb = zip(*((forget(w[i], AX[j]), forget(w[j], AX[i])) for w in words), strict=True)
        assert len(set(zip(qa, qb, strict=True))) == len(set(qa)) == len(set(qb))
    assert all(d == Q(2, 7) for d in totals)
    for w in words:
        hits = [sum(dot(letter[0], j) for letter in w) for j in AX]
        maxsum += max(hits)
        moved += sum(hits)
    assert Q(maxsum, 2*len(words)) == Q(9, 7)
    assert Q(moved, 12*len(words)) == Q(4, 7)
    for d in AX + PAIR:
        chars = {u for u in V if u and not dot(u, d)}
        assert len(chars) == 7
        for v in V:
            if v not in (0, d):
                assert 2*sum(not dot(v, u) for u in chars) == 6
        for a, b in combinations(AX, 2):
            perm = tuple(b if x == a else a if x == b else x for x in AX)
            if (a | b) == d:
                assert all(permute(u, perm) == u for u in chars)
            if not (d & (a | b)):
                assert sum(permute(u, perm) == u for u in chars) == 3
    for size in range(1, 12):
        for s in range(10*size):
            g = Q(8*size, 14*size+s)
            four = Q(maxsum*size, 4*(14*size+s))
            assert four == 9*g/4 and (four > 1) == (g > Q(4, 9))
    print("NO14     28 words, 6 mutual quotients, ordinary and diagonal characters, 660 mixtures")


def channels():
    # A has an even bit x and a centre odd bit y. B' adds independent errors.
    labels = tuple(product((0, 1), repeat=2))
    def trans(a, b, p, q):
        return (p if a[0] != b[0] else 1-p)*(q if a[1] != b[1] else 1-q)
    bits = tuple(product((-1, 1), repeat=2))
    funcs = tuple(product((-1, 1), repeat=4))
    cap_checks = 0
    for n in range(4):
        p = Q(n, 8)
        for m in range(4):
            q = Q(m, 8)
            k = tuple(tuple(trans(a, b, p, q) for b in labels) for a in labels)
            assert all(sum(row) == 1 for row in k)
            for x, y in labels:
                f = tuple((-1)**(a*x+b*y) for a, b in labels)
                z = (1-2*p)**x*(1-2*q)**y
                assert all(sum(row[l]*f[l] for l in range(4)) == z*f[i]
                           for i, row in enumerate(k))
            for r in (1, 4, 12):
                scores = []
                for s in bits:
                    f = tuple(s[x]*(-1)**y for x, y in labels)
                    for _ in range(2*r):
                        f = tuple(sum(row[l]*f[l] for l in range(4)) for row in k)
                    scores.append(sum(f[i]*s[x]*(-1)**y
                                      for i, (x, y) in enumerate(labels))/4)
                assert max(scores) == (1-2*q)**(2*r)
            if m:
                continue
            # Restrict to centre-even functions on the two identical halves.
            for penalty in (1, 2, 4, 8):
                c = max(1-Q(sum(f), 2)**2-penalty*sum(
                    Q(p if i != j else 1-p, 2) for i, j in labels if f[i] != h[j])
                    for f, h in product(bits, repeat=2))
                assert c == max(0, 1-penalty*p)
                for f, h in product(funcs, repeat=2):
                    var = 1-Q(sum(f), 4)**2
                    loss = sum(trans(a, b, p, p)/4 for i, a in enumerate(labels)
                               for j, b in enumerate(labels) if f[i] != h[j])
                    assert var <= 2*c+2*penalty*loss
                    cap_checks += 1
    # Independent comparison of NO19–20 for unequal orbit sizes.
    table_checks = 0
    for s, t in product(((1, 2), (2, 1)), repeat=2):
        for a in range(13):
            rows = ((a, 12*s[0]-a), (12*t[0]-a, 12*(s[1]-t[0])+a))
            if min(sum(rows, ())) < 0:
                continue
            d, _, _ = star_bound(rows)
            loss1 = 1 - sum(Q(rows[i][j]**2, 36*12*s[i]) for i, j in labels)
            loss2 = 1 - sum(Q(rows[i][j]**2, 36*12*t[j]) for i, j in labels)
            assert d <= loss1+loss2 <= 3*loss1 and loss1 <= 2*loss2
            # Lift both quotient letters to independent positions inside each orbit.
            full = [[Q(rows[i][j], s[i]*t[j]) for j in range(2) for _ in range(t[j])]
                    for i in range(2) for _ in range(s[i])]
            g = Q(sum(x for x in t if x == 2), 3)
            r = {(i, j): Q(rows[i][j], 12*s[i]) for i, j in labels}
            extra = sum(Q(s[i], 3*t[j])*r[i, j]*(1-r[i, j]) for i, j in labels)
            assert star_bound(full)[0] == g/2+extra
            table_checks += 1
    print(f"NO16–24  {cap_checks} mirrored cuts, 16 parity channels, {table_checks} orbit laws")


def qmul(a, b):
    # +/- 1,i,j,k in the unit-quaternion group.
    i, j = abs(a), abs(b)
    sign = 1 if a*b > 0 else -1
    if i == 1 or j == 1:
        return sign*i*j
    if i == j:
        return -sign
    return (1 if (i, j) in {(2, 3), (3, 4), (4, 2)} else -1)*sign*(9-i-j)


def qinv(a):
    return a if abs(a) == 1 else -a


def face(w, g, v, h):
    a = qmul(qmul(qmul(w, h), qinv(v)), qinv(g))
    return a if abs(a) == 1 else 0


def layers():
    quats = (-4, -3, -2, -1, 1, 2, 3, 4)
    for w, g, v, h in product(quats, repeat=4):
        assert face(w, g, v, h) == face(w, -g, v, -h)
        assert face(w, g, v, h) == face(v, qinv(g), w, qinv(h))
    grid = [Q(i, 6) for i in range(7)]
    count = 0
    for length in range(1, 7):
        for x in combinations_with_replacement(grid, length):
            y = prod(x)
            for n in (1, 2, 3, 7):
                assert 1-sum(u**(n*length) for u in x)/length <= 1-y**n <= n*(1-y)
                count += 1
    print(f"NO23–31  4096 quaternion faces, {count} tensor inequalities")


def words8():
    # Fix t_4 = 0 to choose the representative in V/<1111>.
    def word(v, t, i):
        return (v ^ (15 if dot(t, i) else 0)) & (15 ^ i)
    cases = 0
    for t in range(8):
        for v in V:
            f = {i: word(v, t, i) for i in AX}
            for i, j, k, l in permutations(AX):
                hi, hj = char(j, v)*char(i, t), char(j, v)*char(j, t)
                assert char(j, f[i]) == hi
                assert char(j | k, f[i])*char(k, f[j]) == hj
                diag = (char(k | l, v), char(i, v)*char(j, t), char(j, v)*char(i, t))
                assert diag[:2] == (char(k | l, f[j]), char(i, f[j])) and diag[2] == hi
                cases += 1
    grid = [Q(i, 16) for i in range(17)]
    rcount, pcount = 0, 0
    for u, x, y in product(grid, repeat=3):
        p = u*x/2+(1-u)*2*y/3
        f3 = u*(2*x-x*x/2)+(1-u)*(4*y-8*y*y/3)
        assert f3 <= 6*p*(1-p) <= 1+2*p*(1-p)
        rcount += 1
    for a, b in product([Q(i, 60) for i in range(61)], repeat=2):
        if a+b > 1:
            continue
        p, w = a/2+2*b/3, 1-2*a
        z, r = 1-2*p, 2*p*(1-p)
        f4 = Q(9, 4)-max(ZERO, Q(3, 2)-3*a-2*b, a+2*b-Q(3, 2))**2/3
        phi = Q(9, 4)-3*max(ZERO, abs(z)-Q(1, 2))**2
        assert f4 <= phi <= min(Q(9, 4), Q(3, 2)+3*r)
        # Rational comparison against 7 - sqrt(13).
        assert 7*(1+r)-2*f4 > 0 and (7*(1+r)-2*f4)**2 >= 13*(1+r)**2
        if z == 0 or (z > 0 and w >= z*z):
            assert 40*f4 <= 67*(1+r)
        pcount += 1
    print(f"NO32–45  {cases} odd sign identities, {rcount} allocations, {pcount} envelopes")


def product4(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def fourier(p):
    return tuple(sum(x*char(i, u) for i, x in enumerate(p)) for u in EVEN)


def orbit_certificate(data):
    if not isinstance(data, dict) or type(data.get("singletons")) is not int or data["singletons"] < 0:
        raise ValueError("Expected nonnegative singleton mass")
    if not isinstance(data.get("blocks"), list):
        raise ValueError("Supply NQ81 block counts")
    out = Counter()
    out.update(dict(g=ZERO, d=ZERO, D=ZERO, H4=ZERO, R2_violation=ZERO, all_q_violation=ZERO))
    for row in data["blocks"]:
        if (not isinstance(row, list) or len(row) != 3 or not all(type(x) is int and x >= 0 for x in row)
                or sum(row) == 0):
            raise ValueError("Each block requires three nonnegative integer masses of positive sum")
        n = sum(row)
        a, b = Q(row[1], n), Q(row[2], n)
        p = a/2+2*b/3
        z, w, r = 1-2*p, 1-2*a, 2*p*(1-p)
        out["g"] += n
        out["d"] += n*r
        out["D"] += n*(1+r)/2
        f4 = Q(9, 4)-max(ZERO, Q(3, 2)-3*a-2*b, a+2*b-Q(3, 2))**2/3
        out["H4"] += n*f4
        # Continuous tests avoid counting an arbitrarily small deviation as a
        # full bad block. NO41 for q=2 has a rational test after squaring.
        q2 = max(ZERO, -z) + z*z*max(ZERO, -w)
        q2 += max(ZERO, max(ZERO, 4*abs(z)-1-abs(w))**2-4*abs(w))
        all_q = max(ZERO, -z) + z*z*max(ZERO, z*z-w)
        out["R2_violation"] += n*q2
        out["all_q_violation"] += n*all_q
        if not all_q:
            assert not q2
        if not q2:
            assert 16*f4 <= 27*(1+r)
    total = data["singletons"] + out["g"]
    if not total:
        raise ValueError("Empty orbit table")
    out["H3_upper"] = 3*out["d"]
    assert 2*out["D"] == out["g"] + out["d"]
    return {k: str(v/total) for k, v in out.items()}


def orbit_tests():
    for i in range(25):
        for j in range(25-i):
            cert = orbit_certificate({"singletons": 0, "blocks": [[24-i-j, i, j]]})
            z, w = 1-Q(i, 24)-Q(j, 18), 1-Q(i, 12)
            assert (Q(cert["all_q_violation"]) == 0) == (z == 0 or (z > 0 and w >= z*z))
            if not j and 0 < i < 24:
                assert Q(cert["R2_violation"]) > 0
    assert orbit_certificate({"singletons": 7, "blocks": []})["D"] == "0"
    print("NO41–42  325 rational orbit laws and the all-singleton limit")


def convolve(p, r):
    return tuple(sum(p[i]*r[i ^ x] for i in range(8)) for x in range(8))


def mirrored():
    ncycle = 0
    for mask in range(1 << 10):
        a = [[0]*4 for _ in range(4)]
        for h, (i, j) in enumerate(combinations_with_replacement(range(4), 2)):
            a[i][j] = a[j][i] = (mask >> h) & 1
        size = sum(map(sum, a))
        step = product4(a, a)
        m = step
        for q in (2, 4, 6, 8):
            assert sum(m[i][i] for i in range(4))*4**q >= size**q
            m = product4(m, step)
            ncycle += 1
    # NO49 for every sign-pair law with denominator 16.
    nsign = 0
    for a, b, c in product(range(17), repeat=3):
        d = 16-a-b-c
        if d >= 0:
            x, y, z = a+b-c-d, a-b+c-d, a-b-c+d
            assert abs(x)+abs(y) <= 16+abs(z)
            nsign += 1
    nroots = 0
    for u, v in product([Q(i, 12) for i in range(13)], repeat=2):
        if v < u*u:
            continue
        p = tuple((1+6*u+v)/8 if not i else
                  (1-v)/8 if i.bit_count() % 2 else (1-2*u+v)/8 for i in range(8))
        assert min(p) >= 0 and sum(p) == 1 and fourier(p) == (1,) + (u,)*6 + (v,)
        for q in (2, 4, 6):
            r = p
            for _ in range(q-1):
                r = convolve(p, r)
            assert fourier(r) == (1,) + (u**q,)*6 + (v**q,)
            if not u:
                translated = [r[ix ^ 1] for ix in range(8)]
                assert fourier(translated) == (1,) + (ZERO,)*6 + (-v**q,)
            nroots += 1
    for i in range(200, 301):
        x = Q(i, 300)
        y = 6*x-5
        lhs = 6**4*(3+63*x**4-96*x**3+32*x**2)
        assert lhs == 63-180*y+1962*y**2+684*y**3+63*y**4
        assert lhs >= 63-180*y+1278*y**2 > 0
        assert 8*(9-3*x*x*(3*x-2)**2) <= 27*(3-x**4)
    for i in range(251):
        p = Q(i, 1000)
        y = 7*p-1
        lhs = 2401*(67*(1+2*p-2*p*p)-90+30*(1-4*p+2*p*p)**2)
        assert lhs == 43-290*y+13474*y*y-2880*y**3+120*y**4
        assert lhs >= 43-290*y+11314*y*y > 0
    print(f"NO46–52  {ncycle} symmetric cycles, {nsign} sign laws, {nroots} roots, 352 quartics")


def controls():
    v, w = (1/tanh(pi*k/32) for k in (1, 3))
    assert all(0 < (4*v*w/(v+w)**2)**n < 1 for n in (1, 3))
    assert Q(4, 3)**3 == Q(64, 27)
    for aspect in (1, 2, 8, 32):
        for n in (128, 1024, 8192):
            N = aspect*n
            d = 4*sin(pi/N)**2
            energy = 2*n*asinh(sin(pi/N))
            assert abs(energy-2*pi/aspect) < 3e-3/aspect
            r = (2/d)/sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
            if aspect == 1:
                assert r <= 2/3+1e-12 and 2*energy < 32
            assert 0 <= 1-r*r <= 8/aspect**2
    for i in range(1, 32):
        r = Q(i, 32)
        k = lambda t: 1+3*r**t
        assert k(1)*k(3)-k(2)**2 == 3*r*(1-r)**2 > 0
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    assert 4*sin(pi/8192)**2 < 1e-6
    for a, b, u, v in product(range(1, 5), repeat=4):
        if u != v:
            assert (a+b)*(a*u*u+b*v*v)-(a*u+b*v)**2 == a*b*(u-v)**2 > 0
    print("Controls  U(1), Maxwell box/longitudinal order, conformal sums, UV pairs")


def audit():
    doc = (ROOT/"README.md").read_text()
    tags = [int(i) for i in re.findall(r"\\tag\{NO(\d+)\}", doc)]
    assert tags == list(range(1, 53)), tags
    extras = re.findall(r"\\tag\{NO(\d+[a-z])\}", doc)
    assert extras == ["5a", "5b", "7a", "14a", "14b", "14c", "50a"]
    assert doc.count(r"\(") == doc.count(r"\)")
    assert doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for url in links:
        assert (ROOT/url.split("#")[0]).is_file(), url
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    calls = re.findall(r"^#print axioms Orbits178\.(\w+)", src, re.MULTILINE)
    assert names == calls and len(names) == len(set(names)) > 0
    print(f"Audit     {len(tags)+len(extras)} numbered displays, {len(links)} links, {len(names)} named proofs")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("The read-only Mathlib cache is absent")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Orbits178\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Orbits178\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0  {len(deps)} declarations, no warnings, dependencies checked")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true", help="Check Audit.lean with the read-only cache")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--pair", metavar="FILE", help="NO4 bound on a JSON matrix of counts; - for stdin")
    inputs.add_argument("--table", metavar="FILE", help="NO7a on sparse NQ four-label rows; - for stdin")
    inputs.add_argument("--orbits", metavar="FILE", help="NO33 and NO41–42 on NQ81 counts; - for stdin")
    args = parser.parse_args()
    supplied = args.pair or args.table or args.orbits
    if supplied:
        raw = sys.stdin.read() if supplied == "-" else Path(supplied).read_text()
        data = json.loads(raw)
        if args.pair:
            out = {k: str(v) for k, v in star_bound(data, details=True).items()}
        elif args.orbits:
            out = orbit_certificate(data)
        else:
            out = square_certificate(data)
        print(json.dumps(out, indent=2))
        if not args.lean:
            return
    for test in (pairs, verify_covers, stabilizers, finite_witness, channels, layers,
                 words8, orbit_tests, mirrored, controls):
        test()
    names = audit()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()
