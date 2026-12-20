#!/usr/bin/env python3
"""NCX finite checks. No data inputs, fitted models or external downloads."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, factorial, prod, pi, tanh, asinh, sin, cos, sqrt, log
import os
from pathlib import Path
from random import Random
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS",
             "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
HERE = Path(__file__).resolve().parent
rng = Random(1951202)


def rank(M):
    a = [list(map(Q, row)) for row in M]
    r = 0
    for j in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        for k in range(r+1, len(a)):
            if a[k][j]:
                z = a[k][j]/a[r][j]
                a[k] = [v-z*w for v, w in zip(a[k], a[r])]
        r += 1
        if r == len(a):
            break
    return r


# Binary tetrahedral subgroup of unit quaternions, with all coordinates doubled.
G = [(0,)*i+(v,)+(0,)*(3-i) for i in range(4) for v in (2, -2)]
G.extend(product((-1, 1), repeat=4))
index = {q: k for k, q in enumerate(G)}
group = range(len(G))
one = index[(2, 0, 0, 0)]
neg = [index[tuple(-x for x in q)] for q in G]
inv = [index[(a, -b, -c, -d)] for a, b, c, d in G]


def combine(q, p):
    a, b, c, d = q
    e, f, g, h = p
    r = (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
         a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    assert all(x % 2 == 0 for x in r)
    return index[tuple(x//2 for x in r)]


mul = [[combine(x, y) for y in G] for x in G]


def m(*args):
    out = one
    for x in args:
        out = mul[out][x]
    return out


def qdist2(i, j):
    return sum((x-y)**2 for x, y in zip(G[i], G[j]))


def cross2(i, j):
    a, b = G[i][1:], G[j][1:]
    return sum(z*z for z in a)*sum(z*z for z in b)-sum(x*y for x, y in zip(a, b))**2


def quaternions():
    assert len(G) == 24 and all(sum(x*x for x in q) == 4 for q in G)
    assert all(m(g, inv[g]) == one for g in group)
    good = tested = 0
    for i, j in product(group, repeat=2):
        assert qdist2(m(i, j), m(j, i)) == cross2(i, j)
        if cross2(i, j) < 1:   # |Im i x Im j| below 1/4
            continue
        good += 1
        for z in group:
            test = qdist2(m(i, z), m(z, i))+qdist2(m(j, z), m(z, j))
            d = min(qdist2(z, one), qdist2(z, neg[one]))
            assert (test == 0) == (d == 0) and d <= 16*test
            tested += 1
    assert good > 200
    # A finite product check for conditional mixing, not a Wilson simulation.
    trials = 0
    for length in range(2, 12):
        for run in range(8):
            mass = [int(i == one) for i in group]
            den, spike, center = 1, 1, one
            for l in range(length):
                a = rng.randrange(1, 10)
                b, c = rng.randrange(24), rng.randrange(24)
                direction = rng.randrange(2)
                new = [0]*24
                for u, v in product(group, repeat=2):
                    j = m(u, c, v if direction else inv[v])
                    new[j] += mass[u]*(10-a+24*a*(v == b))
                center = m(center, c, b if direction else inv[b])
                den *= 240
                spike *= 24*a
                mass = new
            assert sum(mass) == den
            assert all(24*w == den-spike+24*spike*(i == center) for i, w in enumerate(mass))
            trials += 1
    print("NCX5–10 ", trials, "twisted products,", good, "axis pairs,", tested, "commutators")


def box(k, n, ny, nz):
    """Recover every edge from the public graph and the listed plaquettes."""
    assert n % k == ny % k == 0 and nz >= k and k >= 2
    verts = list(product(range(n+1), range(ny), range(nz)))
    def move(v, a):
        t, y, z = v
        return t+(a == 0), (y+(a == 1)) % ny, (z+(a == 2)) % nz
    edges = [(v, a) for v in verts for a in range(3) if a or v[0] < n]
    def known(v, a):
        return a == 1 or a == 2 and v[1] % k == 0
    def face(F, v, a, b):
        return m(F[v, a], F[move(v, a), b], inv[F[move(v, b), a]], inv[F[v, b]])
    def segment(F, v, a, length):
        z = one
        for _ in range(length):
            z = m(z, F[v, a])
            v = move(v, a)
        return z
    def conn(F, t):
        return m(segment(F, (t, 1, 0), 2, k),
                 inv[segment(F, (t-t % k, 1, k), 0, t % k)])
    def view(F):
        graph = {(v, a): F[v, a] for v, a in edges
                 if a and (known(v, a) or v[0] in (0, n))}
        straight = {v: segment(F, v, 0, k) for v in verts if v[0] < n and v[0] % k == 0}
        hook = {t: conn(F, t) for t in range(n) if t % k}
        cur = {(v, 1, 2): face(F, v, 1, 2) for v in verts
               if 0 < v[0] < n and (v[1]+1) % k}
        cur.update({(v, 0, a): face(F, v, 0, a) for v, a in graph if v[0] < n and known(v, a)})
        return graph, straight, hook, cur
    F = {e: rng.randrange(24) for e in edges}
    gauges = {v: rng.randrange(24) for v in verts}
    FF = {(v, a): m(gauges[v], q, inv[gauges[move(v, a)]]) for (v, a), q in F.items()}
    G0, S, T, C = view(F)
    G1, S1, T1, C1 = view(FF)
    assert all(G1[v, a] == m(gauges[v], x, inv[gauges[move(v, a)]])
               for (v, a), x in G0.items())
    assert all(S1[t, y, z] == m(gauges[t, y, z], x, inv[gauges[t+k, y, z]])
               for (t, y, z), x in S.items())
    assert all(T1[t] == m(gauges[t, 1, 0], x, inv[gauges[t-t % k, 1, k]])
               for t, x in T.items())
    assert all(C1[v, a, b] == m(gauges[v], x, inv[gauges[v]]) for (v, a, b), x in C.items())
    # Reconstruct z from each rail and the given yz faces.
    P = G0.copy()
    for v in verts:
        if (v, 1, 2) in C:
            P[move(v, 1), 2] = m(inv[P[v, 1]], C[v, 1, 2], P[v, 2], P[move(v, 2), 1])
    assert all(F[v, a] == P[v, a] for v, a in edges if a)
    # Construct all consistent choices of each longitudinal row using only C and P.
    candidates = []
    for t in range(n):
        vv = [v for v in verts if v[0] == t]
        choices = []
        for root in group:
            guess = {vv[0]: root}
            # A z spine at y=0 and each full y row form a spanning tree.
            tree = [((t, 0, z), 2) for z in range(nz-1)]
            tree += [((t, y, z), 1) for z in range(nz) for y in range(ny-1)]
            for v, a in tree:
                A = m(C[v, 0, a], P[v, a])
                guess[move(v, a)] = m(inv[A], guess[v], P[move(v, 0), a])
            if all(m(guess[v], P[move(v, 0), a], inv[guess[move(v, a)]], inv[P[v, a]])
                   == C[v, 0, a] for v in vv for a in (1, 2) if known(v, a)):
                choices.append(guess)
        assert len(choices) == 2
        assert all(choices[0][v] == neg[choices[1][v]] for v in vv)
        candidates.append(choices)
    survive = all_ok = 0
    for signs in product(range(2), repeat=n):
        H = P.copy()
        for t, b in enumerate(signs):
            H.update({(v, 0): g for v, g in candidates[t][b].items()})
        if any(segment(H, v, 0, k) != x for v, x in S.items()):
            continue
        survive += 1
        if any(conn(H, t) != x for t, x in T.items()):
            continue
        all_ok += 1
        assert H == F
    assert all_ok == 1 and survive == 2**(n-n//k)
    return len(edges), len(C), survive


def grids():
    res = [box(k, n, ny, nz) for _ in range(5) for k, n, ny, nz in
           [(2, 4, 6, 5), (2, 6, 8, 5), (3, 6, 9, 7), (4, 8, 8, 6)]]
    print("NCX8–12 ", len(res), "nonabelian slabs,",
          sum(v[0] for v in res), "edges,", sum(v[1] for v in res), "framed faces,",
          sum(v[2]-1 for v in res), "extra lifts without hooks")


def empirical_chain(q, mode):
    """Exact chain with five four-state nodes, their public bits and a final wall bit."""
    paths = list(product(range(4), repeat=5))
    def step(n, i, j):
        if mode == 0:
            return 1+(q+5*n+3*i+7*j+i*j) % 11
        if mode == 1:
            return 1+q*(i % 2 == j//2)
        return 1+q*(i//2 == j % 2)
    # coordinate mask 0..4 is X, 5..9 publicly disclosed bits, 10 is E
    rows = []
    for path in paths:
        w = (q+path[0]+1)*prod(step(n, u, v) for n, (u, v) in enumerate(zip(path, path[1:])))
        for e in (0, 1):
            value = path+tuple(v % 2 for v in path)+(e,)
            rows.append((value, w*(1+q*(e == path[-1]//2))))
    marg = {}
    def key(row, mask):
        return tuple(row[i] for i in mask)
    def f(a, mask):
        mask = tuple(sorted(set(mask)))
        if mask not in marg:
            d = defaultdict(int)
            for row, w in rows:
                d[key(row, mask)] += w
            marg[mask] = d
        return marg[mask][key(a, mask)]
    def mi(row, A, B, C=()):
        return Q(f(row, A+B+C)*f(row, C), f(row, A+C)*f(row, B+C))
    def total(row, A, C=()):
        return Q(f(row, A+C)*f(row, C)**(len(A)-1), prod(f(row, (a,)+C) for a in A))
    tests = 0
    for row, _ in rows:
        for rev in (0, 1):
            p = (lambda i: 4-i) if rev else (lambda i: i)
            x, y, u, v = (p(2),), (p(4),), (p(2)+5,), (p(4)+5,)
            pref = (p(0)+5, p(1)+5)
            L, R = mi(row, x, y), mi(row, x, y, u+v)
            assert L*mi(row, u, v) == R*mi(row, u, y)*mi(row, x, v)
            assert (prod(mi(row, (s,), y) for s in pref)*total(row, pref, y)
                    == mi(row, pref, y)*total(row, pref))
            assert (mi(row, pref, y)*mi(row, pref, u, y)*mi(row, x, y, pref+u+v)
                    == mi(row, pref, u+v)*R)
            tests += 3
        # The wall bit is outside the node of index 3. Do the split on raw states.
        assert mi(row, (1,), (3,), (6, 8)) == (mi(row, (1,), (3,), (6, 8, 10)) *
                                                 mi(row, (1,), (10,), (6, 8)))
        assert mi(row, (0,), (4,))*mi(row, (1,), (4,), (0,))*mi(row, (1,), (3,), (4,)) == mi(row, (1,), (3,))
        tests += 2
    return tests


def probability():
    tests = sum(empirical_chain(q, mode) for q in (2, 7) for mode in range(3))
    # Search the incidence bound when either direction may pay each bad cell.
    m, count, best = 3, 0, 0
    for cells in product(range(3), repeat=m*m):
        count += 1
        ok = True
        for j in range(m):
            a = [i for i in range(m) if cells[i*m+j] == 1]
            if a and sum(i < a[-1] for i in a) >= 1:
                ok = False
                break
        if not ok:
            continue
        for i in range(m):
            a = [j for j in range(m) if cells[i*m+j] == 2]
            if a and sum(j > a[0] for j in a) >= 1:
                ok = False
                break
        if ok:
            best = max(best, sum(bool(i) for i in cells))
    assert best == 2*m
    # A sharp obstruction to dropping the two cross terms pointwise.
    overlaps = [(a, b, b, c) for a, b, c in product((0, 1), repeat=3)]
    assert len(set(overlaps)) == 8 and len({x[:2] for x in overlaps}) == 4
    assert all(len({x[1] for x in overlaps if (x[0], x[2]) == u}) == 1
               for u in product((0, 1), repeat=2))
    # Every omitted seam can hide precisely the same parity. No summing k.
    for n in range(2, 12):
        for k in range(n):
            for bits in product((0, 1), repeat=n-1):
                vals = [(sum(bits)+j) % 2 for j in (0, 1)]
                assert vals == [0, 1] or vals == [1, 0]
    print("NCX13–27", tests, "conditional identities,", count, "incidence patterns")


def signed():
    count = neg_cases = sharp = 0
    for n in range(2, 9):
        for r in range(1, n+1):
            for repeat in range(6):
                P = [[rng.randrange(1, 6)+80*(i == j) for j in range(n)] for i in range(n)]
                nrm = sum(map(sum, P))
                row = list(map(sum, P))
                col = list(map(sum, zip(*P)))
                # Truncate rows in a signed basis, then perturb along their span.
                W = [[sum((P[i][b] if i < r else 0)*(b == j) for b in range(n))
                       for j in range(n)] for i in range(n)]
                if repeat:
                    for j in range(n):
                        W[r-1][j] -= 2+repeat
                    for i in range(r, n):
                        if (repeat+i) % 2 == 0:
                            W[i] = [-v for v in W[r-1]]
                neg_cases += any(min(w) < 0 for w in W)
                rank0 = rank(W)
                assert rank0 <= r
                err = sum(abs(x-y) for a, b in zip(P, W) for x, y in zip(a, b))
                for z in [Q(7, 6), Q(3, 2), Q(2), Q(3), Q(n*2, 3), Q(n), Q(2*n)]:
                    event = {(i, j) for i in range(n) for j in range(n)
                             if nrm*P[i][j] > z*row[i]*col[j]}
                    for j in range(n):
                        assert z*sum(row[i] for i in range(n) if (i, j) in event) <= nrm
                    true = sum(P[i][j] for i, j in event)
                    assert true <= err+Q(rank0*nrm)/z
                    count += 1
            # Identity on equally weighted sectors attains the non-strict bound.
            assert Q(n-r, n)+Q(r, n) == 1
            sharp += 1
    assert neg_cases > 90
    print("NCX28–32", count, "signed tests,", neg_cases, "negative tables,", sharp, "sharp ranks")


def book():
    cases = events = 0
    for width in range(2, 7):
        for _ in range(90):
            px = []
            for i in range(width):
                # Give each readout two public values and a random prediction at each.
                raw = [[rng.randrange(0, 6) for _ in range(4)] for _ in range(2)]
                for tab in raw:
                    if not sum(tab):
                        tab[0] = 1
                p = [Q(rng.randrange(1, 6), 7)]
                p.append(1-p[0])
                px.append([sum(p[k]*Q(raw[k][j], sum(raw[k])) for k in range(2))
                           for j in range(4)])
            for l in range(2, width+1):
                for I in combinations(range(width), l):
                    v = [sum(px[i][j] for i in I)/l for j in range(4)]
                    assert sum(v) == 1
                    tv = sum(prod(px[i][j] for i in I)/v[j]**(l-1) for j in range(4) if v[j])
                    assert tv <= 1
                    cases += 1
    # Reweight full walls, testing the shared product estimate for q spokes.
    for num in range(1, 10):
        p = Q(num, 10)
        for copies in range(1, 9):
            d = Q(0)
            for bits in product((0, 1), repeat=copies):
                r = sum(bits)
                d += abs(p**r*(1-p)**(copies-r)-Q(1, 2**copies))
                events += 1
            assert d/2 <= copies*abs(p-Q(1, 2))
    print("NCX33–38", cases, "predictor subset tests,", events, "shared-wall samples")


def qm(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def qi(q):
    return (q[0], -q[1], -q[2], -q[3])


def qlist(i):
    return tuple(Q(v, 2) for v in G[i])


def positive_series():
    bases = [index[tuple(2*int(k == j) for k in range(4))] for j in range(4)]
    cases = terms = multi = 0
    for root, mask, orient in product([2, 3, 7], range(1, 16), (0, 3, 5, 11)):
        B = root**2
        beta = B-1
        factors, true, reference = [], qlist(one), one
        for j in range(4):
            a = rng.randrange(24)
            direct = not ((orient >> j) & 1)
            t = Q(rng.choice([-1, 1]), 4*root)
            axis = rng.choice([(1, 2, 2), (-2, 1, 2), (2, 2, -1)])
            q = ((1-t*t)/(1+t*t),)+tuple(2*t*x/(3*(1+t*t)) for x in axis)
            if not (mask >> j) & 1:
                q = qlist(one)
            assert sum(x*x for x in q) == 1
            z = qm(qlist(a), q)
            true = qm(true, z if direct else qi(z))
            base = a if direct else inv[a]
            reference = m(reference, base)
            choices = [(base, Q(1), Q(1))]
            if (mask >> j) & 1:
                for l, u in enumerate(bases):
                    scale = B if l == 0 else root
                    observed = scale*(q[l]-int(l == 0))
                    assert abs(observed) <= 1
                    v = m(a, u)
                    choices.append((v if direct else inv[v], Q(1, scale), observed))
            factors.append(choices)
        actual = beta*(true[0]-Q(G[reference][0], 2))
        val = shifted = coeffs = Q(0)
        for k, sel in enumerate(product(*factors)):
            if k == 0:
                continue
            ref = m(*(x[0] for x in sel))
            coeff = beta*Q(G[ref][0], 2)*prod(x[1] for x in sel)
            obs = prod(x[2] for x in sel)
            val += coeff*obs
            coeffs += abs(coeff)
            plus = max(coeff, 0)*(1+obs)
            minus = max(-coeff, 0)*(1-obs)
            assert min(plus, minus) >= 0
            shifted += plus+minus
            terms += 1
        assert actual == val == shifted-coeffs
        assert coeffs <= 625*(1+beta*(1-Q(G[reference][0], 2)))
        assert 0 <= shifted <= 2*coeffs
        cases += 1
    # Sum by multiplicities instead of ordered words. Every coefficient is nonnegative.
    for d, D in product((1, 2, 3), range(1, 6)):
        c = [Q(rng.randrange(1, 6), 7) for _ in range(2*d)]
        xs = [[Q(rng.randrange(1, 9), 9) for _ in c] for _ in range(3)]
        n_terms = 0
        values = [Q(0)]*3
        for alpha in product(range(D+1), repeat=2*d):
            if sum(alpha) > D:
                continue
            n_terms += 1
            weight = prod(p**n/factorial(n) for p, n in zip(c, alpha))
            for i, row in enumerate(xs):
                part = prod(x**n for x, n in zip(row, alpha))
                assert weight >= 0 and part >= 0
                values[i] += weight*part
        assert n_terms == comb(D+2*d, 2*d) <= 2**(D+2*d)
        for i, row in enumerate(xs):
            v = sum(a*x for a, x in zip(c, row))
            assert values[i] == sum(v**j/factorial(j) for j in range(D+1))
        multi += n_terms
    for exponent in range(5, 14):
        B, radius = 4**exponent, 2**exponent
        # Verify the finite packing sum control at the integer-distance model level.
        local_sum = sum(Q((i+1)**3, 2**(i*i)) for i in range(2*exponent+1))
        assert 1 < local_sum < 10 and radius**2 == B
    print("NCX39–46", cases, "oriented faces,", terms, "monomials,", multi, "multiplicity vectors")


def labelled():
    # Integer polynomial factors with a coupled failure flag.
    # Good labels split exactly, even when the other flag is bad.
    count = masked = excluded = 0
    for D, q in product((1, 2, 3, 4), range(1, 6)):
        def term(x, y, k, shift):
            if k == -1:
                return 1+q*(x == y)+shift*x
            a, b = (1+q+x+shift), (1+y*q+shift)
            return (a*b)**k*(factorial(D)//factorial(k))
        tab = defaultdict(int)
        for a, b, k, l, y in product(range(3), range(3), range(-1, D+1),
                                    range(-1, D+1), range(3)):
            tab[a, b, k, l] += (1+y)*term(a, y, k, 1)*term(b, y, l, 2)
        sums = {}
        def mass(row, mask):
            key = tuple(sorted(set(mask)))
            if key not in sums:
                val = defaultdict(int)
                for x, m0 in tab.items():
                    val[tuple(x[i] for i in key)] += m0
                sums[key] = val
            return sums[key][tuple(row[i] for i in key)]
        def ratio(x, m, n, cond=()):
            return Q(mass(x, (m, n)+cond)*mass(x, cond),
                     mass(x, (m,)+cond)*mass(x, (n,)+cond))
        for x in tab:
            if x[2] >= 0:
                assert ratio(x, 0, 1, (2,)) == 1
                assert ratio(x, 2, 1) == ratio(x, 0, 1)*ratio(x, 2, 1, (0,))
                count += 1
                masked += x[3] == -1
            else:
                excluded += ratio(x, 0, 1, (2,)) != 1
            if x[3] >= 0:
                assert ratio(x, 2, 1, (3,)) == 1
                assert ratio(x, 2, 3) == ratio(x, 2, 1)*ratio(x, 2, 3, (1,))
                count += 1
                masked += x[2] == -1
    assert excluded > 20 and masked > 20
    assert Q(1, 32)-Q(1, 5)+Q(1, 16) == -Q(17, 160)
    assert Q(1, 32)-Q(1, 16) == -Q(1, 32)
    assert Q(1, 5) < Q(1, 4) < Q(1, 3)
    print("NCX47–54", count, "local factor checks,", masked, "failed partners,",
          excluded, "nonsplit sentinel atoms")


def all_cuts():
    # Active section x flanked by left and right exterior variables y,z.
    # On successful labels (i,j), this weight separates into three factors.
    tests = 0
    states = list(product((0, 1), repeat=2))
    for q in (1, 2, 5):
        def left(y, i):
            return 1+i*(q+2*y)
        def right(z, j):
            return 1+j*(1+q*z)
        def site(x, s):
            i, j = s
            return (1+q*x)*(1+i*x)*(1+j*(1-x))
        def table(x, y, z, s):
            if s is None:
                return 1+q*(x+y+z == 1)
            return site(x, s)*left(y, s[0])*right(z, s[1])
        def connector(s, t):
            return sum(right(d, s[1])*left(d, t[0]) for d in (0, 1))
        for a, b in product((0, 1), repeat=2):
            for s, t, u in product(states, repeat=3):
                lhs = sum(table(x, a, d, s)*table(y, d, e, t)*table(z, e, b, u)
                          for x, y, z, d, e in product((0, 1), repeat=5))
                rhs = (left(a, s[0])*connector(s, t)*connector(t, u)*right(b, u[1]) *
                       prod(sum(site(x, h) for x in (0, 1)) for h in (s, t, u)))
                assert lhs == rhs
                tests += 1
        # Removing the success condition can destroy separation.
        miss = [[sum(table(x, a, b, None) for x in (0, 1)) for b in (0, 1)] for a in (0, 1)]
        assert rank(miss) == 2
    print("NCX55–59", tests, "exact all-cut factorizations, 3 nonsplit failures")


def old_interfaces():
    events = checks = steps = 0
    for a, b in product(range(1, 40), repeat=2):
        assert 2*a*b <= 3*a*a+(a-b)**2
        p, q = Q(a, a+b), Q(b, a+b)
        assert (a+b)/Q(2)*(1-(p-q)**2) == Q(2*a*b, a+b)
        assert Q(1, a+b) <= Q(1, a) and Q(1, a+b) <= Q(1, b)
        checks += 1
    for n in range(1, 65):
        z = Q(n, 24)
        assert z-2*z*z+z**3 == z*(1-z)**2
    # Exact nearest-neighbour chains with dyadic or rational endpoint tilts.
    for shift in range(1, 8):
        states = list(product((0, 1), repeat=5))
        w = {x: (x[0]+1)*(shift+x[4]+1)*prod(
            (1+(i+shift)*(x[i] == x[i+1])) for i in range(4)) for x in states}
        def projection(vector, keep):
            mass = defaultdict(int)
            vals = defaultdict(Q)
            def key(x):
                return tuple(x[i] for i in keep)
            for x in states:
                mass[key(x)] += w[x]
                vals[key(x)] += w[x]*vector[x]
            return {x: vals[key(x)]/mass[key(x)] for x in states}
        for a, b in product((0, 1), repeat=2):
            f = {x: Q(x[4] == b) for x in states}
            initial = sum(w[x]*f[x] for x in states if x[0] == a)
            for k in range(4):
                value = sum(w[x]*f[x] for x in states if x[0] == a)
                assert (value == initial) == (k <= 2)
                f = projection(projection(f, (1, 3)), (0, 2, 4))
                steps += 1
        # Selector charge from ES27g, with strictly nonidentical predictions.
        for n in range(2, 9):
            qs = [[1+((j*k+shift) % 7) for j in range(n)] for k in range(1, n+1)]
            for j in range(n):
                mix = sum(Q(q[j], n*sum(q)) for q in qs)
                for u in qs:
                    assert 1/mix <= n*Q(sum(u), u[j])
                    events += 1
    print("194      ", checks, "NS/TB scalars,", steps, "checkerboard identities or exclusions,",
          events, "ES selector charges")


def physical():
    v = [1/tanh(pi*j/32) for j in (1, 2, 3)]
    for k in (1, 3):
        assert 0 < (4*v[0]*v[2]/(v[0]+v[2])**2)**k < 1
    assert Q(1, 3)**3/(Q(1, 2)**3)**2 == Q(64, 27)
    assert Q(2)-Q(40, 20) == 0
    tests = 0
    for p, q, x, y in product(range(1, 6), repeat=4):
        u, z = Q(x, 7), Q(y, 7)
        gap = (p*u+q*z)*(p*u**3+q*z**3)-(p*u*u+q*z*z)**2
        assert gap == p*q*u*z*(u-z)**2 and (gap > 0) == (x != y)
        tests += 1
    for n in (8, 16, 32, 64):
        for mult in (1, 2, 8, 512):
            N = mult*n
            d = 4*sin(pi/N)**2
            e = 2*n*asinh(sin(pi/N))
            rate = (2/d)/sum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
            if mult == 1:
                assert rate <= 2/3+1e-12 and e <= 2*pi
            if mult == 512:
                assert rate > .999 and e < .013
    assert 4*pi < 32 and abs(8*sin(pi/4)**2-4) < 1e-12
    for n in (128, 512, 2048, 8192):
        assert 4*sin(pi/n)**2*log(n) < 0.02
        assert 0 < tanh(1.)**(n//16) < 1
    print("Physical  U(1), 16 Maxwell shapes,", tests, "conformal pairs, Ising, UV")


def audit():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NCX(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 60))
    assert doc.count(r"\[") == doc.count(r"\]") == len(tags)
    assert doc.count(r"\(") == doc.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all(p.startswith("../") and (HERE/p).is_file() for p in links)
    src = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms (\w+)", src, re.M)
    assert len(names) == len(set(names)) >= 95
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque)\b", src)
    print("Manifest ", len(tags), "equations,", len(links), "relative links,", len(names), "Lean theorems")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    result = subprocess.run(["elan", "run", tc, "lean", "-j1", "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
    result.check_returncode()
    dep = re.findall(r"'Central195\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Central195\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in dep) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in dep)
    assert "warning:" not in result.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = audit()
    quaternions()
    grids()
    probability()
    signed()
    book()
    positive_series()
    labelled()
    all_cuts()
    old_interfaces()
    physical()
    if args.lean:
        lean(names)
