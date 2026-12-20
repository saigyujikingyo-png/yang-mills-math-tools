#!/usr/bin/env python3
"""NFD. Deterministic finite checks using only the standard library and a local Lean cache."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import asinh, cos, exp, log, pi, prod, sin, sqrt, tanh
from pathlib import Path
import argparse
import os
import re
import subprocess

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
HERE = Path(__file__).resolve().parent
ZERO = Q(0)


def matrix(n, fun):
    return [[fun(i, j) for j in range(n)] for i in range(n)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def transpose(a):
    return list(zip(*a, strict=True))


def multiply(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b, strict=True))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def pairtrace(a, b, c):
    return inner(a, multiply(b, c))


def rank(a):
    mat = [list(map(Q, row)) for row in a]
    r = 0
    for j in range(len(mat[0])):
        i = next((i for i in range(r, len(mat)) if mat[i][j]), None)
        if i is None:
            continue
        mat[i], mat[r] = mat[r], mat[i]
        for i in range(r+1, len(mat)):
            if mat[i][j]:
                f = mat[i][j]/mat[r][j]
                mat[i] = [x-f*y for x, y in zip(mat[i], mat[r], strict=True)]
        r += 1
    return r


def labels(n):
    """All 2-by-2 decompositions up to coinciding swaps, plus identity and full swap."""
    assert n == 4
    splits = [((0, 1, 2, 3),), ((0,), (1,), (2,), (3,))]
    splits.extend((p[:2], p[2:]) for p in permutations(range(n)))
    maps = {}
    for split in splits:
        inverse = {v: (j, r) for j, row in enumerate(split) for r, v in enumerate(row)}
        def exchange(u, v):
            i, r = inverse[u]
            j, t = inverse[v]
            return n*split[i][t] + split[j][r]
        f = tuple(exchange(*divmod(i, n)) for i in range(n*n))
        assert all(f[f[i]] == i for i in range(n*n))
        maps[f] = split
    return maps


def fold():
    """Positive arms, before and after normalization. All amplitudes are integers."""
    n = 4
    W = range(3)
    cells, complete, folds, noncommuting, strict_cs = 0, 0, 0, 0, 0
    maps = labels(n)
    for seed in range(3):
        # Symmetric positive definite m_z with integer square entries.
        x = [matrix(n, lambda i, j: (11+z+i+seed if i == j else
                                    1+((i+j+z+seed)*(1+i*j)+2*z) % 4)) for z in W]
        m = [matrix(n, lambda i, j: x[z][i][j]**2) for z in W]
        for bank in m:
            assert all(2*row[i] > sum(row) for i, row in enumerate(bank))
        pairs = list(product(range(n), repeat=2))
        u = [matrix(n*n, lambda i, j:
                    x[z][i//n][j//n]*x[z][i % n][j % n]) for z in W]
        G = matrix(n*n, lambda i, j: sum(a[i][j]**2 for a in u))
        assert G == [list(row) for row in transpose(G)]
        Z = pairtrace(G, G, G)
        samples = []
        for left, right, out in product(W, repeat=3):
            # Unnormalized amplitude of one copy after all interior coordinates have gone.
            amp = [[x[left][v][a]*x[right][v][b]*x[out][a][b]
                    for v in range(n)] for a, b in pairs]
            weight = sum(dot(row, row) for row in amp)
            samples.append((weight, amp))
        assert sum(w*w for w, _ in samples) == Z
        for f, split in maps.items():
            S = matrix(n*n, lambda i, j: Q(G[i][j]+G[f[i]][j], 2))
            O = matrix(n*n, lambda i, j: Q(G[i][j]-G[f[i]][j], 2))
            H = matrix(n*n, lambda i, j: sum(a[i][j]*a[f[i]][j] for a in u))
            L = matrix(n*n, lambda i, j: S[i][j]-H[i][j])
            noncommuting += any(G[f[i]][j] != G[i][f[j]]
                                for i, j in product(range(n*n), repeat=2))
            for i, j in product(range(n*n), repeat=2):
                assert H[f[i]][j] == H[i][j] and L[f[i]][j] == L[i][j]
                assert 2*L[i][j] == sum((a[i][j]-a[f[i]][j])**2 for a in u)
                assert 0 <= H[i][j] <= S[i][j]
                assert O[i][j]**2 <= L[i][j]*(S[i][j]+H[i][j])
                strict_cs += H[i][j]**2 < G[i][j]*G[f[i]][j]
                cells += 1
            b = inner(L, S)
            assert b == inner(L, G) and b >= inner(L, L)
            assert inner(O, O) <= 2*b
            # Equivalent sums on the original two-copy endpoint table and the folded trace.
            numerator = 0
            for w, amp in samples:
                fb = [[sum(dot([a[t[r]] for t in split], [a[t[s]] for t in split])
                           for a in amp) for s in range(len(split[0]))]
                      for r in range(len(split[0]))]
                cross = inner(fb, fb)
                assert 0 <= cross <= w*w
                # Independently swap the two residual coordinates before summing.
                assert cross == sum(
                    sum(row[i]*row[f[i*n+j]//n] for row in amp) *
                    sum(row[j]*row[f[i*n+j] % n] for row in amp) for i, j in pairs)
                numerator += cross
                complete += 1
            assert numerator == pairtrace(H, H, G)
            D = Z-numerator
            odd = pairtrace(O, O, G)
            amount = pairtrace(L, S, G)
            assert amount == pairtrace(L, G, G)
            assert amount <= D-odd <= 2*amount
            assert D-odd == pairtrace(S, S, G)-pairtrace(H, H, G)
            assert D >= 0 and odd >= 0
            if len(split) == n:
                assert D == b == 0
            folds += 1
    assert noncommuting and strict_cs
    print("Fold     ", folds, "splittings,", complete, "wall squares,", cells, "entries,",
          noncommuting, "noncommuting,", strict_cs, "strict root losses")


def character(i, j):
    return (-1)**((i & j).bit_count())


def walsh(w):
    return [sum(x*character(j, i) for i, x in enumerate(w)) for j in range(len(w))]


def normalized(w):
    return [Q(x, sum(w)) for x in w]


def convolution(a, b):
    return [sum(x*b[i ^ j] for i, x in enumerate(a)) for j in range(len(a))]


def gram_checks():
    # A and B have the uniform law, B->A a positive convolution on F_2^k.
    # The SVD is diagonal in the Walsh basis. V has two labels and n residual values.
    total = entries = high = strict = 0
    for n in (4, 8):
        labels0 = range(2)
        sample = range(n)
        for seed in range(1, 7):
            a = [matrix(n, lambda i, j: (1+(i+seed+j*l+j) % 3
                          + (1+(i+l) % 3)*seed*(i == j))) for l in labels0]
            norms = [sum(dot(b[i], b[i]) for b in a) for i in sample]
            k = matrix(n, lambda i, r: Q(sum(b[i][r]**2 for b in a), norms[i]))
            m = [sum(row)/n for row in transpose(k)]
            assert sum(m) == 1
            F = [[Q(sum(b[i][r]*b[i][s] for b in a), norms[i])
                  for r, s in product(sample, repeat=2)] for i in sample]
            w = normalized([1+(seed*i+3) % 5+seed**3*(i == 0) for i in sample])
            lam = sorted([x*x for x in walsh(w)], reverse=True)
            T = convolution(w, w)
            assert sum(lam) == n*T[0]
            def averaged_square(v):
                return sum(dot([sum(w[i ^ j]*v[i][r] for i in sample)
                                for r in range(n*n)],
                               [sum(w[i ^ j]*v[i][r] for i in sample)
                                for r in range(n*n)]) for j in sample)/n
            full = averaged_square(F)
            assert 0 <= full <= 1
            for N in range(1, n+1):
                keep = [[k[i][r] >= N*m[r] for r in sample] for i in sample]
                miss = sum((k[i][r] for i in sample for r in sample if not keep[i][r]), ZERO)/n
                high += 0 < miss < 1
                cut = [[f*int(keep[i][r//n] and keep[i][r % n])
                        for r, f in enumerate(F[i])] for i in sample]
                assert 0 <= (inner(F, F)-inner(cut, cut))/n <= 2*miss
                K = matrix(n, lambda i, j: dot(cut[i], cut[j]))
                for i in sample:
                    assert sum(K[i])/n <= Q(1, N)
                    for j in sample:
                        lim = sum((k[j][r] for r in sample if keep[i][r]), ZERO)
                        assert 0 <= K[i][j] <= lim
                        entries += 1
                q = sum(T[i ^ j]*K[i][j] for i in sample for j in sample)/n
                assert q == averaged_square(cut)
                gamma = sum(lam[:N])/N
                assert q <= gamma <= 1
                assert 1-q <= 2*(1-full)+6*miss
                assert q <= full
                strict += q < gamma and 0 < miss < 1
                for l in sample:
                    proj = sum(character(l, i)*character(l, j)*K[i][j]
                               for i in sample for j in sample)/(n*n)
                    assert 0 <= proj <= Q(1, N)
                total += 1
    assert high and strict
    print("Gram     ", total, "thresholds,", entries, "Schur entries,", high,
          "partial trims,", strict, "strict partial bounds")


def paths():
    """Test real spectra on chains without a randomly chosen table."""
    n = 8
    ix = range(n)
    count = sub = win = signed = negatives = 0
    for seed in range(1, 14):
        m = 5
        increments = [normalized([1+(seed*j+i+j*j) % 4 +
                      (4+seed)**3*(j == (seed+i) % n) for j in ix]) for i in range(m)]
        initial = [Q(i == 0) for i in ix]
        kernels = {}
        for l in range(m):
            w = initial
            for j in range(l+1, m+1):
                w = convolution(w, increments[j-1])
                kernels[l, j] = (w, walsh(w))
        whole = kernels[0, m][1]
        assert whole == [prod(walsh(v)[a] for v in increments) for a in ix]
        lam = [x*x for x in whole]
        order = sorted(ix, key=lambda a: lam[a], reverse=True)
        for N in range(1, n+1):
            top = order[:N]
            gamma = sum(lam[a] for a in top)/N
            eta = 1-gamma
            for (l, j), (w, ev) in kernels.items():
                assert gamma <= sum(sorted([x*x for x in ev], reverse=True)[:N])/N
                sub += 1
                # Signed truncated Walsh tables, with a second deliberately signed variant.
                for r in (0, 1, 3, 5, 7):
                    coefficients = ev.copy()
                    for k in range(r, n):
                        coefficients[k] = ZERO
                    for factor in (1, -1):
                        approx = [factor*x/n for x in walsh(coefficients)]
                        err = sum(abs(u-v) for u, v in zip(w, approx, strict=True))
                        assert gamma <= Q(r, N)+err
                        negatives += min(approx) < 0
                        signed += 1
            if 0 < eta < Q(1, 4):
                keep = [a for a in top if (1-lam[a])**2 <= eta]
                assert Q(N-len(keep), N)**2 <= eta
                z = {a: Q(1) for a in keep}
                cost, original = ZERO, ZERO
                for j in range(m):
                    ev = kernels[j, j+1][1]
                    cost += sum(sorted(1-x*x for x in ev)[:len(keep)])
                    original += sum(1-ev[a]**2 for a in keep)
                    for a in keep:
                        z[a] *= ev[a]**2
                        assert z[a] >= lam[a]
                assert all(z[a] == lam[a] for a in keep)
                assert cost <= original
                # Multiply by (1-sqrt eta) without taking a floating-point root.
                assert original <= N*eta or (original-N*eta)**2 <= eta*original**2
                win += 1
            count += 1
    assert negatives and win
    print("Chains   ", count, "spectral windows,", sub, "intervals,", win, "stable families,",
          signed, "signed comparisons of which", negatives, "use negative entries")


def partial_rows():
    covered = cases = approximate = 0
    for n, shift in product((3, 4, 5, 6), range(1, 8)):
        rows = [normalized([1+((1+j+shift)*i+j) % 7+(i == j)*shift*shift
                              for i in range(n)]) for j in range(n)]
        weights = normalized([1+((j+2)*shift) % 11 for j in range(n)])
        marginal = [dot(weights, z) for z in transpose(rows)]
        for b in (1, 2):
            for chosen in combinations(range(n), b):
                for scale in (Q(1), Q(3, 2), Q(2), Q(7, 2)):
                    envelope = [scale*max(rows[j][i] for j in chosen) for i in range(n)]
                    hit, value, leakage, cut = ZERO, ZERO, ZERO, ZERO
                    for p, row in zip(weights, rows, strict=True):
                        ok = any(all(x <= scale*y for x, y in zip(row, rows[j], strict=True))
                                 for j in chosen)
                        if ok:
                            hit += p
                            value += p*sum(x*x/m for x, m in zip(row, marginal, strict=True))
                        trim = [min(x, y) for x, y in zip(row, envelope, strict=True)]
                        leakage += p*(1-sum(trim))
                        cut += p*sum(x*x/m for x, m in zip(trim, marginal, strict=True))
                    assert value <= b*scale and cut <= b*scale
                    assert 0 <= leakage <= 1
                    covered += 0 < hit < 1
                    approximate += leakage > 0
                    cases += 1
    assert covered and approximate
    print("Coverage ", cases, "menus,", covered, "partial hits,", approximate, "with leakage")


def compose(p, q):
    return tuple(p[i] for i in q)


def cycle_group(n, reflections=False):
    return [tuple((b+(1-2*t)*i) % n for i in range(n))
            for t in range(2 if reflections else 1) for b in range(n)]


def group_examples():
    total = rows = equalities = varying = inverse_odd = block_ranks = 0
    for name, group in (("C5", cycle_group(5)), ("D4", cycle_group(4, True)),
                        ("D6", cycle_group(6, True)), ("S3", list(permutations(range(3)))),
                        ("S4", list(permutations(range(4))))):
        q = len(group)
        ix = range(q)
        index = {p: i for i, p in enumerate(group)}
        identity = index[tuple(range(len(group[0])))]
        op = matrix(q, lambda i, j: index[compose(group[i], group[j])])
        inv = [row.index(identity) for row in op]
        centralizer = [frozenset(j for j in ix if op[i][j] == op[j][i]) for i in ix]
        center = frozenset(i for i in ix if len(centralizer[i]) == q)
        classes = {frozenset(op[op[i][j]][inv[i]] for i in ix) for j in ix}
        assert sum(map(len, classes)) == q and sum(map(len, centralizer)) == q*len(classes)
        # For fixed local walls a temporal product follows a permutation.
        for u, v in product((0, q-1), repeat=2):
            for R in (1, q//2, q-1):
                candidate = matrix(q, lambda i, j:
                    int(i < R and j == op[op[u][i]][v]) * (-1)**i)
                assert rank(candidate) == R
                assert sum(sum(map(abs, row)) for row in candidate) == R
                block_ranks += 1
        all_inverse = True
        for cl in classes:
            cb = len(centralizer[min(cl)])
            assert all(len(centralizer[v]) == cb for v in cl)
            assert cb*len(cl) == q
            all_inverse &= all(inv[v] in cl for v in cl)
            T = matrix(q, lambda y, t: Q(sum(op[inv[y]][t] in centralizer[g] for g in cl),
                                             cb*len(cl)))
            actual = matrix(q, lambda i, j: ZERO)
            for b1, b2 in product(cl, repeat=2):
                cell = [u for u in ix if op[b1][u] == op[u][b2]]
                assert len(cell) == cb
                for u, v in product(cell, repeat=2):
                    actual[u][v] += Q(q, len(cl)**2*cb**2)
                rows += 1
            assert T == actual and trace(T) == Q(q, cb)
            assert all(sum(row) == 1 for row in T)
            assert T == [list(row) for row in transpose(T)]
            # T is a convex combination of centralizer projections. Its rank need not be its trace.
            r = rank(T)
            varying += r != trace(T)
            assert Q(q, cb) <= r <= Q(q, len(center))
            for subgroup in ({identity}, center):
                z = len(subgroup)
                N = q//z
                K = matrix(q, lambda i, j: int(op[inv[i]][j] in subgroup))
                assert all(sum(row) == z for row in K)
                assert all(T[i] == T[op[i][u]] for i in ix for u in subgroup)
                assert inner(T, K)/q == Q(z, cb) == trace(T)/N
                equalities += 1
            total += 1
        if name.startswith("S"):
            assert all_inverse
        inverse_odd += not all_inverse
    assert varying and inverse_odd
    print("Groups   ", total, "conjugacy classes,", rows, "pairs of completions,",
          equalities, "sharp equalities,", varying, "rank/trace separations,", block_ranks, "local ranks")


def actual_arms():
    """NFD62--65. Keep all endpoint pairs, including signed and auxiliary amplitudes."""
    cases = heavy = strict = controlled = amplitude = nonempty = 0
    for n, seed in product((2, 3), range(7)):
        xy = list(product(range(n), repeat=2))
        k = len(xy)
        # Each z may use its own factors. The first arm is read with exchanged endpoints.
        m = [matrix(n, lambda i, j: (1+(2*i+j+seed+z) % 3
                    +(j == (i+z) % n)*(5+seed))**2) for z in range(2)]
        alpha = [(1+(x+2*seed) % 3)**2 for x in range(k)]
        gamma = [(1+(2*y+seed) % 4)**2 for y in range(k)]
        def join(t, x, y):
            a, b = xy[x]
            c, d = xy[y]
            return t[0][c][a]*t[1][b][d]
        w = matrix(k, lambda x, y: alpha[x]*gamma[y]*join(m, x, y))
        total = sum(map(sum, w))
        px, py = list(map(sum, w)), list(map(sum, transpose(w)))
        for mode, R, scale in product(("signed", "amplitude"), range(1, n), (1, 3, 200)):
            # Real Schmidt factors include nontrivial left and right auxiliary indices.
            aux = range(2) if mode == "amplitude" else range(1)
            def factor(z, i, l, side, tag):
                return ((i+seed+2*side+z+3*l+tag*(i+1)) % 5-2)
            def f(z, i, j, u, v):
                return sum(factor(z, i, l, 0, u)*factor(z, j, l, 1, v)
                           for l in range(R))
            def reading(z, i, j):
                if mode == "signed":
                    return abs(f(z, i, j, 0, 0))
                return sum(f(z, i, j, u, v)**2 for u in aux for v in aux)
            for z in range(2):
                lifted = [[f(z, i, j, u, v) for j, v in product(range(n), aux)]
                          for i, u in product(range(n), aux)]
                assert rank(lifted) <= R
            # Common scale applied after moduli. Rank before reading is unchanged.
            den = 256 if scale == 1 else 1
            val = [matrix(n, lambda i, j: scale*reading(z, i, j)) for z in range(2)]
            cap = [matrix(n, lambda i, j: min(den*m[z][i][j], val[z][i][j]))
                   for z in range(2)]
            q = matrix(k, lambda x, y: alpha[x]*gamma[y]*join(val, x, y))
            obs = matrix(k, lambda x, y: alpha[x]*gamma[y]*join(cap, x, y))
            # Exterior-only column tilt. The high event and p stay unchanged.
            tilt = [1+(j+seed) % 5 for j in range(k)]
            inv = sum(Q(py[j], tilt[j]) for j in range(k))
            tilted = matrix(k, lambda i, j: q[i][j]*tilt[j])
            clipped = matrix(k, lambda i, j: obs[i][j]*tilt[j])
            mass = sum(map(sum, q))
            norm = total*den**2
            if scale == 1:
                assert q == obs
            for N in (2, 3, 4, 8, 16, 24):
                event = matrix(k, lambda i, j: w[i][j]*total >= N*px[i]*py[j])
                for j in range(k):
                    assert N*sum(px[i] for i in range(k) if event[i][j]) <= total
                xi = [Q(dot(mask, row), sum(row)) if sum(row) else ZERO
                      for mask, row in zip(event, q, strict=True)]
                assert N*dot(px, xi) <= R*R*total
                good = inner(obs, event)
                rows = sum(min(px[i]*den**2, xi[i]*sum(q[i])) for i in range(k))
                assert good <= rows
                assert N*rows**2 <= R*R*norm*mass
                ratio = [Q(dot(mask, row), sum(row)) if sum(row) else ZERO
                         for mask, row in zip(event, tilted, strict=True)]
                assert N*dot(px, ratio) <= R*R*total
                kept = inner(clipped, event)
                assert N*kept**2 <= R*R*norm*sum(map(sum, tilted))
                assert good**2 <= kept*inv*den**2
                if q == obs:
                    assert N*good <= R*R*norm
                    controlled += 1
                cases += 1
                amplitude += mode == "amplitude"
                heavy += mass > norm
                strict += 0 < good < rows
                nonempty += any(map(any, event))
    assert all((heavy, strict, controlled, amplitude, nonempty))
    print("Arms     ", cases, "thresholds and tilts,", amplitude, "with auxiliaries,", heavy,
          "overweight,", controlled, "dominated,", strict, "strict row caps")


def circular(*tables):
    u = tables[0]
    for v in tables[1:]:
        u = multiply(u, v)
    return trace(u)


def double_insertion():
    """NFD60, NFD67--69. Direct time sums vs horizontal products, no transpose shortcut."""
    cases = transposed = walls = 0
    for n, seed, scale in product((2, 3), range(4), (1, 3, 150)):
        m = [matrix(n, lambda i, j: (3+(i+j+seed+z) % 4+7*(i == j))**2)
             for z in range(2)]
        val = [matrix(n, lambda i, j: scale*(i+1+z)*(j+2+seed)) for z in range(2)]
        e = [matrix(n, lambda i, j: abs(m[z][i][j]-val[z][i][j])) for z in range(2)]
        neg = [matrix(n, lambda i, j: max(m[z][i][j]-val[z][i][j], 0)) for z in range(2)]
        def pair(x, y):
            return matrix(n*n, lambda i, j:
                sum(x[z][i//n][j//n]*y[z][i % n][j % n] for z in range(2)))
        G, Be, D = pair(m, m), pair(e, e), pair(neg, m)
        assert inner(D, D) <= inner(G, D)
        assert all(0 <= D[i][j] <= G[i][j] for i, j in product(range(n*n), repeat=2))
        z2, b, k2, loss, err, norm, prior, gap = (0,)*8
        for l, u, r, v in product(range(2), repeat=4):
            def time(x, y):
                return circular(x[l], m[u], y[r], m[v])
            q, replacement = time(m, m), time(val, val)
            single, double, clipped = time(e, m), time(e, e), time(neg, m)
            assert 0 <= clipped <= min(single, q)
            assert abs(replacement-q) <= single+time(m, e)+double
            z2 += q*q
            b += single*single
            k2 += double*double
            loss += clipped*q
            err += (replacement-q)**2
            a = (2*l+3*r+u+v+seed) % 5
            norm += a*a
            prior += a*clipped
            gap += a*(replacement-q)
            walls += 1
        # NFD77: one-arm relative insertion against the untouched remainder.
        E2 = [matrix(n, lambda i,j: Q(e[z][i][j]**2, m[z][i][j])) for z in range(2)]
        G3 = multiply(multiply(G, G), G)
        relative = circular(pair(E2, m), G3)
        weighted = majorant = ZERO
        for z in range(2):
            def local_L(i, j):
                return sum(m[z][a][b]*G3[j*n+b][i*n+a]
                           for a, b in product(range(n), repeat=2))
            for i in range(n):
                envelope = max(Q(local_L(i,j),m[z][i][j]) for j in range(n))
                for j in range(n):
                    weighted += Q(local_L(i,j),m[z][i][j])*e[z][i][j]**2
                    majorant += envelope*e[z][i][j]**2
        assert relative == weighted <= majorant
        assert z2 == circular(G, G, G, G)
        assert b == circular(Be, G, G, G)
        assert k2 == circular(Be, G, Be, G)
        transposed += k2 != circular(Be, G, transpose(Be), G)
        assert loss == circular(D, G, G, G)
        assert prior**2 <= norm*min(b, loss) and gap**2 <= norm*err
        assert err <= 4*b+k2 or (err-4*b-k2)**2 <= 16*b*k2
        cases += 1
    assert transposed
    print("Insertion", cases, "circles,", walls, "wall sums,", transposed,
          "wrong-transpose discrepancies")


def weighted_arc():
    """The external labels are evaluated between the two ends of the long gap."""
    cases = bounded = 0
    for n, seed in product((2, 3, 4), range(6)):
        G = matrix(n, lambda i, j: 1+(i+j+seed) % 4+(7+i)*(i == j))
        T = multiply(G, G)
        H = multiply(T, T)
        # One step for the band, one step on both sides, four steps between label walls.
        short = multiply(G, T)
        order = matrix(n, lambda i, j: (2*i+j+seed) % 3)
        weight = [sum(H[i][j]*short[j][i] for i, j in product(range(n), repeat=2)
                      if order[j][i] == a) for a in range(3)]
        assert min(weight) > 0
        kappa = [Q(a+1, weight[a]) for a in range(3)]
        B = matrix(n, lambda i, j: kappa[order[j][i]]*H[i][j])
        A = multiply(multiply(G, B), G)
        assert inner(A, G) == 6
        W = 6
        sig = matrix(n, lambda i, j: A[j][i]*G[i][j]/W)
        tilt = matrix(n, lambda i, j: 1/(1+W*A[j][i]/G[i][j]))
        assert sum(sig[i][j]/tilt[i][j] for i,j in product(range(n),repeat=2)) == 1+inner(A, A)
        for i, j in product(range(n), repeat=2):
            assert W*W*sig[i][j]*tilt[i][j] <= G[i][j]**2
        base = sum(k*k*w for k, w in zip(kappa, weight, strict=True))
        diff = matrix(n, lambda i, j: kappa[order[j][i]]*(H[i][j]-short[j][i]))
        assert inner(B, B)-base == inner(B, diff)
        assert inner(B, diff)**2 <= inner(B, B)*inner(diff, diff)
        for d in (1, 2, 5):
            f = matrix(n, lambda i, j: Q((3*i+2*j+seed) % (d+1), d))
            fg = matrix(n, lambda i, j: f[i][j]*G[i][j])
            joint = sum(G[i][u]*B[u][v]*G[v][j]*fg[j][i]
                        for i, u, v, j in product(range(n), repeat=4))
            assert joint == inner(transpose(A), fg)
            assert joint**2 <= inner(A, A)*inner(G, fg)
            bounded += 1
        cases += 1
    print("Prior arc", cases, "labelled circles,", bounded, "weighted tests")


def spectral_checks():
    # Common spectral subspace after a signed compression. Allow negative roots.
    total = small = 0
    for n in range(2, 12):
        for bias in range(-2, 8):
            for slope in range(-7, 8):
                z = [Q(bias + (slope*k) % 11 - 4, 20) for k in range(n)]
                s, b = sum(z), dot(z, z)
                if not (b > 0 and 2*s >= b):
                    continue
                a = [x for x in z if x >= b/(4*n)]
                assert sum(a) >= b/4 and len(a) >= b/16
                small += min(z) < 0
                total += 1
    assert small
    # Self-absorbing HS error from a fixed test and an approximating operator.
    errors = 0
    for h, k in product(range(1, 26), range(1, 28)):
        b = Q(h, 13)
        e = Q(k, 31)
        x = min(b, e)
        assert x*x <= b*e
        for j in (b+x, max(0, b-x-e)):
            assert b <= 2*j+3*e and j <= 2*b+2*e
            errors += 1
    print("Physical ", total, "signed compressions including", small,
          "with negative roots,", errors, "HS absorptions")


def interface_checks():
    costs = gram_pairs = arm_pairs = 0
    for v, w in product(range(1, 31), repeat=2):
        assert 2*v*w <= 3*v*v+(v-w)**2
        x, y = Q(v, v+w), Q(w, v+w)
        assert (x+y)/2*(1-((x-y)/(x+y))**2) == 2*x*y/(x+y)
        # Characterizing the witness for the calibrated rectangular time gap.
        assert x-2*x*x+x**3 == x*(1-x)**2
        costs += 1
    for v, w, k, l in product(range(1, 7), repeat=4):
        assert Q(v*w, k*l)*Q(k*l, v*w) == 1
        assert Q(v*k*w*l, v*l*w*k) == 1
        # The Bayes cross pressure averages to the reciprocal of the relative density.
        p = [[v, w], [k, l]]
        z = v+w+k+l
        for a, b in product(range(2), repeat=2):
            left = sum(Q(p[i][j], z)*Q(p[a][j]*p[i][b], p[a][b]*p[i][j])
                       for i, j in product(range(2), repeat=2))
            right = Q(sum(p[a])*sum(row[b] for row in p), p[a][b]*z)
            assert left == right
            arm_pairs += 1
        gram_pairs += 1
    assert 1*5 != 2*3 and 2*3 < 1+9
    print("Prior    ", costs, "NS/TB tests,", gram_pairs, "positive tables,", arm_pairs,
          "ESP cross averages")


def physical():
    v = [1/tanh(pi*j/32) for j in (1, 2, 3)]
    values = [(4*v[0]*v[2]/(v[0]+v[2])**2)**r for r in (1, 3)]
    assert 0 < values[1] < values[0] < 1
    assert Q(1, 3)**3/(Q(1, 2)**3)**2 == Q(64, 27)
    maxwell = 0
    for n, scale in product((8, 16, 32, 64, 128), (1, 2, 16, 512)):
        N = scale*n
        d = 4*sin(pi/N)**2
        e = 2*n*asinh(sin(pi/N))
        rate = (2/d)/sum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
        assert 0 < rate <= 1
        if scale == 1:
            assert rate <= 2/3+1e-12 and e <= 2*pi
        if scale == 512:
            assert rate > .999 and e < .013
        maxwell += 1
    assert 4*pi < 32
    assert Q(2)-Q(40, 20) == 0
    conformal = 0
    for p, q, x, y in product(range(1, 6), repeat=4):
        u, z = Q(x, 7), Q(y, 7)
        gap = (p*u+q*z)*(p*u**3+q*z**3)-(p*u*u+q*z*z)**2
        assert gap == p*q*u*z*(u-z)**2 and (gap > 0) == (x != y)
        conformal += 1
    for n in (128, 512, 2048, 8192):
        assert 4*sin(pi/n)**2*log(n) < 0.02
        assert 0 < tanh(1.)**(n//16) < 1
    for t, v, w in product((0., .5, 1., 2.), (0., 1., 2.), (0., 1., 2.)):
        x, y = 2*exp(-v*t), 3*exp(-w*t)
        assert abs((x+y)*(v*v*x+w*w*y)-(v*x+w*y)**2-x*y*(v-w)**2) < 1e-12
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    print("Controls  U(1) %.6f/%.6f," % tuple(values), maxwell, "Maxwell shapes,",
          conformal, "conformal pairs, Ising and UV")


def manifest():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NFD(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 79))
    assert doc.count(r"\[") == doc.count(r"\]") == len(tags)
    assert doc.count(r"\(") == doc.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all(s.startswith(("../", "./")) and (HERE/s).is_file() for s in links)
    src = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms (\w+)", src, re.M)
    assert len(names) == len(set(names)) == 132
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque)\b", src)
    print("Manifest ", len(tags), "equations,", len(links), "links,", len(names), "Lean theorems")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    toolchain = (core/"lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    result = subprocess.run(["elan", "run", toolchain, "lean", "-j1",
                             "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
    result.check_returncode()
    dep = re.findall(r"'Fold196\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Fold196\.(\w+)' does not depend on any axioms", result.stdout))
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
    theorems = manifest()
    fold()
    gram_checks()
    paths()
    partial_rows()
    group_examples()
    actual_arms()
    double_insertion()
    weighted_arc()
    spectral_checks()
    interface_checks()
    physical()
    if args.lean:
        lean(theorems)
