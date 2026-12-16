#!/usr/bin/env python3
"""Deterministic finite checks for B4–B27. Standard library, no files or network."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import atan2, cos, cosh, exp, expm1, fsum, isclose, log, pi, prod, sin, sqrt, tanh


def near(a, b, tol=3e-9):
    assert isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b, a - b)


def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def diag(v):
    return mat(len(v), lambda i, j: v[i] if i == j else 0)


def transpose(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def chain(*aa):
    return reduce(mm, aa)


def add(*aa):
    return mat(len(aa[0]), lambda i, j: sum(a[i][j] for a in aa))


def diff(a, b):
    return mat(len(a), lambda i, j: a[i][j] - b[i][j])


def mul(a, c):
    return [[x * c for x in row] for row in a]


def inner(a, b):
    return sum(x * y for u, v in zip(a, b) for x, y in zip(u, v))


def norm2(a):
    return inner(a, a)


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def spectral(a):
    """Real symmetric Jacobi rotation with direct residual checks."""
    n = len(a)
    b = [row[:] for row in a]
    v = diag([1.0] * n)
    for _ in range(80 * n * n):
        p, q = max(combinations(range(n), 2), key=lambda z: abs(b[z[0]][z[1]]))
        if abs(b[p][q]) < 4e-14:
            break
        t = .5 * atan2(2 * b[p][q], b[p][p] - b[q][q])
        c, s = cos(t), sin(t)
        xx, xy, yy = b[p][p], b[p][q], b[q][q]
        for i in range(n):
            x, y = v[i][p], v[i][q]
            v[i][p], v[i][q] = c*x + s*y, -s*x + c*y
            if i in (p, q):
                continue
            x, y = b[i][p], b[i][q]
            b[p][i] = b[i][p] = c*x + s*y
            b[q][i] = b[i][q] = -s*x + c*y
        b[p][p] = c*c*xx + 2*c*s*xy + s*s*yy
        b[q][q] = s*s*xx - 2*c*s*xy + c*c*yy
        b[p][q] = b[q][p] = 0.
    lam = [b[i][i] for i in range(n)]
    assert norm2(diff(a, chain(v, diag(lam), transpose(v)))) < 1e-19
    assert norm2(diff(mm(transpose(v), v), diag([1.]*n))) < 1e-21
    return lam, v


def functional(sp, f):
    lam, v = sp
    return chain(v, diag([f(x) for x in lam]), transpose(v))


def masks(u, h, labels):
    return {k: mat(len(u), lambda i, j: u[i][j] if h[i][j] == k else 0)
            for k in labels}


def exact_posterior():
    # Positive, symmetric, strictly diagonally dominant. One circle = 8 steps.
    t = [[10, 1, 2], [1, 7, 3], [2, 3, 12]]
    u, c = mm(t, t), chain(t, t, t)
    v = chain(u, u, u)
    x = inner(u, v)
    pairs = list(product(range(3), repeat=2))
    cells = list(combinations_with_replacement(range(3), 2))
    total = changed = 0
    # Thresholds here test B6's second bound only. Spectral gaps are tested below.
    for assignment in product(range(3), repeat=len(cells)):
        h = mat(3, lambda i, j: 0)
        for k, (i, j) in zip(assignment, cells):
            h[i][j] = h[j][i] = k
        hh, ht = masks(u, h, range(3)), masks(t, h, range(3))
        post = [chain(u, hh[k], u) for k in range(3)]
        assert add(*post) == v
        moved = err = agree_short = agree = 0
        for i, j in pairs:
            y = [0] * 3
            for z, w in pairs:
                y[h[z][w]] += u[j][z]*u[z][w]*u[w][i]
                if h[i][j] == h[z][w]:
                    agree_short += t[i][j]*c[j][z]*u[z][w]*u[w][i]
                    agree += u[i][j]*u[j][z]*u[z][w]*u[w][i]
            assert y == [p[i][j] for p in post]
            old = h[i][j]
            new = next((k for k in (1, 2) if 10*y[k] > (7+k)*v[i][j]), 0)
            if old != new:
                moved += u[i][j]*v[i][j]
                assert 10*y[old] <= 9*v[i][j]
            err += u[i][j]*(v[i][j]-y[old])
        assert err == x - agree and moved <= 10*err
        # B13 without any floating arithmetic.
        term1 = inner(t, u) - inner(u, u)
        term2 = sum(inner(diff(ht[k], hh[k]), diff(chain(c, hh[k], u), hh[k]))
                    for k in range(3))
        term3 = tr(mm(diff(c, u), add(*(chain(w, u, w) for w in hh.values()))))
        assert agree_short - agree == term1 + term2 + term3
        total += 1
        changed += moved > 0
    assert total == 729 and changed > 0
    print(f"B4/B6/B13 exact partitions {total}, reset changed {changed}")


def posterior_reset(u, h):
    n = len(u)
    v = chain(u, u, u)
    keys = sorted(set(sum(h, [])))
    hh = masks(u, h, keys)
    jj = {k: chain(u, hh[k], u) for k in keys}
    assert norm2(diff(add(*jj.values()), v)) < 1e-20
    q, gaps = {}, []
    err, rhs = 0., norm2(diff(v, u))
    for k in keys:
        if not k:
            continue
        eig, _ = spectral(jj[k])
        assert norm2(hh[k]) <= 1.3**2 + 1e-9
        cand = [.80 + .01*t for t in range(11)]
        q[k] = max(cand, key=lambda t: min(abs(t-e) for e in eig))
        gaps.append(min(abs(q[k]-e) for e in eig))
        err += sum(((u[i][j]-v[i][j])*jj[k][i][j]/v[i][j])**2
                   for i, j in product(range(n), repeat=2))
    assert err <= rhs + 1e-10
    assert not gaps or min(gaps) > 1e-4
    new = mat(n, lambda i, j: next((k for k in q if jj[k][i][j] > q[k]*v[i][j]), 0))
    assert new == transpose(new)
    changed = sum(u[i][j]*v[i][j] for i, j in product(range(n), repeat=2)
                  if new[i][j] != h[i][j])
    opp = inner(u, v) - sum(inner(hh[k], jj[k]) for k in keys)
    assert changed <= 10*opp + 1e-8
    return new, changed, min(gaps, default=1.)


def r20(m, d):
    edges = list(combinations(range(m), 2))
    n = m + len(edges)
    g = diag([-1.]*m + [-d]*len(edges))
    for i, (v, w) in enumerate(edges, m):
        for j in (v, w):
            g[j][i] = g[i][j] = sqrt(d/(m-1))
    return g


def calibrated(g):
    lam, vec = spectral(g)
    f1, f2 = [fsum(exp(t*l) for l in lam) for t in (1, 2)]
    shift = log(f1/f2)
    sp = ([x + shift for x in lam], vec)
    u = functional(sp, lambda z: exp(z/4))
    p = functional(sp, lambda z: int(z >= -1))
    la = functional(sp, lambda z: z if z >= -1 else 0.)
    assert min(map(min, u)) > 0
    near(tr(chain(u, u, u, u)), f1*f1/f2)
    return u, p, la


def fractional_groups(rproj):
    # A deterministic equal-trace split. Order by nearest positive row overlaps.
    n = len(rproj)
    rank = round(tr(rproj))
    near(rank, tr(rproj))
    mass = [max(0., rproj[j][j]) for j in range(n)]
    rows = [[0.]*n for _ in range(rank)]
    for row in rows:
        i = max(range(n), key=mass.__getitem__)
        left = 1.
        order = sorted(range(n), key=lambda j: -rproj[i][j]/sqrt(max(rproj[j][j], 1e-20)))
        for j in order:
            take = min(left, mass[j])
            mass[j] -= take
            if take:
                row[j] += take / rproj[j][j]
            left -= take
            if left < 1e-11:
                break
        near(left, 0.)
        near(tr(chain(rproj, diag(row), rproj)), 1.)
    if rows:
        for j in range(n):
            rows[0][j] += max(0., 1.-sum(row[j] for row in rows))
            near(sum(row[j] for row in rows), 1.)
    return rows


def iteration():
    stats = Counter()
    smallest = 1.
    models = [r20(m,d) for m,d in product((3,4,5,6),(2.,6.,15.,35.,80.,160.))]
    for n in (5,7,9):
        for radius in (.09, .23, .41):
            models.append(mat(n, lambda i,j: radius*(2*i/(n-1)-1) if i==j else .2/n))
    for g in models:
        u, p, _ = calibrated(g)
        n = len(u)
        h = mat(n, lambda i, j: 0)
        v = chain(u, u, u)
        for step in range(4):
            old = [row[:] for row in h]
            h0 = masks(u, h, [0])[0]
            rp = functional(spectral(chain(p, h0, p)), lambda z: int(z > .5))
            if tr(rp) < .5:
                break
            groups = fractional_groups(rp)
            stats['rounds'] += 1
            if step:
                stats['extra'] += 1
            hh0 = mm(h0, h0)
            y, ee, qq = [], [], []
            for row in groups:
                ki = chain(h0, diag(row), h0)
                ji = chain(rp, diag(row), rp)
                zi = mat(n, lambda i, j: ki[i][j]/hh0[i][j] if hh0[i][j] > 1e-16 else 0.)
                gi = mat(n, lambda i, j: h0[i][j]*zi[i][j])
                ee.append(sqrt(norm2(diff(gi, ji))))
                ev, _ = spectral(ji)
                q = max((.8, .9), key=lambda b: min(abs(e-b) for e in ev))
                assert min(abs(e-q) for e in ev) >= .05-1e-9
                qq.append(q)
                y.append(zi)
            top = max(map(max, h))
            for i, j in combinations_with_replacement(range(n), 2):
                if h[i][j] or hh0[i][j] < 1e-16:
                    continue
                near(sum(z[i][j] for z in y), 1.)
                best = max(range(len(y)), key=lambda k: y[k][i][j])
                # W9 threshold nearest the larger spectral gap.
                if y[best][i][j] > qq[best]:
                    h[i][j] = h[j][i] = top + 1 + best
            pre = masks(u, h, set(sum(h, [])))
            for k, w in pre.items():
                if k > top:
                    assert sqrt(norm2(w)) <= 1.25*(1+ee[k-top-1]) + 1e-8
            h = mat(n, lambda i, j: h[i][j] if norm2(pre[h[i][j]]) <= 1.3**2 else 0)
            h, moved, gap = posterior_reset(u, h)
            smallest = min(smallest, gap)
            stats['changes'] += moved > 1e-9
            retain = set()
            for k, w in masks(u, h, set(sum(h, []))).items():
                if not k:
                    continue
                rank = sum(e > .5 for e in spectral(w)[0])
                if rank == 1 and abs(sqrt(norm2(w))-1) <= .1 and abs(sqrt(inner(w, v))-1) <= .1:
                    retain.add(k)
            h = mat(n, lambda i, j: h[i][j] if h[i][j] in retain else 0)
            stats['retained'] += len(retain)
            if old == h:
                break
        stats['cases'] += 1
    assert stats['retained'] and stats['extra'] and stats['changes'], stats
    print("B5–B10 finite iterations", dict(stats), f"min chosen gap {smallest:.6f}")


def cycle_hellinger():
    total, paths, max_ratio = 0, 0, 0.
    for n, count, trial in product((2, 3, 4), (4, 5, 6), range(8)):
        f = [(i+1 if (trial+i)%4 else 0) for i in range(n)]
        f = [v / sqrt(sum(w*w for w in f)) for v in f]
        p = mat(n, lambda i, j: f[i]*f[j])
        hh, gg = [], []
        sqerr = linear = 0.
        for k in range(count):
            scale = 10.**(-1-trial%5)
            h = mat(n, lambda i,j:
                    max(0., p[i][j] + scale*(((i+j+1)*(k+1)+i*j+trial)%7 - 3)))
            g = mat(n, lambda i,j: sqrt(h[i][j]*p[i][j]))
            hh.append(h)
            gg.append(g)
            sqerr += norm2(diff(h, p))
            linear += inner(diff(diff(h, p), mul(diff(g, p), 2)), p)
        direct = 0.
        for path in product(range(n), repeat=count):
            a = prod(hh[k][path[k]][path[(k+1)%count]] for k in range(count))
            b = prod(f[i] for i in path)
            direct += (sqrt(a)-b)**2
            paths += 1
        near(direct, tr(chain(*hh)) + 1 - 2*tr(chain(*gg)))
        assert -1e-10 <= linear <= sqerr+1e-10
        # Each difference has HS norm <= sqrt(sqerr). Others have norm <= 1+sqrt(sqerr).
        assert direct <= sqerr*(1 + 3*(2**count)*(1 + sqrt(sqerr))**count) + 1e-12
        max_ratio = max(max_ratio, direct/max(sqerr, 1e-20))
        total += 1
    print(f"B18 cycles {total}, paths {paths}, max ratio {max_ratio:.9f}")


def bridge_mixture():
    # Four alternating 1-step visible/hidden blocks of a symmetric 8-step circle.
    t = [[11, 3, 1], [3, 8, 2], [1, 2, 12]]
    pairs = list(product(range(3), repeat=2))
    hidden = defaultdict(Counter)
    for path in product(range(3), repeat=8):
        wt = prod(t[path[j-1]][path[j]] for j in range(8))
        hidden[(path[2:4], path[6:8])][(path[0:2], path[4:6])] += wt
    total = sum(sum(row.values()) for row in hidden.values())
    assert total == tr(chain(*([t]*8)))
    for row in hidden.values():
        m = sum(row.values())
        y1, y2 = Counter(), Counter()
        for (i, j), w in row.items():
            y1[i] += w
            y2[j] += w
        assert all(row[i,j]*m == y1[i]*y2[j] for i,j in product(pairs, repeat=2))
    max_ratio = 0.
    for trial in range(8):
        def label(ij):
            i, j = ij
            return (i+j+trial*i*j + (trial//3)*int(i == j))%3

        masses, all2, actual = Counter(), defaultdict(Counter), Counter()
        transfer_cost = 0
        marginal = [defaultdict(Counter), defaultdict(Counter)]
        for z, row in hidden.items():
            k = label(z[0])
            masses[k] += sum(row.values())
            for (a,b), val in row.items():
                actual[a,b] += val
                all2[k][a,b] += val
                marginal[0][k][a] += val
                marginal[1][k][b] += val
                transfer_cost += val*((k != label(a)) + (k != label(b)))
        assert len(masses) > 1
        distance = 0.
        remainder = [Counter() for _ in range(3)]
        for z, row in hidden.items():
            k, m = label(z[0]), sum(row.values())
            for i in (0,1):
                cc = Counter()
                for (a,b), val in row.items():
                    cc[(a,b)[i]] += val
                for x in pairs:
                    q = Fraction(marginal[i][k][x], masses[k])
                    first = cc[x] - m*q
                    remainder[k][i,x] += first
                    distance += m/total * (sqrt(cc[x]/m) - sqrt(q))**2
        assert all(all(x == 0 for x in row.values()) for row in remainder)
        l1 = 0.
        for k in masses:
            for a,b in product(pairs, repeat=2):
                centre = Fraction(marginal[0][k][a]*marginal[1][k][b], masses[k])
                l1 += abs(float(all2[k][a,b]-centre))/total
        assert .5*l1 <= 2*distance + 1e-12
        max_ratio = max(max_ratio, .5*l1 / distance)
        p = Counter()
        obs = defaultdict(Counter)
        for (a,b), val in actual.items():
            p[label(a)] += val
            obs[label(a)][a] += val
        mixture = {(a,b): sum(Fraction(obs[k][a]*obs[k][b], p[k]) for k in p)
                   for a,b in product(pairs, repeat=2)}
        assert sum(mixture.values()) == total
        tv = sum(abs(Fraction(actual[key])-value) for key,value in mixture.items())/(2*total)
        assert float(tv) <= .5*l1 + transfer_cost/total + 1e-12
    print(f"B16–B17 bridge paths {3**8}, hidden rows {len(hidden)}, label tests 8, max TV/H2 {max_ratio:.9f}")


def adaptive_preservation():
    # Exact stationary path law. A hidden 3-cycle is chosen once and retained.
    # The observed chain need not be Markov, reversible, or use the same frozen arc.
    words = list(product((0, 1), repeat=8))
    weight = {w: prod(24 if w[i-1] == w[i] else 1 for i in range(8)) for w in words}
    # Lift by 24 so every path can finance each of the 24 cycles containing it.
    rest = Counter({w: 24*weight[w] for w in words})
    cycles = []
    for w, j in product(words, range(8)):
        triple = [w] + [tuple(x^(i==p%8) for i,x in enumerate(w)) for p in (j,j+1)]
        copies = min(weight[z] for z in triple)
        for phase, a in enumerate(triple):
            b = triple[(phase+1)%3]
            assert any(all(a[(u+k)%8] == b[(u+k)%8] for k in range(5)) for u in range(8))
            assert any(a[t:t+2] == b[t:t+2] for t in (0,4))
            rest[a] -= copies
        cycles.append((triple,copies))
    assert min(rest.values()) >= 0
    assert not any(all(tri[0][j]==tri[1][j]==tri[2][j] for tri,_ in cycles) for j in range(8))
    tests = 0
    for lab in ((0,1,2), (0,0,1), (1,0,0), (0,1,0)):
        ref = {z: lab[z[0]+z[2]] for z in words}
        err = Counter()
        for z in words:
            for t in (0,4):
                pred = lab[z[t]+z[t+1]]
                if pred != ref[z]:
                    err[pred] += 24*weight[z]
                    err[ref[z]] += 24*weight[z]
        assert sum(err.values()) < 24*sum(weight.values())
        for steps in range(1,8):
            last, leave, enter = rest.copy(), Counter(), Counter()
            for tri, copies in cycles:
                for i, first in enumerate(tri):
                    final = tri[(i+steps)%3]
                    last[final] += copies
                    if ref[first] != ref[final]:
                        leave[ref[first]] += copies
                        enter[ref[final]] += copies
            assert all(last[z] == 24*weight[z] for z in words)
            assert all(max(leave[k],enter[k]) <= steps*err[k] for k in lab)
            assert sum(leave.values()) <= steps*sum(err.values())
            assert (not sum(leave.values())) == (steps%3 == 0)
            tests += 1
    print(f"B15 stationary hidden cycles {len(cycles)}, adaptive endpoint tests {tests}")


def calibration():
    cases = 0
    for n in (3, 7, 11, 17):
        for k in range(10):
            v = [Fraction((k+3)*i%11-5, 48) for i in range(n)]
            v = [x-sum(v)/n for x in v]
            p = [(1+x)/n for x in v]
            for theta in (Fraction(0), Fraction(1,40), Fraction(1,12), Fraction(1,4)):
                over = sum(max(0, abs(x)-theta) for x in v)
                w = [min(theta,max(-theta,x)) for x in v]
                pos = sum(x for x in w if x > 0)
                neg = -sum(x for x in w if x < 0)
                if pos > neg:
                    w = [x if x <= 0 else x*neg/pos for x in w]
                elif pos < neg:
                    w = [x if x >= 0 else x*pos/neg for x in w]
                assert sum(w) == 0 and max(map(abs, w)) <= theta
                q = [(1+x)/n for x in w]
                l1 = sum(abs(x-y) for x,y in zip(p,q))
                assert over <= n*l1 <= 2*over
                assert sum(x*x for x in w) <= sum(x*x for x in v)
                # Two private decoders given the atom. Exact split via a transport table.
                joint = diag([min(x,y) for x,y in zip(p,q)])
                out = [x-joint[i][i] for i,x in enumerate(p)]
                ins = [x-joint[i][i] for i,x in enumerate(q)]
                for i,j in product(range(n), repeat=2):
                    z = min(out[i],ins[j])
                    joint[i][j] += z
                    out[i] -= z
                    ins[j] -= z
                assert list(map(sum,joint)) == p and list(map(sum,transpose(joint))) == q
                err = 1-sum(sum(x*x for x in row)/p[i] for i,row in enumerate(joint))
                missing = n-len(set(max(range(n), key=row.__getitem__) for row in joint))
                assert 0 <= err <= l1 and missing <= 2*n*err
                cases += 1
    print(f"B19–B21 exact rebalance and independent decoding {cases}")


def diagonal_bias(u, p, la):
    n = len(u)
    w = mm(u, u)
    v = mm(w, u)
    x = tr(mm(u, v))
    h = mat(n, lambda i,j: min(i,j))
    hh = masks(u, h, range(n))
    loss2 = loss4 = linear_rest = 0.
    for i, a in hh.items():
        a2 = mm(a,a)
        a4 = mm(a2,a2)
        xp = inner(v,a)
        t2, t4 = tr(mm(w,a2)), tr(a4)
        loss2 += xp-t2
        loss4 += xp-t4
        assert xp+1e-8 >= t2 >= t4-1e-8
        sp = spectral(a)
        if sum(l > .5 for l in sp[0]) != 1:
            continue
        pi = functional(sp, lambda z: int(z > .5))
        delta = diff(a, pi)
        b = tr(mm(pi, delta))
        lam = tr(mm(la,pi))
        r2, r4 = t2-(1+2*b+.5*lam), t4-(1+4*b)
        near(xp-1-lam, 2*(xp-t2)-(xp-t4)+2*r2-r4)
        assert abs(r4) <= (6+4*sqrt(norm2(delta))+norm2(delta))*norm2(delta) + 1e-8
        tail = diff(diff(w,p),mul(la,.5))
        near(r2, norm2(delta)-norm2(mm(diff(diag([1]*n),p),a))
             +.5*tr(mm(la,diff(a2,pi))) + tr(mm(tail,a2)))
        linear_rest += abs(xp-1-lam)
    assert 0 <= loss2+1e-8 and loss4 <= 3*loss2+1e-7
    # If one adjacent pair differs then the four-cycle cannot be monochromatic.
    assert loss2 <= loss4+1e-7 and loss4 <= x+1e-7
    return linear_rest


def same_spectrum():
    max_bias = 0.
    for n in (2,3,4,5,8):
        N = 2*n
        v = [(2 if i%2==0 else 1)/sqrt(5*n) for i in range(N)]
        d = diag([(-1 if i%2 else 1)/(1+i//2) for i in range(N)])
        rot = mat(N, lambda i,j: 0. if i//2 != j//2 else
                  (-1. if i%2==0 and j%2 else 1.)/sqrt(2))
        a = add(d,mat(N,lambda i,j: v[i]*v[j]/N**2))
        b = chain(rot,a,transpose(rot))
        assert all(a[i][j]>0 and b[i][j]>0 for i,j in combinations(range(N),2))
        ea,eb = spectral(a), spectral(b)
        for x,y in zip(sorted(ea[0]),sorted(eb[0])):
            near(x,y)
        for t in (1/16,1/4,1.,2.,3.):
            aa = functional(ea, lambda x: exp(x*t))
            bb = functional(eb, lambda x: exp(x*t))
            assert min(map(min,aa)) > 0 and min(map(min,bb)) > 0
            assert norm2(diff(bb, chain(rot,aa,transpose(rot)))) < 1e-18
        for g in (a,b):
            max_bias = max(max_bias, diagonal_bias(*calibrated(g)))
        z = fsum(exp(l) for l in ea[0])
        assert N < z <= N+4.
        assert sum(exp(1./j)+exp(-1./j) for j in range(1,n+1)) <= z
    rates = []
    for k in (5,7,9,11,13,15):
        N = 2**k
        for theta in (0., N**(-.25), N**(-.5), N**(-.75)):
            u = max(theta,1/sqrt(N))
            m = int(1/(16*u*u))
            assert m+1 <= N/2 and 1+16*m*u*u <= 2+1e-12
            z_up = N + 2*(cosh(1)-1) + 2*m*(cosh(4*u)-1) + exp(2)*N**-2
            bound = m*max(0, exp(4*u)/z_up-(1+theta)/N)
            if m >= 1:
                assert bound*u*N > .05
                rates.append(bound*u*N)
    print(f"B22–B24 matched spectra 5, diagonal tests 10, max bias sum {max_bias:.8f}, "
          f"nonempty lower bounds {len(rates)}, min scaled bound {min(rates):.8f}")


def shrinking():
    count = 0
    for m in (4,5,6):
        d = log(m)**(4/3)
        ev = spectral(r20(m,d))[0]
        roots = [-d]*(m*(m-1)//2-m)
        for beta,num in ((2.,1), ((m-2)/(m-1),m-1)):
            gap = sqrt((d-1)**2 + 4*d*beta)
            roots.extend([-.5*(d+1)+.5*gap]*num)
            roots.extend([-.5*(d+1)-.5*gap]*num)
        for x,y in zip(sorted(ev),sorted(roots)):
            near(x,y)
    # B26–27 unnormalised masses from exactly two insertions.
    small, large = [], []
    for m, width in product((32,100,1000,10**6),(.003,.008,.015,.025)):
        D = log(m)**(4/3)
        exact = -expm1(-(D-1)/D)/(D-1)
        nsub = 512
        midpoint = fsum(exp(-(D-1)*(i+.5)/(nsub*D)) for i in range(nsub))/(nsub*D)
        near(exact,midpoint,5e-8)
        q = exp(-1-(D-1)*width)*D/(m-1)*exact**2
        b = exp(-1-4*(D-1)*width)*D/(m-1)*exact/8
        small.append(q*m*D*exp(D*width))
        large.append(b*m*exp(4*D*width))
        assert small[-1] >= exp(-3) and large[-1] >= exp(-2)/8
        count += 1
    eta = .1
    for u in (10., 50., 100., 500., 1000., 10000.):
        D = u**(4/3)
        d = eta/u**(1/3)
        near(d*D,eta*u)
        assert u-4*d*D >= .59*u and u-d*D-log(D) >= .58*u
        for t in (.001, .01, .025, .25, .5, 1.):
            # Supremum of 2*x - t*x^(4/3) over x>=0.
            assert 2*u-t*D <= 27/(16*t**3) + 1e-8
    print(f"B25–B27 derivative blocks 3, two-jump integrals {count}, "
          f"minimum scaled pair/step {min(small):.8f}/{min(large):.8f}")


def controls():
    h1,h3 = [1/tanh(pi*j/32) for j in (1,3)]
    for b in (1,3):
        assert (2*sqrt(h1*h3)/(h1+h3))**(2*b) < 1
    near((1*3)**(-3)/(2**(-6)),64/27)
    for gap in (.2,.7,1.):
        k = [1+2*exp(-gap*t) for t in range(1,4)]
        assert k[0]*k[2] > k[1]**2
    for radius in (24,48,96):
        bound = exp(-(.25*radius)**2/72)
        near(bound**4, exp(-(.25*radius*2)**2/72))
    print("Controls: compact U(1) 2, Maxwell flux ratio 64/27, finite spectra 3, Ising area exponents 3")


if __name__ == "__main__":
    exact_posterior()
    iteration()
    adaptive_preservation()
    cycle_hellinger()
    bridge_mixture()
    calibration()
    same_spectrum()
    shrinking()
    controls()
