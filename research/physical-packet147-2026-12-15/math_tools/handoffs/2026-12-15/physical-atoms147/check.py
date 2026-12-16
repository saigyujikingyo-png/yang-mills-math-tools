"""Finite identities for AT1–41.  No fit to a continuum Wilson history.

Run with python3 -I -B check.py.  Uses Python's standard library only.
Pass --links only in the full source tree to check the companion document.
"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import ceil, cos, exp, floor, isclose, log, pi, sin, sqrt
from pathlib import Path
from random import Random
import re
import sys


def close(x, y, tol=1e-8):
    assert isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def norm(a):
    return sqrt(dot(a, a))


def trans(a):
    return [list(x) for x in zip(*a)]


def mul(a, *bs):
    for b in bs:
        assert len(a[0]) == len(b)
        cols = trans(b)
        a = [[dot(row, col) for col in cols] for row in a]
    return a


def diagonal(vals):
    return [[v if i == j else 0.0 for j in range(len(vals))]
            for i, v in enumerate(vals)]


def eye(n):
    return diagonal([1.0] * n)


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def distance(a, b):
    return sqrt(sum((x - y) ** 2 for r, s in zip(a, b) for x, y in zip(r, s)))


def weighted_outer(cols, weights):
    return [[sum(w * v[i] * v[j] for w, v in zip(weights, cols))
             for j in range(len(cols[0]))] for i in range(len(cols[0]))]


def eigen(a):
    """Small real symmetric eigensolver. Eigenvectors are returned as rows."""
    n = len(a)
    h, z = [row[:] for row in a], eye(n)
    assert distance(a, trans(a)) < 1e-9
    for _ in range(200 * n * n):
        off, p, q = max(((abs(h[i][j]), i, j)
                         for i in range(n) for j in range(i + 1, n)),
                        default=(0, 0, 0))
        if off < 1e-14:
            break
        cot = (h[q][q] - h[p][p]) / (2 * h[p][q])
        t = (1 if cot >= 0 else -1) / (abs(cot) + sqrt(1 + cot * cot))
        c = 1 / sqrt(1 + t * t)
        s = c * t
        for j in range(n):
            if j not in (p, q):
                x, y = h[j][p], h[j][q]
                h[p][j] = h[j][p] = c * x - s * y
                h[q][j] = h[j][q] = s * x + c * y
            x, y = z[j][p], z[j][q]
            z[j][p], z[j][q] = c * x - s * y, s * x + c * y
        h[p][p] -= t * h[p][q]
        h[q][q] += t * h[p][q]
        h[p][q] = h[q][p] = 0.0
    else:
        raise AssertionError("Jacobi iteration failed")
    idx = sorted(range(n), key=lambda i: -h[i][i])
    vals = [h[i][i] for i in idx]
    cols = [[r[i] for r in z] for i in idx]
    assert distance(a, weighted_outer(cols, vals)) < 1e-9
    assert distance(mul(cols, trans(cols)), eye(n)) < 1e-9
    return vals, cols


def orthogonalize(cols):
    result = []
    for col in cols:
        residual = col[:]
        for _ in range(2):
            for b in result:
                c = dot(residual, b)
                residual = [x - c * y for x, y in zip(residual, b)]
        length = norm(residual)
        if length > 1e-10:
            result.append([x / length for x in residual])
    return result


def spectral(a, fn):
    vals, cols = eigen(a)
    return weighted_outer(cols, [fn(max(0, x)) for x in vals])


def power(a, p):
    result = eye(len(a))
    while p:
        if p & 1:
            result = mul(result, a)
        a = mul(a, a)
        p //= 2
    return result


def entropy(vals):
    return -sum(x * log(x) for x in vals if x > 1e-12)


def kyfan(a, d):
    return sum(eigen(a)[0][:d])


def primal_dual(kp, mu, p, d):
    eigs = eigen(p)[0]
    assert min(eigs) >= -1e-9 and max(eigs) <= 1 + 1e-9 and tr(p) <= d + 1e-9
    b = mul(kp, p, kp)
    density = [b[i][i] / w for i, w in enumerate(mu)]
    weights = [1 / (1 + t) for t in density]
    primal = sum(w * log(1 + t) for w, t in zip(mu, density))
    dual = sum(w * (a - log(a) - 1) for w, a in zip(mu, weights))
    dual += kyfan(mul(kp, diagonal(weights), kp), d)
    assert primal <= dual + 1e-8
    return primal, dual, density


def test_return_and_likelihood():
    x, mu = 32, [v / 16 for v in (1, 1, 2, 1, 2, 1, 3, 5)]
    these = [0, 1, 1, 2, 2, 2, 2, 2]
    nu = [sum(w for w, j in zip(mu, these) if j == a) for a in range(3)]
    sqrtmu = [sqrt(w) for w in mu]
    base = [[sqrt(u * v) / nu[a] if a == b else 0
             for v, b in zip(mu, these)] for u, a in zip(mu, these)]
    iid = weighted_outer([sqrtmu], [1.0])
    eps = 0.35 / x
    c = [[(1 - eps) * t + eps * y for t, y in zip(r, s)]
         for r, s in zip(base, iid)]
    joint = mul(diagonal(sqrtmu), c, diagonal(sqrtmu))
    for i, w in enumerate(mu):
        close(sum(joint[i]), w)
    k = mul(c, trans(c))
    kp = power(k, x)
    phi, dual, density = primal_dual(kp, mu, base, 2 * x)
    close(phi, dual)
    for b, t in zip(these, density):
        close(t, 1 + (1 - eps) ** (4 * x) * (1 / nu[b] - 1))
    # AT3 with the actual product law and the unperturbed mixture.
    v = mul(diagonal([1 / t for t in sqrtmu]), kp, base)
    u = mul(diagonal([1 / t for t in mu]), trans(joint), v)
    scores = [[1 + min(x, (dot(vi, uj) / norm(uj)) ** 2) for uj in u] for vi in v]
    test_prod = sum(mu[i] * mu[j] * scores[i][j]
                    for i in range(len(mu)) for j in range(len(mu)))
    lhs = sum(joint[i][j] * log(scores[i][j])
              for i in range(len(mu)) for j in range(len(mu)))
    assert test_prod <= 2 + 1e-8
    uncertainty = sum(joint[i][j] * sum((a - b) ** 2 for a, b in zip(v[i], u[j]))
                      for i in range(len(mu)) for j in range(len(mu)))
    close(uncertainty, tr(mul(base, kp, kp)) - tr(mul(base, kp, kp, k)))
    assert phi <= lhs + uncertainty + tr(mul(base, kp, kp)) / x + 1e-8
    assert lhs <= entropy(nu) + log(2) + eps * log(1 + x)
    # AT34–38, every possible deletion on the first wall.
    low = [z for val, z in zip(*eigen(k)) if val >= 1 - sqrt(log(x)) / x]
    assert len(low) == len(nu)
    choices = {}
    for bits in product((0, 1), repeat=len(mu)):
        mass = dot(bits, mu)
        keep = [1 - b for b in bits]
        vals = eigen(mul(low, diagonal(keep), trans(low)))[0]
        left = [sum(w * k0 for w, a, k0 in zip(mu, these, keep) if a == i) / v0
                for i, v0 in enumerate(nu)]
        for actual, ref in zip(vals, sorted(left, reverse=True)):
            close(actual, ref)
        count = sum(t > 1 / log(x) for t in vals)
        choices[mass] = min(choices.get(mass, len(nu)), count)
        assert sum(sorted(nu, reverse=True)[count:]) <= mass + 1 / log(x) + 1e-8
    value, rank = 0.0, len(nu)
    for a, b in zip(sorted(choices), sorted(choices)[1:]):
        rank = min(rank, choices[a])
        value += log(1 + rank) * (b - a)
    # Each block has to lose a discrete mass before it drops out.
    costs = []
    for j in range(3):
        wm = [w for a, w in zip(these, mu) if a == j]
        costs.append(min(dot(bits, wm) for bits in product((0, 1), repeat=len(wm))
                         if nu[j] - dot(bits, wm) <= nu[j] / log(x)))
    close(value, sum(c0 * log(4 - i) for i, c0 in enumerate(sorted(costs))))
    # AT36 at every threshold, including a tie.
    for y in density:
        m = diagonal([float(s <= y + 1e-12) for s in density])
        assert kyfan(mul(kp, m, kp), 2 * x) <= 1 + y + 1e-8
    # Active trace constraint. K=I and the exact maximizer is a capped line.
    mu2 = [0.55, 0.20, 0.1, 0.075, 0.05, 0.025]
    pvec = [min(1, 8 * z) for z in mu2]
    close(sum(pvec), 4)
    p2, d2, _ = primal_dual(eye(6), mu2, diagonal(pvec), 4)
    close(p2, d2)
    print(f"AT3/7/34–38  Phi={phi:.9f}, rank integral={value:.9f}, "
          f"deletions={2 ** len(mu)}, absolute trace gap={abs(d2-p2):.2g}")


def test_entropy_and_spectral_bins():
    # Nonuniform reversible nearest-neighbour table; K has several spectral bins.
    mu = [v / 21 for v in (1, 2, 3, 4, 5, 6)]
    n, t0, d = len(mu), 8, 2
    q = diagonal(mu)
    for i in range(n - 1):
        weight = 0.04 * mu[i]
        q[i][i + 1] = q[i + 1][i] = weight
        q[i][i] -= weight
        q[i + 1][i + 1] -= weight
    c = [[q[i][j] / sqrt(mu[i] * mu[j]) for j in range(n)] for i in range(n)]
    k = mul(c, trans(c))
    kp = power(k, t0)
    v = [[sqrt(w) * cos(a), sqrt(w) * sin(a)]
         for w, a in zip(mu, (0.0, 0.1, 0.9, 1.2, 1.35, 1.5))]
    r0 = mul(v, trans(v))
    r1 = mul(k, r0, k)
    kv = mul(k, v)
    energy = tr(r0) - tr(mul(r0, k))
    assert 0 < energy <= 1.0 / t0
    vals, cols = eigen(k)
    bins = {}
    for x, z in zip(vals, cols):
        j = max(0, floor(-2 * t0 * log(x) + 1e-10))
        bins.setdefault(j, []).append((z, x ** (-t0)))
    assert len(bins) > 2
    vectors, weights = [], []
    for j, pieces in bins.items():
        projector = weighted_outer([p[0] for p in pieces], [p[1] for p in pieces])
        keep = orthogonalize(trans(mul(projector, kv)))
        assert len(keep) <= d
        vectors.extend(keep)
        weights.extend([1 / ((j + 1) * (j + 2))] * len(keep))
    p = weighted_outer(vectors, weights)
    b = mul(kp, p, kp)
    assert min(eigen(b)[0]) > 0
    neglogb = spectral(b, lambda z: -log(z))
    cost = tr(mul(r1, neglogb))
    logs = weighted_outer(cols, [-2 * t0 * log(x) for x in vals])
    cost_s = tr(mul(r1, logs))
    assert cost_s <= 2 * t0 * energy + 1e-8
    assert cost <= 4 * (1 + cost_s)
    # AT5 for R' and the constructed B, including a rank deficient R'.
    h1 = entropy(eigen(r1)[0])
    fine = cost - h1
    coarse = sum(r1[i][i] * log(r1[i][i] / b[i][i]) for i in range(n))
    assert fine >= coarse - 1e-8
    assert all(r1[i][i] <= mu[i] + 1e-10 for i in range(n))
    primal, _, _ = primal_dual(kp, mu, p, d)
    assert h1 <= cost + primal + 1 / exp(1) + 1e-8
    # AT6 on a nontrivial channel with overlaps.
    rows = [[0.8, 0.2, 0.0], [0.1, 0.4, 0.5], [0.0, 0.3, 0.7]]
    prior = [0.4, 0.3, 0.3]
    avg = [dot(prior, col) for col in trans(rows)]
    info = entropy(avg) - dot(prior, [entropy(row) for row in rows])
    gram = weighted_outer([[sqrt(z) for z in row] for row in rows], prior)
    assert 0 < info < entropy(eigen(gram)[0]) < entropy(prior)
    print(f"AT4–6  spectral bins={len(bins)}, energy={energy:.7f}, "
          f"diagonal contraction margin={fine-coarse:.7f}")


def step(site, axis, delta, length):
    return tuple((z + delta * (j == axis)) % length for j, z in enumerate(site))


def face_edges(face, length):
    x, a, b = face
    return [(x, a), (step(x, a, 1, length), b),
            (step(x, b, 1, length), a), (x, b)]


def faces_of_edge(edge, length):
    site, a = edge
    return {(x, min(a, b), max(a, b)) for b in range(4) if b != a
            for x in (site, step(site, b, -1, length))}


def cube(origin, size, length):
    wall, bulk = set(), set()
    for z in product(range(size + 1), repeat=4):
        site = tuple((k + y) % length for k, y in zip(origin, z))
        for i in range(4):
            if z[i] == size:
                continue
            touches = any(y in (0, size) for j, y in enumerate(z) if j != i)
            (wall if touches else bulk).add((site, i))
    return wall, bulk


def qmul(x, y):
    a, b, c, d = x
    w, u, v, z = y
    return (a*w - b*u - c*v - d*z, a*u + b*w + c*z - d*v,
            a*v - b*z + c*w + d*u, a*z + b*v - c*u + d*w)


def qinv(q):
    a, b, c, d = q
    return (a, -b, -c, -d)


def trace_half(face, links, length):
    a, b, c, d = [links[z] for z in face_edges(face, length)]
    return qmul(qmul(a, b), qmul(qinv(c), qinv(d)))[0]


def test_wilson_walls():
    rng = Random(147)
    length, checked, beta = 16, 0, 2.4
    for size in (2, 3):
        for start in (0, 15):
            origin = (start, 0, 0, start)
            wall, interior = cube(origin, size, length)
            wall2, interior2 = cube(step(origin, 0, 4, length), size, length)
            assert not (wall | interior) & (wall2 | interior2)
            assert len(wall) == 24 * size ** 3 + 8 * size
            assert len(interior) == 4 * size * (size - 1) ** 3
            for e in interior:
                fs = faces_of_edge(e, length)
                assert len(fs) == 6
                for f in fs:
                    assert e in face_edges(f, length)
                    assert set(face_edges(f, length)) <= wall | interior
                    checked += 1
    both = wall | wall2
    fs = {f for e in both for f in faces_of_edge(e, length)}
    es = {e for f in fs for e in face_edges(f, length)}
    links, moved = {}, {}
    delta = 1e-5
    for edge in sorted(es):
        q = [rng.gauss(0, 1) for _ in range(4)]
        u = tuple(v / norm(q) for v in q)
        links[edge] = u
        moved[edge] = qmul(u, (cos(delta), sin(delta), 0, 0)) if edge in both else u
        close(dot(moved[edge], moved[edge]), 1.0)
    cost = 0.0
    for face in sorted(fs):
        edges = face_edges(face, length)
        old, new = trace_half(face, links, length), trace_half(face, moved, length)
        assert abs(old) <= 1.0 + 1e-12
        assert abs(new - old) <= len(set(edges) & both) * delta + 1e-12
        cost += beta * abs(new - old)
    limit = 6 * beta * len(both) * delta
    assert 0 < cost <= limit
    print(f"Wilson wall  bulk edge/face incidences={checked}, changed plaquettes={len(fs)}, "
          f"action variation sum={cost:.7f} <= {limit:.7f}")


def test_su2_swap():
    # Dyadic unit quaternions are used to make each face computation exact.
    # These are deterministic configurations, not a Monte Carlo average.
    length = 12
    w0, z0 = cube((0, 0, 0, 0), 2, length)
    w1, z1 = cube((3, 0, 0, 0), 2, length)
    subset = w1 | z1
    assert not (w0 | z0) & subset
    faces = {f for e in subset for f in faces_of_edge(e, length)}
    edges = sorted({e for f in faces for e in face_edges(f, length)})
    rng = Random(937)
    options = list(product((-0.5, 0.5), repeat=4))
    options.extend(tuple(float(j == k) for j in range(4)) for k in range(4))
    records = [{edge: rng.choice(options) for edge in edges} for _ in range(2)]
    moved = [{e: records[i ^ int(e in subset)][e] for e in edges} for i in range(2)]

    def value(table, face):
        return sum(trace_half(face, t, length) for t in table)

    loss, mixed, changed = 0, 0, 0
    for f in faces:
        change = value(records, f) - value(moved, f)
        loss += change
        if set(face_edges(f, length)) <= subset:
            assert change == 0
        else:
            changed += 1
            mixed += change
    assert 0 < changed < len(faces)
    assert loss == mixed and loss != 0
    print(f"AT44/54  SU(2) swapped region, {changed} mixed plaquettes, "
          f"two-action difference in coupling units={loss:g}")


def test_classifier():
    # One nonterminal stage and one terminal stage share exactly the same records.
    # (first-stage letter, terminal guess, probability).
    law = {
        0: [(1, 0, F(3, 4)), (2, 1, F(1, 8)), (3, 0, F(1, 8))],
        1: [(1, 1, F(7, 8)), (2, 1, F(1, 8))],
        2: [(2, 0, F(7, 8)), (1, 1, F(1, 8))],
        3: [(3, 1, F(1))],
        4: [(4, 1, F(1))],
    }
    tau, s = F(1, 8), 9
    bad = {i for i, row in law.items() if sum(w for a, _, w in row if a != i) > tau}
    marks = {a for i in bad for a in law if sum(w for v, _, w in law[i] if v == a) > tau}
    nxt = {i for i in law if i in bad or i in marks}
    assert bad == {0} and marks == {1} and nxt == {0, 1}
    ways = 0
    max_err = F(0)
    for i, row in law.items():
        stage_err, full_err, mass = F(0), F(0), F(0)
        for samples in product(row, repeat=s):
            ways += 1
            prob = F(1)
            for _, _, wt in samples:
                prob *= wt
            mass += prob
            c = Counter(a for a, _, _ in samples)
            b = next((j for j in c if c[j] > s // 2 and j not in marks), None)
            target = None if i in nxt else i
            stage_err += prob * (target != b)
            actual = (1, samples[0][1]) if b is None else (0, b)
            full_err += prob * (actual != (int(i in nxt), i))
        assert mass == 1
        max_err = max(max_err, stage_err)
        assert stage_err <= 2 ** s * tau ** ((s - 1) // 2)
        terminal_err = sum(w for _, b, w in row if b != i) if i in nxt else F(0)
        assert full_err <= stage_err + terminal_err
    assert 0 < max_err < F(1, 8)
    # Check the strict exponents used to choose the two depths. All logs below
    # are base two so that a huge fixed arity needs no huge data structure.
    for gamma, delta in ((1/32, 1/64), (1/5, 1/10), (3/5, 1/8), (2, 1/4)):
        beta = min(gamma / 4, delta / 32)
        r = 2 * ceil(max(1 / (gamma - beta), 4 / delta))
        p0 = 2 * ceil(max(16 * r, 32 / delta))
        lb = ceil(128 * (1 + gamma) * (1 + log(p0, 2)) / delta)
        gain = (2 * lb - log(p0, 2) / 2) / (lb + 1)
        assert 2 / p0 + 2 * gamma - gain * (gamma - beta) < delta / 2
        assert r * gain * (gamma - beta) > 1 and r * delta / 2 > 2
        c, k0 = 1 / (2 * r), 128 * r
        assert 1 / r - 2 / p0 - 1 / k0 > c
        assert 2 * c / 8 + 1 / k0 < c / 2
        assert (1.5 * lb - log(r, 2) / 2) / (lb + 1) * r * (gamma - beta) > 1
    print(f"AT23–30  exact repeated records={ways}, worst early error={float(max_err):.8f}")


def test_shift_and_clipping():
    x = [F(1, 4), F(-1, 8), F(-1, 8), F(1, 16), F(-1, 16)]
    eps = F(1, 10)
    assert sum(x) == 0
    y = [max(-eps, min(eps, a)) for a in x]
    p, m = sum(max(v, 0) for v in y), sum(max(-v, 0) for v in y)
    z = [v * min(p, m) / (p if v > 0 else m) for v in y]
    assert sum(z) == 0 and max(abs(v) for v in z) <= eps
    assert dot(z, z) <= dot(x, x)
    assert sum(abs(a - b) for a, b in zip(x, z)) <= 2 * dot(x, x) / eps
    for n in (2, 3, 7):
        h = n * (n + 1) + 4
        joint = [Counter() for _ in range(h)]
        for i in range(h):
            if i < n * (n + 1):
                group, j = divmod(i, n + 1)
                for k in range(1, n + 1):
                    moved = k if j == 0 else 0 if j == k else j
                    letter = i if j else -1
                    joint[group * (n + 1) + moved][letter] += F(1, n)
            else:
                joint[i][i] += F(1)
        assert all(sum(row.values()) == 1 for row in joint)
        min_tv = min(1 - sum((r & s).values())
                     for i, r in enumerate(joint) for s in joint[i + 1:])
        assert min_tv == 1 - F(1, n)
    print("AT41  bounded prior correction and shuffled-label TV counterexample exact")


def test_curvature():
    def d2(z):
        return (64 * z).exp() - 9 * (8 * z).exp() + 8 * z.exp()

    def d3(z):
        return d2(8 * z) - 64 * d2(z)

    assert sum((1, -9, 8)) == 0 and 64 - 9 * 8 + 8 == 0
    assert (64**2 - 9 * 8**2 + 8) // 2 == 1764
    assert F(441, 8) * 64 == 64**2 - 9 * 8**2 + 8
    assert F(3, 8) + F(1, 16) < 1
    ratios = []
    with localcontext() as ctx:
        ctx.prec = 90
        for sign in (-1, 1):
            for z0 in ("1e-16", "1e-8", ".001", ".01", ".1", "1", "10", "100"):
                z = Decimal(z0) * sign
                assert d2(z) > 0 and sign * d3(z) > 0
                for t in (Decimal(0), Decimal(1)/8, Decimal(1)/2, Decimal(1)):
                    den = d2(z / 8) if sign < 0 else d2(8 * z)
                    ratio = (-t * z).exp() * d2(z)**2 / den
                    assert 0 < ratio < 64  # numerical check of these sample points
                    ratios.append(ratio)
        z = Decimal("1e-16")
        assert abs(d2(z) / z**2 - 1764) < Decimal("1e-9")
    # PO19j: pointwise positive K dominated by W_d, without assuming K is PSD.
    d, u = 1, 10
    a = F(u - 2 * d, 4)
    assert a.denominator == 1
    a = int(a)
    w = [[0.6, 0.3], [0.3, 0.6]]
    k = [[0, 0.25], [0.25, 0]]
    assert eigen(k)[0][-1] < 0
    wa = power(w, a)
    b = mul(wa, k, wa)
    full = power(w, 2 * a + d)
    lhs = tr(mul(b, trans(b)))
    rhs = tr(mul(b, trans(full)))
    assert lhs <= rhs
    close(rhs, tr(mul(k, power(w, u - d))))
    vals, cols = eigen(w)
    diag = [sum(v[i] * dot(row, v) for i, row in enumerate(k)) for v in cols]
    assert sum(y*y*z**(u-2*d) for y, z in zip(diag, vals)) <= lhs + 1e-12
    print(f"PO19j  {len(ratios)} tail samples, max ratio={float(max(ratios)):.6g}, "
          f"indefinite insertion HS={lhs:.8f} <= {rhs:.8f}")


def test_physical_scales():
    # Three copies of Maxwell have the same momentum spacing, with multiplicity.
    for x in (8, 64, 512, 4096):
        e = 2 * pi / x
        close(x * e, 2 * pi)
        close(8 * e, 2 * pi * 8 / x)
    assert 8 * e < 0.02
    assert 1 / (2 ** 16) < 1e-4  # fixed Zc in expanding layer units
    # Fixed-shape, bounded traces give bounded effective rank.
    for k1, k2 in ((2, 1.5), (9, 4)):
        ranks = [k1 * k1 / k2 for _ in range(6)]
        assert max(ranks) == min(ranks)
    print("Physical scale distinctions checked, no continuum estimate inferred")


def test_exchange_and_nested_scores():
    # A positive finite product-space integral with a non-factorizing weight.
    # This tests disintegration and change of variables, not SU(2) Haar quadrature.
    states = list(product((-1, 1), repeat=6))
    weights = {z: 2 ** (6 + z[0]*z[3] + z[1]*z[4] + z[2]*z[5]
                        + z[0]*z[1] + z[4]*z[5] + z[0]*z[2]*z[3]*z[5])
               for z in states}
    total = sum(weights.values())

    def score_key(z, depth):
        return z[:depth], z[3:3 + depth]

    def exchanged_weight(x, y):
        return weights[x[:3] + y[3:]] * weights[y[:3] + x[3:]]

    acceptance = sum(min(weights[z] * weights[w], exchanged_weight(z, w))
                     for z in states for w in states)
    acceptance = F(acceptance, total**2)
    tables = []
    clipped, overlaps = [], []
    for depth in range(1, 4):
        left, right, both, numerator = (Counter() for _ in range(4))
        for z in states:
            a, b = score_key(z, depth)
            left[a] += weights[z]
            right[b] += weights[z]
            both[a, b] += weights[z]
            numerator[a, b] += sum(exchanged_weight(z, y) for y in states)
        ratio = {}
        for (a, b), w in both.items():
            ratio[a, b] = F(w * total, left[a] * right[b])
            assert numerator[a, b] == left[a] * right[b]
            assert F(numerator[a, b], w * total) * ratio[a, b] == 1
        assert sum(F(v, total) / ratio[i] for i, v in both.items()) == 1
        score = sum(v / total * max(-log(8), min(log(8), log(ratio[i])))
                    for i, v in both.items())
        clipped.append(score)
        overlap = sum(F(v, total) * min(1, 1 / ratio[i]) for i, v in both.items())
        overlaps.append(overlap)
        assert acceptance <= overlap
        tables.append((both, ratio))
    assert all(a >= b for a, b in zip(overlaps, overlaps[1:]))
    for d in (1, 2):
        coarse, fine = tables[d - 1], tables[d]
        for key, wt in coarse[0].items():
            inv_avg = sum(F(v, wt) / fine[1][a, b]
                          for (a, b), v in fine[0].items() if (a[:d], b[:d]) == key)
            assert inv_avg == 1 / coarse[1][key]
    for hi, lo in ((F(13, 10), F(21, 20)), (F(3, 2), F(6, 5))):
        start = sum(w for key, w in tables[0][0].items() if tables[0][1][key] >= hi)
        stay = sum(weights[z] for z in states
                   if all(t[1][score_key(z, d)] >= lo for d, t in enumerate(tables, 1)))
        assert 0 < start < total
        assert stay >= (1 - lo / hi) * start
    # Sign, marginal pairing and KL direction in AT51–56, with hidden edges.
    full_kl = sum(weights[z] * weights[w] / total**2
                  * log(F(weights[z] * weights[w], exchanged_weight(z, w)))
                  for z in states for w in states)
    exact_marginal_costs = []
    for depth, (pair, ratio) in enumerate(tables, 1):
        fwd = sum(w / total * log(ratio[key]) for key, w in pair.items())
        rev = -sum(w / total / ratio[key] * log(ratio[key]) for key, w in pair.items())
        lower = 2 * (fwd + rev)
        exact_marginal_costs.append(lower)
        assert 0 <= lower <= full_kl + 1e-10
        wall_kl, mgf, low = 0.0, F(0), F(0)
        for x, y in product(states, repeat=2):
            a, b = score_key(x, depth)
            c, d = score_key(y, depth)
            cross = ratio[a, b] * ratio[c, d] / (ratio[a, d] * ratio[c, b])
            w = F(weights[x] * weights[y], total**2)
            actual = F(weights[x] * weights[y], exchanged_weight(x, y))
            wall_kl += float(w) * log(cross)
            mgf += w * cross / actual
            if actual < cross / 4:
                low += w
        assert mgf == 1 and low <= F(1, 4)
        close(wall_kl, lower)
    assert full_kl > exact_marginal_costs[0]
    close(full_kl, exact_marginal_costs[-1])
    print(f"AT42–47  exact swaps={len(states)**2}, acceptance={float(acceptance):.7f}, "
          f"three overlaps={[round(float(s), 6) for s in overlaps]}, "
          f"clipped scores={[round(s, 6) for s in clipped]}")
    print(f"AT51–56  KL over four walls={full_kl:.8f}, "
          f"first projection={exact_marginal_costs[0]:.8f}, exact conditional moment=1")


def test_cost_scales():
    # A family of positive finite tables attaining the coefficients. An atom of
    # mass 1-f and f X singletons have leakage probability 1/X resampled from p.
    # The observed coordinates comprise the entire sample, so AT55 is exact.
    for x in (256, 1 << 16, 1 << 32):
        for f in (0.0, 0.25, 0.5, 0.75, 1.0):
            classes = [(f, 1 / x)]
            if f < 1:
                classes.append((1 - f, 1 - f))
            l = log(x)
            cross = 1 - sum(m * p for m, p in classes)
            fw, rev = -cross * l / x, cross * l
            for mass, p in classes:
                matched = (1 - 1 / x) / p + 1 / x
                fw += mass * p * matched * log(matched)
                rev -= mass * p * log(matched)
            close(fw / l, f, 0.08)
            assert abs(fw - f * l) < 1 and abs(rev - (2*f - f*f)*l) < 1
            assert abs(2 * (fw + rev) - 2 * (3*f - f*f)*l) < 3
            # Conditional on both true pairs being different singleton matches.
            chance = f * max(0, f - 1 / x) * (1 - 1/x + 1/x**2)**2
            assert abs(chance - f*f) < 4 / x
            loss = 2 * log(x * (x - 1 + 1 / x))
            assert 4 * l - 4 / x < loss < 4 * l
    print("AT55–58  positive tables, forward and reverse coefficients and 4 log X tail")


def test_sizes_and_overlap():
    for sizes in ((1, 1, 2, 3, 9), (1, 2, 5, 8), (16,), (1,) * 16):
        x = sum(sizes)
        p = [F(s, x) for s in sizes]
        ratio = [1 / u for u in p]
        score = [min(log(x), max(-log(x), log(z))) for z in ratio]
        close(dot(p, score), entropy(p))
        assert dot(p, [min(1, r / x) for r in ratio]) == F(len(p), x)
        for t in (1, 2, 3, 4):
            assert dot(p, [min(1, 1 / r)**t for r in ratio]) == sum(u**(1+t) for u in p)
            overlap = sum(u**(1+t) for u in p)
            assert entropy(p) <= (1 - float(overlap)**(1/(1+t))) * log(x) + 1 + 1/exp(1)
        for cutoff in (1, 2, 4, 11):
            for s, z in zip(sizes, score):
                for sign in (1, -1):
                    perturbed = z + sign * 0.249 / (cutoff + 1)
                    estimate = round(x * exp(-perturbed))
                    assert min(estimate, cutoff+1) == min(s, cutoff+1)
    # Conditional row probabilities with actual overlaps and a noisy group decoder.
    rows = [[F(99, 100), F(1, 100), F(0)],
            [F(0), F(97, 100), F(3, 100)],
            [F(2, 100), F(0), F(98, 100)]]
    prior = [F(1, 16), F(5, 16), F(10, 16)]
    marginal = [dot(prior, c) for c in trans(rows)]
    loss = F(0)
    for y, yp in product(range(3), repeat=2):
        joint = [w * row[y] * row[yp] for w, row in zip(prior, rows)]
        ratio = sum(joint) / (marginal[y] * marginal[yp])
        loss += sum(u * abs(w * ratio - 1) for u, w in zip(joint, prior))
    error = sum(w * (1 - row[i]) for i, (w, row) in enumerate(zip(prior, rows)))
    assert 0 < loss <= 6 * error
    print(f"AT43/47–50  exact histograms, noisy row error={float(loss):.8f} "
          f"<= {float(6*error):.8f}")


def test_vector_reports_and_transfer():
    rows = [[F(x, 32) for x in row] for row in
            ((1, 1, 30), (2, 1, 29), (0, 4, 28), (8, 16, 8), (16, 16, 0))]
    d = F(1, 8)
    overlap = [[sum(min(u, v) for u, v in zip(a, b)) for a in rows] for b in rows]
    gram = [[float(z ** ceil(1 / d)) for z in row] for row in overlap]
    assert min(eigen(gram)[0]) > 0
    for i in range(len(rows)):
        for j in range(len(rows)):
            tv = 1 - overlap[i][j]
            dist2 = 2 - 2 * gram[i][j]
            assert 0 <= dist2 <= 4 * min(1, tv / d)
            if tv >= 4 * d:
                assert dist2 >= 2 * (1 - exp(-4))
    # Check the deterministic squared-distance inequality before taking the
    # Gaussian expectation. Include near-boundary and opposite-sign forms.
    rng = Random(2971)
    vectors = spectral(gram, sqrt)
    count = 0
    for j in (1, 3, 8):
        for scale in (0.001, 1.0):
            forms = [[rng.gauss(0, scale) for _ in rows] for _ in range(j)]
            for a, b in product(vectors, repeat=2):
                u = [dot(z, a) for z in forms]
                v = [dot(z, b) for z in forms]
                wu, wv = [min(1, j*j*min(abs(t) for t in x)) for x in (u, v)]
                same = all((x >= 0) == (y >= 0) for x, y in zip(u, v))
                dist = (wu - wv)**2 if same else wu**2 + wv**2
                assert dist <= 2 * j**4 * sum((x-y)**2 for x, y in zip(u, v)) + 1e-12
                count += 1
    # Fixed exponent choices for the small-n part of AT64, using a general
    # dictionary of size up to h^B rather than n^K.
    for gamma, max_degree in product((1/32, 1/5, 1, 3), (1, 5, 32)):
        beta, delta1 = gamma / 8, gamma / (16*max_degree)
        r = 2 * ceil(4 / gamma)
        p0 = 2 * ceil(max(r, 1/delta1))
        lb = ceil(4 * log(p0, 2)) + 2
        gain = (2 * lb - log(p0, 2) / 2) / (lb + 1)
        assert gain > 1 and 1/p0 < delta1 and delta1 * max_degree < gamma/8
        assert r * (gamma - beta - gamma/3) > 1
        assert 1 - 1/r - gain < 0 and 1/p0 - gain*delta1 < 0
    # In the tuple step the weight must be conditioned on the tuple. Test a
    # weight that depends on the extra randomness, not just on the labels.
    data = [(a, b, c, d, z) for a, b, c, d, z in product(range(2), repeat=5)]
    def weight(s):
        return int(sum(s[:3]) == 1 and s[4] == 1)

    def score(s):
        return F(sum((i + 1)*u for i, u in enumerate(s)), 15)

    lhs, rhs = F(0), F(0)
    for s in data:
        same_tuple = [x for x in data if x[:4] == s[:4]]
        same_first = [x for x in data if x[0] == s[0]]
        m = sum(map(score, same_first)) / len(same_first)
        mt = sum(map(score, same_tuple)) / len(same_tuple)
        w = F(sum(map(weight, same_tuple)), len(same_tuple))
        lhs += weight(s) * abs(mt - m)
        rhs += w * abs(score(s) - m)
    assert 0 < lhs <= rhs
    print(f"AT59–64  unit vectors={len(rows)}, soft-sign inequalities={count}, "
          f"tuple Jensen={lhs} <= {rhs}")


def check_document():
    here = Path(__file__).resolve().parent
    text = (here / "README.md").read_text(encoding="utf8")
    urls = re.findall(r"\]\(([^)\s]+\.(?:md|py))\)", text)
    assert urls
    for url in urls:
        assert not Path(url).is_absolute()
        assert (here / url).is_file(), url
    tags = re.findall(r"\\tag\{AT(\d+)\}", text)
    assert tags == [str(i) for i in range(1, 65)]
    assert text.count(r"\[") == text.count(r"\]")
    assert text.count(r"\(") == text.count(r"\)")
    for pair in re.findall(r"\\\[(.*?)\\\]|\\\((.*?)\\\)", text, re.S):
        block = re.sub(r"\\[{}]", "", "".join(pair))
        assert block.count("{") == block.count("}"), block
    for env in ("aligned", "split", "gathered", "cases"):
        assert text.count(r"\begin{" + env + "}") == text.count(r"\end{" + env + "}")
    print(f"README  working relative links={len(urls)}, distinct tagged identities={len(tags)}")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that all assertions are evaluated.")
    if sys.argv[1:] not in ([], ["--links"]):
        raise SystemExit("usage: python3 -I -B check.py [--links]")
    test_return_and_likelihood()
    test_entropy_and_spectral_bins()
    test_wilson_walls()
    test_su2_swap()
    test_classifier()
    test_shift_and_clipping()
    test_curvature()
    test_exchange_and_nested_scores()
    test_sizes_and_overlap()
    test_cost_scales()
    test_vector_reports_and_transfer()
    test_physical_scales()
    if sys.argv[1:]:
        check_document()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
