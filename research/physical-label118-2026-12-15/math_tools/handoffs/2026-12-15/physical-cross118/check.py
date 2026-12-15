"""Offline finite checks for the transverse cuts. Run with python3 -I -B."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import ceil, exp, fsum, isclose, log, log1p, pi, prod, sqrt
from pathlib import Path
from random import Random
import re


def bits(*indices):
    return sum(1 << i for i in set(indices))


def close(x, y):
    assert isclose(x, y, rel_tol=2e-10, abs_tol=2e-10), (x, y)


class Law:
    def __init__(self, weights):
        self.w = weights
        self.z = sum(weights)
        self.mass = {}

    def marginal(self, mask):
        if mask not in self.mass:
            tab = defaultdict(int)
            for x, w in enumerate(self.w):
                tab[x & mask] += w
            self.mass[mask] = dict(tab)
        return self.mass[mask]

    def ratios(self, d, e, f=0):
        d, e = d & ~f, e & ~f
        assert not d & e
        de = d | e | f
        full, lawf = self.marginal(de), self.marginal(f)
        df, ef = self.marginal(d | f), self.marginal(e | f)
        rat = {x: Fraction(w * lawf[x & f], df[x & (d | f)] * ef[x & (e | f)])
               for x, w in full.items()}
        assert sum(Fraction(w, 1) / rat[x] for x, w in full.items()) == self.z
        return de, rat

    def tag_entropy(self, tag, cond):
        by_tag = defaultdict(int)
        for x, w in enumerate(self.w):
            by_tag[x & cond, tag(x)] += w
        margin = self.marginal(cond)
        return fsum(w * log(margin[k] / w) for (k, _), w in by_tag.items()) / self.z

    def spectral(self, a, b):
        aa, bb, ab = self.marginal(a), self.marginal(b), self.marginal(a | b)
        m = [[sqrt(ab[i | j] / self.z) for j in bb] for i in aa]
        gram = [[fsum(x*y for x, y in zip(r, s)) for s in m] for r in m]
        xrank = 1 / fsum(x*x for row in gram for x in row)
        v = [1.0] * len(gram)
        for _ in range(400):
            y = [fsum(x*y for x, y in zip(r, v)) for r in gram]
            lo, hi = min(t/s for t, s in zip(y, v)), max(t/s for t, s in zip(y, v))
            if hi - lo < 1e-13:
                break
            scale = max(y)
            v = [t/scale for t in y]
        assert hi - lo < 1e-12
        aheat = 2 / (hi + lo)
        assert aheat <= xrank + 1e-9 and xrank <= aheat**2 + 1e-9
        return aheat, xrank


def read(table, x):
    mask, values = table
    return values[x & mask]


def posterior_identity(law, a, walls, tag):
    """Check C34, including loss of support when the label is given."""
    tests = 0
    for i, w in enumerate(walls, 1):
        last, k = a[i-1], a[i]
        g = law.ratios(last, w, k)
        masks = {k, w, last | k, last | w, last}
        joint = {m: defaultdict(int) for m in masks}
        for x, weight in enumerate(law.w):
            for m in masks:
                joint[m][x & m, tag(x)] += weight
        inverse, change = [], []
        for x, weight in enumerate(law.w):
            u = tag(x)
            by = {m: joint[m][x & m, u] for m in masks}
            post = {m: Fraction(by[m], law.marginal(m)[x & m]) for m in masks}
            inv = Fraction(by[last | k] * by[w], by[last | w] * by[k])
            assert (read(g, x) * inv * post[last | w] * post[k]
                    == post[last | k] * post[w])
            inverse.append(float(inv) * weight)
            change.append(float(post[last] / post[last | k]) * weight)
            tests += 1
        assert max(fsum(inverse), fsum(change)) <= (1 + 1e-12) * law.z
    return tests


def center_cut(law, a, b, wall, seam_a, seam_b, tag_a, tag_b):
    """Flip the B endpoint alone after establishing full Wilson symmetry."""
    assert not (seam_a | seam_b) & wall
    assert not seam_a & ~a and not seam_b & ~b
    mask, h = law.ratios(a, b, wall)
    joint = law.marginal(mask)
    grouped = defaultdict(lambda: [0, 0])
    qsum = total = failed = disagreed = 0.0
    thresholds = (0.125, 0.5, 1.0, 2.0)
    tails, post = [0.0] * len(thresholds), [0.0] * len(thresholds)
    changed = 0
    for x, weight in joint.items():
        y = x ^ seam_b
        assert joint[x ^ seam_a ^ seam_b] == weight
        assert tag_b(y) == tag_b(x)
        assert joint[x] * h[y] == joint[y] * h[x]
        hat = (h[x] + h[y]) / 2
        q = Fraction(weight, law.z) / h[x]
        phat = Fraction(weight + joint[y], 2 * law.z)
        assert q * hat == phat
        changed += int(hat != h[x])
        qsum += float(q)
        total += float(phat)
        grouped[x & wall][int(tag_a(x))] += weight
        if tag_a(x) != tag_b(x):
            failed += float(phat)
            disagreed += float(q)
        for j, eta in enumerate(thresholds):
            if hat <= eta:
                tails[j] += float(q)
            post[j] += float(q) * eta / (eta + float(hat))
    close(qsum, 1.0)
    close(total, 1.0)
    assert changed > 0
    best = 1 - sum(max(row) for row in grouped.values()) / law.z
    assert best <= disagreed + 1e-10
    for eta, tail, posterior in zip(thresholds, tails, post):
        assert disagreed <= tail + failed / eta + 1e-10
        assert tail <= 2 * posterior + 1e-10
    return len(joint), changed, best, disagreed


def geometry():
    shape = (14, 12, 14, 12)
    counts = [0] * 4
    tested = 0
    for x in product(*(range(n) for n in shape)):
        d = [min(a, n-a) for a, n in zip(x, shape)]
        for j in range(4):
            yj = (x[j]+1) % shape[j]
            dy = min(yj, shape[j]-yj)
            upper, lower = d.copy(), d.copy()
            upper[j], lower[j] = max(d[j], dy), min(d[j], dy)
            a = [upper[0] == 0]
            for k in range(1, 4):
                widths = [k] + [k-i+1 for i in range(1, k+1)]
                a.append(all(upper[h] <= widths[h] for h in range(k+1)))
                in_w = upper[k] <= 1
                assert not a[k] or in_w
                assert not (in_w and a[k-1]) or a[k]
                if in_w and not a[k]:
                    assert any(lower[h] >= widths[h] for h in range(k))
                if a[k]:
                    assert upper[0] <= shape[0] // 2 - 4
            for i, v in enumerate(a):
                counts[i] += v
            tested += 1
    assert all(x > 0 for x in counts)
    return tested, counts


def analyze(law, a, b, walls, tag):
    t = [law.ratios(ak, b) for ak in a]
    groups = []
    for i, wall in enumerate(walls, 1):
        last, core = a[i-1], a[i]
        assert not core & ~wall and not last & wall & ~core
        groups.append([law.ratios(last, b, wall), law.ratios(last, wall, core),
                       law.ratios(core, b, last), law.ratios(last, wall, core | b)])
    h = [law.tag_entropy(tag, k) for k in a]
    hw = [law.tag_entropy(tag, k) for k in walls]
    delta = law.tag_entropy(tag, b)
    terminal = law.tag_entropy(tag, 0) - h[-1]
    aheat, xrank = law.spectral(a[0], b)
    sums = [0.0] * 12
    s = [0.0] * 6
    i0 = i3 = jpm = jplus = alpha = direct = 0.0
    thresholds = [1.02, 1.5, 2, 5, 10]
    tails = [[0.0] * 6 for k in thresholds]
    low = [[0] * 4 for _ in range(4)]
    for x, weight in enumerate(law.w):
        prob = weight / law.z
        ts = [read(tt, x) for tt in t]
        rr = [read(y, x) for g in groups for y in g]
        for i in range(3):
            u, v, m, n = rr[4*i:4*i+4]
            assert ts[i] * m * n == ts[i+1] * u * v
        rp = [v for i, v in enumerate(rr) if i % 4 < 2]
        rm = [v for i, v in enumerate(rr) if i % 4 >= 2]
        odds = prod(rp) / prod(rm)
        assert odds == ts[0] / ts[3]
        i0 += prob * log(ts[0])
        i3 += prob * log(ts[3])
        direct += prob / (1 + float(ts[0]))
        alpha += prob / sqrt(ts[0])
        jpm += prob / (1 + float(odds))
        jplus += prob / prod(1 + float(v) for v in rp)
        for j, v in enumerate(rr):
            sums[j] += prob * log(v)
        for j, v in enumerate(rp):
            s[j] += prob / (1 + float(v))
            for k, tail in zip(thresholds, tails):
                if v > k:
                    tail[j] += prob
        cost = fsum(max(0, log(v)) for v in rp)
        for i in range(4):
            for k in range(4):
                if cost <= k / 10 and log(ts[3]) <= i / 10:
                    low[i][k] += weight
    assert min(sums) >= -2e-10
    close(i0 - i3, fsum(v if j % 4 < 2 else -v for j, v in enumerate(sums)))
    for j in range(3):
        hdiff = h[j+1] - h[j]
        assert hdiff <= sums[4*j+1] + min(hw[j], sums[4*j] + delta) + 1e-9
    assert terminal <= i3 + delta + 1e-9
    assert aheat**(-1.5) - 1e-9 <= alpha <= aheat**(-0.5) + 1e-9
    assert 0.5 * alpha**2 <= direct + 1e-9
    assert jpm >= 1 / (16 * aheat**6) - 1e-9
    for i in range(4):
        for k in range(4):
            assert low[i][k] / law.z <= exp((i/10+k/10-log(aheat))/8) + 1e-9
    for k, tail in zip(thresholds, tails):
        for m, sv in zip(tail, s):
            assert sv <= 0.5 + 1e-9
            assert sv <= 1/k + (1-m)/(2-m) + 1e-9
            assert m <= (1-2*sv)/(1-sv) + 4/k + 1e-9
    return (aheat, xrank, i0, i3, jplus, jpm), sums


def wilson():
    # Four-dimensional Z2 Wilson law on 2 x 2 x 1 x 1. The short axes have
    # self-loops. Every oriented elementary square uses the actual edge IDs.
    shape = (2, 2, 1, 1)
    sites = list(product(*(range(n) for n in shape)))
    edges = [(x, j) for x in sites for j in range(4)]
    edge_id = {e: i for i, e in enumerate(edges)}

    def shift(x, j):
        return tuple((z + int(k == j)) % shape[k] for k, z in enumerate(x))

    plaquettes, incident = [], []
    for x in sites:
        for j, k in combinations(range(4), 2):
            ij = [edge_id[e] for e in ((x, j), (shift(x, j), k), (shift(x, k), j), (x, k))]
            mask = 0
            for v in ij:
                mask ^= 1 << v
            plaquettes.append(mask)
            incident.append(bits(*ij))
    # beta=log(2), s=1-g. A common factor makes flat/nonflat weights 4 and 1.
    law = Law([4**sum((x & p).bit_count() % 2 == 0 for p in plaquettes)
               for x in range(1 << len(edges))])

    def plane(j, pos):
        return bits(*(i for i, (x, k) in enumerate(edges) if k != j and x[j] == pos))

    def boundary(mask):
        out = 0
        for face in incident:
            if face & ~mask:
                out |= face & mask
        return out

    a = [plane(0, 0)]
    b = plane(0, 1)
    walls = [plane(j, 0) for j in range(1, 4)]
    for wall in walls:
        a.append(a[-1] & wall)
    assert a[-1] == 0
    allbits = (1 << len(edges)) - 1
    y = [1 << edge_id[x, 2] for x in sites]
    groups = [(y[0], y[3], allbits ^ (y[0] | y[1] | y[3])),
              (allbits ^ (y[0] | y[1] | y[3]), y[0], y[3]),
              (y[0], allbits ^ (y[0] | y[2] | y[3]), y[3])]
    cropped = 0
    for left, right, pin in groups:
        raw = law.ratios(left, right, pin)
        shrink = law.ratios(boundary(left), boundary(right), boundary(pin))
        assert raw[0].bit_count() > shrink[0].bit_count()
        assert any(r != 1 for r in raw[1].values())
        for x in range(len(law.w)):
            assert read(raw, x) == read(shrink, x)
            cropped += 1
    data, _ = analyze(law, a, b, walls, lambda x: bool(x & y[0]))
    seam = [1 << edge_id[(t, 1, 0, 0), 1] for t in range(2)]
    # Under the x twist alone, (x winding, y loop) retains the y loop.
    cut = center_cut(law, a[0], b, walls[0], *seam,
                     lambda x: bool(x & y[1]), lambda x: bool(x & y[3]))
    replicas = wilson_replicas(law, shape, edges)
    return data, cropped, cut, replicas


def asymmetric():
    # Fresh variables entering the overlap make both families of debit terms
    # genuinely nonconstant. The fourth coordinate encodes a noisy copy.
    a = [bits(0, 1, 2, 3), bits(1, 2, 3, 6), bits(2, 6, 7), bits(6, 8)]
    b = bits(4, 5)
    walls = [bits(1, 2, 3, 4, 6, 7), bits(0, 2, 4, 6, 7, 8), bits(1, 3, 5, 6, 8, 9)]
    rng = Random(118)
    count = checked = 0
    for j in range(12):
        weights = [rng.randrange(1, 160) * (1 if (x & bits(0, 2, 4)).bit_count() % 2 else 3+j)
                   for x in range(1024)]
        law = Law(weights)
        def label(x):
            return (x & bits(0, 2)).bit_count() % 2

        _, sums = analyze(law, a, b, walls, label)
        assert all(s > 1e-7 for s in sums)
        checked += posterior_identity(law, a, walls, label)
        count += 1
    return count, checked


def calibrate():
    # Uniform flat winding labels with three independent spatial periods.
    for q in (2, 3, 4, 5):
        counts = defaultdict(int)
        for winding in product(range(q), repeat=4):
            u = winding[1:]
            for i in (1, 2, 3):
                v = tuple(k for j, k in enumerate(winding) if j != i)
                counts[i, v, u[i-1]] += 1
        assert len(counts) == 3*q**4 and set(counts.values()) == {1}
    # Six true high-ratio events can be disjoint, despite comparable means.
    for q in (7, 19, 101, 1009, 10**9):
        high = Fraction(q, 6)
        other = Fraction(5*q, 6*(q-1))
        assert high > 1 > other
        s = (1 / (1+high) + 5 / (1+other)) / 6
        assert abs(s - Fraction(5, 11)) < Fraction(2, q)
        assert (1/high + 5/other) / 6 == 1
    return 4, 5


def repair_permutations():
    group = list(permutations(range(4)))
    where = {v: i for i, v in enumerate(group)}
    mult = [[where[tuple(g[i] for i in k)] for k in group] for g in group]
    n = len(group)
    labels = range(32 * n)
    size = [2 ** ((i // n) % 4) for i in labels]
    size[n] = 4
    p = [[i - i % n + mult[g][i % n] for i in labels] for g in range(n)]
    # Damage one multiplication on the first orbit and one weight on the next.
    p[1][0] = p[1][1]
    pairs = list(product(range(n), repeat=2))
    good = {u for u in labels if all(p[g][p[k][u]] == p[mult[g][k]][u]
                                     for g, k in pairs)}
    assert 0 < len(good) < len(labels)
    assert all(row[u] in good for row in p for u in good)
    for u in set(labels) - good:
        for row in p:
            row[u] = u
    for u in labels:
        orbit = {row[u] for row in p}
        if len({size[v] for v in orbit}) != 1:
            for row in p:
                for v in orbit:
                    row[v] = v
    assert all(sorted(row) == list(labels) for row in p)
    assert all(p[g][p[k][u]] == p[mult[g][k]][u] for g, k in pairs for u in labels)
    packed, seen = defaultdict(list), set()
    for u in labels:
        if u in seen:
            continue
        orbit = {row[u] for row in p}
        seen.update(orbit)
        weight = sum(size[v] for v in orbit)
        assert (n * 8) % weight == 0
        packed[weight].append(orbit)
    groups, leftovers = [], set()
    for j, orbits in packed.items():
        step = (n * 8) // j
        for k in range(0, len(orbits), step):
            batch = set().union(*orbits[k:k+step])
            if k + step <= len(orbits):
                assert sum(size[u] for u in batch) == n * 8
                groups.append(batch)
            else:
                leftovers.update(batch)
    groups[0].update(leftovers)
    assert set().union(*groups) == set(labels)
    assert all(row[v] in group for group in groups for v in group for row in p)
    return len(labels), len(good), len(groups)


def transpose(a):
    return list(zip(*a))


def matmul(a, b):
    cols = transpose(b)
    assert len(a[0]) == len(b)
    return [[sum(s*t for s, t in zip(row, col)) for col in cols] for row in a]


def wilson_replicas(law, shape, edges):
    def section(axis, pos):
        leading = [i for i, (x, t) in enumerate(edges) if x[axis] == pos and t != axis]
        mask = bits(*leading)
        code = {bits(*(i for j, i in enumerate(leading) if index >> j & 1)): index
                for index in range(1 << len(leading))}
        cut = [bits(*(j for j, i in enumerate(leading)
                      if edges[i][1] == t and edges[i][0][t] == shape[t]-1))
               for t in range(4) if t != axis]
        flips = [sum(c*switch for c, switch in zip(cut, switches))
                 for switches in product(range(2), repeat=len(cut))]
        assert len(set(flips)) == 8
        return mask, code, flips

    def table(left, right):
        lmask, lcode, _ = left
        rmask, rcode, _ = right
        data = [[0] * len(rcode) for _ in lcode]
        for x, weight in law.marginal(lmask | rmask).items():
            data[lcode[x & lmask]][rcode[x & rmask]] += weight
        return [[v / law.z for v in row] for row in data]

    def regenerate(tab, flips):
        return [[fsum(row[k ^ f] for f in flips) / len(flips)
                 for k in range(len(row))] for row in tab]

    def stochastic(tab):
        return [[v / fsum(row) for v in row] for row in tab]

    a, b, s, t = (section(i, j) for i, j in product(range(2), repeat=2))
    jx, jy = table(a, b), table(s, t)
    common = table(a, s)
    assert (a[0] & s[0]).bit_count() == 2
    assert sum(v > 0 for row in common for v in row) == 2**10
    tx = stochastic(transpose(common))
    px, py = list(map(fsum, jx)), list(map(fsum, jy))
    results = []
    for average in (False, True):
        hx = regenerate(jx, b[2]) if average else jx
        hy = regenerate(jy, t[2]) if average else jy
        kx, ky = stochastic(hx), stochastic(hy)
        turn = matmul(tx, kx)
        cross = matmul(transpose(turn), matmul(hy, turn))
        angle = matmul(transpose(kx), matmul(common, ky))
        delta, tv, info = [], [], []
        for i, row in enumerate(cross):
            close(fsum(row), px[i])
            close(fsum(angle[i]), px[i])
            for j, q in enumerate(row):
                p = hx[i][j]
                close(p, hx[j][i])
                close(q, cross[j][i])
                assert min(p, q, angle[i][j]) > 0
                delta.append((p-q)**2 / (2*(p+q)))
                tv.append(abs(p-q)/2)
                info.append(angle[i][j] * log(angle[i][j]/(px[i]*py[j])))
        d, dist, mutual = fsum(delta), fsum(tv), fsum(info)
        assert dist**2 <= d + 1e-12 <= dist + 2e-12
        assert 0 < mutual <= min(-fsum(u*log(u) for u in law1) for law1 in (px, py))
        results.extend((d, mutual))
    return results


def replica_checks():
    """Two independent payloads per hidden label, with arbitrary cross correlations."""
    rng = Random(780)
    trials = 0
    for case in range(12):
        size = 2 + case % 4
        n = 2 * size
        cells = list(product(range(n), repeat=2))
        raw = [[rng.randrange(1, 41) * (int(x//2 == y//2) if case < 4 else 1)
                for y in range(n)] for x in range(n)]
        mass = sum(map(sum, raw))
        law = [[Fraction(a, mass) for a in row] for row in raw]
        px, py = list(map(sum, law)), list(map(sum, transpose(law)))
        tx = [[law[x][y] / py[y] for x in range(n)] for y in range(n)]
        labels = range(size)
        mu, nu = ([p[2*i] + p[2*i+1] for i in labels] for p in (px, py))
        joint = [[sum(law[2*i+a][2*j+b] for a, b in product(range(2), repeat=2))
                  for j in labels] for i in labels]
        gamma = [[sum(joint[i][j] * joint[k][j] / nu[j] for j in labels)
                  for k in labels] for i in labels]
        miss = 1 - sum(max(joint[i][j] for i in labels) for j in labels)
        loss = 1 - sum(gamma[i][i] for i in labels)
        ideal = sum(mu[i] * (mu[i] - gamma[i][i]) / (mu[i] + gamma[i][i]) for i in labels)
        assert miss <= loss <= 2 * miss and loss/2 <= ideal <= loss
        info = fsum(float(joint[i][j]) * log(joint[i][j]/(mu[i]*nu[j]))
                    for i, j in product(labels, repeat=2) if joint[i][j])
        for error in (Fraction(0), Fraction(1, 101), Fraction(1, 5)):
            def regenerate(p, marg):
                return [[error*p[v] + (1-error)*int(u//2 == v//2)*p[v]/marg[v//2]
                         for v in range(n)] for u in range(n)]

            kx, ky = regenerate(px, mu), regenerate(py, nu)
            hx = [[px[x]*w for w in kx[x]] for x in range(n)]
            hy = [[py[y]*w for w in ky[y]] for y in range(n)]
            turn = matmul(tx, kx)
            cross = matmul(transpose(turn), matmul(hy, turn))
            angle = matmul(transpose(kx), matmul(law, ky))
            assert list(map(sum, cross)) == px == list(map(sum, angle))
            assert list(map(sum, transpose(angle))) == py
            delta = 1 - 2 * sum(hx[i][j] * cross[i][j] / (hx[i][j] + cross[i][j])
                                for i, j in cells if hx[i][j])
            assert abs(delta-ideal) <= 16 * error
            cutoff = log(size)
            score = 0.0
            for x, y in cells:
                if not error:
                    i, j = x//2, y//2
                    assert cross[x][y] == gamma[i][j] * px[x] * px[y] / (mu[i]*mu[j])
                    assert angle[x][y] == joint[i][j] * px[x] * py[y] / (mu[i]*nu[j])
                r = float(angle[x][y] / (px[x]*py[y]))
                score += float(angle[x][y]) * (log1p(r) - log1p(r / size))
            if not error:
                original_score = score
                assert delta == ideal
                assert abs(score-info) <= log(2) + 2/exp(1)
            assert abs(score-original_score) <= 4 * float(error) * cutoff + 1e-10
            trials += 1
    return trials


def theta(s):
    # Sum directly, independent of the Poisson transformation in the text.
    return 1 + 2 * fsum(exp(-pi*s*k*k) for k in range(1, 1 + ceil(sqrt(44/(pi*s)))))


def oscillators(scaled, rho):
    box = range(-13, 14)
    return exp(-6 * fsum(log1p(-exp(-2*pi*rho*sqrt(
        fsum((k*a)**2 for k, a in zip(indices, scaled)))))
        for indices in product(box, repeat=len(scaled)) if any(indices)))


def photons():
    rho, g, z = 0.5, 1.25, 1
    answer = []
    for x, y in ((48, 48), (96, 96), (48, 2), (96, 2)):
        trace, target = [], []
        for k in (1, 2, 3):
            r = rho * k
            osc = oscillators((1.0, x/y, x/z), r)
            flux = prod((theta(r*g**2*a*a/(y*z)) * theta(r*a*a/(g**2*y*z)))**3
                        for a in (x, y, z))
            trace.append(osc * flux)
            if y == x:
                target.append(oscillators((1, 1), r) * (x/(r*z))**3)
            else:
                target.append(oscillators((1,), r) * prod(
                    (theta(r*g**2*s) * theta(r*s/g**2))**3 for s in (y/z, z/y)))
            close(trace[-1], target[-1])
        rank = trace[0]**2 / trace[1]
        excess = trace[0] * trace[2] / trace[1]**2 - 1
        close(rank, target[0]**2 / target[1])
        close(excess, target[0] * target[2] / target[1]**2 - 1)
        assert excess > (64/27 - 1 if y == x else 0)
        answer.append((rank, excess))
    close(answer[1][0], 8 * answer[0][0])
    close(answer[3][0], answer[2][0])
    return answer


def ising_chains():
    # beta=log(2), fields from {-6,0,6} times beta. Clear a common denominator.
    # Test all paths of length six by positive 2 x 2 transfer matrices.
    tested = 0
    for fields in product((-6, 0, 6), repeat=7):
        def diag(j, spin):
            return 1 << (6 + fields[j] * spin)

        signs = (-1, 1)
        mat = [[diag(0, a) if a == b else 0 for b in signs] for a in signs]
        for j in range(1, len(fields)):
            mat = [[diag(j, b) * sum(mat[u][v] * (4 if b == c else 1)
                                     for v, c in enumerate(signs)) for b in signs]
                   for u in range(2)]
        rows = [sum(r) for r in mat]
        cols = [sum(c) for c in zip(*mat)]
        norm = sum(rows)
        det = mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
        assert det == 15**6 * 2**(12 * 7)
        dot = mat[0][0] - mat[0][1] - mat[1][0] + mat[1][1]
        assert dot * norm - (rows[1]-rows[0]) * (cols[1]-cols[0]) == 4 * det
        # Compare to an independent law with two deliberately different means.
        l1_num = sum(abs(15*mat[i][j] - norm*(1, 2)[i]*(3, 2)[j])
                     for i, j in product(range(2), repeat=2))
        assert 4 * det * 30 <= 6 * l1_num * norm
        tested += 1
    return tested


def links():
    doc = Path(__file__).with_name("README.md")
    targets = re.findall(r"\]\(([^)\s]+)\)", doc.read_text(encoding="utf-8"))
    local = 0
    for ref in targets:
        if ref.startswith(("https://", "http://")):
            continue
        assert (doc.parent / ref.split("#", 1)[0]).is_file(), ref
        local += 1
    return local, len(targets) - local


def main():
    print("geometry_edges_and_sections", *geometry())
    data, cropped, cut, replicas = wilson()
    print("wilson_A_X_I0_I3_Jplus_Jsigned", *(f"{v:.9f}" for v in data))
    print("exact_cropped_ratios", cropped)
    print("one_endpoint_center_counts_and_errors", *cut)
    print("wilson_replica_delta_info_plain_center", *(f"{v:.9f}" for v in replicas))
    print("asymmetric_laws_and_posterior_identities", *asymmetric())
    print("winding_and_six_event_controls", *calibrate())
    print("permutation_repair", *repair_permutations())
    print("replica_and_information_controls", replica_checks())
    for rank, excess in photons():
        print("maxwell_X_and_V_over_X", f"{rank:.9f}", f"{excess:.9f}")
    print("ising_paths", ising_chains())
    print("local_links_external_links_skipped", *links())
    print("all checks passed")


if __name__ == "__main__":
    main()
