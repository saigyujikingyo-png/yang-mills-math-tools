"""Independent finite checks for DE1--85 and selected CN identities. Read-only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import exp, expm1, fsum, log, log1p, pi, cos, sin, sqrt
from pathlib import Path
from random import Random
import re


def close(x, y, tol=4e-11):
    assert abs(x - y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def binary_entropy(x):
    return -x * log(x) - (1 - x) * log1p(-x) if 0 < x < 1 else 0.0


class Law:
    """An exact unnormalised finite table, indexed by one-character names."""

    def __init__(self, labels, table):
        self.labels = labels
        self.table = table
        self.total = sum(table.values())
        self.cache = {}
        assert len(set(labels)) == len(labels)
        assert all(v > 0 and len(t) == len(labels) for t, v in table.items())

    def weights(self, t, subset):
        subset = "".join(sorted(set(subset)))
        if subset not in self.cache:
            pos = tuple(self.labels.index(a) for a in subset)
            lookup = {u: tuple(u[i] for i in pos) for u in self.table}
            groups = Counter()
            for u, w in self.table.items():
                groups[lookup[u]] += w
            self.cache[subset] = {u: groups[lookup[u]] for u in self.table}
        return self.cache[subset][t]

    def prob(self, t, u, given=""):
        return F(self.weights(t, given + u), self.weights(t, given))

    def ratio(self, t, u, v, given=""):
        return self.prob(t, u, given + v) / self.prob(t, u, given)

    def average(self, f):
        return sum(w * f(t) for t, w in self.table.items()) / self.total

    def info(self, u, v, given=""):
        return self.average(lambda t: log(self.ratio(t, u, v, given)))


def separators():
    """DE4, DE7, DE8 and DE32. Neither conditional tail is taken on a foreign law."""
    cases = rows = noisy = changed = 0
    for k, leak in product((2, 3, 7), (1, 2, 9)):
        table = {}
        for t in product(range(2), repeat=7):
            a, f, x, p, y, g, j = t
            left = k ** ((a == x) + (f == (a ^ x)))
            ring = 2 ** (x == p) * 3 ** (y == p) * k ** (x == y)
            right = 3 ** (j == y) * 2 ** (g == (j ^ y))
            table[t] = left * ring * right * leak ** (a == (g ^ j))
        law = Law("afxpygj", table)
        hs = {}
        for t in law.table:
            q = law.ratio(t, "afx", "ygj", "p")
            inc = law.ratio(t, "a", "j", "pfg")
            parts = (law.ratio(t, "f", "ygj", "p"),
                     law.ratio(t, "afx", "g", "pf"),
                     law.ratio(t, "a", "ygj", "pfgj"),
                     law.ratio(t, "afx", "ygj", "pfga"))
            assert q == inc * parts[0] * parts[1] * parts[2] * parts[3]
            h = q / law.ratio(t, "x", "y", "p")
            assert h == law.ratio(t, "af", "ygj", "xp") * law.ratio(t, "x", "gj", "yp")
            assert h == law.prob(t, "afgj", "pxy") / (
                law.prob(t, "af", "xp") * law.prob(t, "gj", "yp"))
            if leak == 1:
                assert h == 1
            hs[t] = h
            rows += 1
        kl = law.average(lambda t: log(hs[t]))
        ci = law.info("af", "pygj", "x") + law.info("gj", "pafx", "y")
        assert -1e-12 <= kl <= ci + 1e-12
        tv = law.average(lambda t: max(F(), 1 - 1 / hs[t]))
        assert float(2 * tv * tv) <= kl + 1e-12
        for threshold in (F(5, 4), F(3, 2), F(2)):
            assert law.average(lambda t: F(hs[t] > threshold)) * (1 - 1 / threshold) <= tv
        changed += int(tv > 0)
        # Raw label Z = a, remote target J = j, coarse output x.
        raw = law.average(lambda t: F(t[0] == t[6]))
        sample = law.average(lambda t: law.prob(t, "j", "x") if t[0] == t[6]
                             else 1 - law.prob(t, "j", "x"))
        assert abs(float(raw - sample)) <= sqrt(max(0, law.info("a", "j", "x")) / 2) + 1e-12
        # Give the full layer x an additional noisy output, then bin away x itself.
        nt = {}
        for t, w in table.items():
            for out in (0, 1):
                nt[t + (out,)] = w * (k if out == t[2] else 1)
        nl = Law("afxpygjb", nt)
        assert nl.info("af", "ygj", "b") <= (
            nl.info("af", "ygj", "x") + nl.info("af", "x", "b") + 1e-12)
        noisy += 1
        # Pair of windows with a controlled non-Markov perturbation.
        pair = {}
        for t in product(range(2), repeat=7):
            a, b, e, f, x, y, c = t
            pair[t] = (k ** ((a == e) + (b == f) + (a == x) + (b == y))
                       * 3 ** ((x == c) + (y == c)) * 2 ** (e == f)
                       * leak ** (a == (b ^ c)))
        z = Law("abefxyc", pair)
        qp = {}
        for t in pair:
            local = z.prob(t, "a", "ex") * z.prob(t, "b", "fy")
            p = z.prob(t, "ab", "efxyc")
            qp[t] = p / local
            assert qp[t] == z.ratio(t, "a", "fyc", "ex") * z.ratio(t, "b", "exca", "fy")
            if leak == 1:
                assert qp[t] == 1
            rows += 1
        kl = z.average(lambda t: log(qp[t]))
        close(kl, z.info("a", "fyc", "ex") + z.info("b", "exca", "fy"))
        assert z.average(lambda t: 1 / qp[t]) == 1
        tv = z.average(lambda t: max(F(), 1 - 1 / qp[t]))
        assert float(2 * tv * tv) <= kl + 1e-12
        # Test the own-measure numerator bound and the product reference denominator.
        for v in ("xy", "xyc"):
            for field, end in (("a", "e"), ("b", "f"), ("ab", "ef")):
                numerator = F()
                for t, w in pair.items():
                    pred = F(1)
                    for letter, inputs in zip("ab", ("ex", "fy")):
                        if letter in field:
                            pred *= z.prob(t, letter, inputs)
                    numerator += w * pred / z.prob(t, field, end + v)
                assert numerator == z.total
        cases += 1
    # A tail on the wrong law can be almost certain even with a finite positive table.
    p, q, pred = F(1, 1000), F(999, 1000), F(1, 2)
    assert p / pred < F(1, 100) and q > F(99, 100)
    print("DE4,7,8,32  tables", cases, "atoms", rows, "noisy bins", noisy,
          "nonzero CMI perturbations", changed)


def geometry():
    """Cut a four-dimensional lattice at two boundaries. Every plaquette is local."""
    n = 11
    bounds = ((4, 7), (1, 10))
    vec = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))

    def add(p, d):
        return tuple(a + b for a, b in zip(p, vec[d]))

    def locate(p, d):
        # Edge midpoint in doubled coordinates. Closed cells meet on tangent edges.
        q = tuple(2 * a + b for a, b in zip(p, vec[d]))
        r = max(abs(t - 11) for t in q)
        for j, (lo, hi) in enumerate(bounds):
            if all(2 * lo < v < 2 * hi for v in q):
                return j * 2 - 2, r
            if all(2 * lo <= v <= 2 * hi for v in q):
                return j * 2 - 1, r
        return 2, r

    edges = {}
    faces = 0
    for p in product(range(n + 1), repeat=4):
        for d in range(4):
            if p[d] < n:
                edges[p, d] = locate(p, d)
    classes = Counter(x for x, _ in edges.values())
    assert set(classes) == set(range(-2, 3))
    for (p, d), (j, radius) in edges.items():
        if p[0] == 5 and d != 0 and all(5 <= v < 6 for v in p[1:]):
            assert j == -2
        if j in (-1, 1):
            assert radius == (3 if j == -1 else 9)
        for e in range(d + 1, 4):
            if p[e] == n:
                continue
            labels, radii = zip(edges[p, d], edges[p, e], edges[add(p, e), d],
                                edges[add(p, d), e])
            assert max(labels) - min(labels) <= 1
            assert max(radii) - min(radii) <= 2
            faces += 1
    assert faces == 6 * n**2 * (n + 1)**2
    print("DE6,14,30   lattice edges", len(edges), "plaquettes", faces,
          "wall sizes", classes[-1], classes[1])


def z2_ring():
    """Two radial layers of Z2 Wilson plaquettes around a three-link circle."""
    spin = (-1, 1)
    wall = list(product(spin, repeat=3))

    def local(x, z, u):
        w = 1
        for i in range(3):
            w *= 5 if x[i] * u[(i + 1) % 3] * z[i] * u[i] == 1 else 1
        return w

    calls = ratios = active = words = ranktests = 0
    residual = 0.0
    for pu, pv in product(spin, repeat=2):
        k = {}
        for x, y in product(wall, repeat=2):
            k[x, y] = sum(local(x, z, (pu, *u)) * local(y, z, (pv, *v))
                          for z in wall for u in product(spin, repeat=2)
                          for v in product(spin, repeat=2))
            calls += 8 * 4 * 4
        raw = {(x, y): k[x, y] * (5 + sum(x)) * (4 - sum(y)) for x, y in k}
        law = Law("xy", raw)
        for q in (None, *product(spin, repeat=2)):
            def aa(x):
                return 1 if q is None else (3 if x[0] == q[0] else 1)

            def bb(y):
                return 1 if q is None else (4 if y[1] * q[0] == q[1] else 1)

            d = 1 if q is None else 4 * 5
            tilted = {(x, y): w * aa(x) * bb(y) for (x, y), w in raw.items()}
            z = Law("xy", tilted)
            pword = F(z.total, d * law.total)
            rn = {t: z.ratio(t, "x", "y") for t in k}
            for t in k:
                x, y = t
                ea = F(sum(raw[u, y] * aa(u) for u in wall), law.weights(t, "y"))
                eb = F(sum(raw[x, v] * bb(v) for v in wall), law.weights(t, "x"))
                assert law.ratio(t, "x", "y") / rn[t] == ea * eb / (d * pword)
                assert ea * eb <= d
                words += 1
            # DE17 with a two-letter report from the inner wall.
            qlaw = Law("xyb", {(x, y, x[0]): w for (x, y), w in tilted.items()})
            approx = {(x, y): qlaw.prob((x, y, x[0]), "x") *
                      qlaw.prob((x, y, x[0]), "y", "b") for x, y in k}
            assert sum(approx.values()) == 1
            tv = sum(max(F(), z.prob(t, "xy") - approx[t]) for t in k)
            for threshold in (F(5, 4), F(3), F(5), F(8)):
                hit = z.average(lambda t: F(rn[t] >= threshold))
                assert float(hit - tv) <= sqrt(2 / float(threshold)) + 1e-12
                ranktests += 1
            overlap = inv = F()
            for (x, y), (a, b) in product(k, repeat=2):
                ratio = F(k[x, y] * k[a, b], k[x, b] * k[a, y])
                assert ratio == rn[x, y] * rn[a, b] / (rn[x, b] * rn[a, y])
                mass = F(tilted[x, y] * tilted[a, b], z.total**2)
                inv += mass / ratio
                overlap += mass * min(F(1), 1 / ratio)
                active += int(ratio != 1)
                ratios += 1
            assert inv == 1 and 0 < overlap < 1
            # A restricted protocol keeps a rectangular support in both coordinates.
            restricted = {(x, y): w for (x, y), w in raw.items()
                          if x[0] == pu and y[1] * pu == pv}
            assert len(restricted) == 16
            # Integrate the mixed derivative of log of a bilinear interpolation.
            # Here the weight is affine by rows and columns; only the calculus is tested.
            x, a, y, b = wall[0], wall[1], wall[4], wall[5]
            A, B = k[a, b], k[x, b] - k[a, b]
            C, D = k[a, y] - k[a, b], k[x, y] - k[x, b] - k[a, y] + k[a, b]
            goal = log(F(k[x, y] * k[a, b], k[x, b] * k[a, y]))
            steps = 64
            area = fsum((A * D - B * C) / (A + B * t + C * s + D * t * s)**2
                        for i in range(steps) for j in range(steps)
                        for t, s in [((i + .5) / steps, (j + .5) / steps)]) / steps**2
            residual = max(residual, abs(area - goal))
    assert active and residual < 0.005
    print("DE11-17     Z2 ring fills", calls, "tilted pairs", words, "swaps", ratios,
          "nontrivial", active, "rank tests", ranktests, "area error %.2g" % residual)



def matching():
    permanent_cases = assignments = scaled_cases = 0
    for n in (2, 3):
        indices = range(n)
        for strength in (1, 11, 100):
            k = {(x, y): (strength if x == y else 1 + (x + 2 * y) % 3)
                 for x, y in product(indices, repeat=2)}
            joint = {(x, y): (x + 2) * (5 - y) * k[x, y] for x, y in k}
            for r in (2, 3):
                orders = list(permutations(range(r)))
                for x in product(indices, repeat=r):
                    for y in product(indices, repeat=r):
                        def permutation_weights(mat):
                            out = []
                            for order in orders:
                                v = 1
                                for i, j in enumerate(order):
                                    v *= mat[x[i], y[j]]
                                out.append(v)
                            return out
                        a, b = permutation_weights(k), permutation_weights(joint)
                        assert all(u * sum(b) == v * sum(a) for u, v in zip(a, b))
                        assert sum(u*u for u in a) >= (2 * max(a) - sum(a)) * sum(a)
                        row_product = 1
                        for s in x:
                            row_product *= sum(k[s, t] for t in y)
                        assert sum(a) <= row_product
                        permanent_cases += 1
                        assignments += len(a)
    # Positive matrices with many high pairs, including a few bad pairs to be pruned.
    for n in (4, 8, 16, 32):
        diag = n**7
        mat = {(i, j): diag if i == j else 1 + ((7 * i + j) % 5)
               for i, j in product(range(n), repeat=2)}
        mat[1, 2] = mat[2, 0] = diag
        keep = [i for i in range(n)
                if sum(mat[i, j] for j in range(n) if i != j) < diag // n
                and sum(mat[j, i] for j in range(n) if i != j) < diag // n]
        assert keep == list(range(3, n))
        a = {(i, j): F(mat[i, j], mat[i, i]) for i, j in product(keep, repeat=2)}
        row = max(sum(a[i, j] for j in keep if j != i) for i in keep)
        col = max(sum(a[j, i] for j in keep if j != i) for i in keep)
        assert row < F(1, n) and col < F(1, n)
        assert all(F(2, 3) * a[i, i] > F(4, 3) * row for i in keep)
        scaled_cases += 1
    print("DE19-21     matrices", permanent_cases, "permutations", assignments,
          "pruned examples", scaled_cases)


def hash_table(hbits, b, tau, first, mode):
    """Uniform J, possibly corrupted local J'. Its two chunks are revealed in sequence."""
    size = 1 << hbits
    m = 2
    assert m * (b + tau + 1) <= hbits - 1
    last = hbits - first
    chunks = [(n >> last, n % (1 << last)) for n in range(size)]
    weights = ((0, 10),) if mode == 0 else ((0, 9), (mode, 1))
    posts = defaultdict(Counter)
    atoms = []
    for j in range(size):
        for mask, prob in weights:
            a = chunks[j ^ mask]
            atoms.append((j, a, prob))
            for i in range(3):
                posts[a[:i]][j] += prob
    totals = {s: sum(v.values()) for s, v in posts.items()}
    candidates = {}
    for a, row in posts.items():
        if not a:
            continue
        prior = posts[a[:-1]]
        entries = []
        for r in range(tau + 1, hbits + 1):
            cand = [j for j, w in row.items() if (w << (r - tau)) >= totals[a]
                    and (prior[j] << (r + b)) <= totals[a[:-1]]]
            assert len(cand) <= 1 << (r - tau)
            if cand:
                entries.append((r, cand))
        candidates[a] = entries
    return size, chunks, posts, totals, candidates, atoms


def affine_values(rng, size, bits):
    mask = [rng.randrange(size) for _ in range(bits)]
    shift = rng.randrange(1 << bits)
    return [shift ^ sum(((v & m).bit_count() % 2) << i for i, m in enumerate(mask))
            for v in range(size)]


def scan(fvals, hbits, candidates, j, a):
    for i in (1, 2):
        for r, cand in candidates[a[:i]]:
            key = fvals[j] >> (hbits - r)
            same = [c for c in cand if fvals[c] >> (hbits - r) == key]
            if len(same) == 1:
                return (a[:i-1], i, r, key), same[0]
    return None, None


def decoding():
    rng = Random(873512)
    cases = selections = stop2 = fake = censored = nonuniform = rectangles = 0
    v, d = 0, 1
    for hbits, b, tau, first in ((7, 1, 1, 3), (9, 2, 1, 4), (11, 2, 2, 5)):
        for error in (0, 1, 1 << (hbits - 1)):
            size, chunks, posts, totals, candidates, atoms = hash_table(
                hbits, b, tau, first, error)
            for index in range(10):
                fvals = affine_values(rng, size, hbits)
                cache = defaultdict(Counter)
                correct = defaultdict(Counter)
                used = Counter()
                fails = bad = 0
                false_hits = 0
                for j, a, prob in atoms:
                    h, declared = scan(fvals, hbits, candidates, j, a)
                    high = 2 * posts[a][j] >= totals[a]
                    possible = any(j in cand for i in (1, 2) for _, cand in candidates[a[:i]])
                    assert not high or possible
                    if h is None:
                        fails += prob
                        if high:
                            assert any((fvals[y] >> (hbits - r)) == (fvals[j] >> (hbits - r))
                                       for i in (1, 2) for r, li in candidates[a[:i]]
                                       if j in li for y in li if y != j)
                        continue
                    prefix, i, r, bits = h
                    assert fvals[j] >> (hbits - r) == bits
                    cache[h][j] += prob
                    used[h] += prob
                    selections += 1
                    stop2 += (i == 2)
                    if j == declared:
                        correct[h][j] += prob
                        assert (posts[prefix][j] << (r + b)) <= totals[prefix]
                    else:
                        assert fvals[declared] >> (hbits - r) == bits
                        bad += prob
                        fake += 1
                        false_hits += 1
                assert sum(used.values()) + fails == totals[()]
                small_mass = 0
                for h in cache:
                    prefix, i, r, _ = h
                    if (used[h] << (r + v)) < totals[prefix]:
                        small_mass += used[h]
                        censored += 1
                    else:
                        for j, w in correct[h].items():
                            assert (w << (b - v)) <= used[h]
                    nonuniform += int(len(set(cache[h].values())) > 1)
                assert small_mass <= F(2 * hbits, 1 << v) * totals[()]
                # The protocol can examine longer prefixes at earlier indices.
                # Hold a successful cache fixed and exhaust the full product,
                # including local and remote inputs that never co-occur in the law.
                if hbits == 7 and index < 3:
                    graph = defaultdict(set)
                    for j in range(size):
                        for a in chunks:
                            h, _ = scan(fvals, hbits, candidates, j, a)
                            if h is None:
                                continue
                            prefix, i, _, _ = h
                            assert prefix == a[:i-1]
                            graph[h].add((j, a[i-1]))
                    for edges in graph.values():
                        js = {t[0] for t in edges}
                        aa = {t[1] for t in edges}
                        assert len(js) * len(aa) == len(edges)
                        rectangles += 1
                if hbits >= 9:
                    def cost(g):
                        excess = 0
                        for h, row in cache.items():
                            c = sum(w for j, w in row.items() if g[j] == 0)
                            excess += abs(2 * c - used[h])
                        return excess / (2 * totals[()])
                    # A finite search checks actual extraction, separately from the proof.
                    best = min(cost(affine_values(rng, size, d)) for _ in range(6))
                    bound = .5 * 2 ** (-(b - v - d) / 2)
                    assert best <= (bad + small_mass) / totals[()] + bound + 1e-12
                cases += 1
    assert stop2 and fake and rectangles
    print("DE22-26,28  hash trials", cases, "success atoms", selections,
          "second block", stop2, "false", fake, "low-mass caches", censored,
          "unequal weights", nonuniform, "rectangles", rectangles)


def signs():
    # Pairwise-independent affine extraction second moments, with subprobabilities.
    trials = 0
    for hbits, dbits in ((2, 1), (3, 1), (3, 2)):
        n, d = 1 << hbits, 1 << dbits
        q = [F(1 + ((j + 5) % 3), 4 * n) for j in range(n)]
        mass = sum(q)
        second = F()
        number = 0
        for masks in product(range(n), repeat=dbits):
            for bias in range(d):
                row = [F()] * d
                for j in range(n):
                    val = sum(((j & mask).bit_count() % 2) << k for k, mask in enumerate(masks))
                    row[bias ^ val] += q[j]
                second += sum((v - mass / d)**2 for v in row)
                number += 1
        assert second / number == (1 - F(1, d)) * sum(v*v for v in q)
        trials += number
    checked = 0
    for n in (4, 8):
        for q in (1, 2, 3):
            for skew in (1, 3, 6):
                mat = [[(skew if j == 0 else 1) * (1 + (2 * i + j) % 3)
                        for j in range(n)] for i in range(q)]
                total = sum(map(sum, mat))
                bias = sum(max(F(), sum(F(mat[i][a], total) for i in range(q)) - F(1, n))
                           for a in range(n))
                advantage = F()
                for sig in product((-1, 1), repeat=n):
                    advantage += sum(abs(sum(s * v for s, v in zip(sig, row))) for row in mat)
                    checked += 1
                advantage /= 2 * (1 << n) * total
                assert float(advantage - bias) <= .5 * sqrt(q / n) + 1e-12
    print("DE26,27     affine maps", trials, "post-report signs", checked)


def heatbath():
    # Binary Markov chain, endpoint correlation r**d. The sum of all spins is
    # a test function for the second eigenvalue of the single-spin heat bath.
    tests = 0
    for d, r in product((1, 2, 3, 5, 7), (F(3, 5), F(9, 10), F(99, 100))):
        z = {}
        for x in product((-1, 1), repeat=d+1):
            w = F(1, 2)
            for i in range(d):
                w *= (1 + r * x[i] * x[i+1]) / 2
            z[x] = w
        assert sum(z.values()) == 1
        assert sum(w * x[0] * x[d] for x, w in z.items()) == r**d
        var = sum(w * sum(x)**2 for x, w in z.items())
        energy = F()
        for x, w in z.items():
            for i in range(d+1):
                flip = x[:i] + (-x[i],) + x[i+1:]
                energy += w * (2 * z[flip] / (z[flip] + w))**2
        assert energy / var <= 18 * (1 - r**d) / (d*d * r**d)
        tests += 1
    print("DE29,30     heat bath Rayleigh tests", tests)



def gf_rank(rows):
    pivot = {}
    for row in rows:
        while row:
            i = row.bit_length()
            if i not in pivot:
                pivot[i] = row
                break
            row ^= pivot[i]
    return len(pivot)


def full_size_codes():
    # Each row calculation covers all 2**H equiprobable labels without enumerating.
    # A1 reveals high bits of J. The second block reveals the remaining bits.
    rng = Random(5481013)
    checks = []
    for d in (8, 12, 16):
        m, tau, v, b = 2, 32*d, 32*d, 97*d
        hbits = 132*m*d + 1
        eta = F(2*m*hbits, 1 << tau) + F(m*hbits, 1 << v) + F(1, 2 << (32*d))
        assert eta <= F(1, 1 << (30*d))
        for first in ((hbits - 1) // 2, 20*d):
            last = hbits - first
            if first >= tau + b:
                # First posterior support is a translate of the low-bit subspace.
                i, r = 1, last + tau
                assert last > 0 and r <= hbits - b
                previous = []
            else:
                i, r = 2, tau + 1
                assert last + tau > hbits - b and r <= last - b
                previous = [1 << j for j in range(last, hbits)]
            prefix = [rng.getrandbits(hbits) for _ in range(r)]
            if i == 1:
                assert gf_rank([w & ((1 << last) - 1) for w in prefix]) == last
            report = [rng.getrandbits(hbits) for _ in range(d)]
            rank = gf_rank(previous + prefix)
            assert gf_rank(previous + prefix + report) == rank + d
            checks.append((hbits, i, d))
    print("DE23-26     exact subspace tests", len(checks), "largest H", max(x[0] for x in checks))


def transfer():
    """A positive symmetric semigroup with nonuniform diagonal and rational powers."""
    cases = pairs = arcs = 0
    max_res = 0
    for rate in (F(1, 7), F(2, 5), F(3, 4), F(13, 14)):
        vec = (F(1, 3), F(2, 3), F(2, 3))
        states = range(3)

        @lru_cache(maxsize=None)
        def s(j, x, y):
            return (rate**j) * int(x == y) + (1 - rate**j) * vec[x] * vec[y]

        def trace(j):
            return 1 + 2 * rate**j

        def c(j, x, y):
            return float(s(j, x, y)) / sqrt(s(j, x, x) * s(j, y, y))

        for k in (4, 5, 6, 7, 8, 11):
            for r in range(1, k // 2 + 1):
                j = 2 * r
                prior = [s(k, x, x) / trace(k) for x in states]
                assert sum(prior) == 1
                mean = 0.0
                yset = [(a, b) for a, b in product(states, repeat=2) if s(k-j, a, b) > 0]
                post = {}
                for x in states:
                    post[x] = {(a, b): s(r, x, a) * s(k-j, a, b) * s(r, b, x) / s(k, x, x)
                               for a, b in yset}
                    assert sum(post[x].values()) == 1
                    arcs += len(yset)
                for x, y in product(states, repeat=2):
                    d = sqrt((s(j-1, x, x) * s(j-1, y, y)) / (s(j, x, x) * s(j, y, y)))
                    assert 1 - c(j, x, y) <= d * (1 - c(j-1, x, y)) + 1e-12
                    mean += float(s(1, x, y) * s(k-1, x, y) / trace(k)) * (1 - c(j, x, y))
                    tv = sum(abs(post[x][a] - post[y][a]) for a in yset) / 2
                    bound = 4 * sqrt(max(0, 2 * (1 - c(j, x, y)))) * float(s(j, x, x) / s(k, x, x))
                    assert float(tv) <= bound + 1e-12
                    pairs += 1
                assert mean <= 4 * (trace(j-1) - trace(j)) / trace(k) + 1e-12
                assert sum(prior[x] * s(j, x, x) / s(k, x, x) for x in states) == trace(j) / trace(k)
                q0 = {(a, b): sqrt(s(r, a, a) * s(r, b, b)) * float(s(k-j, a, b))
                      for a, b in yset}
                z = sum(q0.values())
                assert z <= trace(r) + 1e-12
                q0 = {a: p / z for a, p in q0.items()}
                m2 = sum(float(prior[x] * post[x][a]**2) / q0[a]
                         for x, a in product(states, yset))
                assert m2 <= float(trace(r)**2 / trace(k)) + 1e-12
                # H is sent through an asymmetric stochastic encoder, independent given X.
                channel = ((F(2, 3), F(1, 3)), (F(1, 5), F(4, 5)), (F(3, 4), F(1, 4)))
                epsilon = F()
                kl = delta = 0.0
                for h in (0, 1):
                    mass = [prior[x] * channel[x][h] for x in states]
                    avg = {a: sum(mass[x] * post[x][a] for x in states) / sum(mass) for a in yset}
                    for x, a in product(states, yset):
                        p, q = post[x][a], avg[a]
                        epsilon += mass[x] * abs(p - q) / 2
                        kl += float(mass[x] * p) * log(p / q)
                        delta += float(mass[x]) * (float(p) * log(float(p) / q0[a]) -
                                                  float(q) * log(float(q) / q0[a]))
                max_res = max(max_res, abs(kl - delta))
                close(kl, delta)
                bnd = binary_entropy(float(epsilon)) + float(epsilon) * log(
                    trace(r)**2 / (trace(k) * epsilon**2))
                assert 0 <= kl <= bnd + 1e-12
                cases += 1
    print("CN8-13      transfer cases", cases, "pairs", pairs, "arc atoms", arcs,
          "KL residual %.2g" % max_res)


@lru_cache(maxsize=None)
def spherical(z):
    """a(z)=integral exp(z v_1)dHaar(v) on S^3, from its positive even series."""
    if z == 0:
        return 0.0, 0.0, .25, 0.0, .125
    assert 0 < z < 600
    term = 1.0
    sums = [[1.0], [], [], [], []]
    for m in range(1, 1200):
        term *= (z*z / 4) / (m * (m+1))
        sums[0].append(term)
        deriv = term
        for j in range(1, 5):
            deriv *= (2*m - j + 1) / z
            sums[j].append(deriv)
        if m > z and term < 1e-23:
            break
    else:
        raise AssertionError(z)
    den = fsum(sums[0])
    return log(den), *(fsum(q) / den for q in sums[1:])


def sphere_tests():
    tested = moments = cnt = near = bare_neg = 0
    error = 0.0
    best = 10.0
    for beta in (8, 16, 32, 64):
        for r in (3, 4, 5, 6, 7, 8):
            z = beta * r
            la, a, a2, a3, a4 = spherical(z)
            close(z*z * (1-a2), 3*z*a, 1e-10)
            close(z**4 * (1-2*a2+a4), 5*z**3 * (a-a3), 1e-8)
            if r <= 6:
                assert z**4 * (1-2*a2+a4) < 540*beta*beta
            assert exp(beta + spherical(z-beta)[0] - la) < 3
            assert beta*beta * (a2 - a*a) > 0
            moments += 1
        for t, angle, diff, direction in product(
                (5, 5.5, 5.9), (0.002, 0.01),
                (-pi, -1.5, -.5, -.05, -.001, -1e-5, 0, 1e-5, .001, .05, 1.2, 2.9),
                (-1, 0, 1)):
            # u=(1,0,0,0), y=(cos a,sin a,0,0).
            # x rotates about y through a tangent direction; account for another axis.
            ct, st = cos(angle), sin(angle)
            assert sqrt((t-ct)**2 + st**2) <= 5
            delta = (ct*(cos(diff)-1)-direction*st*sin(diff),
                     st*(cos(diff)-1)+direction*ct*sin(diff),
                     sqrt(1-direction**2)*sin(diff))
            xi = delta[0]
            hq = st * delta[1]
            d2 = sum(z*z for z in delta)
            q2 = d2 - xi*xi
            r = sqrt((t+xi)**2 + q2)
            lt, at, mt2, _, _ = spherical(beta*t)
            lr, ar, _, _, _ = spherical(beta*r)
            slope = beta**2 * (mt2 - at*at)
            sec = beta * (ar - at) / (r-t) if abs(r-t) > 1e-9 else slope
            mu = slope*t / (ct*at)
            naive = beta * (at - ar * (t+xi)/r)
            phi = naive - mu * ar * hq/r
            rhs = (sec*d2/(2*ct) + (beta*ar/r - sec)*q2/(r+t+xi)
                   + (sec/ct - mu*ar/r)*hq)
            error = max(error, abs(phi-rhs))
            close(phi, rhs, 3e-10)
            if diff:
                assert phi > 0
                best = min(best, phi / min(1.0, beta*d2))
                bare_neg += int(naive < 0)
            else:
                near += 1
            # The moment generating function uses a shifted S^3 tilt, not simulated data.
            for param in (-.1, -.04, .03, .15):
                vec = (beta*(t+xi-param), beta*delta[1]-param*mu*st, beta*delta[2])
                lshift = spherical(sqrt(sum(u*u for u in vec)))[0]
                log_mgf = lshift - lr + param*(beta*at-phi)
                assert -1e-10 <= log_mgf <= 6 * param**2 * (1 + phi) + 1e-10
                cnt += 1
            rmid = sqrt((t+xi/2)**2 + q2/4)
            log_aff = spherical(beta*rmid)[0] - .5*(lt+lr)
            assert log_aff <= 1e-10
            if diff:
                assert -2 * expm1(log_aff) > 1e-5 * min(1, beta*d2)
            tested += 1
    assert bare_neg and near and best > 0
    print("CN3,19-22,30 sphere moments", moments, "tilts", tested,
          "MGF tests", cnt, "wrong sign without correction", bare_neg,
          "algebra residual %.2g" % error)


def su2_covariance():
    """Two original SU(2) plaquettes sharing v, all remaining links fixed.
    Their partition function is a(beta |x+y|), x,y unit quaternions.
    """
    residual = 0.0
    for beta, (x0, x1, y0, y1) in product((1.3, 4, 9),
                                         ((.1, .7, -.5, .8), (.75, -.2, -.1, .3))):
        def logz(x, y):
            return spherical(2*beta*cos((x-y)/2))[0]

        def mixed(x, y):
            # beta^2 x'(alpha)^T Cov(v) y'(theta)
            ang = (x-y)/2
            norm = 2*beta*cos(ang)
            _, a, m2, _, _ = spherical(norm)
            return beta**2 * (-sin(ang)**2 * (m2 - a*a) + cos(ang)**2 * a / norm)
        steps = 28
        def simpson_weight(i):
            return 1 if i in (0, steps) else 4 if i % 2 else 2
        goal = logz(x1, y1) + logz(x0, y0) - logz(x1, y0) - logz(x0, y1)
        result = fsum(simpson_weight(i) * simpson_weight(j) *
                      mixed(x0 + i*(x1-x0)/steps, y0 + j*(y1-y0)/steps)
                      for i, j in product(range(steps+1), repeat=2))
        result *= (x1-x0)*(y1-y0)/(9*steps**2)
        residual = max(residual, abs(goal - result))
    assert residual < 5e-7
    print("DE16        SU(2) two-plaquette integrals", 6, "max error %.2g" % residual)



def replica_spectrum():
    """Positive 2 by 2 tables that are squares of integer amplitudes."""
    cases = cycled = tails = encodings = 0
    for vals in ((1, 1, 2, 2), (3, 1, 1, 4), (1, 4, 9, 2), (13, 1, 1, 17),
                 (19, 3, 2, 1), (1, 9, 1, 8), (12, 2, 7, 6)):
        labels = tuple(product((0, 1), repeat=2))
        b = dict(zip(labels, vals))
        law = Law("xy", {t: u*u for t, u in b.items()})
        prob = {t: law.prob(t, "xy") for t in labels}
        ratio = {t: law.ratio(t, "x", "y") for t in labels}
        for x, y in labels:
            inv = overlap = F()
            for a, c in labels:
                target = F(b[x, c]*b[a, y], b[x, y]*b[a, c])**2
                inv += prob[a, c] * target
                overlap += prob[a, c] * min(F(1), target)
            assert inv * ratio[x, y] == 1
            for r in (1, 2, 3, 11):
                assert 1 - (1 - overlap)**r <= min(F(1), r / ratio[x, y])
        # The two eigenvalues sum to 1 and have the following product.
        det = F((b[0, 0]*b[1, 1] - b[0, 1]*b[1, 0])**2, law.total**2)
        tau = .5 * (1 - sqrt(1 - 4*det))
        spec = (1-tau, tau)
        traces = [F(2), F(1)]
        for r in range(2, 6):
            traces.append(traces[-1] - det * traces[-2])
            raw = F()
            second = F()
            for pairs in product(labels, repeat=r):
                w = amp = F(1)
                for i, (x, y) in enumerate(pairs):
                    w *= prob[x, y]
                    amp *= F(b[x, pairs[(i+1) % r][1]], b[x, y])
                raw += w * amp
                second += w * amp**2
                cycled += 1
            assert raw == traces[-1] and second == 1
            close(raw, sum(x**r for x in spec))
        for j in range(1, 5):
            from math import comb
            uu = sum((-1)**i * comb(j, i) * traces[i+1] for i in range(j+1))
            close(uu, sum(v*(1-v)**j for v in spec))
            assert tau <= uu + j / 2 + 1e-14
        for t in (F(11, 10), F(3), F(6), F(10), F(100), F(1000)):
            ev = sum(prob[a] for a in labels if ratio[a] >= t)
            assert ev <= tau + 2 / sqrt(t)
            tails += 1
        # The one-letter conditional predictor uses the y marginal.
        tv = sum(abs(prob[a] - law.prob(a, "x") * law.prob(a, "y")) for a in labels) / 2
        assert tau <= 2*tv + 1e-12
        # The row features live on the unit circle in the two y coordinates.
        rows = [[sqrt(law.prob((x, y), "y", "x")) for y in (0, 1)] for x in (0, 1)]
        weights = [law.prob((x, 0), "x") for x in (0, 1)]
        mean = [sum(float(p)*rows[x][y] for x, p in enumerate(weights)) for y in (0, 1)]
        residual = 1 - sum(t*t for t in mean)
        assert float(tv)**2 <= 2*residual + 1e-12
        assert residual + 1e-12 >= tau
        # Quantise the top projected row coordinate in an eta-net on [-1,1].
        g00 = F(b[0, 0]**2 + b[1, 0]**2, law.total)
        g01 = F(b[0, 0]*b[0, 1] + b[1, 0]*b[1, 1], law.total)
        norm = sqrt(float(g01)**2 + (1 - tau - float(g00))**2)
        axis = (float(g01)/norm, (1-tau-float(g00))/norm)
        for step in (1, 2, 5, 16, 64):
            eta = .5 / step
            code = [round(step * sum(u*v for u, v in zip(row, axis))) for row in rows]
            tvq = tv if code[0] == code[1] else F()
            assert float(tvq)**2 <= 2 * (tau + eta**2) + 1e-12
            encodings += 1
        cases += 1
    print("DE15a,b,18a-c positive tables", cases, "cycles", cycled, "tails", tails,
          "row nets", encodings)


def colored_posteriors():
    """CN29 chain rule and CN34 message resampling, for correlated finite models."""
    tests = projected = terms = 0
    for strength, scheme in product((2, 4, 9), (0, 1, 2)):
        table = {}
        for t in product(range(2), repeat=7):
            x, y, z, a, b, c, u = t
            bit = ((x ^ z), (x ^ y ^ z), (y & z))[scheme]
            table[t] = (strength**((x == a) + (y == b) + (z == c))
                        * 3**((a == b) + (b == c) + (x == z)) * (5 if bit == u else 1))
        law = Law("xyzabcu", table)
        full = law.info("xyz", "abc", "u")
        total = 0
        for current, given in (("a", "ub"), ("c", "uba"), ("b", "uac")):
            cost = law.info("xyz", current, given)
            total += cost
            ci = law.labels.index(current)
            support = defaultdict(dict)
            for t in table:
                key = tuple(t[law.labels.index(k)] for k in given)
                part = t[:3]
                q = law.prob(t, "xyz", given)
                p = law.prob(t, current, given+"xyz")
                value = p if t[ci] else 1-p
                slot = support[key].setdefault(part, (q, value, law.prob(t, given)))
                assert slot == (q, value, law.prob(t, given))
            hell = 0.0
            for sample in support.values():
                assert sum(t[0] for t in sample.values()) == 1
                for (p, f, mass), (q, g, _) in product(sample.values(), repeat=2):
                    hell += float(p*q*mass)*((sqrt(f)-sqrt(g))**2 + (sqrt(1-f)-sqrt(1-g))**2)
                    terms += 1
            assert hell <= 4*cost + 1e-11
        close(total, law.info("xyz", "ac", "ub") + law.info("xyz", "b", "uac"))
        assert total <= 2*full + 1e-12
        tests += 1
        # Now change the message so that the other layer is actually consulted.
        leak = {t: w * (7 if (t[3] ^ t[4]) == t[-1] else 1) for t, w in table.items()}
        actual = Law("xyzabcu", leak)
        compare = {t: actual.prob(t, "xyzabc") * actual.prob(t, "u", "xyz") for t in leak}
        assert sum(compare.values()) == 1
        kl = sum(float(actual.prob(t, "xyzabcu")) * log(actual.prob(t, "xyzabcu") / compare[t])
                 for t in leak)
        close(kl, actual.info("u", "abc", "xyz"))
        for event in (lambda t: t[-1] == (t[3] ^ t[4]), lambda t: t[3] == t[-1],
                      lambda t: (t[2] ^ t[4]) == t[6]):
            p = sum(actual.prob(t, "xyzabcu") for t in leak if event(t))
            q = sum(compare[t] for t in leak if event(t))
            binary = p * log(p/q) + (1-p) * log((1-p)/(1-q))
            assert p * log(1/q) - log(2) <= binary + 1e-12 <= kl + 2e-12
            projected += 1
    print("CN29,34     colored laws", tests, "posterior pairs", terms,
          "message KL projections", projected)


def cell_scan():
    # Exact posterior increments for a correlated hidden chain. Local pin at step
    # i is the previous observed spin. Older observations are exterior data.
    tested = nonzero = 0
    for n in (2, 3, 4):
        xnames, ynames = "abcd"[:n], "wxyz"[:n]
        for strength in (3, 13):
            table = {}
            for t in product((0, 1), repeat=2*n):
                obs, hidden = t[:n], t[n:]
                links = sum(a == b for a, b in zip(hidden, hidden[1:]))
                table[t] = 5**links * strength**sum(a == b for a, b in zip(obs, hidden))
            law = Law(xnames+ynames, table)
            for t in table:
                total = F(1)
                for i in range(n):
                    pin = xnames[i-1] if i else ""
                    extra = xnames[:max(0, i-1)]
                    score = law.ratio(t, xnames[i], ynames[i], pin)
                    gain = law.ratio(t, xnames[i], ynames, xnames[:i])
                    correction = law.ratio(t, xnames[i], extra, pin)
                    assert score == gain * correction
                    nonzero += int(correction != 1)
                    total *= gain
                    tested += 1
                assert total == law.prob(t, ynames, xnames) / law.prob(t, ynames)
    assert nonzero
    # Scan in two separated slits. Verify identical ring pins for every mate.
    # Only the locations of the plane blocks enter the masks.
    width, extent, nx = 64, 12, 4096
    left = (16, 144, 272)
    right = tuple(2048+x for x in left)
    ring = [(dx, dy, dz) for dx, dy, dz in product(range(-4, 5), repeat=3)
            if max(abs(dx), abs(dy), abs(dz)) >= 2]
    mask_cases = 0
    for origin, mates in [(x, right) for x in left] + [(x, left) for x in right]:
        for x, y, z in product((0, 1, 7, 62, 63), (0, 1, 6, 11), (0, 5, 11)):
            masks = set()
            for mate in mates:
                pin = []
                for dx, dy, dz in ring:
                    a = (origin+x+dx) % nx
                    b, c = (y+dy) % extent, (z+dz) % extent
                    current = origin <= a < origin+width
                    partner = mate <= a < mate+width
                    assert not partner
                    known = (not current and not partner) or (current and (a-origin, b, c) < (x, y, z))
                    if known:
                        pin.append((dx, dy, dz))
                masks.add(tuple(pin))
                mask_cases += 1
            assert len(masks) == 1
    # The collision argument uses first failed row numbers, including a zero outcome.
    collisions = 0
    for n in (2, 3, 5):
        for den in (3, 5):
            for t in product(range(den+1), repeat=n):
                if sum(t) > den:
                    continue
                p = (den - sum(t), *t)
                mass = sum(F(k, den) for k in t)
                hit = sum(F(p[i]*p[i], den**2) for i in range(1, n+1))
                assert mass**2 <= n*hit
                collisions += 1
    for n in (180, 240, 300):
        L = float(2**n)
        h = 32 * 2**(-n//3)
        m = 64 * int(256/h) * int(1024/h)
        rooms = 2 * int(1/(16*h)) * int(1/(32*h))
        v = 12*log(2+L)
        d = .4*L/m
        assert .5*L - sqrt(L) - 8*m*v > m*d
        assert log(rooms*m) - .1*d < -100
    print("DE33-36     posterior steps", tested, "nonzero residuals", nonzero,
          "slit masks", mask_cases, "first-row tables", collisions)


def challenge():
    """Expose the candidate list but never its hidden index, and sum out reference
    groups separately. Ties and correlations within a group are kept exactly.
    """
    cases = rankings = probes = active = 0
    rare_count = correct_rare = false_rare = F()
    for raw in (((1, 1), (1, 1)), ((1000000, 1), (1, 2000)),
                ((12, 1, 3), (2, 16, 2), (4, 1, 9)),
                ((250000, 1, 1), (1, 130, 1), (1, 1, 90))):
        ids = range(len(raw))
        k = {(a, b): raw[a][b] for a, b in product(ids, repeat=2)}
        tilted = {t: x * (2+t[0]) * (5-t[1]) for t, x in k.items()}
        law = Law("xy", tilted)
        by = {y: law.prob((0, y), "y") for y in ids}
        phi = {(x, y): law.prob((x, y), "x", "y") for x, y in k}
        for r, q in ((2, 1), (2, 4), (3, 2), (3, 4)):
            pos = range(r)
            fail = wrong = correct = false_hi = prob_hi = F()
            fake_by_pair = Counter()
            for ys in product(ids, repeat=r):
                list_mass = F(1)
                for y in ys:
                    list_mass *= by[y]
                true_fail = Counter()
                for x in ids:
                    passes = []
                    for b in pos:
                        pb = F()
                        for refs in product(ids, repeat=q):
                            likelihood = F(1)
                            for z in refs:
                                likelihood *= phi[z, ys[b]]
                            passed = all(any(k[x, ys[a]] * k[z, ys[b]] <=
                                             k[x, ys[b]] * k[z, ys[a]] for z in refs)
                                         for a in pos if a != b)
                            pb += likelihood * int(passed)
                            rankings += 1
                        passes.append(pb)
                    # Given all public y's and x, reference groups are conditionally independent.
                    single = []
                    for b in pos:
                        val = passes[b]
                        for a in pos:
                            if a != b:
                                val *= (1 - passes[a])
                        single.append(val)
                    assert sum(single) <= 1
                    for j in pos:
                        t = (x, ys[j])
                        w = list_mass * phi[t] / r
                        err = sum(single) - single[j]
                        true_fail[j] += phi[t] * (1-passes[j])
                        fail += w * (1-passes[j])
                        wrong += w * err
                        correct += w * single[j]
                        phony = 1 - (1 - sum(single) + single[j])
                        assert phony == err
                        # Probability of any false candidate passing, ties included.
                        none = F(1)
                        for b in pos:
                            if b != j:
                                none *= 1-passes[b]
                        fake_by_pair[t] += w * (1-none)
                        if law.ratio(t, "x", "y") >= 100:
                            active += 1
                            prob_hi += w
                            false_hi += w * (1 - single[j])
                        probes += 1
                assert all(true_fail[j] <= F(r-1, q+1) for j in pos)
            for t, w in fake_by_pair.items():
                assert w <= law.prob(t, "xy") * q*(r-1) / law.ratio(t, "x", "y")
            assert wrong <= fail <= F(r-1, q+1)
            assert false_hi <= F(r-1, q+1) + F(q*(r-1), 100)
            assert correct + wrong <= 1
            # Check the actual events as well as a worst-case error bound.
            if prob_hi:
                rare_count += prob_hi
                correct_rare += prob_hi - false_hi
                false_rare += false_hi
            cases += 1
    assert active and 0 < false_rare < rare_count and correct_rare > rare_count / 2
    print("DE37-40     challenge laws", cases, "reference groups", rankings, "probes", probes,
          "high-score probes", active, "weighted high-score success %.6f" % float(correct_rare/rare_count))


def q8_box():
    """Exact finite noncommutative regression. Keep four active links of a 4D
    Wilson box, freeze all spectators, restrict active values to Q8 with counting
    measure. This does not replace SU(2) Haar in the physical argument.
    """
    # Encoding 2*i + s for (-1)**s times 1, i, j, k.
    def mul(a, b):
        i, j, sign = a//2, b//2, (a ^ b) & 1
        if i == 0 or j == 0:
            return 2*(i+j) + sign
        if i == j:
            return 1-sign
        return 2*(6-i-j) + (sign ^ int((j-i) % 3 != 1))

    def inverse(a):
        return a ^ int(a >= 2)

    def shift(p, i):
        return p[:i] + (p[i]+1,) + p[i+1:]

    ids = range(8)
    assert mul(2, 4) == 6 and mul(4, 2) == 7
    assert all(mul(x, inverse(x)) == 0 for x in ids)
    assert all(mul(x, mul(y, z)) == mul(mul(x, y), z) for x, y, z in product(ids, repeat=3))

    active = (((2, 1, 2, 2), 1), ((0, 1, 2, 2), 1),
              ((1, 1, 2, 2), 1), ((1, 1, 2, 2), 0))
    faces = []
    for p in product(range(5), repeat=4):
        for i in range(4):
            for j in range(i+1, 4):
                if p[i] == 4 or p[j] == 4:
                    continue
                links = ((p, i), (shift(p, i), j), (shift(p, j), i), (p, j))
                if set(links) & set(active):
                    assert not {active[0], active[1]} <= set(links)
                    faces.append(links)
    frozen = {edge: 0 for face in faces for edge in face}
    # Deterministic nonidentity background including transverse links.
    frozen[((1, 1, 2, 2), 2)] = 2
    frozen[((1, 1, 2, 2), 3)] = 4
    frozen[((0, 1, 2, 2), 0)] = 6
    k = Counter()
    for values in product(ids, repeat=4):
        field = dict(frozen)
        field.update(zip(active, values))
        weight = 1
        for c, d, e, f in faces:
            plaquette = mul(mul(field[c], field[d]), inverse(mul(field[f], field[e])))
            # The true half traces are 1,-1,0. Double the beta=log(2) factor.
            weight *= 4 if plaquette == 0 else 1 if plaquette == 1 else 2
        k[values[:2]] += weight
    assert len(k) == 64 and min(k.values()) > 0
    # External tilt is allowed only on the wall.
    assert any(k[0, i]*k[1, j] != k[0, j]*k[1, i] for i, j in product(ids, repeat=2))
    print("DE42        Q8 active plaquettes", len(faces), "fills", 8**4)
    return dict(k)


def local_responses():
    k = q8_box()
    ids = range(8)
    samples = queries = inverse = thresholds = 0
    nonconstant = 0
    for scheme in (0, 1, 2):
        def aa(x):
            return (1, int(x % 2 == 0), 1 + x % 3)[scheme]

        def bb(y):
            return (1, 1 + y % 3, 4 if y < 3 else 1)[scheme]

        xs = [x for x in ids if aa(x)]
        arm = {(x, y): aa(x) * k[x, y] for x in xs for y in ids}
        table = {t: u * bb(t[1]) * (1+(5*t[1]+1) % 7) for t, u in arm.items()}
        law = Law("xy", table)
        px = {x: law.prob((x, 0), "x") for x in xs}
        py = {y: law.prob((xs[0], y), "y") for y in ids}
        w = {(x, y): F(arm[x, y], sum(arm[z, y] for z in xs)) for x, y in table}
        assert all(w[t] == law.prob(t, "x", "y") for t in table)
        assert all(sum(w[x, y] for x in xs) == 1 for y in ids)
        cap = {x: max(w[x, y] for y in ids) for x in xs}
        mean_ratio = sum(law.prob(t, "xy") * law.ratio(t, "x", "y") for t in table)
        assert 1 < mean_ratio <= sum(cap.values())
        for ref in ids:
            assert sum(law.prob((x, y), "xy") * w[x, ref] / px[x] for x, y in table) == 1
            for (x, y), row in w.items():
                expected_inv = F()
                for z in xs:
                    pair = F(k[x, y] * k[z, ref], k[x, ref] * k[z, y])
                    assert pair == w[x, y] * w[z, ref] / (w[x, ref] * w[z, y])
                    expected_inv += w[z, ref] / pair
                    nonconstant += int(pair != 1)
                    inverse += 1
                assert expected_inv == w[x, ref] / row
            for y in ids:
                tv = sum(abs(w[x, y] - w[x, ref]) for x in xs) / 2
                for cutoff in (F(11, 10), F(3, 2), F(2), F(8)):
                    region = [x for x in xs if w[x, y] >= cutoff*w[x, ref]]
                    hit = sum(w[x, y] for x in region)
                    decoy = sum(w[x, ref] for x in region)
                    assert decoy * cutoff <= 1 and hit - decoy <= tv
                    thresholds += 1
        for r in (2, 3):
            for cost in (1, 4):
                for ys in product(ids, repeat=r):
                    prob = F(1)
                    for y in ys:
                        prob *= py[y]
                    for x in xs:
                        weights = [w[x, y] for y in ys]
                        z = sum(weights)
                        for pos in range(r):
                            # Posterior by local normalisers and by the hidden-position law.
                            m = prob * weights[pos] / r
                            assert m / (prob*z/r) == weights[pos] / z
                            queries += 1
                worst, avg = F(), F()
                for ys in product(ids, repeat=r):
                    prob = F(1)
                    for y in ys:
                        prob *= py[y]
                    score = F()
                    for x in xs:
                        rows = [w[x, y] for y in ys]
                        val = sum(max(F(), (1+cost)*q - cost*sum(rows)) for q in rows)
                        assert val == max(F(), (1+cost)*max(rows)-cost*sum(rows))
                        score += val / r
                    avg += score * prob
                    worst = max(worst, score)
                    samples += 1
                assert 0 <= avg <= worst <= min(1, sum(cap.values()) / r)
                for cut in (F(3, 2), F(3), F(10)):
                    high = sum(law.prob(t, "xy") for t in table if law.ratio(t, "x", "y") >= cut)
                    assert high <= avg + cost*(r-1)/cut
                    for env in (cap, px, {x: w[x, 0] for x in xs}):
                        tail = {y: sum(max(F(), w[x, y]-env[x]) for x in xs) for y in ids}
                        assert worst <= sum(env.values())/r + max(tail.values())
                        assert high <= sum(env.values())/cut + sum(py[y]*tail[y] for y in ids)
            # The other positions have mean response equal to the true marginal.
            for x, y in table:
                assert sum(py[z] * w[x, z] / w[x, y] for z in ids) * (r-1) == (
                    (r-1) / law.ratio((x, y), "x", "y"))
        # DE53--55. A noisy side report and a stochastic reconstructed wall.
        for noise in (1, 2, 11):
            def kt(t, y):
                return F(noise if t == y % 3 else 1, noise+2)

            envelope = sum(max(kt(t, y) for y in ids) for t in range(3))
            measured = {(x, y, t): mass * kt(t, y) for (x, y), mass in table.items()
                        for t in range(3)}
            joint = Law("xyt", measured)
            assert joint.info("x", "t") <= joint.info("y", "t") + 1e-11
            ratio_mean = capital_mean = F()
            upper = 0.0
            for u in measured:
                x, y, t = u
                p = joint.prob(u, "xyt")
                assert joint.prob(u, "x", "yt") == w[x, y]
                target = (3*w[x, t] + w[x, (t+4) % 8]) / 4
                mx = target / px[x]
                ratio_mean += p * mx
                capital_mean += p * mx / joint.ratio(u, "t", "x")
                upper += float(p) * max(0, log(mx))
            assert ratio_mean <= envelope and capital_mean == 1
            assert upper <= joint.info("t", "x") + 2 + 1e-11
            # Any subcoupling that keeps x is bounded by the common density.
            for y in ids:
                for t in range(3):
                    keep = sum(min(w[x, y], w[x, t]) for x in xs)
                    tv = sum(abs(w[x, y] - w[x, t]) for x in xs)/2
                    assert keep + tv == 1
                    for threshold in (2, 5):
                        selected = sum(min(w[x, y], w[x, t]) for x in xs if
                                       w[x, y] >= threshold*w[x, t])
                        assert selected * threshold <= 1
    assert nonconstant
    print("DE42-55     open-box candidate lists", samples, "posterior entries", queries,
          "reference swaps", inverse, "threshold tests", thresholds, "noisy reports", 9)


def mobile_walls():
    """Single and cyclic mobile boundaries with exact, unequal partition weights."""
    cases = shifts = reads = 0
    for r in (2, 3, 4, 5):
        for right, blank, cost in ((11, 5, 2), (41, 2, 6), (101, 13, 8)):
            ids = range(r)
            alphabet = range(r+1)
            # Label r is an erasure. The wall-dependent factor cancels only after
            # explicit normalization in one copy or cyclic multiplication.
            w = {(j, a): (j+2)*(right if j == a else blank if a == r else 1)
                 for j, a in product(ids, alphabet)}
            z = [sum(w[j, a] for a in alphabet) for j in ids]
            assert len(set(z)) == r
            den = right + blank + r - 1
            correct, wrong = F(right, den), F(r-1, den)
            b = correct - cost*wrong
            assert b > 0
            purity = F()
            score = F()
            for a in alphabet:
                row = [F(w[j, a], z[j]) for j in ids]
                purity += sum(t*t for t in row)/sum(row)
                score += max(F(), (1+cost)*max(row) - cost*sum(row)) / r
            mode_squared = F((right-1)**2, den*(right+r-1))
            assert 1+(r-1)*mode_squared == purity >= r*b / 4
            assert 1+(r-1)*int(mode_squared > b/8) >= r*b/8
            assert score == b
            cases += 1
            cycle_z = [0]*r
            fail = 0
            trace = F()
            for a in product(alphabet, repeat=r):
                pred = next(((v-i) % r for i, v in enumerate(a) if v < r), 0)
                weights = []
                for j in ids:
                    mass = 1
                    for i, v in enumerate(a):
                        mass *= w[(i+j) % r, v]
                    cycle_z[j] += mass
                    weights.append(mass)
                    fail += mass * int(pred != j)
                    shifts += 1
                trace += F(sum(m*m for m in weights), sum(weights))
                reads += 1
            normalizer = 1
            for v in z:
                normalizer *= v
            assert all(t == normalizer for t in cycle_z)
            trace /= normalizer
            err = F(fail, r*normalizer)
            assert err <= (1 - correct)**r + r*wrong
            assert r - trace <= 2*r*err
    print("DE56-60     one-box laws", cases, "cyclic words", reads,
          "shift weights", shifts)


def colored_scan():
    """DE61-65, including biased sublaws, two-message protocols and a defect
    in the nominal separator. All likelihood products are evaluated exactly."""
    cases = atoms = coin_tests = different = defects = 0
    active = "abcd"
    wall = "wxyz"
    labels = active + wall + "j"
    colors = ((0, 2), (1, 3))
    n = len(active)
    for k, leak in product((2, 6), (1, 3)):
        table, thin = {}, {}
        for t in product((0, 1), repeat=9):
            a, y, j = t[:4], t[4:8], t[8]
            wt = (k**sum(x == z for x, z in zip(a, y)) *
                  3**sum(x == z for x, z in zip(a, a[1:])) *
                  5**sum(x == z for x, z in zip(y, y[1:])) *
                  7**(j == sum(y) % 2) * leak**(a[0] == a[2]))
            table[t] = wt
            thin[t] = wt * F(9 if a[0] != a[2] else 1, 10) * F(3 if a[1] != a[3] else 1, 4)
        rho, posterior = Law(labels, table), Law(labels, thin)
        s0 = posterior.total/rho.total
        data_kl = posterior.average(lambda t: log(thin[t]/table[t]/s0))
        assert data_kl <= log(1/s0)
        mean_v = mean_private = mean_bound = full = F()
        color_mean, normalized, hmass, moment = [[F(), F()] for _ in range(4)]
        residual, target, lower, tv = [[0.0, 0.0] for _ in range(4)]
        losses = 0.0
        for t in table:
            atoms += 1
            p0 = rho.prob(t, labels)
            q0 = posterior.prob(t, labels)
            ratio, private, cap, whole = F(1), F(1), F(1), F(1)
            color_ratio, distortion, neg_exp = [[F(1), F(1)] for _ in range(3)]
            for i in range(n):
                col = i % 2
                a = active[i]
                pin = active[i-1] if i else ""
                local = pin + active[i+1:i+2] + wall[i]
                cursor = active[:i]
                before = wall + "j" + "".join(active[z] for z in range(n) if
                                              z % 2 != col or z < i)
                p = rho.prob(t, a, cursor)
                pj = rho.prob(t, a, cursor+"j")
                w = rho.prob(t, a, local)
                hat = rho.prob(t, a, before)
                ws = posterior.prob(t, a, local)
                if leak == 1:
                    assert w == hat
                v = F(2 if t[i] == (t[i-1] if i else 1) else 1, 3)
                ratio *= v/p
                whole *= pj/w
                color_ratio[col] *= pj/hat
                distortion[col] *= hat/w
                lower[col] += float(q0)*log(ws/w)
                losses += float(q0)*max(0, log(w/ws))
                # First message comes from the current block. Second one uses the wall
                # and the earlier message. Conditional on the full sample, average both.
                averaged, envelope, exponential, prob = F(), F(), F(), F()
                for u, b in product((0, 1), repeat=2):
                    left = F(3 if t[i] == u else 1, 4)
                    right = F(4 if (t[n+i] ^ u) == b else 1, 5)
                    c = left*w + (1-left)*(1-w)
                    wt = left*w/c
                    vt = F(2 if (u ^ b ^ (t[i-1] if i else 0)) == t[i] else 1, 3)
                    assert pj/p * vt/wt == (pj/w)*(vt*c/(p*left))
                    averaged += left*right * vt*c/(p*left)
                    envelope += vt/p
                    exponential += left*right * vt/wt
                    prob += left*right
                    coin_tests += 1
                assert prob == 1 and averaged <= envelope
                private *= averaged
                cap *= envelope
                neg_exp[col] *= exponential
            mean_v += p0 * ratio
            mean_private += p0 * private
            mean_bound += p0 * cap
            full += p0 * whole
            for col, group in enumerate(colors):
                subset = "".join(active[z] for z in group)
                ext = "".join(a for a in labels if a not in subset)
                # Q is rho on the exterior, and a product of local kernels inside.
                mass = rho.prob(t, ext)
                for i in group:
                    local = (active[i-1] if i else "") + active[i+1:i+2] + wall[i]
                    mass *= rho.prob(t, active[i], local)
                assert p0/mass == distortion[col]
                color_mean[col] += p0 * color_ratio[col]
                normalized[col] += mass
                hmass[col] += p0 / distortion[col]
                moment[col] += mass * neg_exp[col]
                residual[col] += float(p0)*log(p0/mass)
                target[col] += float(q0)*log(q0/mass)
                tv[col] += abs(float(p0-mass))/2
        assert mean_v == 1
        assert mean_private <= mean_bound == 4**n
        assert color_mean == normalized == hmass == moment == [1, 1]
        different += int(full != 1 and leak == 1)
        for col in range(2):
            assert tv[col]**2 * 2 <= residual[col] + 1e-11
            assert lower[col] <= target[col] + 1e-11
            assert s0*target[col] <= (s0*log(1/s0) + residual[col] + tv[col]) + 1e-11
            if leak == 1:
                close(target[col], data_kl)
            defects += int(tv[col] > 0)
        assert losses <= sqrt(n*sum(lower)/2) + 1e-11
        if leak == 1:
            assert s0*losses <= s0*sqrt(n*len(colors)*log(1/s0)/2)+1e-11
        cases += 1
    assert different == 2 and defects == 2
    # At these levels all three integer divisions are exact.
    for power in (90, 180, 270):
        L = 2**power
        K, A, budget = 32, 64, 4
        h = F(K, 2**(power//3))
        s = F(A, 2**(4*power//9))
        count = (2*h/s)*(8/s)*(32/s)
        assert count.denominator == 1 and count == F(512*K*L, A**3)
        assert s <= h/32 and count*budget*log(2) < .25*L
    print("DE61-65     colored laws", cases, "atoms", atoms, "private replies", coin_tests,
          "nonunit uncolored products", different, "perturbed colors", defects)


def reflected_band():
    """DE66-70. A length-3 band, its length-6 reflection, a length-8 circle,
    and distinct endpoint weights. Each observation also carries a noisy local reply."""
    cases = rows = tests = 0
    largest = 0.0
    for rate, accuracy in product((2, 9), (2, 7)):
        def kernel(t, a, b):
            sign = 1 if a == b else -1
            return ((rate+1)**t + sign*(rate-1)**t)//2

        labels = "xabypqst"
        base = {}
        for row in product((0, 1), repeat=8):
            x, a, b, y, p, q, s, t = row
            base[row] = (kernel(1, x, a)*kernel(1, a, b)*kernel(1, b, y)
                         * accuracy**((a == p)+(b == q))
                         * 3**((s == (a ^ p))+(t == (b ^ q))))
        mirror = Law(labels, {u: w*kernel(3, u[3], u[0]) for u, w in base.items()})
        ordinary = Law(labels, {u: w*kernel(5, u[3], u[0]) for u, w in base.items()})
        z = 2*kernel(6, 0, 0)
        assert mirror.total == z*(4*(accuracy+1))**2
        dist = mirror.average(lambda u: abs(1-ordinary.prob(u, labels)/mirror.prob(u, labels))/2)
        dev = F()
        for u in base:
            dev += ordinary.prob(u, "aps")*abs(1-mirror.prob(u, "a", "ps") /
                                               ordinary.prob(u, "a", "ps")) / 2 / 32
        assert dev <= 2*dist
        for cutoff in (F(3, 2), F(2), F(5)):
            plus = ordinary.average(lambda u: F(ordinary.prob(u, "a", "ps") >
                                                 cutoff * mirror.prob(u, "a", "ps")))
            minus = ordinary.average(lambda u: F(mirror.prob(u, "a", "ps") >
                                                  cutoff * ordinary.prob(u, "a", "ps")))
            assert (1 - 1/cutoff)*plus <= dev and (cutoff-1)*minus <= dev
            tests += 1
        for f in ((1, 1), (2, 9), (37, 1)):
            weighted = Law(labels, {u: w*f[u[0]]*f[u[3]] for u, w in base.items()})
            d = sum(f[i]*f[j]*kernel(3, i, j) for i, j in product((0, 1), repeat=2))
            second = F(z*(sum(a*a for a in f))**2, d*d)
            assert weighted.total == d*(4*(accuracy+1))**2
            norm, projected, own, close_to_mirror = F(), F(), F(), F()
            rhs, first, last = 0.0, 0.0, 0.0
            for u in base:
                p, h = mirror.prob(u, labels), weighted.prob(u, labels)
                ratio = F(z*f[u[0]]*f[u[3]], d*kernel(3, u[3], u[0]))
                assert h == ratio*p
                norm += ratio**2*p
                projected += h*weighted.prob(u, "abpqst")/mirror.prob(u, "abpqst")
                joint = mirror.prob(u, "ab", "pqstxy")
                assert joint == weighted.prob(u, "ab", "pqstxy")
                w1, w2 = mirror.prob(u, "a", "ps"), mirror.prob(u, "b", "qt")
                rhs += float(p)*log(joint/(w1*w2))
                first += float(p)*log(mirror.prob(u, "a", "pqstxy")/w1)
                last += float(p)*log(mirror.prob(u, "b", "apqstxy")/w2)
                hp = weighted.prob(u, "ab", "pqst")
                hw = weighted.prob(u, "a", "ps")*weighted.prob(u, "b", "qt")
                own += h*abs(1-hw/hp)/2
                close_to_mirror += h*abs(1-w1*w2/hp)/2
                rows += 1
            close(rhs, first+last)
            assert norm == second and projected <= second
            assert float(close_to_mirror)**2 <= second*rhs/2 + 1e-11
            assert float(own) <= (sqrt(second*rhs/2) +
                                   sqrt(second*max(0, first)/2) +
                                   sqrt(second*max(0, last)/2) + 1e-11)
            largest = max(largest, float(second))
            cases += 1
    print("DE66-70     reflected bands", cases, "weighted atoms", rows,
          "two-tail tests", tests, "largest second moment %.5f" % largest)


def clipped_reports():
    """DE71-78. A global report sees the whole middle, exterior and endpoint.
    The selected law really changes the inner conditional distribution."""
    layouts = priors = codes = probes = changed = positive = 0
    names = "abcxyzwuet"
    middle, wall = "abc", "xyz"
    for strength in (5, 31):
        tab, sub = {}, {}
        for row in product((0, 1), repeat=len(names)):
            a, b, c, x, y, z, w, u, e, t = row
            match = ((a == x)+(b == y)+(c == z))
            exterior = ((x == e)+(y == e)+(z == e))
            first = (a ^ b ^ c) if x == w else (e ^ y ^ z)
            wt = (strength**match * 5**exterior * 3**((a == b)+(b == c))
                  * 2**(w == a) * 3**(u == e) * 2**(w == u) * 7**(first == t))
            tab[row] = wt
            sub[row] = wt * F(9 if (a ^ b ^ c) == e else 1, 10)
        ordinary = Law(names, tab)
        selected = Law(names, sub)
        for context in ("w", "wu"):
            fields = []
            for i in range(3):
                given = "w" + (middle[i-1] if i else "")
                border = wall[i] + middle[i+1:i+2]
                fields.append((middle[i], given, border))
            base = ordinary.info(middle, "e", context)
            paid = ordinary.info(middle, "t", context)
            chain = sum(ordinary.info(a, y, pin+"t") for a, pin, y in fields)
            assert chain + paid >= base - 1e-10
            # Verify exact excesses in DE72, including a joint report which changes W.
            cmi_extra = sum(ordinary.info(a, "t", pin+y) for a, pin, y in fields)
            further = sum(ordinary.info(a, context+middle[:i], pin+"t")
                          for i, (a, pin, y) in enumerate(fields))
            local = sum(ordinary.info(a, y, context+middle[:i]+"e")
                        for i, (a, pin, y) in enumerate(fields))
            close(chain + paid - base, cmi_extra + further + local)
            assert cmi_extra > 0 and local > 0
            layouts += 1
            for h in (ordinary, selected):
                outcomes, shots = {}, {}
                total = F()
                weight = h.total
                for row, wt in h.table.items():
                    p = F(wt, weight)
                    q = F(1)
                    pref = [F(1)]*4
                    swapped = [F(1)]*4
                    private = F(1)
                    for i, (a, pin, y) in enumerate(fields):
                        w = ordinary.prob(row, a, pin+y)
                        assert w == ordinary.prob(row, a, context + middle[:i]+"e"+y)
                        changed += int(w != h.prob(row, a, context + middle[:i]+"e"+y))
                        q *= w
                        private *= h.prob(row, a, pin+"t")
                        # Local unnormalised response, including a deliberately arbitrary wall factor.
                        def response(bit, env, neighbor):
                            extra = 2**(bit == row[6]) if i == 0 else 3**(bit == row[i-1])
                            if i < 2:
                                extra *= 3**(bit == neighbor)
                            return extra*(2+env+neighbor)*strength**(bit == env)

                        m = row[i]
                        true = [response(bit, row[3+i], row[i+1] if i < 2 else 0) for bit in (0, 1)]
                        assert F(true[m], sum(true)) == w
                        for candidate in range(4):
                            env = candidate % 2 ^ row[6]
                            neighbor = candidate // 2 ^ (row[i-1] if i else 0)
                            ref = [response(bit, env, neighbor) for bit in (0, 1)]
                            pref[candidate] *= F(ref[m], sum(ref))
                            expectation = sum(F(ref[bit], sum(ref)) *
                                              F(ref[m]*true[bit], true[m]*ref[bit])
                                              for bit in (0, 1))
                            swapped[candidate] *= expectation
                            probes += 2
                    den = h.prob(row, middle, context)
                    outcomes[row] = q/den
                    # Four prefix code lengths are 1, 2, 3, 3. Pick AFTER seeing the full sample.
                    fees = (2, 4, 8, 8)
                    best = min(range(4), key=lambda b: fees[b]/pref[b])
                    assert swapped[best] == pref[best]/q
                    shots[row] = pref[best]/(den*fees[best])
                    total += p * sum(pref[b]/(den*fees[b]) for b in range(4))
                    assert q/private * h.prob(row, middle, context+"t")/den == (
                        outcomes[row]*h.prob(row, middle, context+"t")/private)
                    codes += 1
                assert total == 1
                assert h.average(lambda row: shots[row]) <= 1
                for threshold in (F(1), F(3, 2), F(3)):
                    good = {u: v for u, v in h.table.items() if outcomes[u] >= threshold}
                    if not good:
                        continue
                    post = Law(names, good)
                    p = float(post.total/h.total)
                    target = sum(h.info(a, y, pin+"t") for a, pin, y in fields)
                    kept = sum(post.info(a, y, pin+"t") for a, pin, y in fields)
                    cost = h.info(middle, "t", context)
                    a1 = target + 3*binary_entropy(p)
                    a2 = p*kept
                    a3 = p*post.average(lambda row: log(outcomes[row]*h.prob(row, middle, context) /
                                                       post.prob(row, middle, context+"t")))
                    a4 = p*log(threshold)-cost+p*log(p)-binary_entropy(p)
                    assert a1+1e-9 >= a2 >= a3-1e-10 and a3 >= a4-1e-10
                    positive += int(a3 > 1e-8)
                    priors += 1
    assert changed and positive
    print("DE71-78     clipped layouts", layouts, "success branches", priors,
          "changed conditionals", changed, "adaptive choices", codes, "swap terms", probes)


def refinement():
    """DE79-82. Correlated trials, nonnested candidate lists and exact Kraft sums."""
    cases = words = failures = repairs = 0
    levels = (1, 2, 4, 8)
    for sizes in ((1, 3, 4, 8), (2, 1, 7, 5), (1, 2, 2, 6), (1, 1, 1, 2)):
        assert all(b <= 2**j for b, j in zip(sizes, levels))
        # Binary lengths j+r+1 give the advertised bound in nats.
        assert sum(F(b, 2**(j+r+1)) for r, (j, b) in enumerate(zip(levels, sizes))) <= 1
        for tilt in (3, 15):
            jset = range(8)
            w = {(y, a): F(tilt if y == a else 1, tilt+7)
                 for y, a in product(jset, repeat=2)}
            gap = [F() for _ in levels]
            tail = [F() for _ in levels]
            paid, fail, mass = F(), F(), F()
            for y in jset:
                # All three walls are functions of a single uniform label. Draws of the
                # three blocks are independent given that label, hence correlated marginally.
                walls = (y, (y+3) % 8, (5*y+1) % 8)
                for obs in product(jset, repeat=3):
                    p = F(1, 8)
                    for x, a in zip(walls, obs):
                        p *= w[x, a]
                    mass += p
                    ok, charge, loss = True, 0, F(1)
                    for x, a in zip(walls, obs):
                        reached = False
                        for r, b in enumerate(sizes):
                            candidates = [(q+3*r) % 8 for q in range(b)]
                            pred = x if x in candidates else candidates[0]
                            tv = F(tilt-1, tilt+7) if pred != x else F()
                            gap[r] += p*tv/3
                            bad = w[x, a] > 2*w[pred, a]
                            tail[r] += p*bad/3
                            if not bad and not reached:
                                charge += levels[r]+r+1
                                loss *= w[x, a]/w[pred, a]
                                repairs += int(r > 0)
                                reached = True
                        if not reached:
                            ok = False
                            charge += levels[-1]+len(levels)
                    assert loss <= 2**3
                    failures += int(not ok)
                    fail += p*int(not ok)
                    paid += p*charge
                    words += 1
            assert mass == 1 and fail <= 6*gap[-1]
            assert all(a <= 2*b for a, b in zip(tail, gap))
            assert paid <= 6+6*sum((j+1)*g for j, g in zip(levels[:-1], gap))
            cases += 1
    assert failures and repairs
    # j=2**r. Contrast a bounded dyadic sum, a critical one and a slower tail.
    for depth in (12, 24, 48, 96, 192):
        total = 2**depth
        for slope in (1.25, 2/3, 0.5):
            cost = 1+fsum(2**(r*(1-slope)) for r in range(depth))
            if slope > 1:
                assert cost < 8
            elif slope == 2/3:
                assert 1 < cost/total**(1/3) < 5
            else:
                assert cost > total**.5
    print("DE79-82     adaptive tables", cases, "correlated words", words,
          "later choices", repairs, "failed words", failures)


def acceptance():
    """One-bit OPEN-box acceptance and fractional moments under correlated choices."""
    tests = small = words = 0
    for k in (11, 137, 1021):
        ids = range(4)
        kernel = {(x, y): (2+y)*(k if y == x else 2+x) for x, y in product(ids, repeat=2)}
        w = {(x, y): F(kernel[x, y], sum(kernel[z, y] for z in ids))
             for x, y in product(ids, repeat=2)}
        scores = []
        for x, y, z in product(ids, repeat=3):
            prob = F()
            raw = F()
            for u in ids:
                power = F(kernel[x, z]*kernel[u, y], kernel[x, y]*kernel[u, z])
                raw += w[u, z]*power
                prob += w[u, z]*min(1, power)
            assert raw == w[x, z]/w[x, y] and 0 < prob <= min(1, raw)
            for repeats in (1, 2, 8, 31):
                if raw*2*repeats < 1:
                    assert 2*(1-prob)**repeats >= 1
                    small += 1
                tests += 1
            scores.append((-log(prob), -log(raw)))
        for pair in product(scores, repeat=2):
            for cutoff in (2, 8, 16):
                if sum(x[1] for x in pair) >= cutoff/2:
                    lhs = sum(min(x[0], cutoff)**(2/3) for x in pair)
                    assert lhs+1e-13 >= (cutoff/2)**(2/3)
                    words += 1
    assert small and words
    print("DE83-85     repeated tests", tests, "small ratios", small,
          "fractional inequalities", words)


def verify_readme():
    here = Path(__file__).resolve().parent
    data = (here / "README.md").read_text(encoding="utf8")
    references = re.findall(r"\]\(([^)]+)\)", data)
    assert references and all(not r.startswith(("/", "http", "#")) for r in references)
    for ref in references:
        assert (here / ref.split("#")[0]).is_file(), ref
    tags = re.findall(r"\\tag\{(DE[0-9]+[a-z]?)\}", data)
    assert len(tags) == len(set(tags))
    assert all("DE"+str(i) in tags for i in range(1, 86))
    assert data.count(r"\[") == data.count(r"\]")
    assert data.count(r"\(") == data.count(r"\)")
    print("README      links", len(references), "unique targets", len(set(references)),
          "numbered identities", len(tags))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    for test in (separators, geometry, z2_ring, replica_spectrum, matching, decoding,
                 signs, full_size_codes, heatbath, transfer, sphere_tests, su2_covariance,
                 colored_posteriors, cell_scan, challenge, local_responses, mobile_walls,
                 colored_scan, reflected_band, clipped_reports, refinement, acceptance, verify_readme):
        test()
    print("OK")

