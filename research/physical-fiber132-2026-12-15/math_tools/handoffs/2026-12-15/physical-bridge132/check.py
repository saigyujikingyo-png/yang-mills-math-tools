"""Finite checks for BG1–38. Python standard library, no inputs or file writes."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import cos, exp, fsum, log, pi, prod, sin, sqrt
from random import Random

RNG = Random(132151216)
stats = defaultdict(int)
worst = defaultdict(float)


def check(group, truth):
    if not truth:
        raise AssertionError(group)
    stats[group] += 1


def bound(group, left, right, tolerance=3e-10):
    gap = max(left - right, 0.0) / max(1.0, abs(left), abs(right))
    worst[group] = max(worst[group], gap)
    check(group, gap < tolerance)


def close(group, left, right):
    bound(group, abs(left - right), 0)


def entropy_checks():
    # Three states and a symmetric positive transition. A non-Markov,
    # subnormalized weighting chooses both a test and the two stopping points
    # after observing the whole ring. The anchor is not part of the selector.
    n = 8
    states = range(3)
    eigen = 0.41

    def K(x, y, t):
        return (1 - eigen**t) / 3 + (eigen**t if x == y else 0.0)

    rows = []
    p = defaultdict(float)
    weights = defaultdict(float)
    joint = defaultdict(float)
    for path in product(states, repeat=n):
        a = path[0]
        ref = prod(K(path[t], path[(t + 1) % n], 1) for t in range(n))
        label = (path[2] + 2 * path[5] + path[-1]) % 3
        density = (1 + (sum(path) + path[3] * path[4]) % 11) / 50
        mass = ref * density
        u = 1 + ((path[2] + path[-1]) % 2)
        v = 6 + ((path[5] + path[1]) % 2)
        weights[(u, v)] += mass
        rows.append((path, label, u, v, mass))
        for t in range(1, n):
            p[t, a, path[t]] += mass
            joint[t, a, path[t], label, u, v] += mass

    def surprise(t, a, z):
        return log((K(a, z, t)**2 + K(a, z, n-t)**2) / p[t, a, z])

    B = max(surprise(t, path[0], path[t]) for path, _, u, v, _ in rows
            for t in (u, v))
    for t, a, z in p:
        bound("BG6", -log(11/100), surprise(t, a, z))

    def marginal(u, v, cuts):
        out = defaultdict(float)
        for path, i, left, right, mass in rows:
            if left == u and right == v:
                for t, s in cuts:
                    out[path[0], i, t, s, path[t:s+1]] += mass
        return out

    def qcell(a, i, t, s, word, u, v):
        q = sqrt(joint[t, a, word[0], i, u, v] *
                 joint[s, a, word[-1], i, u, v])
        return q * prod(K(x, y, 1) for x, y in zip(word, word[1:]))

    def raw_entropy(table, u, v):
        return fsum(val * log(val / qcell(*key, u, v))
                    for key, val in table.items() if val > 0)

    total = 0.0
    for (u, v), mass in weights.items():
        cuts = [(u, 3), (3, 5), (5, v)]
        cells = marginal(u, v, cuts)
        whole = marginal(u, v, [(u, v)])
        delta = raw_entropy(cells, u, v)
        diff = raw_entropy(whole, u, v) - delta
        bound("BG7_nonnegative", 0, delta)
        bound("BG7_chain", 0, diff)
        markov = 0.0
        for (a, i, _, _, word), val in whole.items():
            model = prod(cells[a, i, t, s, word[t-u:s-u+1]] for t, s in cuts)
            model /= prod(joint[t, a, word[t-u], i, u, v] for t in (3, 5))
            markov += val * log(val / model)
        close("BG7_identity", diff, markov)
        for t, s in cuts:
            qsum = 0.0
            qevent = 0.0
            pevent = 0.0
            kl = 0.0
            for key, val in cells.items():
                _, i, x, y, word = key
                if (x, y) != (t, s):
                    continue
                q = qcell(*key, u, v)
                qsum += q
                if sum(word) % 3 == i:
                    qevent += q
                    pevent += val
                kl += val * log(val/q)
            bound("BG7_mass", qsum, mass)
            for z in (0.125, 0.6, 1.2, 2.0):
                bound("BG15_entropy", z * pevent, kl + (exp(z)-1) * qevent)
        total += delta
    bound("BG7_total", total, sum(weights.values()) *
          (B + log(3 * len(weights)) + log(11/50)))

    # Test a rank two projection and two momentum cutoffs. Using the
    # unlabelled density in the cutoff is essential to the direct sum bound.
    basis = [[1/sqrt(3)]*3, [1/sqrt(2), -1/sqrt(2), 0],
             [1/sqrt(6), 1/sqrt(6), -2/sqrt(6)]]
    for t in range(1, n):
        for j in (2, 2.5, 2.77, 2.9, 3.1, 3.2, 3.35):
            for ids in ((1,), (0, 2), (1, 2)):
                val = 0
                for a, i, (u, v) in product(states, states, weights):
                    vec = [sqrt(joint[t, a, z, i, u, v])
                           if surprise(t, a, z) >= j else 0.0 for z in states]
                    val += sum(sum(x*y for x, y in zip(basis[d], vec))**2
                               for d in ids)
                bound("BG8", val, 4 * len(ids) * exp(-j))


def balance(r):
    p, q = [1], [1]
    while len(p) < r:
        p, q = p + q, p + [-x for x in q]
    return p + [-x for x in p]


def shift_checks():
    for power in range(9):
        r = 2**power
        signs = balance(r)
        n = 2*r
        check("BG11_balance", len(signs) == n and sum(signs) == 0)
        for k in range(n):
            a = fsum(z*cos(2*pi*k*l/n) for l, z in enumerate(signs))
            b = fsum(z*sin(2*pi*k*l/n) for l, z in enumerate(signs))
            bound("BG11_frequency", a*a+b*b, 8*r)
        trials = product([-1, 1], repeat=n) if n <= 8 else (
            [RNG.uniform(-1, 1) for _ in range(n)] for _ in range(12))
        for seq in trials:
            val = fsum((sum(signs[j]*seq[(i+j) % n] for j in range(n))/r)**2
                       for i in range(n))/n
            bound("BG11_trajectory", val, 8 / r)

    # The extra point must be an extreme of the good samples. Check ties
    # and empty hulls by enumerating every subset of four lattice sites.
    for k in range(1, 6):
        for mask in range(16):
            missed = 0
            for seq in product(range(4), repeat=k+1):
                t = seq[-1]
                if mask & (1 << t):
                    eligible = [x for x in seq[:-1] if mask & (1 << x)]
                    if not eligible or t < min(eligible) or t > max(eligible):
                        missed += 1
            check("BG13", missed * (k+1) <= 2 * 4**(k+1))


def repair(order, long_starts, forbidden):
    # Entries are paths of original vertices, not independent vertices.
    n = len(order)
    repairs = 0

    def bad(i):
        return (order[i % n][-1], order[(i+1) % n][0]) in forbidden

    while True:
        seam = next((i for i in range(n) if bad(i)), None)
        if seam is None:
            return repairs
        single = seam if len(order[seam]) == 1 else (seam+1) % n
        assert len(order[single]) == 1
        for alt in range(n):
            if (alt-single) % n in (0, 1, n-1) or alt in long_starts:
                continue
            order[single], order[alt] = order[alt], order[single]
            if all(not bad(u) for u in (single-1, single, alt-1, alt)):
                repairs += 1
                break
            order[single], order[alt] = order[alt], order[single]
        else:
            raise AssertionError("BG34 no repair")
        assert repairs <= n


def rearrangements():
    n = 256
    r = n//2
    signs = balance(r)
    for trial in range(60):
        artificial = {r-1, n-1}
        forbidden = {(RNG.randrange(n), RNG.randrange(n)) for _ in range(180)}
        heavy_row, heavy_col = RNG.sample(range(n), 2)
        forbidden.update((heavy_row, k) for k in RNG.sample(range(n), 110))
        forbidden.update((k, heavy_col) for k in RNG.sample(range(n), 110))
        forbidden.difference_update((i, (i+1) % n) for i in artificial)
        must = set(RNG.sample(sorted(set(range(n)) - artificial), 5))
        # Include one preserved edge whose ratio is arbitrarily small.
        first = next(iter(must))
        forbidden.add((first, (first+1) % n))
        d = max(sqrt(len(forbidden)), sqrt(len(must)*n))
        forced = must.copy()
        for x in range(n):
            if sum(i == x for i, j in forbidden) > d:
                forced.add(x)
            if sum(j == x for i, j in forbidden) > d:
                forced.add((x-1) % n)
        blocks = []
        for v in range(n):
            if (v-1) % n in forced:
                continue
            seg = [v]
            while seg[-1] in forced:
                seg.append((seg[-1]+1) % n)
            blocks.append(seg)
        long = [p for p in blocks if len(p) > 1]
        singles = [p for p in blocks if len(p) == 1]
        order = []
        for block in long:
            order.extend((block, None))
        order.extend([None]*(len(singles)-len(long)))
        fixed = {i for i, block in enumerate(order) if block}
        pool = {1: [p for p in singles if p[0] < r],
                -1: [p for p in singles if p[0] >= r]}
        for lst in pool.values():
            RNG.shuffle(lst)
        pos = 0
        for i, block in enumerate(order):
            if block is None:
                color = signs[pos]
                order[i] = (pool[color] or pool[-color]).pop()
            pos += len(order[i])
        repairs = repair(order, fixed, forbidden)
        stats["BG34_swaps"] += repairs
        perm = sum(order, [])
        check("BG34_perm", sorted(perm) == list(range(n)))
        arcs = set(zip(perm, perm[1:]+perm[:1]))
        conserved = {(i, (i+1) % n) for i in forced}
        check("BG34_forced", conserved <= arcs)
        check("BG34_new", not ((arcs - conserved) & forbidden))
        defects = sum((i < r) != (s == 1) for i, s in zip(perm, signs))
        check("BG34_colors", defects <= 4*len(forced) + 2*repairs)
        # Nonconstant endpoint weights and seams verify cancellation exactly.
        left = [F(RNG.randrange(1, 9), 11) for _ in range(n)]
        right = [F(RNG.randrange(1, 9), 13) for _ in range(n)]

        def value(i, j):
            if (i, j) in forbidden:
                return F(1, 10**6)
            if i in must and (i+1) % n == j:
                return F(10**7)
            return F(1 + (i*17+j*37+trial) % 4, 2)
        orig = prod(left[i]*right[(i+1) % n] *
                    (1 if i in artificial else value(i, (i+1) % n))
                    for i in range(n))
        changed = prod(left[i]*right[j]*value(i, j) for i, j in arcs)
        check("BG35_ratio", orig <= 4**n * changed)
        obs = [F(RNG.randrange(-4, 5), 4) for _ in range(n)]
        raw = sum(obs[:r])-sum(obs[r:])
        new = sum(s*obs[i] for s, i in zip(signs, perm))
        check("BG35_change", abs(raw-new) <= 2*defects)


def classes():
    # Unequal reset classes with one star. The two outer arms are sampled
    # conditionally and the full table is compared before taking marginals.
    q = [F(1, 6), F(1, 3), F(1, 4), F(1, 8), F(1, 8)]
    assert sum(q) == 1
    cl = [0, 0, 1, 2, 2]
    p = [sum(m for m, k in zip(q, cl) if k == j) for j in range(3)]
    a, mid, b = F(3, 5), F(4, 5), F(7, 9)

    def step(i, j, keep):
        return (1-keep) * q[j] + (keep*q[j]/p[cl[i]] if cl[i] == cl[j] else 0)
    beta = {(j, keep): [sum(q[x]/p[j]*step(x, y, keep) for x in range(5)
                              if cl[x] == j) for y in range(5)]
            for j in range(2) for keep in (a, b)}
    total = F(0)
    matched = F(0)
    stars = F(0)
    for h, i, j, k in product(range(5), repeat=4):
        mass = q[h]*step(h, i, a)*step(i, j, mid)*step(j, k, b)
        total += mass
        if cl[i] == cl[j] == 2:
            stars += mass
        if cl[i] == cl[j] < 2:
            label = cl[i]
            matched += mass
            predicted = beta[label, a][h]*q[i]*step(i, j, mid)*beta[label, b][k]
            check("BG19_conditional", mass == predicted)
    check("BG19_mass", total == 1)
    nonstar = 1-p[2]
    check("BG30", 1-matched-stars <= min(2*(1-mid)*nonstar,
                                          1-(1-nonstar)**2-mid*nonstar))
    # The chance of returning after a reset is kept in this finite example.
    check("BG19_return", matched == mid*nonstar+(1-mid)*sum(w*w for w in p[:2]))
    for weights in ([1,1,2,8,8], [2,3,4,6,15,20], [1,9,47,53,90]):
        for u in range(1, sum(weights)+1):
            j = next(t for t in sorted(weights)
                     if sum(x for x in weights if x <= t) >= u)
            check("BG22", sum(x for x in weights if x < j) < u <=
                  sum(x for x in weights if x <= j))


def bounded_residual():
    for m in range(2, 6):
        n = 2**m
        pts = list(product(range(n), (-1, 1)))
        a = F(n-1, n)
        w = a/(2*n)

        def asymmetry(x, y):
            return x[1] * y[1] * (-1)**((x[0] & y[0]).bit_count())
        check("BG38_trace", sum(asymmetry(x, x) for x in pts) == 0)
        for x in pts:
            check("BG38_markov", sum(asymmetry(x, z) for z in pts) == 0)
            for y in pts:
                num = sum(asymmetry(x, z)*asymmetry(z, y) for z in pts)
                odd_kernel = x[1]*y[1]/(2*w) if x[0] == y[0] else 0
                check("BG38_square", w*num == a*a/n*odd_kernel)
                if x != y:
                    diff = sum(abs(asymmetry(x, z)-asymmetry(y, z)) for z in pts)
                    check("BG38_rows", w*diff >= a)


if __name__ == "__main__":
    entropy_checks()
    shift_checks()
    rearrangements()
    classes()
    bounded_residual()
    for key in sorted(stats):
        print(f"{key:<23} {stats[key]:>6}    {worst[key]:.3e}")
    print("All finite identities and bounds passed.")
