#!/usr/bin/env python3
"""Tests for WL0–27 and WM1–11. Standard library only. No input or output files."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import ceil, exp, fsum, isfinite, isqrt, log, pi, sin


class Checks:
    def __init__(self):
        self.rows = Counter()
        self.floats = 0
        self.max_error = 0.0
        self.name = "setup"

    def exact(self, condition, detail=None):
        if not condition:
            raise AssertionError((self.name, self.rows[self.name], detail))
        self.rows[self.name] += 1

    def close(self, lhs, rhs, *, upper=False):
        scale = max(1.0, abs(float(rhs)))
        delta = float(lhs) - float(rhs)
        error = (max(delta, 0.0) if upper else abs(delta)) / scale
        if not isfinite(delta) or error > 2e-11:
            raise AssertionError((self.name, lhs, rhs, error, upper))
        self.floats += 1
        self.max_error = max(self.max_error, error)

    def run(self, cases):
        for case in cases:
            self.name = case.__name__
            before = self.floats
            case()
            print(f"{self.name:25s} exact={self.rows[self.name]:6d}"
                  f"  float={self.floats - before:5d}")
        print(f"PASS  exact={sum(self.rows.values())}  float={self.floats}"
              f"  max_residual={self.max_error:.3e}")


check = Checks()


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a, strict=True)]


def matmul(a, b):
    columns = transpose(b)
    return [[dot(row, col) for col in columns] for row in a]


def power(a, exponent):
    out = identity(len(a))
    for _ in range(exponent):
        out = matmul(out, a)
    return out


def scale(a, c):
    return [[c * x for x in row] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(row, col, strict=True)]
            for row, col in zip(a, b, strict=True)]


def kron(a, b):
    return [[x * y for x in row for y in col] for row in a for col in b]


def form(e, a):
    return dot(e, [dot(row, e) for row in a])


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def check_strictly_positive(a):
    """Positive leading pivots by exact Schur complements."""
    check.exact(a == transpose(a))
    while a:
        check.exact(a[0][0] > 0)
        a = [[a[i][j] - Q(a[i][0] * a[0][j], a[0][0])
              for j in range(1, len(a))] for i in range(1, len(a))]


def overlap():
    # W_s = I + (2**s-1) vv*, v_i**2 = r_i. Exactly two kinds of sites.
    # The path between two endpoints is the same bridge at both temperatures.
    for m in range(3, 17):
        h, cold = 2**m, 2*m
        for heavy in (Q(1, h), Q(1, 2), 1 - Q(1, h)):
            r = (heavy, (1-heavy)/(h-1))
            multiplicity = (1, h-1)

            def slice_law(t):
                return [(1+(2**t-1)*x)/(h-1+2**t) for x in r]

            def endpoint_law(t, b):
                a, w = 2**b-1, 2**(t-b)-1
                return [((1+(a+w)*r[i] if same else 0)+a*w*r[i]*r[j])
                        / (h-1+2**t) for i, j, same in
                        [(0, 0, True), (0, 1, False),
                         (1, 1, True), (1, 1, False)]]

            q, ordinary = slice_law(cold), slice_law(2)
            check.exact(dot(r, multiplicity) == 1)
            for row in (q, ordinary):
                check.exact(dot(row, multiplicity) == 1)
            gamma = dot([min(x, y) for x, y in zip(q, ordinary)], multiplicity)
            check.exact(gamma == 1 - abs(q[0]-ordinary[0]))
            if heavy == Q(1, 2):
                check.exact(ordinary[0] == Q(5, 2*(h+3)))
                check.exact(abs(q[0]-Q(1, 2)) <= Q(1, h))
                check.exact(abs(gamma-Q(1, 2)) <= Q(4, h))
            for b in (1, 2, 3):
                count = (1, 2*(h-1), h-1, (h-1)*(h-2))
                p, u = endpoint_law(b+2, b), endpoint_law(cold, b)
                check.exact(dot(p, count) == dot(u, count) == 1)
                common = dot([min(x, y) for x, y in zip(p, u)], count)
                check.exact(common <= 1)
                clipped = dot([min(x, y/2**b) for x, y in zip(ordinary, q)],
                              multiplicity)
                check.exact(clipped >= gamma/2**b)
                check.exact(abs(common-clipped) <= Q(2**(b+3), h))
                if heavy == Q(1, 2):
                    check.exact(abs(common-Q(1, 2**(b+1))) <= Q(2**(b+3), h))
    # Tight diagonal ratio in probability, divergent mean and endpoint information.
    # The two endpoint law under the top vector is 1/2 copy + 1/2 fresh sample.
    for k in (4, 6, 8, 12, 16, 24, 32):
        h = 2**(k*k)
        heavy = Q(k-1, k)
        light = Q(1, k*(h-1))
        first, rest = [(1+r)/(2*r) for r in (heavy, light)]
        check.exact(first <= 2 < rest)
        check.exact(light*(h-1) == Q(1, k))
        check.exact(first*heavy+rest*light*(h-1) == Q(h+1, 2))
        check.exact((1+heavy)/(h+1)+light*(h-1) < Q(2, k))
        # Conditional on a copy, equal endpoints carry log(1/r) nats.
        # Use logs of integer counts so that k=32 does not overflow.
        entropy_r = -float(heavy)*log(heavy)+log(k*(h-1))/k
        check.close(k*log(2), entropy_r, upper=True)
    # A single common component suffices to prevent a group permutation.
    g = (Q(3, 5), Q(4, 5), Q(0), Q(0))
    for order in ((0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1)):
        for cap in (Q(1, 4), Q(1, 2), Q(3, 4), Q(1)):
            v = tuple(min(x, cap) for x in g)
            proj = tuple((v[i//2*2]+v[i//2*2+1])/2 for i in range(4))
            y = tuple(x-z for x, z in zip(v, proj))
            check.exact(dot(y, y) <= dot(g, y))
            gv, vv = (tuple(t[j] for j in order) for t in (g, v))
            check.exact(dot(g, gv) >= dot(v, vv))
            if vv == v:
                check.exact(dot(g, gv) >= dot(v, v) > 0)
            if not dot(g, gv):
                check.exact(not dot(v, vv))


def replication_and_weights():
    # Q = independent bits. P = theta Q + (1-theta) delta_all_zero.
    for r in range(1, 9):
        for p in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)):
            for theta in (Q(0), Q(1, 3), Q(1)):
                joint = Counter()
                for bits in product(range(2), repeat=r):
                    m = sum(bits)
                    u = p**m * (1-p)**(r-m)
                    v = theta*u + (1-theta)*(m == 0)
                    joint["q"] += u
                    joint["p"] += v
                    joint["common"] += min(u, v)
                    if not m:
                        joint["none"] += u
                    if bits[0]:
                        joint["first"] += v
                check.exact(joint["q"] == joint["p"] == 1)
                check.exact(joint["none"] == (1-p)**r)
                check.exact(joint["none"] >= joint["common"]-r*joint["first"])
                check.exact(joint["common"] == theta+(1-theta)*(1-p)**r)
    # Without independence every replica can carry exactly the same bit.
    for r in range(2, 9):
        check.exact(Q(1, 2)**r < Q(1, 2))  # WL12 would fail for this coupling
    # Pairwise independence does not split one variable from the other two.
    bits = Counter((x, y, x ^ y) for x, y in product(range(2), repeat=2))
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        check.exact(len({(w[i], w[j]) for w in bits}) == 4)
    check.exact(sum(abs(Q(bits[w], 4)-Q(1, 8))
                    for w in product(range(2), repeat=3))/2 == Q(1, 2))
    # WL27 coefficients on all two-group assignments.
    q = [Q(i, 10) for i in (1, 4, 2, 3)]
    ordinary = [Q(1, 4)]*4
    for cap, label in product((Q(1, 2), Q(1), Q(3)), product(range(2), repeat=4)):
        common = [min(x, cap*y) for x, y in zip(q, ordinary)]
        ps, ss = [], []
        for a in range(2):
            ids = [i for i, v in enumerate(label) if v == a]
            p, sigma = sum(q[i] for i in ids), sum(common[i] for i in ids)
            gamma = sum(min(q[i]/p, ordinary[i]) for i in ids)
            check.exact(sigma <= p and sigma <= max(1, cap)*gamma)
            ps.append(p)
            ss.append(sigma)
        check.exact(sum(ss) == sum(common))
        for delta in product((Q(0), Q(1, 3), Q(1)), repeat=2):
            check.exact(dot(ps, delta) <= 1 - sum(common) + dot(ss, delta))


def integer_geometry():
    # Parameter L = j**12, t = L**(-4/3), mesh L**(-4).
    for kind in (0, 1, 2):
        prev_w = None
        for j in (16, 32, 64, 128, 256):
            L, t = j**12, Q(1, j**16)
            mesh = Q(1, L**4)
            v = (Q(0), t, Q(1, j**14))[kind]
            H, D = 1/(v+t), L+1
            z = H*D
            k = isqrt(z.numerator//z.denominator)
            k += (k*k < z)
            z = t/(k*mesh**2)
            s = isqrt(z.numerator//z.denominator)*mesh
            w = k*(v+2*s)
            check.exact((k-1)**2 < H*D <= k*k)
            check.exact(s*s <= t/k < (s+mesh)**2)
            check.exact(all((value/mesh).denominator == 1 for value in (v, s, w)))
            check.exact(D < k < H)
            check.exact(s > t and w < 1)
            check.exact(prev_w is None or w < prev_w)
            prev_w = w
            # Two copies, three walls each. Space circle of length 24.
            positions = sorted(x+shift for x in (0, 8, 16) for shift in (0, 2))
            for a, b in zip(positions, positions[1:]+[24]):
                check.exact(b-a-w > 1)
            check.exact(1/(Q(1, L)+t) < L)  # v=1/L cannot pay WL24 via WL14


def survival():
    # The two compressed powers need not commute.
    kernel = scale([[125, 2, 1], [2, 124, 2], [1, 2, 125]], Q(1, 128))
    check_strictly_positive(kernel)

    def block(n):
        return [row[:2] for row in power(kernel, n)[:2]]

    for s, v in product((1, 2, 3), (0, 1, 2, 4)):
        a, b = block(s), block(v)
        if v and v != s:
            check.exact(matmul(a, b) != matmul(b, a))
        step = matmul(matmul(a, b), a)
        for e in ((Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13))):
            loss = 4*(1-form(e, a)) + 2*(1-form(e, b))
            for k in range(1, 10):
                deficit = 1-form(e, power(step, k))
                check.exact(0 <= deficit <= 1)
                check.exact(deficit <= k*(1-form(e, step)) <= k*loss)
                if k == 1:
                    check.exact(loss < 1)


def wall_product():
    # Two three-step windows K,K**2,K, two rank-two gaps Pi.
    k = [[9, 2, 1, 0], [2, 8, 1, 1], [1, 1, 8, 2], [0, 1, 2, 9]]
    k2 = power(k, 2)
    window = power(k, 4)
    pi2 = [[int(i//2 == j//2) for j in range(4)] for i in range(4)]
    gap = power(k, 5)
    delta = add(scale(gap, 2), scale(pi2, -(12**5)))
    # Exact check of the HS estimate for one replacement on the remaining chain.
    for other in (gap, pi2):
        chain = matmul(matmul(window, other), window)
        absolute = sum(abs(delta[i][j])*chain[j][i] for i, j in product(range(4), repeat=2))
        check.exact(absolute**2 <= sum(dot(r, r) for r in delta)
                    * sum(dot(r, r) for r in chain))
    counts = Counter()
    for x in product(range(4), repeat=8):
        a, b, c, d, u, v, w, z = x
        pairs = k[a][b]*k2[b][c]*k[c][d]*k[u][v]*k2[v][w]*k[w][z]
        raw = pairs*gap[d][u]*gap[z][a]
        inserted = pairs*pi2[d][u]*pi2[z][a]
        first = 2*delta[d][u]*gap[z][a]
        second = 12**5*pi2[d][u]*delta[z][a]
        check.exact(4*raw-12**10*inserted == pairs*(first+second))
        counts["raw"] += raw
        counts["all"] += inserted
        if all(y//2 == a//2 for y in x):
            counts[a//2] += inserted
    check.exact(counts["raw"] == trace(power(k, 18)))
    check.exact(counts["all"] == trace(power(matmul(window, pi2), 2)))
    check.exact(counts[0]+counts[1] < counts["all"])
    for label in range(2):
        block = [2*label, 2*label+1]
        total = sum(k[a][b]*k2[b][c]*k[c][d]
                    for a, b, c, d in product(block, repeat=4))
        xi = Q(total, 2*12**4)
        check.exact(Q(counts[label], 4*12**8) == xi**2)
        check.exact(0 < xi < 1)


def tilted_two_walls():
    # Each insertion sees a pair of walls. The interior may leave the label.
    kernel = scale([[10, 1, 1], [1, 9, 2], [1, 2, 9]], Q(1, 12))
    e1 = (Q(3, 5), Q(4, 5))
    e = [x*y for x, y in product(e1, repeat=2)]
    p = [[x*y for y in e1] for x in e1]
    perturb = Q(1, 31)
    a1 = add(scale(p, 1-perturb), scale(identity(2), perturb))
    a = kron(a1, a1)
    states = list(product(range(2), repeat=2))
    for v in (0, 2):
        b = [row[:2] for row in power(kernel, v)[:2]]
        insert = [[[Q(0) for _ in states] for _ in states] for _ in range(2)]
        for i, x in enumerate(states):
            for j, y in enumerate(states):
                if v == 0:
                    insert[int(x[0] != x[1])][i][j] = Q(i == j)
                    continue
                for mid in product(range(3), repeat=2):
                    mark = int((x[0]+2*x[1]+3*mid[0]+mid[1]+2*y[0]+y[1]) % 4 == 0)
                    insert[mark][i][j] += (kernel[x[0]][mid[0]]*kernel[mid[0]][y[0]]
                                          * kernel[x[1]][mid[1]]*kernel[mid[1]][y[1]])
        base = add(*insert)
        check.exact(base == kron(b, b))
        if v:
            check.exact(insert[1] != transpose(insert[1]))
        center = form(e, insert[1])/form(e, base)
        check.exact(0 < center < 1)
        check.exact(form(e, add(insert[1], scale(base, -center))) == 0)
        for k, selected in [(4, {0, 2, 3}), (5, {1, 3}), (6, set(range(6)))]:
            # Enumerate every word, including the unselected slots.
            bins = Counter()
            step = [matmul(matmul(a, d), a) for d in insert]
            for word in product((0, 1), repeat=k):
                state = list(e)
                for bit in reversed(word):
                    state = [dot(row, state) for row in step[bit]]
                mass = dot(e, state)
                check.exact(mass >= 0)
                bins[sum(word[i] for i in selected)] += mass
            one = matmul(matmul(a1, b), a1)
            check.exact(sum(bins.values()) == form(e1, power(one, k))**2)
            for ratio in (Q(1, 2), Q(2)):
                raw = add(insert[0], scale(insert[1], ratio))
                twisted = matmul(matmul(a, raw), a)
                bound = form(e, raw)+2*perturb*max(1, ratio)
                check_strictly_positive(add(scale(identity(4), bound*bound),
                                            scale(matmul(transpose(twisted), twisted), -1)))
                exact_mgf = sum(mass*ratio**s for s, mass in bins.items())
                order = identity(4)
                for i in range(k):
                    f = raw if i in selected else base
                    order = matmul(order, matmul(matmul(a, f), a))
                check.exact(exact_mgf == form(e, order))
                check.exact(exact_mgf <= bound**len(selected))
                theta = log(ratio)
                check.close(exp(-theta*float(center))*float(form(e, raw)),
                            1+exp(1)*theta*theta/2, upper=True)
                for eps in (Q(1, 6), Q(1, 3)):
                    sign = 1 if ratio > 1 else -1
                    tail = sum(mass for s, mass in bins.items()
                               if sign*(Q(s, len(selected))-center) > eps)
                    exponent = -theta*float(center+sign*eps)*len(selected)
                    check.close(float(tail), float(exact_mgf)*exp(exponent), upper=True)
    # Choosing positions after seeing the readings destroys deterministic sampling.
    words = list(product((0, 1), repeat=8))
    fixed = sum(all(w[i] for i in range(4)) for w in words)
    adaptive = sum(sum(w) >= 4 for w in words)
    check.exact((fixed, adaptive) == (16, 163))


def empirical_information():
    # U is iid uniform. Z is a uniformly selected coordinate, location unreported.
    for n, k in [(3, 4), (4, 3), (5, 2)]:
        rows = list(product(range(n), repeat=k))
        size = len(rows)
        frequencies = [tuple(Q(row.count(z), k) for z in range(n)) for row in rows]
        check.exact(all(sum(col)/size == Q(1, n) for col in zip(*frequencies)))
        info = fsum(float(p/size)*log(float(n*p))
                    for row in frequencies for p in row if p)
        # The positive Hahn set for (Y_i,Z) minus the product is the diagonal.
        tvs = []
        for i in range(k):
            joint = Counter()
            for u, counts in zip(rows, frequencies):
                for z, p in enumerate(counts):
                    joint[u[i], z] += p/size
            tv = sum(abs(p-Q(1, n*n)) for p in joint.values())/2
            check.exact(tv == Q(n-1, n*k))
            check.exact(tv == sum(joint[z, z] for z in range(n))-Q(1, n))
            tvs.append(tv)
        check.exact(max(tvs) == min(tvs))
        eps2 = Q(1, 2)
        bad, event_p, event_r, deviation, paired = (Q(0) for _ in range(5))
        for row in frequencies:
            deviation += sum(p*abs(p-Q(1, n)) for p in row)/size
            for other in frequencies:
                diffs = [abs(p-q) for p, q in zip(row, other)]
                paired += dot(row, diffs)/size**2
                ids = [i for i, value in enumerate(diffs) if value > eps2]
                if len(ids) > 1:
                    bad += Q(1, size**2)
                else:
                    event_p += sum(row[i] for i in ids)/size**2
                    event_r += Q(len(ids), n*size**2)
        check.exact(0 < bad < 1)
        check.exact(0 < event_r <= Q(1, n))
        check.exact(0 < event_p <= 1)
        check.exact(tvs[0] <= deviation <= paired <= eps2+bad+event_p)
        divergence = sum(float(p)*log(float(p/q)) for p, q in
                         [(event_p, event_r), (1-event_p, 1-event_r)] if p)
        check.close(divergence, info, upper=True)
        check.close(log(n)*float(event_p), divergence+log(2), upper=True)
    # Concentration for each test does not permit arbitrary observed test selection.
    for k in range(1, 15):
        reference = Q(1, 2**k)
        actual = Q(1)
        check.close(-log(reference)*float(actual), k*log(2))
        check.exact(actual > reference)
    # TV o(1) alone cannot be divided by the exponential threshold.
    for k in (8, 16, 32, 64):
        check.exact(Q(1, k) / Q(1, 2**k) > k)


def marginal(weights, indices):
    out = Counter()
    for point, mass in weights.items():
        out[tuple(point[i] for i in indices)] += mass
    return out


def entropy(weights):
    total = sum(weights.values())
    return fsum(-p/total*log(p/total) for p in weights.values() if p)


def info(weights, left, right):
    return (entropy(marginal(weights, left))+entropy(marginal(weights, right))
            -entropy(marginal(weights, left+right)))


def tv_dependence(weights, left, right):
    total = sum(weights.values())
    a, b = marginal(weights, left), marginal(weights, right)
    joint = marginal(weights, left+right)
    return Q(sum(abs(total*joint[x+y]-a[x]*b[y]) for x, y in product(a, b)),
             2*total**2)


def gap_information(kernel, steps, mats, sub):
    # Divide by a row-sum bound so that every normalized K_s is a contraction.
    norm = max(map(sum, kernel))
    total = sum(sub.values())
    log_norm = log(norm)
    q = {i: marginal(sub, (i,)) for i in (0, 1, 3, 4)}

    def log_f(i, state):
        return 0.5*log(q[i][state,]/total)

    def marginal_cost(coords, first_step):
        edge, center, last = coords
        a, b = mats[first_step:first_step+2]
        vals = marginal(sub, coords)
        relative, ref = [], []
        for (x, y, z), w in vals.items():
            log_r = (log_f(edge, x) + log(a[x][y]) + log(b[y][z])
                     + log_f(last, z)
                     - (steps[first_step]+steps[first_step+1])*log_norm)
            relative.append(w/total*(log(w/total)-log_r))
            ref.append(exp(log_r))
        check.close(fsum(ref), 1.0, upper=True)
        check.close(0, fsum(relative), upper=True)
        return fsum(relative)

    # p_a N(T) equals the unnormalized submass after the common rescaling.
    cross = bound = sum(steps)*log_norm-log(total)
    for left, right, j in [(0, 1, 0), (3, 4, 3)]:
        mat = mats[j]
        pair = marginal(sub, (left, right))
        cross += fsum(w/total*(log(mat[x][y])-steps[j]*log_norm
                               -log_f(left, x)-log_f(right, y))
                      for (x, y), w in pair.items())
        bound += log(trace(mat))-steps[j]*log_norm
        for i in (left, right):
            divergence = fsum(w/total*log(w*trace(mat)/(total*mat[x][x]))
                              for (x,), w in q[i].items())
            check.close(0, divergence, upper=True)
            bound -= 0.5*divergence
        for x, y in pair:
            check.exact(mat[x][y]**2 <= mat[x][x]*mat[y][y])
    inner, outer = (1, 2, 3), (4, 5, 0)
    mi = info(sub, inner, outer)
    check.close(mi, info(sub, inner, (0, 4)))
    check.close(cross, mi+marginal_cost(inner, 1)+marginal_cost(outer, 4))
    check.close(cross, bound, upper=True)
    check.close(mi, bound, upper=True)

    # WM10, squared to keep every comparison exact. Reference densities are
    # measured against the two true conditional marginals, with distinct cuts.
    ins, outs = marginal(sub, inner), marginal(sub, outer)
    z = Q(total, norm**sum(steps))

    def ratio_squared(coords, vals, j):
        left, _, right = coords
        return {(x, y, u): q[left][x,]*q[right][u,] *
                Q(mats[j][x][y]*mats[j+1][y][u],
                  weight*norm**(steps[j]+steps[j+1]))**2
                for (x, y, u), weight in vals.items()}

    rin2, rout2 = ratio_squared(inner, ins, 1), ratio_squared(outer, outs, 4)
    diagonal = {(i, x): Q(total*mats[j][x][x], norm**steps[j]*q[i][x,])
                for i, j in [(0, 0), (1, 0), (3, 3), (4, 3)]
                for (x,) in q[i]}
    for w, weight in sub.items():
        inside, outside = w[1:4], (w[4], w[5], w[0])
        likelihood = Q(total*weight, ins[inside]*outs[outside])
        rhs = rin2[inside]*rout2[outside]/z**2
        identity_rhs = rhs
        for i, j, step in ((0, 1, 0), (3, 4, 3)):
            identity_rhs *= (Q(total*mats[step][w[i]][w[j]], norm**steps[step])**2
                             / (q[i][w[i],]*q[j][w[j],]))
        check.exact(likelihood**2 == identity_rhs)
        for i in (0, 1, 3, 4):
            rhs *= diagonal[i, w[i]]
        check.exact(likelihood**2 <= rhs)


def four_cuts():
    # t-, u0, mark, u1, t+, exterior midpoint. The edge units are integers.
    kernels = [
        [[9, 2, 1, 2], [2, 9, 2, 1], [1, 2, 9, 2], [2, 1, 2, 9]],
        [[7, 2, 1], [2, 6, 2], [1, 2, 5]],
    ]
    for kernel in kernels:
        check_strictly_positive(kernel)
        n = len(kernel)
        for steps in [(1, 1, 2, 2, 1, 3), (2, 2, 1, 3, 2, 2)]:
            mats = [power(kernel, s) for s in steps]
            weights = {}
            for point in product(range(n), repeat=6):
                val = 1
                for i, mat in enumerate(mats):
                    val *= mat[point[i]][point[(i+1) % 6]]
                weights[point] = val
            total = sum(weights.values())
            check.exact(total == trace(power(kernel, sum(steps))))
            cuts = (0, 1, 3, 4)
            inner, ends, outer = (1, 2, 3), (0, 4), (0, 4, 5)
            cut_steps = (steps[0], steps[1]+steps[2], steps[3], steps[4]+steps[5])
            cut_mats = [power(kernel, s) for s in cut_steps]
            trace_bound = sum(log(trace(mat)) for mat in cut_mats)-log(total)
            corr = sum(entropy(marginal(weights, (i,))) for i in cuts)
            corr -= entropy(marginal(weights, cuts))
            check.close(info(weights, inner, ends), info(weights, (1, 3), ends))
            check.close(info(weights, inner, ends), corr, upper=True)
            check.close(corr, trace_bound, upper=True)
            # C1 identity includes the mismatch of diagonal heat densities.
            q = marginal(weights, (0,))
            mismatch, remainder = 0.0, 0.0
            for j, mat in enumerate(cut_mats):
                x, y = cuts[j], cuts[(j+1) % 4]
                pair = marginal(weights, (x, y))
                mismatch += fsum(q[i,]/total*log(q[i,]*trace(mat)/(total*mat[i][i]))
                                 for i in range(n))
                remainder -= fsum(w/total*log(mat[i][l]/(mat[i][i]*mat[l][l])**0.5)
                                  for (i, l), w in pair.items())
            check.close(corr+mismatch+remainder, trace_bound)
            joint = Counter()
            conditional = 0.0
            for a in (0, 1):
                sub = {w: mass for w, mass in weights.items() if w[2] % 2 == a}
                gap_information(kernel, steps, mats, sub)
                pa = sum(sub.values())/total
                cond = info(sub, inner, ends)
                conditional += pa*cond
                check.close(pa*cond, trace_bound, upper=True)
                check.exact(tv_dependence(sub, (2,), ends)
                            == tv_dependence(sub, (2,), outer))
                base = marginal(sub, (0, 1, 2, 3, 4))
                for w, mass in sub.items():
                    jump = mats[4][w[4]][w[5]]*mats[5][w[5]][w[0]]
                    check.exact(mass*cut_mats[3][w[4]][w[0]] == base[w[:5]]*jump)
                    joint[a, w[0], w[4]] += mass
            check.close(info(weights, inner, ends),
                        info(joint, (0,), (1, 2))+conditional)
    # Conditioning on an event that reads both bridges can destroy independence.
    # Given independent fair bits, selecting equality makes their joint TV 1/2.
    check.exact(tv_dependence({(0, 0): 1, (1, 1): 1}, (0,), (1,)) == Q(1, 2))


def equal_gaps():
    # WM11. Nonconstant positive ground state. D_C is symmetric but is not
    # assumed to be positive semidefinite. Use PSD only for the middle arc.
    strict = False
    for vector, norm in [((3, 4), 5), ((1, 2, 2), 3), ((1, 2, 2, 4), 5)]:
        f = [Q(x, norm) for x in vector]
        n = len(f)
        check.exact(dot(f, f) == 1)
        kernel = scale(add(identity(n), [[x*y for y in f] for x in f]), Q(1, 2))
        for s, b in product((1, 2), (1, 2, 5)):
            side, middle = power(kernel, s), power(kernel, b)
            square = power(kernel, 2*s)
            for threshold in (Q(1, 4), Q(1, 2), 1, Q(3, 2), 2, 3, 4, 8):
                d = [[x*(x > threshold*f[i]*f[j]) for j, x in enumerate(row)]
                     for i, row in enumerate(side)]
                v = [dot(row, f) for row in d]
                p, both = dot(f, v), form(v, middle)
                check.exact(p*p <= both <= p <= 1)
                for i in range(n):
                    check.exact(threshold*f[i]*v[i] <= square[i][i])
                joint = Counter()
                for i, j, k, l in product(range(n), repeat=4):
                    prob = f[i]*side[i][j]*middle[j][k]*side[k][l]*f[l]
                    joint[bool(d[i][j]), bool(d[k][l])] += prob
                check.exact(sum(joint.values()) == 1)
                check.exact(joint[True, True] == both)
                union = 1-joint[False, False]
                check.exact(p <= union == 2*p-both <= 2*p-p*p)
                strict |= p < union < 2*p-p*p
    check.exact(strict)


def phase_and_gaps():
    # Sieve on the actual finite cyclic group, using integer bins.
    bins = 8
    for period in (63, 64, 127, 256):
        families = [(), (1,), (period//2,), (1, period//2, period-1),
                    (period//3, period//5)]
        for frequencies, step in product(families, (1, 2, 5, 17)):
            k = 2049
            groups = defaultdict(list)
            for i in range(k):
                key = tuple(((p*i*step) % period)*bins//period for p in frequencies)
                groups[key].append(i)
            best = max(groups.values(), key=len)
            selected = [i-best[0] for i in best]
            check.exact(len(selected)*bins**len(frequencies) >= k)
            check.exact(min(selected) == 0 and max(selected) < k)
            for i in selected:
                phases = [(p*i*step) % period for p in frequencies]
                check.exact(all(min(j, period-j)*bins < period for j in phases))
                if frequencies:
                    radius = sum(2*abs(sin(pi*j/period)) for j in phases)
                    check.close(radius, len(frequencies)*2*pi/bins, upper=True)
            if period % 2 == 0 and period//2 in frequencies:
                check.exact(all(i*step % 2 == 0 for i in selected))
    # Nyquist for a one-step shift always changes sign even as the mesh shrinks.
    for period in (16, 64, 256, 1024):
        check.close(2*abs(sin(pi*(period//2)/period)), 2)
    # Keep the outer coordinates fixed and translate all three inner coordinates.
    # The row weights g are deliberately nonuniform.
    raw = [[9, 2, 1, 2], [2, 9, 2, 1], [1, 2, 9, 2], [2, 1, 2, 9]]
    g = [1, 2, 2, 4]
    check.exact(dot(g, g) == 25)
    for left, right in [(1, 2), (4, 5), (7, 8)]:
        a, b = power(raw, left), power(raw, right)
        for shift in range(4):
            change, mass, shifted = 0, 0, 0
            forward, backward, moved = Counter(), Counter(), Counter()
            for x, y, m, v, z in product(range(4), repeat=5):
                weight = g[x]*raw[y][m]*raw[m][v]*g[z]
                ref = weight*a[x][y]*b[v][z]
                val = weight*a[x][(y-shift) % 4]*b[(v-shift) % 4][z]
                change += abs(val-ref)
                mass += ref
                shifted += val
                forward[x, y, m, v, z] += ref
                backward[x, y, m, v, z] += val
                moved[x, (y+shift) % 4, (m+shift) % 4, (v+shift) % 4, z] += ref
            denom = 25*14**(left+2+right)
            check.exact(mass == shifted and 0 < mass <= denom)
            check.exact(moved == backward)
            check.exact((not shift) == (forward == moved))
            # Eigenvalues of raw/14: 1, 8/14, 6/14, 8/14.
            cost = fsum((base/14)**s * 2*abs(sin(pi*j*shift/4))
                        for s in (left, right) for j, base in [(1, 8), (2, 6), (3, 8)])
            check.close(change/denom, cost, upper=True)
            if left > 1 and shift:
                check.exact(0 < change < denom)
                check.exact(cost < 1)


def array_smoothing():
    # Three positions, two one-bit walls each. The one-step translation swaps
    # two sector names, and its square cycles the three positions within a row.
    r = 3
    space = list(product(range(4), repeat=r))
    n = len(space)
    step = [[3, 1], [1, 3]]
    channel = kron(step, step)
    denominator = 16**r
    for a in (0, 1):
        for i in range(6):
            check.exact((a+2*i) % 2 == a)
            check.exact((a+2*i+1) % 2 != a)
    for mode in range(3):
        def mark(x, y):
            return [int((x % 2) != (x//2)),
                    int(x == 0 and y != 0),
                    int((x+2*y) % 3 == 0)][mode]
        first = Counter()
        last = Counter()
        centered = Counter()
        mean = Q(sum(channel[x][y]*mark(x, y)
                     for x, y in product(range(4), repeat=2)), 4*16)
        total = variance = Q(0)
        for x, y in product(space, repeat=2):
            mass = 1
            values = []
            for i in range(r):
                mass *= channel[x[i]][y[i]]
                values.append(mark(x[i], y[i]))
            avg = Q(sum(values), r)-mean
            total += mass
            first[x] += mass*avg
            last[y] += mass*avg
            centered[x] += mass*(values[0]-mean)
            variance += mass*avg*avg
        check.exact(total == denominator*n)
        check.exact(variance/total == mean*(1-mean)/r)
        for vec in (first, last):
            norm2 = sum(z*z for z in vec.values())/(denominator**2*n)
            check.exact(norm2 <= variance/total)
            check.exact(sum(vec.values()) == 0)
        for x in space:
            orbit = [x[i:]+x[:i] for i in range(r)]
            check.exact(first[x] == sum(centered[y] for y in orbit)/r)
        if mode == 1:
            check.exact(first != last)
        # A finite positive-time smoothing K_t=(1-d)P_orbit+dI.
        d = Q(1, 37)
        residue = sum((d*(centered[x]-first[x]))**2 for x in space)
        check.exact(residue/(denominator**2*n) <= d*d)
        if mode:
            check.exact(residue > 0)


def parity_classes():
    # Conditional on class j, the second wall is the first plus j, modulo n.
    # Each wall alone is uniform in every class. Only the pair reports j.
    for n in (2, 3, 5):
        iid = Q(1, n*n)
        d = Q(n-1, n)
        for j in range(n):
            joint = Counter((y, (y+j) % n) for y in range(n))
            for i in (0, 1):
                check.exact(all(count == 1 for count in marginal(joint, (i,)).values()))
            check.exact(sum(abs(Q(joint[x], n)-iid)
                            for x in product(range(n), repeat=2))/2 == d)
        for left, right in product((0, 1, 2, 3, 4), repeat=2):
            # Each exterior endpoint copies the hidden class with probability a/4,
            # otherwise draws a fresh uniform class. All weights have one scale.
            full = Counter()
            for j, y, x, z in product(range(n), repeat=4):
                p = left*n*(x == j)+4-left
                q = right*n*(z == j)+4-right
                full[y, (y+j) % n, x, z] += p*q
            check.exact(sum(full.values()) == 16*n**4)
            for coord, weight in [(2, left), (3, right)]:
                check.exact(tv_dependence(full, (0, 1), (coord,)) == d*weight/4)
            score = tv_dependence(full, (0, 1), (2, 3))
            check.exact(max(left, right)*d/4 <= score
                        <= d*(4*left+4*right-left*right)/16)
            check.exact(tv_dependence(full, (0,), (2, 3)) == 0)
            check.exact(tv_dependence(full, (1,), (2, 3)) == 0)
            if left or right:
                check.exact(score > 0)


def priority():
    # At true row j, FT19 simultaneously controls only the candidates at least
    # as heavy as j. The lighter ones can have arbitrary errors in this test.
    weights = [Q(1, 8), Q(3, 8), Q(1, 4), Q(1, 4)]
    delta = Q(1, 2)
    failed_first_hit = 0
    for j in range(4):
        for other in product((Q(0), Q(1, 3), Q(3, 4)), repeat=3):
            targets = list(other)
            targets.insert(j, Q(3, 4))
            for flags in product((0, 1), repeat=4):
                scores, fresh = [], []
                for i, mu in enumerate(targets):
                    covered = weights[i] >= weights[j]
                    err = (2*flags[i]-1)*delta/9
                    scores.append(mu+err if covered else Q(flags[i]))
                    fresh.append(mu-err if covered else Q(0))
                passed = [i for i, s in enumerate(scores) if s > 3*delta/4]
                winner = max(passed, key=lambda i: weights[i])
                check.exact(weights[winner] >= weights[j])
                check.exact(fresh[winner] > delta/3)
                failed_first_hit += fresh[passed[0]] <= delta/3
    check.exact(failed_first_hit > 0)


if __name__ == "__main__":
    check.run([overlap, replication_and_weights, integer_geometry, survival,
               wall_product, tilted_two_walls, empirical_information, four_cuts,
               equal_gaps, phase_and_gaps, array_smoothing, parity_classes, priority])
