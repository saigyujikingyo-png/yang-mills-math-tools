"""Read-only deterministic checks for CL1--36. Run with Python 3 -I -B.

Raw paths, transfer matrices and low-dimensional orbit counts are separate
calculations. Unless a test says float, use Python integers or Fractions.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import cosh, exp, log, sqrt, tanh, fsum


totals = Counter()
roundoff = []


def check(condition, group):
    if not condition:
        raise AssertionError(group)
    totals[group] += 1


def close(actual, expected, group):
    error = abs(actual - expected) / max(1.0, abs(actual), abs(expected))
    roundoff.append(error)
    check(error < 2.0e-12, group)


def matrix(n, func):
    return tuple(tuple(func(i, j) for j in range(n)) for i in range(n))


def identity(n):
    return matrix(n, lambda i, j: int(i == j))


def scale(factor, a):
    return tuple(tuple(factor * x for x in row) for row in a)


def plus(a, b):
    return tuple(tuple(x + y for x, y in zip(u, v)) for u, v in zip(a, b))


def minus(a, b):
    return plus(a, scale(-1, b))


def mm(a, b):
    columns = tuple(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in columns) for row in a)


def chain(operators):
    answer = identity(len(operators[0]))
    for op in operators:
        answer = mm(answer, op)
    return answer


def power(a, k):
    if k < 0:
        raise ValueError("exponent")
    result = identity(len(a))
    while k:
        if k & 1:
            result = mm(result, a)
        k >>= 1
        if k:
            a = mm(a, a)
    return result


def trace(a):
    return sum(row[j] for j, row in enumerate(a))


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def outer(x, y):
    return matrix(len(x), lambda i, j: x[i] * y[j])


def projector(x):
    return scale(F(1, dot(x, x)), outer(x, x))


def mass(a):
    return sum(map(sum, a))


def frob_squared(a):
    return sum(dot(row, row) for row in a)


def psd3(a):
    # All principal minors of a real symmetric 3 by 3 matrix.
    for i in range(3):
        if a[i][i] < 0:
            return False
        for j in range(i):
            if a[i][j] != a[j][i] or a[i][j] ** 2 > a[i][i] * a[j][j]:
                return False
    x, y, z = a
    det = sum(x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3]
                      - y[(i + 2) % 3] * z[(i + 1) % 3]) for i in range(3))
    return det >= 0


def raw_weight(steps, kernel):
    answer = 1
    for x, y in zip(steps, steps[1:]):
        answer *= kernel[x][y]
    return answer


def table(n, counter):
    return matrix(n, lambda i, j: counter[i, j])


# Integer one-step weights. Common scalar is restored only where needed.
K = ((11, 5, 2), (5, 11, 2), (2, 2, 14))
LABELS = ((0, 3, 0), (3, 1, 1), (0, 1, 2))
GOOD = frozenset((0, 1))
P = tuple(projector(x) for x in ((1, 1, 1), (1, 1, -2), (1, -1, 0)))
ROOTS = (18, 12, 6)
H = tuple(matrix(3, lambda x, y: K[x][y] * (LABELS[x][y] == j))
          for j in range(4))


def labels(xs):
    return tuple(LABELS[x][y] for x, y in zip(xs, xs[1:]))


def accepted(values):
    return values[0] in GOOD and all(v == values[0] for v in values)


def constrained(k):
    return plus(power(H[0], k), power(H[1], k))


def labels_and_loops():
    check(psd3(K) and K == plus(plus(scale(18, P[0]), scale(12, P[1])),
                                scale(6, P[2])), "spectrum")
    for i, j in product(range(3), repeat=2):
        check(mm(P[i], P[j]) == scale(int(i == j), P[i]), "spectrum")
    # For W=K/12, these are the exact positive leading roots of H_j.
    # The nonzero blocks for j=0,1 have characteristic polynomial
    # z^2 - 11 z - 4 before rescaling, while j=3 has both signs.
    for b in (8, 9, 10):
        # (11+sqrt(137))/24 is below one. Test the lower cutoff by squaring.
        retained = 137 >= (13-F(24, b))**2
        answer = (retained, retained, F(2, 12) <= F(1, b), F(7, 12) <= F(1, b))
        check({i for i, keep in enumerate(answer) if keep} == GOOD, "threshold")
    all_same, first = Counter(), Counter()
    for xs in product(range(3), repeat=4):
        path = xs + (xs[0],)
        value = raw_weight(path, K)
        word = labels(path)
        first[word[0]] += value
        if len(set(word)) == 1:
            all_same[word[0]] += value
    v, w, q = [], [], []
    for j, h in enumerate(H):
        v.append(F(first[j], 12**4))
        q.append(F(all_same[j], 12**4))
        w.append(F(frob_squared(h), 12**2))
        check(first[j] == trace(mm(h, power(K, 3))), "CL2-loop")
        check(all_same[j] == trace(power(h, 4)), "CL2-loop")
        a, b, c = v[-1], w[-1], q[-1]
        check(b - 1 == a - b + b*b - c - (a - c) - (b - 1)**2,
              "CL2-identity")
        check(c <= a and c <= b*b, "CL2-signs")
    delta = minus(scale(F(1, 12**3), power(K, 3)), scale(F(1, 12), K))
    check(sum((a-b)**2 for a, b in zip(v, w)) <= max(w) * frob_squared(delta),
          "CL2-Cauchy")
    for b in (8, 9):
        direct = 0
        for xs in product(range(3), repeat=b):
            path = xs + (xs[0],)
            if accepted(labels(path)):
                direct += raw_weight(path, K)
            totals["CL3-closed-paths"] += 1
        check(trace(constrained(b)) == direct, "CL3-loop")
        # Negative eigenvalues of both surviving blocks contribute at odd b.
        if b == 9:
            check(direct**2 < 4 * (11 * (direct // 2) +
                                     4 * (trace(constrained(b-1)) // 2)) *
                  (trace(constrained(b-1)) // 2), "CL3-odd-remainder")
        for k in range(2, b + 1):
            upper = scale(3 * 12**(k-2), constrained(2))
            check(psd3(minus(upper, constrained(k))), "CL3-block-order")
    for k in range(2, 8):
        counts = Counter()
        for path in product(range(3), repeat=k + 1):
            if accepted(labels(path)):
                counts[path[0], path[-1]] += raw_weight(path, K)
            totals["CL3-open-paths"] += 1
        check(table(3, counts) == constrained(k), "CL3-open-kernel")


def mistakes(word):
    return (sum(z not in GOOD for z in word)
            + sum(a != b for a, b in zip(word, word[1:])))


def block_expansion():
    # Different block lengths exercise order at shared endpoints.
    widths = (2, 3, 2)
    s, T = sum(widths), 32
    free = [power(K, r) for r in widths]
    good = [constrained(r) for r in widths]
    check(mm(good[0], free[1]) != mm(free[1], good[0]), "CL8-noncommuting")
    direct = [Counter() for _ in range(4)]
    strict = [False] * 3
    for path in product(range(3), repeat=s + 1):
        word = labels(path)
        failed = sum(not accepted(block) for block in
                     (word[:2], word[2:5], word[5:]))
        count = mistakes(word)
        value = raw_weight(path, K)
        check(failed <= count, "CL8-paths")
        for r in range(failed, 4):
            direct[r][path[0], path[-1]] += value
            if r < 3 and count > r:
                strict[r] = True
    check(any(strict), "CL8-strict-inclusion")
    for bad_limit in range(4):
        positive, expanded = scale(0, K), scale(0, K)
        nterms = 0
        for size in range(bad_limit + 1):
            for failed in combinations(range(3), size):
                exact_factors = [minus(free[i], good[i]) if i in failed
                                 else good[i] for i in range(3)]
                positive = plus(positive, chain(exact_factors))
                for k in range(size + 1):
                    for vacant in combinations(failed, k):
                        factors = [free[i] if i in vacant else good[i]
                                   for i in range(3)]
                        term = chain(factors)
                        expanded = plus(expanded, scale((-1)**(size-k), term))
                        schatten(term, vacant, good, widths, T)
                        nterms += 1
        check(nterms <= 3**len(widths), "CL8-count")
        check(expanded == positive == table(3, direct[bad_limit]), "CL8-kernel")
        check(trace(mm(positive, power(K, s))) <= trace(power(K, 2*s)),
              "CL8-short-arc")
    # Entrywise domination does not imply monotonicity of trace norm.
    # For any real 2 by 2 A, ||A||_1^2=||A||_HS^2+2|det A|.
    a, b = ((1, 1), (1, 0)), ((1, 1), (1, 1))
    squared = lambda x: frob_squared(x) + 2 * abs(x[0][0]*x[1][1] -
                                                   x[0][1]*x[1][0])
    check(all(x <= y for u, v in zip(a, b) for x, y in zip(u, v)) and
          squared(a) == 5 and squared(b) == 4, "CL8-mask-warning")


def schatten(term, vacant, good, widths, T):
    # Trace evaluated on the ordered integer product; eigenvalue majorants
    # computed separately. No assumption of a PSD masked kernel.
    s = sum(widths)
    u = sum(widths[i] for i in vacant)
    z = F(T, T-u)
    check(1/z + sum(F(widths[i], T) for i in vacant) == 1,
          "CL9-holder-exponents")
    scale_t = 12
    roots = [r / scale_t for r in ROOTS]
    lams = [log(r) for r in roots]
    D = minus(scale(F(1, scale_t**(T-s)), power(K, T-s)),
              scale(F(1, scale_t**s), power(K, s)))
    measured = abs(float(trace(mm(term, D)) / F(scale_t**s)))
    deltas = [abs(x**(T-s)-x**s) for x in roots]
    zn = sum(x**T for x in roots)
    p = float(z)
    norm = lambda indices: sum(deltas[i]**p for i in indices)**(1/p)
    all_cost = norm(range(3))
    high = [i for i, x in enumerate(lams) if x >= 1/T]
    low = [i for i, x in enumerate(lams) if x < 1/T]
    check(norm(high) <= len(high)**((s-u)/T) * zn**(1-s/T) *
          (1+1e-12), "CL9-high-float")
    moment = sum(x*x*y for x, y in zip(lams, roots))
    thin = sum(y**(p/(2-p)) for y in roots)
    check(norm(low) <= exp(1)*T*sqrt(moment)*thin**(1/p-0.5),
          "CL9-low-float")
    upper = zn**(u/T) * all_cost
    for i, block in enumerate(good):
        if i not in vacant:
            upper *= sqrt(frob_squared(block)) / scale_t**widths[i]
    check(measured <= upper * (1+1e-12), "CL9-full-float")


def window_cover():
    for n in range(24, 105):
        for k in range(6, n//4 + 1):
            gap = k//3
            full = list(range(0, n-gap+1, gap))
            for start in range(n):
                check(any((pos-start) % n <= k-gap for pos in full),
                      "CL7-cyclic-cover")
    for n in range(32, 97):
        for q in range(4, 13):
            starts = [i*n//q for i in range(q+1)]
            longest = (n+q-1)//q
            for start in range(n):
                for k in set((4*longest, n-1, n)):
                    if k > n:
                        continue
                    included = sum(b-a for a, b in zip(starts, starts[1:])
                                   if (a-start) % n + b-a <= k)
                    check(2*included >= k, "CL10-cyclic-count")


def endpoint_tests():
    # Unit kernel K/(21/2), so the same two letters pass at T=8 and T=9.
    roots = [F(2*a, 21) for a in ROOTS]
    unit = scale(F(2, 21), K)
    for T in (8, 9):
        raw, platform = Counter(), Counter()
        for xs in product(range(3), repeat=T):
            path = xs+(xs[0],)
            value = raw_weight(path, K)
            passed = accepted(labels(path))
            for t in range(1, T):
                slot = (t, xs[0], xs[t])
                raw[slot] += value
                if passed:
                    platform[slot] += value
            totals["CL10c-raw-cycles"] += 1
        for t in range(1, T):
            g = T-t
            retained, closure = power(unit, t), power(unit, g)
            near_t = sum(abs(x**t-x) for x in roots)
            near_g = sum(abs(x**g-x) for x in roots)
            cost = sum(unit[x][y]*abs(closure[x][y]-unit[x][y])
                       for x, y in product(range(3), repeat=2))
            check(cost <= max(roots)*near_g, "CL10a-absolute")
            loss = F(0)
            for x, y in product(range(3), repeat=2):
                long = F(2, 21)**T * raw[t, x, y]
                check(long == retained[x][y]*closure[x][y], "CL10b-raw-endpoints")
                keep = closure[x][y] <= 2*unit[x][y]
                loss += abs(long*keep-retained[x][y]*unit[x][y])
            check(loss <= max(roots)*(near_g+near_t), "CL10b-restriction")
            for cutoff in (2, 3, 9):
                restricted = matrix(3, lambda x, y:
                    closure[x][y] if closure[x][y] <= cutoff*unit[x][y] else 0)
                discarded = F(2, 21)**T * sum(
                    platform[t, x, y] for x, y in product(range(3), repeat=2)
                    if not restricted[x][y])
                majorant = unit if t == 1 else scale(F(2, 21)**t, constrained(t))
                check(discarded**2 <= 4*frob_squared(majorant)*near_g**2,
                      "CL10c-platform-disagreement")
                check(frob_squared(restricted) <= cutoff*trace(power(unit, g+1)),
                      "CL10d-HS-cap")
                # Select the top spectral band and compare each separate
                # contribution to its own Holder bound after the actual mask.
                top = scale(roots[0]**t-roots[0], P[0])
                low = minus(minus(retained, unit), top)
                check(abs(trace(mm(restricted, top))) <=
                      cutoff*roots[0]*abs(roots[0]**t-roots[0]), "CL10d-top")
                check(trace(mm(restricted, low))**2 <=
                      frob_squared(low)*frob_squared(restricted), "CL10d-low")


def long_plateau_endpoints():
    # Rank-one semigroup with exponent log 2 and h=2^k. All formulas
    # use the elementary diagonal and off-diagonal circle weights.
    for k in (12, 18, 30, 50, 90, 150):
        h = 2**k
        diag = lambda s: 1+F(2**s-1, h)
        off = lambda s: F(2**s-1, h)
        pl = h*diag(1)**k / (2*h-1)
        for t in range(2, k-1):
            g = k-t
            long = h*diag(t)*diag(g)/(2*h-1)
            other = h*(h-1)*off(t)*off(g)/(2*h-1)
            short = h*diag(t)*diag(1)/(h+2**(t+1)-1)
            check(long+other == 1 and long >= pl, "CL10c-exact-mass")
            check(diag(g) <= 2*diag(1) and off(g) > 2*off(1),
                  "CL10c-two-slice-event")
            check(long-pl <= F(1, 2**t)+F(1, 2**g), "CL10c-rate")
            L = log(h/k**2)
            check(log(float(off(g)/off(1))) >= (g/k)*(L+2*log(L))-1,
                  "CL10d-off-label-float")
            overlap = 1-abs(short-long)
            target = F(h+2**g-1, 2*h-1)
            check(abs(overlap-target) <= F(6, 2**g), "CL20a-long-plateau")
            # In this example the diagonal plateau and high parts give
            # a mixture of zero and nonzero clock rates, with a common root
            # along the whole record. A single grid step has same-state rate
            # nearly 1/2 on the high component, so a two-step run has rate 1/4.
        run = h*diag(1)**2*diag(k-2)/(2*h-1)
        check(abs(run-F(5, 8)) <= F(8, h), "CL30-zero-rate-mixture")


def negative_tail_and_positive_bridge():
    roots = [F(2*u, 21) for u in ROOTS]
    unit = scale(F(2, 21), K)
    last = F(1)
    for s in range(1, 28):
        z = sum(u**s for u in roots)
        negative_mass = roots[-1]**s / z
        check(negative_mass < last, "CL20b-negative-tilt")
        last = negative_mass
        for t in range(1, 7):
            final_z = sum(u**(s+t) for u in roots)
            low = F(0)
            for x in range(3):
                a = power(unit, s)[x][x]/final_z
                b = power(unit, s+t)[x][x]/final_z
                check(a*roots[0]**t >= b, "CL20a-positive-tilt")
                low += max(a-b, 0)
            check(low <= roots[-1]**s*(1-roots[-1]**t)/final_z,
                  "CL20b-negative-tail")
            test = sum((u**(s+t)/final_z) * max(F(1), u)**(-t) for u in roots)
            check(z/final_z-test == roots[-1]**s*(1-roots[-1]**t)/final_z,
                  "CL20c-truncated-trace")
    # Middle eigenfunction has positive root and opposite signs; the
    # absolute-value bridge is a different probability measure.
    u = (1, 1, -2)
    length = dot(u, u)
    q = [F(x*x, length) for x in u]
    for t in (1, 2, 5):
        middle = Counter()
        total = 0
        for path in product(range(3), repeat=t+1):
            value = abs(u[path[0]] * u[path[-1]]) * raw_weight(path, K)
            middle[path[-1]] += value
            total += value
        normalizer = F(total, length)
        check(12**t <= normalizer <= 18**t, "CL20d-normalizer")
        observed = [F(middle[x], total) for x in range(3)]
        check(observed != q, "CL20d-actual-slice")
        for mask in range(8):
            ref = sum(q[x] for x in range(3) if mask & (1 << x))
            got = sum(observed[x] for x in range(3) if mask & (1 << x))
            check(got*normalizer >= 12**t * ref and
                  (got*normalizer)**2 <= 18**(2*t)*ref,
                  "CL20d-actual-bounds")


def high_band_paths():
    # Restore scale 21/2. Then A consists exactly of the first two roots.
    T, t = 8, 2
    check([i for i, u in enumerate(ROOTS) if log(u/(21/2)) >= 1/T]
          == [0, 1], "CL11-cut-float")
    whole, kept, left = Counter(), Counter(), Counter()
    for xs in product(range(3), repeat=T):
        seq = xs + (xs[0],)
        raw = raw_weight(seq, K)
        prefix = seq[:t+1]
        whole[prefix] += raw
        (kept if accepted(labels(seq)) else left)[prefix] += raw
        totals["CL12-closed-paths"] += 1
    z = sum(whole.values())
    hz = ROOTS[0]**T + ROOTS[1]**T
    check(z == trace(power(K, T)), "CL12-trace")
    check(sum(kept.values()) == trace(constrained(T)), "CL12-retained-weight")
    comp = power(K, T-t)
    signed, bands = Counter(), [Counter(), Counter(), Counter()]
    endpoint = Counter()
    for path, value in whole.items():
        x, y = path[0], path[-1]
        raw = raw_weight(path, K)
        for i, (u, a) in enumerate(zip(ROOTS, P)):
            bands[i][path] = raw * u**(T-t) * a[y][x]
        check(value == raw * comp[y][x] ==
              sum(b[path] for b in bands), "CL12-per-prefix")
        signed[path] = (bands[0][path] + bands[1][path]) / hz
        endpoint[x, y] += signed[path]
        check(value == left[path] + kept[path], "CL12-partition")
    check(min(bands[1].values()) < 0, "CL12-signed-band")
    check(sum(signed.values()) == 1 and min(signed.values()) >= 0,
          "CL12-aggregate")
    densities = []
    for x in range(3):
        q = sum(F(ROOTS[i]**T, hz) * P[i][x][x] for i in range(2))
        densities.append(q)
        for index in range(t+1):
            check(sum(prob for path, prob in signed.items()
                      if path[index] == x) == q, "CL12-single-slice")
    raw_t = power(K, t)
    for path, prob in signed.items():
        x, y = path[0], path[-1]
        check(prob == endpoint[x, y] * F(raw_weight(path, K), raw_t[x][y]),
              "CL12-original-bridges")
    # Independent comparison of the positive envelope on complete paths.
    low = Counter()
    gap = 0.0
    for path in whole:
        x, y = path[0], path[-1]
        prob = raw_weight(path, K) / 18**t
        low[path] = prob * sum(float(F(ROOTS[i]**T, hz) * P[i][x][y])
                               for i in range(2))
        high = prob * sqrt(float(densities[x] * densities[y]))
        check(high + 1e-14 >= low[path], "CL13-envelope-float")
        gap += high - low[path]
    check(-1e-12 <= gap <= 1-sum(low.values())+1e-12,
          "CL13-total-cost-float")
    # Common bridges imply equality of weighted, clipped overlaps before
    # and after forgetting the interior. This also tests nonunit odds.
    for a, b in product((1, 2, 5), repeat=2):
        denominator = trace(power(K, 2*t))
        full = sum(min(a * F(raw_weight(p, K)*raw_t[p[0]][p[-1]], denominator),
                       b * signed[p]) for p in whole)
        ends = sum(min(a*F(raw_t[x][y]**2, denominator), b*endpoint[x, y])
                   for x, y in product(range(3), repeat=2))
        check(full == ends, "CL18-bridge-overlap")


def finite_angles():
    phi = ((3, 4), (5, -12), (8, 15))
    d = (5, 13, 17)
    unit = tuple(tuple(F(x, s) for x in v) for v, s in zip(phi, d))
    angle = sum(K[i][j]*d[i]*d[j] * sum((x-y)**2 for x, y
                in zip(unit[i], unit[j])) for i, j in product(range(3), repeat=2))
    phi_cost = 18 * sum(dot(u, u) for u in phi) - sum(
        K[i][j] * dot(phi[i], phi[j]) for i, j in product(range(3), repeat=2))
    d_cost = 18 * dot(d, d) - sum(K[i][j] * d[i] * d[j]
                                  for i, j in product(range(3), repeat=2))
    check(angle == 2*(phi_cost-d_cost) and 0 <= angle <= 2*phi_cost,
          "CL15-energy")
    # A coherent insertion. Global orthogonality kills its integral, but
    # changing just one observed letter leaves the cross term.
    f, g = (1, 1, 1), (1, 1, -2)
    full = [(x+y)**2 for x, y in zip(f, g)]
    diag = [x*x+y*y for x, y in zip(f, g)]
    check(sum(full) == sum(diag) and full[2] != diag[2], "CL17-coherent")
    weights = [F(1, 6), F(1, 2), F(1, 3)]
    check(dot(full, weights) != dot(diag, weights) or
          dot(full, weights[::-1]) != dot(diag, weights[::-1]), "CL17-local")


def intermediate_insertions():
    # Compare a real closed-path sum with all intermediate spectral terms.
    # Cutting down to equal spectral bands is tested as a negative control.
    for t, s in ((1, 2), (2, 3), (2, 5)):
        direct = Counter()
        for xs in product(range(3), repeat=t+s):
            direct[xs[0], xs[t]] += raw_weight(xs+(xs[0],), K)
            totals["CL29-closed-paths"] += 1
        for x, y in product(range(3), repeat=2):
            contributions = {(i, j): ROOTS[i]**t * ROOTS[j]**s *
                             P[i][x][y] * P[j][y][x]
                             for i, j in product(range(3), repeat=2)}
            check(sum(contributions.values()) == direct[x, y], "CL29-all-bands")
            if x == y:
                check(sum(contributions[i, i] for i in range(3)) != direct[x, y],
                      "CL29-diagonal-only-wrong")

    # Exact (noncommuting) telescoping at three successive restrictions.
    for word in product((0, 1), repeat=3):
        lengths = (1, 2, 1)
        W = [scale(F(1, 12**k), power(K, k)) for k in lengths]
        B = [matrix(3, lambda i, j: int(i == j) * w[i][j]) for w in W]
        ops = [b if flag else minus(w, b) for w, b, flag in zip(W, B, word)]
        for root, proj in zip(ROOTS, P):
            factors = [1 if flag else F(root, 12)**k-1
                       for flag, k in zip(word, lengths)]
            scalar = 1
            for a in factors:
                scalar *= a
            lhs = mm(minus(chain(ops), scale(scalar, identity(3))), proj)
            rhs = scale(0, K)
            for j, (op, a) in enumerate(zip(ops, factors)):
                after = 1
                for b in factors[j+1:]:
                    after *= b
                error = minus(op, scale(a, identity(3)))
                term = chain(ops[:j]+[error, proj])
                rhs = plus(rhs, scale(after, term))
            check(lhs == rhs, "CL29-telescope")


def nuisance_chain(n):
    # n physical labels, with a binary nuisance coordinate. The one-step
    # nuisance retains a 2^(-n) bias, so resampling it is not an exact identity.
    nstates = 2*n
    d = 2**n
    row = 4*n*d
    a = matrix(nstates, lambda x, y:
               (1+n*(x//2 == y//2)) * (d + (1 if x%2 == y%2 else -1)))
    check(all(sum(u) == row for u in a), "CL33-positive-rows")
    check(all(x > 0 for u in a for x in u), "CL33-full-support")
    z = frob_squared(a)
    # For a uniform reference, Pi simply re-averages nuisance coordinates.
    pi_op = matrix(nstates, lambda x, y: F(int(x//2 == y//2), 2))
    approx = mm(mm(pi_op, a), pi_op)
    check(mass(approx) == mass(a), "CL32-total")
    entry_l1 = F(sum(abs(c-e) for r, s in zip(a, approx) for c, e in zip(r, s)),
                 nstates*row)
    check(entry_l1 == F(1, d), "CL32-weighted-l1")
    ordinary = matrix(nstates, lambda x, y: F(a[x][y]**2, z))
    high = scale(F(1, nstates*row), a)
    check(mass(ordinary) == mass(high) == 1, "CL19-normalization")
    same_p = sum(ordinary[x][y] for x, y in product(range(nstates), repeat=2)
                 if x//2 == y//2)
    same_q = sum(high[x][y] for x, y in product(range(nstates), repeat=2)
                 if x//2 == y//2)
    check(same_q == F(n+1, 2*n), "CL20-same")
    overlap = sum(min(c, e) for r, s in zip(ordinary, high) for c, e in zip(r, s))
    check(abs(overlap-F(1, 2)) <= F(3, n), "CL19-overlap")
    # Full forward simulation sends the off-label event to the extra symbol.
    for law, rate in ((ordinary, F(1)), (high, F(1, 2))):
        simulated = Counter()
        for x, y in product(range(nstates), repeat=2):
            simulated[y if x//2 == y//2 else -1] += law[x][y]
        error = abs(simulated[-1]-(1-rate))
        error += sum(abs(simulated[y]-rate/nstates) for y in range(nstates))
        check(error/2 <= F(2, n), "CL24-forward")
        # Reverse simulation uses the ordinary conditional law when Y is
        # given and the high-law complement when only the symbol is given.
        reverse_error = F(0)
        for x, y in product(range(nstates), repeat=2):
            colmass = sum(u[y] for u in ordinary)
            simulated_pair = rate/nstates * ordinary[x][y]/colmass
            if x//2 != y//2:
                simulated_pair += (1-rate)*high[x][y]/(1-same_q)
            reverse_error += abs(simulated_pair-law[x][y])
        check(reverse_error/2 <= F(2, n), "CL24-reverse")
    check(1-same_p <= F(1, n), "CL21-errors")

    # The true two-label transition is inferred from the uncompressed
    # two-slice table. Compare the reconstructed three-slice law against
    # every raw triple, not just its two consecutive marginals.
    label_pair = Counter()
    for x, y in product(range(nstates), repeat=2):
        label_pair[x//2, y//2] += high[x][y]
    label_mass = [sum(label_pair[j, k] for k in range(n)) for j in range(n)]
    transition = matrix(n, lambda j, k: label_pair[j, k]/label_mass[j])
    error = F(0)
    raw_two = Counter()
    for x, y, z0 in product(range(nstates), repeat=3):
        actual = F(a[x][y] * a[y][z0], nstates * row**2)
        raw_two[x, z0] += actual
        j, k, l = x//2, y//2, z0//2
        predicted = label_mass[j]*transition[j][k]*transition[k][l]/8
        error += abs(actual-predicted)
        totals["CL35-raw-triples"] += 1
    check(error <= F(2, d) and error > 0, "CL35-chain-l1")
    a2 = power(a, 2)
    for x, z0 in product(range(nstates), repeat=2):
        check(raw_two[x, z0] == F(a2[x][z0], nstates * row**2),
              "CL35-bridge-sum")


def exterior_lists():
    # The list can use the entire complement of the two observed steps.
    # Check the exterior randomization on raw histories and exhibit failure
    # if one silently assumes the same bridge after filtering the circle.
    raw, filtered = {}, {}
    length = 8
    direct = Counter()
    for xs in product(range(3), repeat=length):
        path = xs+(xs[0],)
        x, y, z = xs[:3]
        outside = (x,)+xs[2:]
        weight = raw_weight(path, K)
        raw.setdefault(outside, Counter())[y] += weight
        if not accepted(labels(path)):
            filtered.setdefault(outside, Counter())[y] += weight
        direct[x, z, y] += weight
    k2 = power(K, 2)
    witness = 0
    real = randomized = 0
    for outside, row in raw.items():
        x, z = outside[:2]
        prediction = sum((j+1)*u for j, u in enumerate(outside)) % 3
        for y in range(3):
            bridge = K[x][y]*K[y][z]
            check(row[y]*k2[x][z] == sum(row.values())*bridge,
                  "CL35a-raw-exterior")
            altered = filtered.get(outside, Counter())
            witness += int(altered[y]*k2[x][z] != sum(altered.values())*bridge)
        if prediction not in (x, z):
            real += row[prediction]
            randomized += F(sum(row.values())*direct[x, z, prediction],
                            sum(direct[x, z, y] for y in range(3)))
    check(witness > 0, "CL35a-filtered-bridge-warning")
    check(real == randomized and real > 0, "CL35a-list-randomization")
    for k in (12, 18, 30, 60):
        h = 2**k
        # Directly count triples with equal versus different outer labels.
        # In either case, all eligible middle labels have the same weight.
        off = F(2**(k-2)-1, h)
        same_ends = F(h*(h-1), h*h) * (1+off)
        unequal_ends = F(h*(h-1)*(h-2), h*h) * off
        prob = (same_ends + unequal_ends) / (2*h-1)
        z = lambda s: h-1+2**s
        target = 1 - F(2*z(k-1)-z(k-2), z(k))
        check(abs(prob-target) <= F(2, h), "CL35b-ordinary")
        high = prob / (1-F(h, z(k))*(1+F(1, h))**k)
        check(abs(high-F(1, 4)) <= F(4*k, h), "CL35b-filtered")


def grouped_kernel_raw(m):
    """Independent state-by-state implementation of one CL36 observation step."""
    h = m*m
    return matrix(h, lambda x, y: h*int(x == y) + m*int(x//m == y//m) + 2)


def color_partition(m):
    h = m*m
    return ((h+m+2, (m-1)*(m+2), 2*(h-m)),
            (m+2, h+(m-1)*(m+2), 2*(h-m)),
            (2, 2*(m-1), 2*h+2*(h-m)))


def grouped_small():
    # Check the reduction used for large k against a full h-state matrix.
    for m in (2, 4, 8):
        h = m*m
        raw = grouped_kernel_raw(m)
        block = color_partition(m)
        code = [0 if x == 0 else 1 if x < m else 2 for x in range(h)]
        for x in range(h):
            for d in range(3):
                check(sum(v for y, v in enumerate(raw[x]) if code[y] == d)
                      == block[code[x]][d], "CL36-group-sums")
        for k in (1, 2, 3):
            whole, reduced = power(raw, k), power(block, k)
            check(trace(whole) == h*reduced[0][0], "CL36-full-trace")
            for x in range(h):
                check(whole[x][0] == reduced[code[x]][0], "CL36-full-return")
        # Explicitly sum two observed steps followed by the true complement.
        # We condition the first state to be zero by permutation symmetry.
        k = 5
        rest = power(raw, k-2)
        both_same = one_same = within_other = return_after_change = 0
        all_paths = 0
        for x, y in product(range(h), repeat=2):
            weight = raw[0][x] * raw[x][y] * rest[y][0]
            all_paths += weight
            one_same += weight * (x == 0)
            both_same += weight * (x == y == 0)
            within_other += weight * (0 < x < m)
            return_after_change += weight * (x != 0 and y == 0)
            totals["CL36-raw-prefixes"] += 1
        check(all_paths == power(block, k)[0][0], "CL36-path-total")
        check(both_same == block[0][0]**2 * power(block, k-2)[0][0],
              "CL36-path-both")
        check(one_same == block[0][0] * power(block, k-1)[0][0],
              "CL36-path-one")
        check(within_other == block[0][1]*power(block, k-1)[1][0],
              "CL36-path-list")
        check(return_after_change > 0, "CL36-finite-return")


def grouped_scale(k):
    # m=2^k, T=k t; the common scalar shift cancels exactly in probabilities.
    # Class 0 is the initial state, 1 its group minus itself, 2 other groups.
    m, h = 2**k, 4**k
    block = color_partition(m)
    total = power(block, k)[0][0]
    check(h*total == (3*h-2*m)*h**k, "CL36-peak-trace")
    all_constant = block[0][0]**k
    den = total-all_constant
    one = F(block[0][0]*power(block, k-1)[0][0] - all_constant, den)
    two = F(block[0][0]**2*power(block, k-2)[0][0] - all_constant, den)
    other = F(block[0][1]*power(block, k-1)[1][0], den)
    returned = F((power(block, 2)[0][0]-block[0][0]**2)
                 * power(block, k-2)[0][0], den)
    # Signed high complement from spectral projections, independently of
    # the positive, constant-history subtraction above.
    top = F(h, 2*h-m)
    middle = 1-top
    predicted_other = F((m-1)*(m+2), h)*(top/4 + middle/2)
    check(abs(other-predicted_other) <= F(6*k, m), "CL36-list-complement")
    for value, target in ((one, F(3, 8)), (two, F(5, 32)), (other, F(3, 8)),
                          (two-one*one, F(1, 64)), (returned, F(0))):
        check(abs(value-target) <= F(8*k, m), "CL36-rational-rate")
    if k >= 20:
        check(two-one*one > F(1, 128) and returned < F(1, 1000),
              "CL36-mixture-not-iid")
    return float(one), float(two), float(other), float(two-one*one)


def single_slice_pairs():
    # A positive projector with either flat or concentrated diagonal. Both
    # transfer matrices have the same nontrivial eigenvalue at all times.
    gaps = []
    for n in (4, 8, 16, 32, 64, 128):
        peaked = [1-F(1, n)] + [F(1, n*(n-1))]*(n-1)
        rows = []
        for q in ([F(1, n)]*n, peaked):
            # W_t=I+vv*, v_j^2=q_j; W_2t=I+3vv*, Z_2t=n+3.
            p = [(1+3*x)/(n+3) for x in q]
            check(sum(p) == sum(q) == 1, "CL20-one-slice")
            overlap = F(0)
            measured = F(0)
            q_total = p_total = F(0)
            for i, j in product(range(n), repeat=2):
                # No square root needed in products, also off diagonal.
                mass_p = ((1+q[i])**2 if i == j else q[i]*q[j]) / (n+3)
                mass_q = (q[i]+q[i]**2 if i == j else q[i]*q[j]) / 2
                overlap += min(mass_p, mass_q)
                measured += abs(mass_p-mass_q)
                p_total += mass_p
                q_total += mass_q
            check(p_total == q_total == 1 and overlap == 1-measured/2,
                  "CL20-two-slice")
            ov0 = sum(map(min, p, q))
            predicted = sum(min(x, y/2) for x, y in zip(p, q))
            check(abs(predicted-overlap) <= F(4, n), "CL20-attenuation")
            rows.append((ov0, overlap))
        check(rows[0][0] == 1 and rows[1][0] <= F(5, n), "CL20-same-spectrum")
        gaps.append(tuple(float(t) for row in rows for t in row))
    return gaps[-1]


def boundary_counterexample():
    # Explicit normalized diagonal histories at T=sqrt(h), D=T/2.
    observed = []
    for root_h in (2, 4, 8, 16, 32):
        h = root_h**2
        vals = [1/root_h]*(h//2)+[-1/root_h]*(h//2)
        short = [exp((root_h/2)*z) for z in vals]
        long = [exp(root_h*z) for z in vals]
        tv = fsum(abs(x/fsum(short)-y/fsum(long)) for x, y in zip(short, long))/2
        close(fsum(long)/h, cosh(1), "boundary-float")
        close(fsum(short)/h, cosh(0.5), "boundary-float")
        close(tv, (tanh(1)-tanh(0.5))/2, "boundary-float")
        check(abs(tv-(1-h/fsum(long))) > 0.19, "boundary-fails-float")
        observed.append(tv)
    return observed[-1]


def main():
    labels_and_loops()
    block_expansion()
    window_cover()
    high_band_paths()
    endpoint_tests()
    long_plateau_endpoints()
    negative_tail_and_positive_bridge()
    finite_angles()
    intermediate_insertions()
    for n in (3, 5, 9, 16):
        nuisance_chain(n)
    exterior_lists()
    grouped_small()
    for k in (3, 4, 5, 8, 12, 20, 36, 60):
        rates = grouped_scale(k)
    overlaps = single_slice_pairs()
    boundary = boundary_counterexample()
    print("deterministic checks", sum(totals.values()))
    print(" / ".join(f"{name}={count}" for name, count in sorted(totals.items())))
    print("two-band one, two, list, covariance (k=60)", rates)
    print("flat and peaked single, pair overlaps (n=128)", overlaps)
    print("square-root TV compared with proposed extrapolation",
          boundary, 1-1/cosh(1))
    print("max scaled error among floating equalities", max(roundoff))


if __name__ == "__main__":
    main()
