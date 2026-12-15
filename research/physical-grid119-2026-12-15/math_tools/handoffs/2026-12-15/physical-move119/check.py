"""Independent finite checks for M1--M24. Standard library only, no file I/O."""

from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, exp, isclose, log, log1p, pi, sqrt
from random import Random


def close(x, y, tol=2e-11):
    assert isclose(float(x), float(y), rel_tol=tol, abs_tol=tol), (x, y)


def separator():
    """An explicit coefficient-norm certificate for the M12 polynomial."""
    a0, a1, bound = Q(6, 5), Q(3), Q(4)
    j0 = 7
    d = ceil(log(32) * float((bound / a1) ** j0))
    norm = (1 + (a0 / bound) ** j0) ** d - 1
    miss = (1 - (a1 / bound) ** j0) ** d
    assert 0 < norm < Q(1, 32) and 0 < miss < Q(1, 32)
    theta_sq = 4 * (1 + Q(1, 32)) ** 2 / 32
    for k in (1, 3, 5, 9, 13, 23):
        anorm = sum(comb(k, i) * norm**i * (1 + norm) ** (k - i)
                    for i in range(k // 2 + 1, k + 1))
        bad = sum(comb(k, i) * miss**i * (1 - miss) ** (k - i)
                  for i in range(k // 2 + 1, k + 1))
        assert max(anorm, bad) ** 2 <= theta_sq**k < 1
    print(f"separator j0={j0}, d={d}, norm={float(norm):.6g}, "
          f"high miss={float(miss):.6g}")


def reset_pair():
    """One reset block. h identical copies cancel from all probabilities."""
    print("reset   k       P(C)-1/2       disagreement       E[P|1-P|]")
    for k in (4, 8, 16, 32, 64):
        n = 1 + (1 << (8 * k))
        ell = Q(1, 4)

        def power(s):
            value = 2 * k * s
            assert int(value) == value
            return Q(1, 1 << int(value))

        def kernel(s):
            q = power(s)
            return ((1 + (n - 1) * q) / n, (1 - q) / n)

        def trace(s):
            return 1 + (n - 1) * power(s)

        def pair_average(f):
            return n * (f[0] + (n - 1) * f[1]) / trace(4)

        assert trace(4) == 2
        base, longer = kernel(2), kernel(2 + ell)
        weights = tuple(u * u for u in base)
        p = tuple(v / u for v, u in zip(longer, base))
        mean = trace(4 + ell) / trace(4)
        event = tuple(int(u >= mean) for u in p)
        assert event == (0, 1)
        assert pair_average([w * u for w, u in zip(weights, p)]) == mean
        assert pair_average([w * u**2 for w, u in zip(weights, p)]) == (
            trace(4 + 2 * ell) / trace(4))
        err = pair_average([w * u * abs(1 - u) for w, u in zip(weights, p)])
        pr = pair_average([w * u for w, u in zip(weights, event)])
        d, o = kernel(1)
        same_both = n * (d**4 + (n - 1) * o**4) / trace(4)
        disagreement = 2 * (1 - pr - same_both)
        assert 0 < disagreement < 8 * power(1)
        assert abs(pr - Q(1, 2)) < 2 * power(2)
        assert err < 3 * power(ell)
        # The overlapping subarc argument is exact, including clipping.
        u = 2 - Q(1, 8)
        pu = [v / w for v, w in zip(kernel(u + ell), kernel(u))]
        loss = pair_average([c * w * max(v - 1, 0)
                             for c, w, v in zip(kernel(4 - u), kernel(u), pu)])
        hs_plus = pair_average([max(v - w, 0)**2
                                for v, w in zip(kernel(u + ell), kernel(u))])
        assert loss**2 <= hs_plus * trace(2 * (4 - u)) / trace(4)
        print(f"       {k:2d}    {float(pr - Q(1,2)): .5e}"
              f"       {float(disagreement):.5e}         {float(err):.5e}")


def heat_center(x, bits):
    """A cluster with crossing at 7/2, h=2**bits and two moving roots."""
    aa = (9 - 2 * x, 12.5 - 3 * x)
    slope = (-2.0, -3.0)
    length = bits * log(2)

    def values(t, l=length):
        q = [exp(t * val - l) for val in aa]
        return log1p(sum(q)), tuple(u / (1 + sum(q)) for u in q)

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    z1, p1 = values(1)
    z2, p2 = values(2)
    b = z1 - z2
    log_xh = 2 * z1 - z2
    bp = dot(p1, slope) - 2 * dot(p2, slope)
    xp = 2 * dot(p1, slope) - 2 * dot(p2, slope)

    def target(t):
        return t * b + values(t)[0] - log_xh - log(2)

    lo, hi = 2.0, (length + 4) / max(aa)
    assert target(lo) < 0 < target(hi)
    for _ in range(58):
        mid = (lo + hi) / 2
        if target(mid) < 0:
            lo = mid
        else:
            hi = mid
    t = (lo + hi) / 2
    close(target(t), 0)
    _, p = values(t)
    m, g = dot(p, slope), dot(p, aa)
    second = dot(p, [s * s for s in slope])
    variance = second - m * m
    remainder = second - 2 * m * m
    dt = -(t * (m + bp) - xp) / (g + b)
    dlog = t * m + dt * g
    dm = sum(u * d * (t * d + dt * a - dlog)
             for u, d, a in zip(p, slope, aa))
    assert x * dt / t > 15 / 32 and abs(dm - t * remainder) < 8
    xi2 = sum(u * ((d - m)**2 - variance + 2 * (d - m) / (x * t))**2
              for u, d in zip((1 - sum(p), *p), (0, *slope)))
    # Fixed initial layer at the same t and x, with h0=2.
    _, p0 = values(t, log(2))
    v0 = dot(p0, [s * s for s in slope]) - dot(p0, slope)**2
    return t, dt, variance, remainder, xi2, v0


def crossing():
    print("cross  bits     L*int|r-2m^2|     L*int Xi^2     L*int v0"
          "     int T^2(v-v0)/L^2")
    grid = 768
    for bits in (24, 48, 96, 144):
        length = bits * log(2)
        acc = [0.0] * 4
        for i in range(grid + 1):
            x = 3 + i / grid
            t, dt, v, rem, xi2, v0 = heat_center(x, bits)
            assert 0.8 < v < 2.6
            if i in (grid // 4, grid // 2, grid * 3 // 4):
                step = 0.000001
                numerical = (heat_center(x + step, bits)[0] -
                             heat_center(x - step, bits)[0]) / (2 * step)
                close(numerical, dt, 2e-8)
            weight = (0.5 if i in (0, grid) else 1) / grid
            row = (length * abs(rem), length * xi2, length * v0,
                   (t / length)**2 * (v - v0))
            acc = [s + weight * a for s, a in zip(acc, row)]
        assert 0 < min(acc) and max(acc[:3]) < 8 and acc[3] > 0.1
        print(f"      {bits:3d}    " + "   ".join(f"{s:14.7f}" for s in acc))


def mm(a, b):
    cols = tuple(zip(*b))
    return [[sum(u * v for u, v in zip(row, col)) for col in cols] for row in a]


def had(a, b):
    return [[x * y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def powers(a, n):
    out = [[[Q(i == j) for j in range(len(a))] for i in range(len(a))]]
    for _ in range(n):
        out.append(mm(out[-1], a))
    return out


def raw_chain():
    """Costs C=C^t, matrix 2^(-beta C), beta=1-y. Divide derivatives by log(2)."""
    rng = Random(11920261215)
    measurements = 0
    for dim, count in product(range(2, 6), range(4)):
        cost = [[0] * dim for _ in range(dim)]
        for i, j in product(range(dim), repeat=2):
            if i < j:
                cost[i][j] = cost[j][i] = rng.randint(3, 7)
        a = [[Q(1, 1 << c) for c in row] for row in cost]
        assert all(sum(row) < 2 for row in a)  # symmetric, strictly diagonally dominant
        cost_step = had(a, cost)
        power = powers(a, 20)
        for size in (8, 12, 16):
            t = Q(7 + count, 3)
            eps = Q(4, size)
            x = 4
            s = size // 2
            z = [trace(power[size + j]) for j in range(5)]
            local = [trace(mm(cost_step, power[size + j - 1])) / z[j]
                     for j in range(3)]
            # Conditional expected midpoint cost on the retained half.
            ins = mm(mm(power[s // 2], cost_step), power[s - 1 - s // 2])
            states = tuple(product(range(dim), repeat=2))
            wt = [power[s][i][j]**2 / z[0] for i, j in states]
            assert sum(wt) == 1
            rr = [[power[s + k][i][j] * z[0] / (power[s][i][j] * z[k])
                   for i, j in states] for k in range(3)]
            cond = [ins[i][j] / power[s][i][j] for i, j in states]

            def pair(u, v):
                return sum(w * f * g for w, f, g in zip(wt, u, v))

            for i in range(3):
                assert pair(rr[i], cond) == local[i]
                for j in range(3):
                    assert pair(rr[i], rr[j]) == z[0] * z[i + j] / (z[i] * z[j])
            sigma = [(r - 1) / (t * eps) for r in rr[1]]
            xi = [((1 + 2 * eps / x) * v - 2 * (1 + eps / x) * u + 1)
                  / (t * eps)**2 for u, v in zip(rr[1], rr[2])]
            assert pair(xi, rr[0]) == pair(sigma, rr[0]) == 0
            assert 1 + (t * eps)**2 * pair(sigma, sigma) == z[0] * z[2] / z[1]**2
            action = [(size + j) * local[j] for j in range(3)]
            dy = (action[2] - 2 * action[1] + action[0]) / (t * eps)**2
            assert dy == size * pair(xi, cond)
            reflection = sum(v * v for row in ins for v in row) / z[0]
            assert reflection == pair(cond, cond)
            info = size**2 * (reflection - local[0]**2)
            assert dy**2 <= info * pair(xi, xi)
            if size == 12:
                # Same retained half of 6 steps. Total periods 12,10,8.
                alt = {}
                alt_local = {}
                for length in (8, 10, 12):
                    zalt = trace(power[length])
                    alt[length] = [power[length - s][i][j] * z[0] /
                                   (power[s][i][j] * zalt) for i, j in states]
                    alt_local[length] = trace(mm(cost_step, power[length - 1])) / zalt
                    assert pair(alt[length], cond) == alt_local[length]
                theta = [(5 * u - 2 * v - 3) / 3 for u, v in zip(alt[10], alt[8])]
                mixture = [(5 * u + 2 * v + 3) / 10 for u, v in zip(alt[10], alt[8])]
                post = [(5 * u - 2 * v - 3) / (5 * u + 2 * v + 3)
                        for u, v in zip(alt[10], alt[8])]
                assert all(-1 <= v <= 1 for v in post)
                assert pair(mixture, rr[0]) == 1 and pair(mixture, post) == 0
                signed = -12 * alt_local[12] + 20 * alt_local[10] - 8 * alt_local[8]
                assert signed == size * pair(theta, cond)
                assert signed == size * Q(10, 3) * pair(
                    mixture, [u * v for u, v in zip(post, cond)])
            # Independently perturb the coupling and check the signed derivative.
            def susceptibility(y):
                step = [[2.0 ** (-(1 - y) * c) for c in row] for row in cost]
                pw = powers(step, size + 2)
                logs = [log(trace(pw[size + j])) for j in range(3)]
                return (logs[2] - 2 * logs[1] + logs[0]) / float(t * eps)**2
            h = 2e-5
            derivative = (susceptibility(h) - susceptibility(-h)) / (2 * h)
            close(derivative, log(2) * float(dy), 1e-8)
            measurements += 1
    print("exact positive transfer M15/M22/M24 and numerical dy:", measurements)



def qmul(a, b):
    """Q8 encoded by 1,2,3,4 = 1,i,j,k and their negatives."""
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    return (1 if a * b > 0 else -1) * table[abs(a) - 1][abs(b) - 1]


def q8_two_plaquettes():
    """Open pair of Wilson squares, reduced to two ordered holonomies X,Y."""
    group = tuple(range(-4, 0)) + tuple(range(1, 5))
    assert qmul(2, 3) == -qmul(3, 2) == 4
    for x, y, z in product(group, repeat=3):
        assert qmul(x, qmul(y, z)) == qmul(qmul(x, y), z)
    states = list(product(group, repeat=2))
    faces = lambda g: 0 if g == 1 else 2 if g == -1 else 1
    fx, fy = ([Q(faces(t[k])) for t in states] for k in (0, 1))
    action = [x + y for x, y in zip(fx, fy)]
    f = [Q(qmul(x, y) != qmul(y, x)) for x, y in states]
    for base in (2, 3, 5, 11):
        w = [Q(1, base ** int(s)) for s in action]
        w = [v / sum(w) for v in w]

        def pair(a, b):
            return sum(c * x * y for c, x, y in zip(w, a, b))

        def condition(a, key):
            totals, masses = {}, {}
            for i, (x, y) in enumerate(states):
                k = key(x, y)
                totals[k] = totals.get(k, 0) + w[i] * a[i]
                masses[k] = masses.get(k, 0) + w[i]
            return [totals[key(x, y)] / masses[key(x, y)] for x, y in states]

        # Three free outer links on each square, one common link fixing XY.
        ops = ((3, lambda x, y: y), (3, lambda x, y: x), (1, qmul))

        def boundary(a):
            return [[v - u for v, u in zip(a, condition(a, op))]
                    for _, op in ops]

        def heat(a):
            return [sum(v * op[0] for v, op in zip(row, ops))
                    for row in zip(*boundary(a))]

        def averaged(a):
            return [v - u / 7 for v, u in zip(a, heat(a))]

        f1 = averaged(f)
        score = heat(f1)
        assert pair(score, action) == pair(f1, heat(action))
        cost = sum(mult * pair(d, d) for (mult, _), d in zip(ops, boundary(f1)))
        assert 0 < pair(f1, score) == cost
        assert pair(f1, score) ** 2 == cost * pair(f1, heat(f1))
        predicted = [(3 * u + 3 * v + w0) / 4
                     for u, v, w0 in zip(condition(fx, ops[0][1]),
                                         condition(fy, ops[1][1]),
                                         condition(action, ops[2][1]))]
        assert predicted == [s - ds / 4 for s, ds in zip(action, heat(action))]
    print("Q8 two adjacent squares, 64 ordered fluxes, exact beta=log b:", 4)


def su2_action():
    """Recompute d_j using direct Z4 series division and angular quadrature."""
    from decimal import Decimal as D, localcontext
    from math import cos, sin

    minimum = Q(11169, 1000) - 1 / (4 * (Q(49, 36) - Q(681, 1000)))
    assert minimum > Q(108, 10) and 39.6 / (pi * pi) - 4 > 0.012
    with localcontext() as context:
        context.prec = 110
        for b in (1, 2, 4):
            cutoff = 49 * b
            q = [D(1)]
            for i in range(1, cutoff + 241):
                q.append(q[-1] * (9 * b * b) / (i * (i + 1)))
            assert q[-1] < D("1e-500")
            denominator, g = [], []
            for j in range(cutoff + 1):
                terms = [u * ((-1) ** j * comb(i, j)) for i, u in enumerate(q)
                         if i >= j]
                denominator.append(sum(terms))
                num = 2 * sum(i * v for i, v in enumerate(terms, j)) / b
                g.append((num - sum(denominator[k] * g[j - k]
                                    for k in range(1, j + 1))) / denominator[0])
            d = [-v for v in g[1:]]
            assert min(d) > 0 and 0 < sum(d) < g[0] < 6
            a4 = g[0] / 6
            close(d[0], 3 * a4 + 18 * b * (1 - 3 * a4 / (6 * b) - a4 * a4))
            for w in (D(0), D("0.1"), D("0.5"), D("0.9"), D(1)):
                r = float((36 * (1 - w)).sqrt())
                series = [q[0]] + [v * (1 - w)**i for i, v in enumerate(q[1:], 1)]
                exact = 2 * sum(i * v for i, v in enumerate(series)) / (b * sum(series))
                tail = g[0] - exact - sum(v * w**i for i, v in enumerate(d, 1))
                assert -D("1e-90") <= tail <= 6 * w**cutoff + D("1e-90")
                num = den = 0.0
                for j in range(1, 2048):
                    angle = j * pi / 2048
                    z = cos(angle)
                    wt = exp(b * r * (z - 1)) * sin(angle)**2
                    num += wt * (6 - r * z)
                    den += wt
                close(num / den, 6 - exact, 2e-12)
            print(f"SU2 beta={b}, M={cutoff}, d1={float(d[0]):.9f}, "
                  f"sum d={float(sum(d)):.9f}")
    print(f"deletion margin min={float(minimum):.9f}, zeta={39.6/pi**2-4:.9f}")


def posterior_check():
    """Time-oriented reset at p near 3/11. No continuum inputs used."""
    print("posterior  t         p             L2 theta error    L1 posterior error")
    for t in (18, 36, 72, 108, 144):
        h = 3 * (1 << (t - 3))
        n = h + 1

        def kernel(k):
            off = Q((1 << k) - 1, n)
            return 1 + off, off

        def z(k):
            return h + (1 << k)

        p = Q(z(1)**2, z(2) * z(t)) * Q(z(2), z(1))**t
        assert Q(1, 4) < p < Q(1, 3)
        s = t // 2
        base = kernel(s)
        w = [n * u**2 * mult / z(t) for u, mult in zip(base, (1, n - 1))]
        assert sum(w) == 1
        decision = [int(u**2 * z(2) <= 2 * v**2 * z(t))
                    for u, v in zip(base, kernel(1))]
        assert decision == [1, 0]

        def density(a):
            return [v * z(t) / (u * z(a)) for u, v in zip(base, kernel(a - s))]

        r5, r2 = density(5 * t // 6), density(2 * t // 3)
        theta = [(5 * u - 2 * v - 3) / 3 for u, v in zip(r5, r2)]
        mixture = [(5 * u + 2 * v + 3) / 10 for u, v in zip(r5, r2)]
        post = [(3 * u) / (10 * v) for u, v in zip(theta, mixture)]
        assert [int(u > 0) for u in post] == decision
        assert sum(u * v for u, v in zip(theta, w)) == 0
        err2 = sum(mass * (u - d / p + 1)**2
                   for mass, u, d in zip(w, theta, decision))
        err1 = sum(mass * ratio * abs(v - (3 * d - 3 * p) / (7 * d + 3 * p))
                   for mass, ratio, v, d in zip(w, mixture, post, decision))
        assert err2 < Q(200, 1 << (t // 3))
        assert err1 < Q(30, 1 << (t // 6))
        print(f"         {t:3d}    {float(p):.8f}          "
              f"{sqrt(float(err2)):.6e}        {float(err1):.6e}")


def moving_intervals():
    """A scalar interpolation with log h=y, A=9-2x. Tests only M27--M30."""
    print("moving    t     count      net sum          max endpoint error")
    for t in (36, 72, 108, 144):
        intervals = []
        errors = []
        total = 0.0
        for i in range(t + 1):
            x = 3 + i / t
            a = 9 - 2 * x

            def p(y):
                u = log1p(exp(a - y))
                v = log1p(exp(2 * a - y))
                return exp(2 * u - v - t * (u - v) - log1p(exp(t * a - y)))

            def b(y):
                return sum(c * log1p(exp(s * a - y))
                           for c, s in ((1, t), (-2, 5 * t / 6), (1, 2 * t / 3)))

            def source(y):
                return sum(c / (1 + exp(y - s * a))
                           for c, s in ((1, t), (-2, 5 * t / 6), (1, 2 * t / 3)))

            def threshold(goal):
                lo, hi = t * a - 2, t * a
                assert p(lo) < goal < p(hi)
                for _ in range(64):
                    mid = (lo + hi) / 2
                    if p(mid) < goal:
                        lo = mid
                    else:
                        hi = mid
                close(p(hi), goal)
                return hi

            start, stop = threshold(0.25), threshold(1 / 3)
            if intervals:
                assert stop < intervals[-1][0]
            intervals.append((start, stop))
            delta = b(start) - b(stop)
            errors.append(abs(delta - log(4 / 3)))
            steps = 64
            integral = sum((1 if j in (0, steps) else 4 if j % 2 else 2)
                           * source(start + (stop - start) * j / steps)
                           for j in range(steps + 1)) * (stop - start) / (3 * steps)
            close(delta, integral, 1e-10)
            total += integral
        assert max(errors) < 8 * exp(-t / 6) + 1e-12 and total > 0.28 * t
        print(f"        {t:3d}     {len(intervals):3d}        {total:10.6f}"
              f"           {max(errors):.5e}")


def torus_scalar():
    """Sampled M39 and deterministic same-W fibres. Does not sample Gibbs fields."""
    from math import cos, sin

    grid = 2048
    angles = [cos((j + 0.5) * pi / grid) for j in range(grid)]

    def g_and_curvature(b, v):
        r = sqrt(v)
        s = b * r
        q = [exp(s * (z - 1)) for z in angles]
        weight = sum(q)
        a = sum(u * z for u, z in zip(q, angles)) / weight
        variance = sum(u * (z - a)**2 for u, z in zip(q, angles)) / weight
        third = sum(u * (z - a)**3 for u, z in zip(q, angles)) / weight
        curvature = (-a + s * variance + s * s * third) / (4 * r**3)
        return r * a, -curvature

    for b in (1, 2, 4, 8, 16, 64, 256):
        values = [g_and_curvature(b, v)[1] for v in (1, 4, 9, 18, 25, 30, 36)]
        assert all(a > c for a, c in zip(values, values[1:]))
        assert 0.0005 < values[-1] < 0.002
        # Each v lies on the real geometry v=26+10*cos(phi), D=5.
        center, width = 36 - 4 / b, 2 / b
        curvature = (2 * g_and_curvature(b, center)[0]
                     - g_and_curvature(b, center + width)[0]
                     - g_and_curvature(b, center - width)[0])
        assert 0.002 < curvature * b**2 < 0.01
        for j in range(24):
            phi = 2 * pi * j / 24
            w = 1 / (10 * sqrt(1 + 6 * b))
            direction = 1 if sin(phi) * cos(phi) >= 0 else -1
            lo = phi + direction * w / 2
            hi = phi + direction * w
            arc = abs(cos(hi) - cos(lo))
            assert 0.1 * w * (abs(sin(phi)) + w) < arc < w * (abs(sin(phi)) + w)
        print(f"torus b={b:3d}, -G''(36)={values[-1]:.9f}, "
              f"b^2 fibre difference={curvature * b**2:.9f}")


def packing_moments():
    """Independent two-valued fibre residuals, checking the norm powers in M41."""
    for n in (1, 2, 3, 8, 21, 64, 256, 512):
        weights = [Q(comb(n, k), 1 << n) for k in range(n + 1)]

        def moment(power):
            return sum(p * abs(2 * k - n)**power for k, p in enumerate(weights))

        one, two, four = (moment(j) for j in (1, 2, 4))
        assert two == n and four == 3 * n * n - 2 * n
        assert two**3 <= one**2 * four
        assert Q(n, 3) <= one**2 <= n
    print("packing: 8 exact conditional-product moment checks")


def main():
    packing_moments()
    torus_scalar()
    posterior_check()
    moving_intervals()
    separator()
    reset_pair()
    crossing()
    raw_chain()
    q8_two_plaquettes()
    su2_action()
    print("All finite checks passed. No continuum or production-law claim.")


if __name__ == "__main__":
    main()

