"""Finite checks for Rect.md. Run with python3 -IB rect_check.py."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import log, pi
from random import Random


# Signed indices of 1,i,j,k. The tests use exact Q8 arithmetic.
GROUP = (1, -1, 2, -2, 3, -3, 4, -4)
TABLE = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))


def mul(x, y):
    sign = 1 if x * y > 0 else -1
    return sign * TABLE[abs(x) - 1][abs(y) - 1]


def inv(x):
    return x if abs(x) == 1 else -x


def real(x):
    return x if abs(x) == 1 else 0


def dist2(x, y):
    return 2 - 2 * real(mul(x, inv(y)))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def matmul(a, b):
    columns = list(zip(*b))
    return [[dot(row, column) for column in columns] for row in a]


def action(h, y):
    return tuple(mul(mul(h[a], y[a]), inv(h[1 - a])) for a in (0, 1))


def ring_word(x, start, length):
    pos, f = start, 1
    for _ in range(abs(length)):
        e = pos if length > 0 else 1 - pos
        f = mul(f, x[e] if length > 0 else inv(x[e]))
        pos = 1 - pos
    return f


def transfer_test():
    """Two spatial edges, unequal positive magnetic weights, actual gauge sum."""
    assert all(mul(mul(x, y), z) == mul(x, mul(y, z))
               for x, y, z in product(GROUP, repeat=3))
    # For beta=log 2 the electric kernel times 4 has Gram form
    # 2 + <u,v> + 1_{u=v}. The common multiplier cancels in all ratios.
    gram = {}
    for x, y in product(GROUP, repeat=2):
        g = real(mul(x, inv(y)))
        gram[x, y] = 2 ** (1 + g)
        assert gram[x, y] == 2 + g + (x == y)
    states = list(product(GROUP, repeat=2))
    idx = {x: i for i, x in enumerate(states)}
    n = len(states)
    labels = range(n)
    weights = [{-1: 2, 0: 3, 1: 7}[real(mul(*x))] for x in states]
    kernel = [[weights[i] * weights[j] * gram[x[0], y[0]] * gram[x[1], y[1]]
               for j, y in enumerate(states)] for i, x in enumerate(states)]
    moves = [[idx[action(h, y)] for h in states] for y in states]
    projection = [[row.count(i) for i in labels] for row in moves]
    assert all(weights[i] == weights[j] for i in labels for j in moves[i])
    assert matmul(projection, projection) == [[n * x for x in row] for row in projection]
    projected = matmul(kernel, projection)
    assert projected == matmul(projection, kernel)
    assert all(projected[i][j] == sum(kernel[i][k] for k in moves[j])
               for i, j in product(labels, repeat=2))
    powers = {1: projected}
    plain = {1: kernel}
    for k in range(2, 6):
        powers[k] = matmul(powers[k - 1], projected)
        plain[k] = matmul(plain[k - 1], kernel)
    widths = (2, 3, 5)
    totals = {j: sum(powers[j][x][x] for x in labels) for j in widths}
    for j in widths:
        # Replacing the projected denominator by the full trace changes it.
        assert totals[j] < n ** j * sum(plain[j][x][x] for x in labels)
        a = powers[j - 1]
        assert all(a[x][y] == a[y][x] and a[x][y] > 0
                   for x, y in product(labels, repeat=2))
        for width in range(1, j):
            z = sum(n**width * plain[width][x][y] * powers[j-width][y][x]
                    for x, y in product(labels, repeat=2))
            assert z == totals[j]
    tests = 0
    for start, ell in product((0, 1), (-7, -4, -2, -1, 1, 2, 3, 5, 8)):
        end = (start + ell) % 2
        f = [ring_word(y, start, ell) for y in states]
        # For ell=2 both temporal sides use one and the same h[start].
        transformed = [[mul(mul(h[start], f[y]), inv(h[end])) for h in states]
                       for y in labels]
        assert transformed == [[f[k] for k in moves[y]] for y in labels]
        physical = {j: [0] * 5 for j in widths}
        reduced = {j: [0] * 5 for j in widths}
        cauchy = {j: [0] * 3 for j in widths}
        for x, y in product(labels, repeat=2):
            block = [0] * 5
            for k, transported in zip(moves[y], transformed[y]):
                block[dist2(f[x], transported)] += kernel[x][k]
            u, v = 1 + real(f[x]), 1 + real(f[y])
            for j in widths:
                tail = powers[j - 1][y][x]
                for d in (0, 2, 4):
                    physical[j][d] += tail * block[d]
                weight = n * kernel[x][y] * tail
                reduced[j][dist2(f[x], f[y])] += weight
                # Test the Hilbert-Schmidt pairing on v_x*u and v_x*(2-u).
                cauchy[j][0] += weight * u * v
                cauchy[j][1] += weight * u * (2 - v)
                cauchy[j][2] += weight * (2 - u) * (2 - v)
        for j in widths:
            assert physical[j] == reduced[j] and sum(reduced[j]) == totals[j]
            if ell == 8:
                assert reduced[j][0] == totals[j]
            if abs(ell) == 2:
                assert min(reduced[j][0::2]) > 0
            aa, ac, cc = cauchy[j]
            assert ac * ac <= aa * cc
            tests += 1
    return tests


def repeated_extension():
    """A symmetric 4D cubature with identity covariance tests the Taylor step."""
    tests = 0
    for scale in (2, 5, 11, 32):
        # z = 1 + xi/scale, xi uniformly distributed on the eight unit axes times 2.
        means = [Fraction(0)] * 8
        for x in GROUP:
            a = 1 + Fraction(2 * real(x), scale)
            b = Fraction(2 if x > 0 else -2, scale) if abs(x) > 1 else Fraction(0)
            denom = 1 + a * a + b * b
            a, b = 2 * a / denom, 2 * b / denom
            assert a * a + b * b <= 1
            re, im = Fraction(1), Fraction(0)
            for t in range(1, 8):
                re, im = a * re - b * im, a * im + b * re
                means[t] += re / 8
        assert means[2] != means[1] ** 2
        for t in range(1, 8):
            assert abs(1 - means[t]) <= min(2, Fraction(56 * t * t, scale**2))
            tests += 1
    assert 32 * pi * pi < 1024 and 16 * 112 / 1024 < log(8)
    return tests


def frame_test():
    """Q8 central measure with the same first two multipliers as rho=1/4."""
    # The weights for +/-1 and the six imaginary units sum to 128.
    step = {x: 35 if x == 1 else 3 if x == -1 else 15 for x in GROUP}
    assert sum(step.values()) == 128
    distribution = {1: 1}
    tests = 0
    for h in range(6):
        mass = 128 ** (2 * h)
        assert sum(distribution.values()) == mass
        for u in GROUP:
            for v in GROUP:
                together = separate = 0
                for x, wx in distribution.items():
                    together += wx * real(mul(inv(v), mul(mul(inv(x), u), x)))
                    for y, wy in distribution.items():
                        separate += wx * wy * real(mul(inv(v), mul(mul(inv(x), u), y)))
                scalar = real(mul(inv(v), u))
                assert together * (1 if abs(u) == 1 else 4**(4*h)) == scalar * mass
                assert separate * 4**(4*h) == scalar * mass**2
                tests += 1
        for _ in range(2):
            updated = Counter()
            for x, wx in distribution.items():
                for y, wy in step.items():
                    updated[mul(x, y)] += wx * wy
            distribution = updated
    return tests


PERIODS = (2, 3, 5, 17)
AXES = tuple(range(4))


def segment(axis, length):
    step = axis + 1 if length > 0 else -axis - 1
    return (step,) * abs(length)


def word(order, delta):
    return tuple(b for i in order for b in segment(i, delta[i]))


def reverse(path):
    return tuple(-b for b in path[::-1])


def walk(field, root, path):
    x = [q % n for q, n in zip(root, PERIODS)]
    f = 1
    for b in path:
        axis = abs(b) - 1
        if b < 0:
            x[axis] = (x[axis] - 1) % PERIODS[axis]
        value = field[tuple(x), axis]
        f = mul(f, value if b > 0 else inv(value))
        if b > 0:
            x[axis] = (x[axis] + 1) % PERIODS[axis]
    return tuple(x), f


def make_field(seed):
    gen = Random(seed)
    return {(x, i): gen.choice(GROUP)
            for x in product(*(range(n) for n in PERIODS)) for i in AXES}


def swap(field, root, before, width, run, after, target, stats):
    """Check equality of the chord costs after removing both common paths."""
    assert run and len(width) == 1 and len(set(run)) == 1
    j, i = abs(width[0]) - 1, abs(run[0]) - 1
    assert j != target and j != i
    stats["swaps"] += 1
    stats["full"] += len(run) == PERIODS[i]
    stats["repeated"] += len(run) > PERIODS[i]
    stats["negative"] += run[0] < 0 or width[0] < 0
    x, _ = walk(field, root, before)
    a, b = run + width, width + run
    u, f = walk(field, root, before + a + after)
    v, g = walk(field, root, before + b + after)
    assert u == v
    assert dist2(f, g) == dist2(walk(field, x, a)[1], walk(field, x, b)[1])


def lifted_test(field):
    stats = Counter()
    root = (1, 2, 4, 16)
    for order in permutations(AXES):
        for sign, extra, turns in product((-1, 1), (-1, 0, 1), (1, 3)):
            delta = [(-1)**i * sign * (turns * n + extra) for i, n in enumerate(PERIODS)]
            blocks = [segment(i, delta[i]) for i in order]
            for axis, b in product(AXES, (-1, 1)):
                width = segment(axis, b)
                pivot = order.index(axis)
                for h in range(3, pivot, -1):
                    swap(field, root, sum(blocks[:h], ()), width, blocks[h],
                         sum(blocks[h + 1:], ()), order[-1], stats)
                dst = delta[:]
                dst[axis] += b
                moved = (sum(blocks[:pivot + 1], ()) + width + sum(blocks[pivot + 1:], ()))
                assert walk(field, root, moved) == walk(field, root, word(order, dst))
                stats["edges"] += 1
    assert all(stats[k] > 0 for k in ("full", "repeated", "negative"))
    return stats


def chart_test(u, v):
    """The target 17-cycle comes after all three short cycles, with r=2."""
    stats = Counter()
    order = (2, 0, 1, 3)
    short = order[:-1]
    roots = ((0, 0, 0, -1), (0, 0, 0, 1))
    assert all(PERIODS[i] < 16 for i in short) and PERIODS[3] >= 16

    def chart_word(root, x, signs):
        delta = [x[i] - (PERIODS[i] if signs[i] else 0) for i in range(3)]
        return word(order, delta + [x[3] - root[3]])

    def frame(root, path):
        return mul(inv(walk(v, root, path)[1]), walk(u, root, path)[1])

    values = {}
    for x in product(range(3), range(4), range(6), (0, 1)):
        prefix = word(short, x)
        if walk(u, roots[0], prefix)[1] != walk(u, roots[1], prefix)[1]:
            stats["different_short_paths"] += 1
        for root in roots:
            paths = {s: chart_word(root, x, s) for s in product((0, 1), repeat=3)}
            for s, p in paths.items():
                values[root, x, s] = frame(root, p)
                for i in short:
                    if s[i]:
                        continue
                    changed = list(s)
                    changed[i] = 1
                    q = paths[tuple(changed)]
                    circle = segment(i, PERIODS[i])
                    earlier = order[:order.index(i)]
                    delta = [x[k] - s[k]*PERIODS[k] for k in range(3)]
                    a = word(earlier, delta)
                    # The suffix may include the long target segment.
                    loops = []
                    for field in (u, v):
                        pq = mul(walk(field, root, p)[1], inv(walk(field, root, q)[1]))
                        assert pq == walk(field, root, a + circle + reverse(a))[1]
                        loops.append(pq)
                    assert dist2(frame(root, p), frame(root, q)) == dist2(*loops)
                    for j in range(len(a) - 1, -1, -1):
                        swap(u, root, a[:j], a[j:j+1], circle, a[j+1:] + reverse(a), 3, stats)
                    assert walk(u, root, circle + a + reverse(a)) == walk(u, root, circle)
                    stats["short_changes"] += 1
                    if x[i] == PERIODS[i]:
                        standard = list(x)
                        standard[i] = 0
                        assert q == chart_word(root, standard, s)
                        old = list(x)
                        old[i] -= 1
                        for sign_choice in (s, tuple(changed)):
                            for point in (old, x):
                                lifted_steps = point[i] - sign_choice[i] * PERIODS[i]
                                assert lifted_steps == (PERIODS[i] * (1 - sign_choice[i])
                                                        - int(point is old))
                        stats["seams"] += 1
    plus = (0, 0, 0)
    for x in product(range(3), range(4), range(6), (0, 1)):
        for i in AXES:
            if x[i] >= (PERIODS[i] if i < 3 else 1):
                continue
            y = tuple(q + (k == i) for k, q in enumerate(x))
            edge = segment(i, 1)
            ux, vx = walk(u, x, edge)[1], walk(v, x, edge)[1]
            # Compare in the common transported frame at y.
            old = [mul(mul(inv(vx), values[z, x, plus]), ux) for z in roots]
            new = [values[z, y, plus] for z in roots]
            assert dist2(*old) == dist2(*(values[z, x, plus] for z in roots))
            # Each step changes a unit-vector distance by at most the two edge errors.
            err = sum(dist2(o, h) for o, h in zip(old, new))
            assert dist2(*new) <= 3 * (dist2(*old) + err)
            stats["overlap_steps"] += 1
    assert stats["different_short_paths"] > 0 and stats["seams"] > 0
    return stats


def dyadic_test(field):
    """Translate every waypoint, including the first random center."""
    stats = Counter()
    gen = Random(1365)
    root = (0, 0, 0, 0)
    for length in (2, 3, 5, 17, 71, 129):
        for x in range(length-1):
            for s in (1, 2, 4, 8, 16, 32, 64):
                a = set(range(max(0, x-s), min(length, x+s+1)))
                b = set(range(max(0, x+1-s), min(length, x+s+2)))
                tv = 1 - Fraction(len(a & b), max(len(a), len(b)))
                assert tv * s <= 1
                stats["open_interval_couplings"] += 1
    for order in permutations(AXES):
        for i, sign in product(AXES, (-1, 1)):
            for _ in range(5):
                x = tuple(gen.randrange(-n, n+1) for n in PERIODS)
                centers = [tuple(xi + gen.randrange(-s, s+1) for xi in x)
                           for s in (16, 8, 4, 2, 1)] + [x]
                shifted = [tuple(q + (axis == i) * sign * PERIODS[i]
                                 for axis, q in enumerate(c)) for c in centers]

                def itinerary(points):
                    path_words = [word(order, points[0])]
                    for a, b in zip(points, points[1:]):
                        path_words.append(word(order, [t-u for u, t in zip(a, b)]))
                    return path_words

                a, b = itinerary(centers), itinerary(shifted)
                assert a[1:] == b[1:]
                y, fa = walk(field, root, sum(a, ()))
                z, fb = walk(field, root, sum(b, ()))
                assert y == z
                prefix = word(order[:order.index(i)], centers[0])
                loop = segment(i, sign * PERIODS[i])
                transported = walk(field, root, prefix + loop + reverse(prefix))[1]
                assert mul(fb, inv(fa)) == transported
                stats["shifted_routes"] += 1
                if abs(centers[0][i]) > PERIODS[i]:
                    stats["shifted_multi_turn"] += 1
    assert stats["shifted_multi_turn"] > 0
    return stats


def arithmetic_test():
    tests = 0
    for period in range(2, 20):
        for ell in range(1, 6 * period + 3):
            q, a = divmod(ell, period)
            for start, direction in product(range(period), (1, -1)):
                counts = Counter((start + direction * k - (direction < 0)) % period
                                 for k in range(ell))
                gram = sum(d*d for d in counts.values())
                assert gram == period*q*q + a*(2*q + 1)
                assert gram * period <= ell * (ell + period)
                assert (gram == ell) == (ell <= period)
                tests += 1
    for nu in (Fraction(1, 17), Fraction(7, 100)):
        w = (nu - Fraction(1, 17)) / 8
        h = Fraction(1, 2) - 4*nu + 4*w
        big_r = Fraction(1, 4) - 3*nu/2 + w
        assert nu < big_r < h
        assert h == (1 + nu)/4 - 30*w
        assert 2*h - Fraction(1, 2) - nu/2 == -60*w
    return tests


def noncommuting_test():
    """Rational points on the two orthogonal one-parameter subgroups."""
    h = Fraction(1, 4096)
    c, s = (1-h*h)/(1+h*h), 2*h/(1+h*h)
    assert c*c + s*s == 1
    cosines, sines = [Fraction(1)], [Fraction(0)]
    for _ in range(32):
        x, y = cosines[-1], sines[-1]
        cosines.append(c*x-s*y)
        sines.append(s*x+c*y)
    tests = 0
    for r, n1, n2 in ((16, 2, 3), (16, 5, 31), (9, 17, 23)):
        tau_prod = min(r, n1)*min(r, n2)
        wide_e2 = 400**2*tau_prod*s**4
        narrow_e2 = 4*n1*s**4
        for a, b in product(range(1, n1+1), range(1, n2+1)):
            ab_last = sines[a]*sines[b]
            ba_last = -ab_last
            squared_chord = (ab_last-ba_last)**2
            assert squared_chord <= a*b*wide_e2
            if b == 1:
                assert squared_chord <= a*narrow_e2
            tests += 1
        assert 2*sines[r]**2 >= r*r*s*s
    return tests


if __name__ == "__main__":
    print("physical trace histograms", transfer_test())
    print("repeated extension", repeated_extension())
    print("endpoint moment identities", frame_test())
    print("label multiplicities", arithmetic_test())
    print("noncommuting rectangles", noncommuting_test())
    field_u, field_v = make_field(365), make_field(563)
    print("lifts", dict(lifted_test(field_u)))
    print("charts", dict(chart_test(field_u, field_v)))
    print("dyadic", dict(dyadic_test(field_v)))
