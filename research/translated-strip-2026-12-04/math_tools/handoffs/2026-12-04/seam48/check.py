"""Finite incidence checks, Haar moment checks, and rational Wilson bounds."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


def next_site(site, axis, size, twist):
    coords = list(site)
    coords[axis] = (coords[axis] + 1) % size
    if axis == 0 and coords[0] == 0 and twist:
        coords[1], coords[2] = coords[2], coords[1]
    return tuple(coords)


def next_axis(site, axis, size, twist):
    if twist and site[0] == size - 1 and axis in (1, 2):
        return 3 - axis
    return axis


def face(site, first, second, size, twist):
    moved = next_site(site, second, size, twist)
    parallel = next_axis(site, first, size, twist) if second == 0 else first
    return (
        ((site, first), 1),
        ((next_site(site, first, size, twist), second), 1),
        ((moved, parallel), -1),
        ((site, second), -1),
    )


def endpoints(edge, size, twist):
    site, axis = edge
    return site, next_site(site, axis, size, twist)


def directed_ends(loop, size, twist):
    result = []
    for edge, sign in loop:
        start, end = endpoints(edge, size, twist)
        result.append((start, end) if sign > 0 else (end, start))
    return result


def is_closed(loop, size, twist):
    ends = directed_ends(loop, size, twist)
    return all(end == ends[(i + 1) % 4][0] for i, (_, end) in enumerate(ends))


def edge_set(loop):
    return frozenset(edge for edge, _ in loop)


def time_shift(edge, size, twist):
    site, axis = edge
    return next_site(site, 0, size, twist), next_axis(site, axis, size, twist)


def top_counts(loop, size, twist):
    return Counter(site for pair in directed_ends(loop, size, twist) for site in pair if site[0] == 0)


def chosen_sites(size):
    for x, y in combinations(range(size), 2):
        for j in range(size // 2):
            yield (size - 1, x, y, 2 * j)


def geometry(size, twist):
    volume = size**4
    directions = (*combinations((1, 2, 3), 2), (1, 0), (2, 0), (3, 0))
    degrees = Counter()
    mismatches = 0
    chosen = set(chosen_sites(size))
    marked = set()
    for site in product(range(size), repeat=4):
        for first, second in directions:
            loop = face(site, first, second, size, twist)
            assert len(edge_set(loop)) == 4 and is_closed(loop, size, twist)
            degrees.update(edge for edge, _ in loop)
            shifted = frozenset(time_shift(edge, size, twist) for edge, _ in loop)
            translated = face(next_site(site, 0, size, twist), next_axis(site, first, size, twist),
                              next_axis(site, second, size, twist), size, twist)
            assert shifted == edge_set(translated)
            if site[0] != size - 1 or second != 0:
                continue
            wrong = face(site, first, second, size, not twist)
            if loop == wrong:
                assert first == 3 and site[1] == site[2]
                continue
            mismatches += 1
            assert not is_closed(wrong, size, twist)
            counts = top_counts(wrong, size, twist)
            assert min(counts.values()) == 1
            if site in chosen and first == 3:
                assert len(counts) == 4 and marked.isdisjoint(counts)
                marked.update(counts)
    assert len(degrees) == 4 * volume and set(degrees.values()) == {6}
    assert mismatches == 3 * size**3 - size**2
    assert len(marked) == 4 * len(chosen)
    assert F(len(chosen), size**3) >= F(4, 25)
    return mismatches, len(chosen)


def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def inverse(q):
    return (q[0], -q[1], -q[2], -q[3])


UNIT = (1, 0, 0, 0)
Q8 = [tuple(int(i == k) * sign for i in range(4)) for k in range(4) for sign in (-1, 1)]
CONFIG = [
    tuple(F(x, norm) for x in row)
    for row, norm in [((1, 2, 2, 0), 3), ((2, -1, 0, 2), 3), ((0, 1, 2, 2), 3),
                      ((1, 1, 1, 1), 2), ((3, 4, 0, 0), 5), ((0, 3, 4, 0), 5)]
]


def link(edge):
    (t, x, y, z), axis = edge
    return CONFIG[(t + 3 * x + 5 * y + 7 * z + 11 * axis) % len(CONFIG)]


def transformed_trace(loop, gauge, size, twist):
    out = UNIT
    for edge, sign in loop:
        start, end = endpoints(edge, size, twist)
        value = qmul(gauge.get(start, UNIT), qmul(link(edge), inverse(gauge.get(end, UNIT))))
        out = qmul(out, value if sign > 0 else inverse(value))
    return out[0]


def gauge_moments(twist):
    # Q8 agrees with SU(2) Haar on all polynomials through degree two in one
    # independent unit quaternion, by its zero mean and covariance I/4.
    size = 5
    assert qmul(CONFIG[0], CONFIG[1]) != qmul(CONFIG[1], CONFIG[0])
    assert all(qmul(q, inverse(q)) == UNIT for q in CONFIG + Q8)
    sites = list(chosen_sites(size))[:2]
    correct = [face(s, 3, 0, size, twist) for s in sites]
    wrong = [face(s, 3, 0, size, not twist) for s in sites]
    pivots = [next(s for s, count in top_counts(loop, size, twist).items() if count == 1) for loop in wrong]
    assert pivots[0] not in top_counts(wrong[1], size, twist)
    assert pivots[1] not in top_counts(wrong[0], size, twist)
    initial = [transformed_trace(loop, {}, size, twist) for loop in correct]
    moments = Counter()
    for q, r in product(Q8, repeat=2):
        gauge = dict(zip(pivots, (q, r)))
        assert [transformed_trace(loop, gauge, size, twist) for loop in correct] == initial
        a, b = [transformed_trace(loop, gauge, size, twist) for loop in wrong]
        for m, n in product(range(3), repeat=2):
            moments[m, n] += a**m * b**n
    marginal = (F(1), F(0), F(1, 4))
    for (m, n), value in moments.items():
        assert value / 64 == marginal[m] * marginal[n]


def exp_lower(x, order=24):
    return sum((F(x) ** k / factorial(k) for k in range(order + 1)), F(0))


def exp_upper(x, order=24):
    x = F(x)
    ratio = x / (order + 2)
    assert 0 <= ratio < 1
    return exp_lower(x, order) + x ** (order + 1) / factorial(order + 1) / (1 - ratio)


def rational_checks():
    pi_upper = F(22, 7)
    assert 8 / (3 * pi_upper**3) > F(1, 12)
    assert pi_upper**5 < 18**2
    assert pi_upper**5 < 4**2 * 2**5
    assert exp_lower(7) > 768 and exp_lower(F(5, 2)) > 9
    assert 2 * (3 + 4 * 7 + 3 * F(5, 2)) < 80
    assert F(9, 5) + F(3, 5**4) < 2
    assert exp_lower(5) > 128 and 80 + 2 * 5 < 128
    assert 80 + 9 + F(3, 5**3) < 90
    assert F(90 * 25, 4) < 563
    assert F(10, 7) ** 2 > 2 and F(4, 3) ** 2 < 2
    assert exp_upper(1) < F(11, 4) and exp_upper(3) < 21
    assert 1 / (4 * F(10, 7) * F(11, 4)) > F(1, 16)
    assert F(4, 3) / (2 * 21) > F(1, 32)
    assert (4 - F(4, 3)) / (19 * 16 * 32) == F(1, 3648)

    weights = {p: F(9 if p == (0, 0, 0) else 1, 16) for p in product(range(2), repeat=3)}
    seam = sum(weight for (x, y, _), weight in weights.items() if x == y)
    translation = sum(weight * (-1) ** ((x - y) % 2) for (x, y, _), weight in weights.items())
    assert (seam, translation) == (F(3, 4), F(1, 2))
    assert 1 - translation**2 == 1 - max(0, 2 * seam - 1)**2


def main():
    for size in (5, 6, 7, 8):
        untwisted = geometry(size, False)
        assert geometry(size, True) == untwisted
        print(f"N={size}: {untwisted[0]} mismatched faces, {untwisted[1]} disjoint Haar loops in either geometry")
    for twist in (False, True):
        gauge_moments(twist)
    print("Exact SU(2) Haar moments through bidegree (2,2): E[P1^2 P2^2] = 1/16")
    rational_checks()
    size, v = 256, 1024
    log_moment_lower = v * (3 * size**3 - size**2) - 90 * size**3
    print(f"N={size}, v={v}: log E_0[(dmu_R/dmu_0)^2] >= {log_moment_lower}")
    print("All rational bounds passed; Var(S) >= N^4/(3648 v^2) for v >= 128.")


if __name__ == "__main__":
    main()
