"""Exact finite checks for the axis-exchange response. Python standard library."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial


def bessel_ratio_cf(order, v, depth=85):
    """Interval from both possible tails of the adjacent-order continued fraction."""
    low, high = Q(0), Q(1)
    for index in range(order + depth, order - 1, -1):
        denom = 2 * (index + 1) / v
        low, high = 1 / (denom + high), 1 / (denom + low)
    return low, high


@lru_cache(maxsize=None)
def bessel_series(order, v):
    term = (v / 2) ** order / factorial(order)
    partial = term
    for k in range(1, 100):
        term *= (v / 2) ** 2 / (k * (k + order))
        partial += term
    ratio = (v / 2) ** 2 / (100 * (100 + order))
    assert ratio < 1
    return partial, partial + term * ratio / (1 - ratio)


def log_unit_interval(x):
    """For 1 <= x <= 2, bound log x by the positive atanh series."""
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    # Round t down and up to a rational grid before taking large powers.
    scale = 10**24
    low = Q((t * scale).__floor__(), scale)
    high = Q((t * scale).__ceil__(), scale)
    total = lambda y: sum(2 * y ** (2 * k + 1) / (2 * k + 1) for k in range(30))
    return total(low), total(high) + 2 * high**61 / (61 * (1 - high * high))


def log_interval(x):
    if x < 1:
        left, right = log_interval(1 / x)
        return -right, -left
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 2**shift:
        shift -= 1
    left, right = log_unit_interval(x / 2**shift)
    l2, u2 = log_unit_interval(Q(2))
    return left + shift * l2, right + shift * u2


def check_characters():
    count = 0
    for v in map(Q, [Q(1, 4), 1, 2, 7, 20, 38]):
        base_lo, base_hi = bessel_series(1, v)
        r0_lo, r0_hi = bessel_ratio_cf(1, v)
        assert v * (-1 + r0_lo) >= -2
        for j in (1, 2, 3, 7, 16, 32, 70):
            lo, hi = bessel_series(j + 1, v)
            nextlo, nexthi = bessel_series(j + 2, v)
            rlo, rhi = bessel_ratio_cf(j + 1, v)
            assert max(nextlo / hi, rlo) <= min(nexthi / lo, rhi)
            dlow = j + v * (rlo - r0_hi)
            dhigh = j + v * (rhi - r0_lo)
            costlow, _ = log_interval(base_lo / hi)
            assert 0 < dlow <= dhigh < costlow + 2
            assert (v * rhi + j + Q(3, 2)) ** 2 < v**2 + (j + Q(3, 2)) ** 2
            count += 1
    # Numerical constants for the all-volume estimate in the article.
    _, l24 = log_interval(Q(24))
    _, l768 = log_interval(Q(768))
    _, l4 = log_interval(Q(4))
    _, l2 = log_interval(Q(2))
    coeff = 6 + Q(5, 4) * (
        Q(6, 5) * l24 + 9 + 6 + 6 * l768 + 6 * l4
        + (2 * l768 + 2 * l2) / 5**4 + Q(3, 5**3)
    )
    assert coeff < 91
    return count


def matmul(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, column)) for column in columns] for row in a]


def cube_geometry():
    """Gauge quotient of the one-cube open spatial graph, three distinct axes."""
    sites = list(product(range(2), repeat=3))
    edges = []
    for x in sites:
        for axis in range(3):
            if not x[axis]:
                y = tuple(1 if i == axis else x[i] for i in range(3))
                edges.append((x, y))
    index = {edge: i for i, edge in enumerate(edges)}
    faces = []
    for normal in range(3):
        for coordinate in (0, 1):
            faces.append(sum(1 << i for i, (x, y) in enumerate(edges)
                             if x[normal] == y[normal] == coordinate))
    assert all(p.bit_count() == 4 for p in faces)
    gauges = []
    for mask in range(1 << (len(sites) - 1)):
        value = {x: int(mask >> i & 1) for i, x in enumerate(sites)}
        gauges.append(sum((value[x] ^ value[y]) << i for i, (x, y) in enumerate(edges)))
    assert len(set(gauges)) == 128
    reps = []
    orbit = {}
    for raw in range(1 << len(edges)):
        if raw in orbit:
            continue
        for transform in gauges:
            orbit[raw ^ transform] = len(reps)
        reps.append(raw)
    rotate = lambda x: (x[1], x[0], x[2])
    perm = [index[rotate(x), rotate(y)] for x, y in edges]
    refl = [orbit[sum(((raw >> i) & 1) << perm[i] for i in range(12))] for raw in reps]
    bad = [sum((raw & p).bit_count() % 2 for p in faces) for raw in reps]
    return reps, gauges, refl, bad, faces


def check_cube():
    # At v=log(2), a negative face has weight 1/4.  Scale the transfer
    # matrix and its derivative by the same constant fixed at this v.
    reps, gauges, refl, bad, faces = cube_geometry()
    n = len(reps)
    assert n == 32
    kernel = [[0] * n for _ in reps]
    deriv = [[0] * n for _ in reps]
    electric = [[0] * n for _ in reps]
    for i, x in enumerate(reps):
        for j, y in enumerate(reps):
            for g in gauges:
                defects = (x ^ y ^ g).bit_count()
                cost = bad[i] + bad[j] + 2 * defects
                weight = 1 << (36 - cost)
                kernel[i][j] += weight
                deriv[i][j] -= cost * weight
                electric[i][j] -= 2 * defects * weight
            assert deriv[i][j] == electric[i][j] - (bad[i] + bad[j]) * kernel[i][j]
    assert all(refl[refl[i]] == i and kernel[refl[i]][refl[j]] == kernel[i][j]
               for i in range(n) for j in range(n))
    k2 = matmul(kernel, kernel)
    k3 = matmul(k2, kernel)
    k4 = matmul(k2, k2)
    def traces(matrix):
        return sum(matrix[i][i] for i in range(n)), sum(matrix[i][refl[i]] for i in range(n))
    z, zr = traces(k4)
    dz, dzr = (4 * x for x in traces(matmul(k3, deriv)))
    r = Q(zr, z)
    h = Q(z - zr, z + zr)
    derivative = Q(dz, z) - Q(dzr, zr)
    score = Q(dz - dzr, z - zr) - Q(dz + dzr, z + zr)
    assert 0 < h < 1 and score == derivative * (1 - h**2) / (2 * h)
    # Direct summation of endpoint-law moments of the true arc ratio.
    second = {}
    for m, (arc, outer) in enumerate(((kernel, k3), (k2, k2), (k3, kernel)), start=1):
        moment = sum(Q(outer[i][j] * arc[i][refl[j]] ** 2, arc[i][j])
                     for i in range(n) for j in range(n)) / z
        mean = Q(sum(outer[i][j] * arc[i][refl[j]]
                     for i in range(n) for j in range(n)), z)
        assert mean == r
        second[m] = moment
    assert second[1] > second[2] == 1 > second[3] >= r**2
    left, right = matmul(deriv, kernel), matmul(kernel, deriv)
    half_deriv = [[left[i][j] + right[i][j] for j in range(n)] for i in range(n)]
    mean_score = -Q(sum(half_deriv[i][j] * k2[i][j] for i in range(n) for j in range(n)), z)
    mean_score_weight = -Q(sum(half_deriv[i][j] * k2[i][refl[j]]
                               for i in range(n) for j in range(n)), z)
    assert 2 * (mean_score_weight - mean_score * r) / r == derivative
    assert Q(-94, 10**6) < derivative < Q(-93, 10**6)
    assert Q(-2784, 1000) < score < Q(-2783, 1000)
    # Independent angle-space evaluation of the electric score.  Gauge-invariant
    # Walsh characters are exactly the even-degree edge subsets (32 on this graph).
    cycles = [mask for mask in range(4096) if all((mask & g).bit_count() % 2 == 0 for g in gauges)]
    assert len(cycles) == n and all(face in cycles for face in faces)
    # Haar and gauge averages in the transfer's scaled integer representation.
    norm = 1 << 48
    for i, x in enumerate(reps):
        for j, y in enumerate(reps):
            amplitude = Q(0)
            rate = Q(0)
            for c in cycles:
                spin = c.bit_count()
                eig = Q(5, 8) ** (12 - spin) * Q(3, 8) ** spin
                term = (-1) ** ((c & (x ^ y)).bit_count() % 2) * eig
                amplitude += term
                rate += term * (-Q(2, 5) * (12 - spin) + Q(2, 3) * spin)
            m = Q(1, 2 ** (bad[i] + bad[j]) * n)
            assert amplitude * m * norm == kernel[i][j]
            assert rate * m * norm == electric[i][j]
    # A three-coupling check with noncommuting magnetic and electric factors.
    # v = log 2, log 4, log 16, so the middle bare coupling is the geometric mean.
    def sector_rows(gamma):
        powers = [gamma**k for k in range(37)]
        ordinary = []
        differential = []
        for i, x in enumerate(reps):
            row, drow = [], []
            for j, y in enumerate(reps):
                costs = [bad[i] + bad[j] + 2 * (x ^ y ^ g).bit_count() for g in gauges]
                row.append(sum(powers[36 - c] for c in costs))
                drow.append(-sum(c * powers[36 - c] for c in costs))
            ordinary.append(row)
            differential.append(drow)
        sq = matmul(ordinary, ordinary)
        normal, twisted = traces(matmul(sq, sq))
        dn, dt = (4 * x for x in traces(matmul(matmul(sq, ordinary), differential)))
        scale = (4096 * gamma**36) ** 4
        return (Q(normal + twisted, 2 * scale), Q(normal - twisted, 2 * scale),
                Q(dn - dt, normal - twisted) - Q(dn + dt, normal + twisted))
    rows = [sector_rows(gamma) for gamma in (2, 4, 16)]
    for col in (0, 1):
        assert rows[1][col] ** 2 < rows[0][col] * rows[2][col] * 2**96
    full = [p + m for p, m, _ in rows]
    hmid = rows[1][1] / rows[1][0]
    gain = full[0] * full[2] * 2**96 * (1 + hmid) ** 2 / (full[1] ** 2 * hmid)
    _, l2 = log_interval(Q(2))
    assert 2 * l2**2 * abs(rows[1][2]) < log_interval(gain)[0]
    return r, derivative, score


def swap_pair(a, b):
    pair = list(product((-1, 1), repeat=2))
    def k(s, x, y):
        return (1 + s * x[0] * y[0]) * (1 + s * x[1] * y[1]) / 4
    z = sum(k(a, x, y) * k(b, x, y) for x in pair for y in pair)
    mean = sum(k(a, x, y[::-1]) * k(b, x, y) for x in pair for y in pair) / z
    second = sum(k(a, x, y[::-1]) ** 2 * k(b, x, y) / k(a, x, y)
                 for x in pair for y in pair) / z
    t = a * b
    assert mean == (1 + t**2) / (1 + t) ** 2
    assert second - 1 == 4 * a * (a - b) * (1 + a**2) * (1 - t) / ((1 - a**2) * (1 + t)) ** 2
    return mean, second


def main():
    print(f"SU(2) Bessel series and continued-fraction bounds: {check_characters()} positive channels")
    r, derivative, score = check_cube()
    print(f"Z2 cube, time 4: r={r}, D'={derivative}, dlog(h)/dv={score}")
    for s in (Q(1, 4), Q(2, 3), Q(3, 4), Q(63, 64)):
        for n in (4, 6, 10):
            for m in range(1, n):
                _, second = swap_pair(s**m, s ** (n - m))
                assert (second > 1) == (2 * m < n)
                assert (second == 1) == (2 * m == n)
    # Coarse, finite rational witness of the half-arc obstruction.
    a, b = Q(1, 8), Q(1, 512)
    mean, second = swap_pair(a, b)
    assert mean**100 > Q(19, 20) and second**100 > 300
    print(f"100 swapped pairs: r>19/20, ordinary second moment>300 (widening to half gives 1)")


if __name__ == "__main__":
    main()
