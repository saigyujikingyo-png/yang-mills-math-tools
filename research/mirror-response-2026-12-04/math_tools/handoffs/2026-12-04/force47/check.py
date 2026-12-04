"""Exact finite checks for the original Wilson one-line shear estimates."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial


def positive_series(first, next_ratio, terms=64):
    """Bound a positive series once its successive term ratios decrease."""
    term = first
    total = term
    for index in range(terms):
        term *= next_ratio(index)
        total += term
    ratio = next_ratio(terms)
    assert 0 <= ratio < 1
    return total, total + term * ratio / (1 - ratio)


def exponential(x):
    return positive_series(Q(1), lambda index: x / (index + 1))


def bessel(order, x):
    return positive_series(
        (x / 2) ** order / factorial(order),
        lambda index: x * x / (4 * (index + 1) * (index + order + 1)),
    )


def haar_partition(x):
    lo, hi = bessel(1, x)
    return 2 * lo / x, 2 * hi / x


def haar_mean(x):
    num_lo, num_hi = bessel(2, x)
    den_lo, den_hi = bessel(1, x)
    return num_lo / den_hi, num_hi / den_lo


def check_constants():
    e_lo, e_hi = exponential(Q(1))
    universal_k = Q("8.859314")
    # Squared upper comparison for 21 (7/5)^(5/2) / (4e).
    second_moment_budget = universal_k / 2 + Q(4, 81)
    assert (4 * e_lo * second_moment_budget) ** 2 > 21**2 * Q(7, 5) ** 5
    assert 16 * universal_k < Q("141.750")
    assert 20 * universal_k < Q("177.187")
    assert 64 * universal_k < Q("566.997")

    beta, t = Q("2.299188"), Q(7, 16)
    reduced = beta * (1 - t)
    m_lo, m_hi = haar_mean(reduced)
    j_lo, j_hi = haar_partition(beta)
    jr_lo, jr_hi = haar_partition(reduced)
    exp_lo, exp_hi = exponential(t * beta)
    moment_lo = beta * (1 - m_hi) * exp_lo * jr_lo / (t * e_hi * j_hi)
    moment_hi = beta * (1 - m_lo) * exp_hi * jr_hi / (t * e_lo * j_lo)
    full_lo, full_hi = haar_mean(6 * beta)
    d_lo, d_hi = beta * (1 - full_hi), beta * (1 - full_lo)
    k_lo, k_hi = 2 * (moment_lo - d_hi**2), 2 * (moment_hi - d_lo**2)
    assert Q("2.47393476") < moment_lo <= moment_hi < Q("2.47393477")
    assert Q(".24510508") < d_lo <= d_hi < Q(".24510509")
    assert Q("4.82771652") < k_lo <= k_hi < Q("4.82771653")
    assert 16 * k_hi < Q("77.244")
    assert 20 * k_hi < Q("96.555")
    assert 64 * k_hi < Q("308.974")
    print("single-face tilt and two private links: certified constants at beta >= 2 and beta = 2.299188")


def move(point, axis, amount, periods):
    return tuple((value + (amount if i == axis else 0)) % periods[i]
                 for i, value in enumerate(point))


def translate(point, delta, periods):
    return tuple((value + shift) % length
                 for value, shift, length in zip(point, delta, periods))


def clover(missing, periods):
    axes = tuple(axis for axis in range(3) if axis != missing)
    faces = {}
    for t, i, j in product((-1, 1), (0, -1), (0, -1)):
        start = move((0, 0, 0, t % periods[3]), axes[0], i, periods)
        start = move(start, axes[1], j, periods)
        faces[(axes, start)] = Q(1, 8)
    assert len(faces) == 8
    return faces


def face_edges(face, periods):
    (a, b), p = face
    return {(a, p), (b, p), (a, move(p, b, 1, periods)), (b, move(p, a, 1, periods))}


def shear(positive, negative):
    assert positive.keys().isdisjoint(negative)
    return {**positive, **{face: -coefficient for face, coefficient in negative.items()}}


def shift_word(word, delta, periods):
    return {(axes, translate(p, delta, periods)): v for (axes, p), v in word.items()}


def reflection(word, n, periods):
    # z-x=n. The coordinate swap preserves the positive directions of each edge.
    result = {}
    for (axes, (x, y, z, t)), v in word.items():
        reflected_directions = tuple(sorted((2, 1, 0)[a] for a in axes))
        new_foot = ((z - n) % periods[0], y, (x + n) % periods[2], t)
        result[(reflected_directions, new_foot)] = v
    return result


def haar_pair(word, delta, periods):
    # A nonidentical plaquette in the product has an exclusive Haar link.
    shifted = shift_word(word, delta, periods)
    return sum(a * shifted.get(face, 0) for face, a in word.items()) / 4


def check_faces():
    for size in range(4, 24, 2):
        periods = (size, size, size, 6)
        by_axis = [clover(axis, periods) for axis in range(3)]
        for first, second in combinations(range(3), 2):
            for face_a, face_b in product(by_axis[first], by_axis[second]):
                axes_a, foot_a = face_a
                axes_b, foot_b = face_b
                common, = set(axes_a).intersection(axes_b)
                a, = set(axes_a) - set(axes_b)
                b, = set(axes_b) - set(axes_a)
                candidates_a = [p for direction, p in face_edges(face_a, periods) if direction == a]
                candidates_b = [p for direction, p in face_edges(face_b, periods) if direction == b]
                assert any(p[common] != q[common] for p, q in product(candidates_a, candidates_b))
                assert first != second and (foot_a[3] != foot_b[3] or a != b)

        force = shear(by_axis[0], by_axis[2])
        original = shear(by_axis[1], by_axis[0])
        for n in range(size // 2):
            translated = shift_word(force, (-n, 0, n, 0), periods)
            assert reflection(force, n, periods) == {k: -v for k, v in translated.items()}
        for direction, start in {edge for face in force for edge in face_edges(face, periods)}:
            for point in (start, move(start, direction, 1, periods)):
                assert (point[2] - point[0]) % size in {size - 1, 0, 1}
        for n in range(1, size // 2):
            assert haar_pair(force, (0, 0, 2 * n, 0), periods) + haar_pair(
                force, (-n, 0, n, 0), periods
            ) == 0
        force_pairs = [haar_pair(force, (0, 0, n, 0), periods) for n in range(size)]
        original_pairs = [haar_pair(original, (0, 0, n, 0), periods) for n in range(size)]
        assert force_pairs[0] == Q(1, 16) and force_pairs[1] == Q(1, 64)
        assert sum(force_pairs) == Q(3, 32)
        assert sum(original_pairs) == Q(1, 8) == 2 * sum(original_pairs[::2])

        # The original clover z-Nyquist amplitude vanishes as a configuration polynomial.
        nyquist = defaultdict(Q)
        for n in range(size):
            for face, value in shift_word(original, (0, 0, n, 0), periods).items():
                nyquist[face] += (-1) ** n * value
        assert all(value == 0 for value in nyquist.values())
    print("10 ordinary tori: two private links, complete reflection geometry, Haar pairs and parity saturation")


def check_covariance():
    for size in range(4, 28, 2):
        half = size // 2
        values = [[(13 * x * z + 19 * x**2 + 7 * z**3 + 3) % 31
                   for z in range(size)] for x in range(size)]
        odd = [[values[x][z] - values[z][x] for z in range(size)] for x in range(size)]

        def pair(dx, dz):
            return sum(odd[x][z] * odd[(x + dx) % size][(z + dz) % size]
                       for x, z in product(range(size), repeat=2))

        zero = sum(pair(0, r) for r in range(size))
        alternating = sum((-1) ** r * pair(0, r) for r in range(size))
        diagonal = sum(pair(-r, r) for r in range(size))
        chord = sum(pair(0, 2 * n) + pair(-n, n) for n in range(1, half))
        assert min(zero, alternating, diagonal) >= 0
        assert zero + alternating + diagonal == 3 * pair(0, 0) + pair(-half, half) + 2 * chord
        for n in range(1, half):
            assert pair(0, 2 * n) == pair(-2 * n, 0)
            assert pair(0, 2 * n) + pair(-n, n) == Q(
                2 * pair(-n, n) + pair(0, 2 * n) + pair(-2 * n, 0), 2
            )
    print("12 translation groups: signed oblique identity with both nonnegative Fourier remainders")


def check_spectral_atoms():
    # These two cyclic groups have rational cosine tables at every frequency.
    tables = {
        4: [1, 0, -1, 0],
        6: [1, Q(1, 2), Q(-1, 2), -1, Q(-1, 2), Q(1, 2)],
    }
    for size, cosine in tables.items():
        for seed in range(12):
            values = [(2 * i**3 + seed * i + 5) % 13 for i in range(size)]
            covariance = [Q(sum(values[i] * values[(i + r) % size] for i in range(size)), size)
                          for r in range(size)]
            masses = [sum(cosine[(j * r) % size] * covariance[r] for r in range(size)) / size
                      for j in range(size)]
            assert min(masses) >= 0 and sum(masses) == covariance[0]
            second_moment = sum(c * c for c in covariance) / size
            assert second_moment == sum(m * m for m in masses) <= covariance[0] * max(masses)
            for q in range(1, size + 1):
                for j in range(size):
                    block = sum(cosine[(j * (r - s)) % size] * covariance[(r - s) % size]
                                for r, s in product(range(q), repeat=2)) / q**2
                    assert block >= masses[j]
    print("24 rational spectral tables: Fourier block domination and exact cyclic Parseval")


def check_two_walls():
    for size in range(4, 20, 2):
        half = size // 2
        site_pairs = list(product(range(size), repeat=2))
        m = {(x, y): (3 * x**2 + 5 * y**3 + 7 * x * y) % 23 - 8 for x, y in site_pairs}
        # The weight is invariant under a joint translation and under rolling only the far wall.
        weight = {(x, y): 1 + (x - y) % half for x, y in site_pairs}
        far = lambda x, y: (x, (y + half) % size)
        for n in range(1, half):
            translated = {(x, y): m[((x + n) % size, (y + n) % size)] for x, y in site_pairs}
            g = {p: Q(m[p] + translated[p], 2) for p in site_pairs}
            reflection_pair = sum(weight[p] * g[p] * g[far(*p)] for p in site_pairs)
            plus = sum(weight[p] * (g[p] + g[far(*p)]) ** 2 / 4 for p in site_pairs)
            minus = sum(weight[p] * (g[p] - g[far(*p)]) ** 2 / 4 for p in site_pairs)
            same = sum(weight[p] * m[p] * m[far(*p)] for p in site_pairs)
            cross = sum(weight[p] * m[p] * translated[far(*p)] for p in site_pairs)
            assert same + cross == 2 * reflection_pair
            assert -2 * reflection_pair == 2 * (minus - plus)
            assert max(0, -2 * reflection_pair) <= 2 * minus
    print("eight two-wall systems: signed difference of squares and its remote-odd upper bound")


if __name__ == "__main__":
    check_constants()
    check_faces()
    check_covariance()
    check_spectral_atoms()
    check_two_walls()
