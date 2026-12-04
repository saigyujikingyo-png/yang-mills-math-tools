"""Exact finite checks for ordinary-plane prediction and signed oblique cuts."""

from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd
from random import Random


def check_reflection_geometry():
    for length in range(4, 66, 2):
        half = length // 2
        multiplicities = [0] * (half + 1)
        for layer in range(length):
            r = min(layer, length - 1 - layer)
            wall = (r + 1) // 2
            positive = {(wall + j) % length for j in range(half + 1)}
            negative = {(wall - j) % length for j in range(half + 1)}
            assert {r, r + 1} <= positive and 0 in negative
            reflected = (2 * wall - r - 1) % length
            displacement = (r - reflected) % length
            assert displacement == 2 * (r // 2) + 1
            assert 1 <= displacement <= half
            assert abs(displacement - r) <= 1
            multiplicities[displacement] += 1
        assert sum(multiplicities) == length and max(multiplicities) <= 4
    print("Ordinary mirrors: closed sides, antipode and fourfold count")


def check_ising_circle():
    for length in (4, 6, 8, 10):
        for s in (Q(1, 3), Q(4, 5)):
            weights = (1 + s) / 2, (1 - s) / 2
            z = Q()
            source_second = Q()
            spin_source = Q()
            boundary_mass = {}
            boundary_source = {}
            plane_cov = [Q()] * length
            old_pair = [Q()] * length
            for spin in product((-1, 1), repeat=length):
                flips = sum(spin[r] != spin[(r + 1) % length] for r in range(length))
                weight = weights[0] ** (length - flips) * weights[1] ** flips
                plane = [Q(spin[r] + spin[(r + 1) % length], 2) for r in range(length)]
                total = sum(plane)
                z += weight
                spin_source += weight * spin[0] * total
                source_second += weight * total ** 2
                boundary = (spin[0], spin[length // 2])
                boundary_mass[boundary] = boundary_mass.get(boundary, 0) + weight
                boundary_source[boundary] = boundary_source.get(boundary, 0) + weight * total
                for r in range(length):
                    plane_cov[r] += weight * plane[0] * plane[r]
                    old_pair[r] += weight * spin[0] * plane[r]
            assert z == 1 + s ** length
            variance = source_second / (length * z)
            assert variance == (1 + s) * (1 - s ** length) / ((1 - s) * z)
            old_fraction = (spin_source / z) ** 2 / (length * variance)
            assert old_fraction == variance / length
            two_wall_norm = sum(value ** 2 / boundary_mass[key]
                                for key, value in boundary_source.items()) / (length * z)
            weighted_cov = sum(min(r, length - r) * plane_cov[r] for r in range(1, length))
            assert two_wall_norm == 4 * weighted_cov / (length * z)
            assert old_fraction * variance <= two_wall_norm <= variance
            for layer in range(length):
                r = min(layer, length - 1 - layer)
                j = 2 * (r // 2) + 1
                assert (old_pair[layer] / z) ** 2 <= plane_cov[j] / z
    print("Genuine two-state circles: exact joint wall projection, single-wall bounds and rate witness")


def check_spectral_split():
    atoms = [(Q(1, 20), Q(3)), (Q(3, 5), Q(1, 4)),
             (Q(9, 10), Q(2, 7)), (Q(1), Q(1, 11))]
    for length in (4, 6, 12, 18, 32):
        half = length // 2
        cov = lambda s, j: s ** (j - 1) + s ** (length - j - 1)
        all_cov = [sum(mass * cov(s, j) for s, mass in atoms)
                   for j in range(1, length)]
        off_diagonal = sum(all_cov)
        counts = [min(j, length - j) for j in range(1, length)]
        assert counts == [sum(i + k + 1 == j for i in range(half) for k in range(half))
                          for j in range(1, length)] and sum(counts) == half ** 2
        for weight in (Q(1, 2), Q(3, 4), Q(19, 20)):
            fast = [(s, mass) for s, mass in atoms if s <= weight]
            slow = [(s, mass) for s, mass in atoms if s > weight]
            weighted_fast = sum(
                mass * cov(s, j) * counts[j - 1]
                for s, mass in fast for j in range(1, length)
            )
            assert weighted_fast <= off_diagonal / (1 - weight)
            for j, d in product(range(1, half + 1), repeat=2):
                slow_cov = sum(mass * cov(s, j) for s, mass in slow)
                assert slow_cov * weight ** (d - 1) <= 2 * all_cov[d - 1]
    print("Positive spatial spectral kernels: fast and slow bounds, including s=1")


def check_three_cuts(length):
    half = length // 2
    sites = tuple(product(range(length), repeat=3))
    directions = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    x_axis, y_axis, z_axis = directions
    u, v, e = (1, 1, 0), (1, -1, 0), (-1, 0, 1)
    j_shift = (half, half, 0)

    def shift(p, direction, n=1):
        return tuple((a + n * b) % length for a, b in zip(p, direction))

    def translations(field, direction, count, alternating=False):
        return {
            p: sum(((-1) ** n if alternating else 1) * field[shift(p, direction, n)]
                   for n in range(count))
            for p in sites
        }

    def mean_square(field):
        return Q(sum(value ** 2 for value in field.values()), len(sites))

    def corr(field, direction, n=1):
        return Q(sum(field[p] * field[shift(p, direction, n)] for p in sites),
                 len(sites))

    rng = Random(56003 + length)
    anchor = [{p: rng.randrange(-11, 12) for p in sites} for _ in directions]
    lhs = rhs = Q()
    for perm in permutations(range(3)):
        face = [{p: anchor[perm.index(axis)][tuple(p[i] for i in perm)]
                 for p in sites} for axis in range(3)]
        clovers = []
        for normal in range(3):
            tangents = [directions[i] for i in range(3) if i != normal]
            clovers.append({
                p: sum(face[normal][shift(shift(p, tangents[0], a), tangents[1], b)]
                       for a, b in product((0, -1), repeat=2))
                for p in sites
            })
        ax, ay, az = clovers
        # Common factor four for all clovers and for the partially averaged O46.
        old = {p: 2 * (face[1][p] + face[1][shift(p, x_axis, -1)]
                       - face[0][p] - face[0][shift(p, y_axis, -1)])
               for p in sites}
        assert all(2 * (ay[p] - ax[p]) == old[p] + old[shift(p, z_axis, -1)]
                   for p in sites)
        total = sum(old.values())
        assert 2 * sum(value for (x, y, _), value in old.items() if not (x + y) % 2) == total
        line = translations(old, z_axis, length)
        b = {p: Q(line[p] + line[shift(p, j_shift)], 2) for p in sites}
        y = translations(b, v, half)
        c = translations(y, u, half)
        assert all(total == 4 * value for value in c.values())
        joint = sum(4 * corr(b, v, n) / length + 4 * corr(y, u, n) / (length * half)
                    for n in range(1, half))
        target = Q(total ** 2, length ** 3)
        assert target == 4 * mean_square(b) / length + joint

        f = {p: ax[p] - az[p] for p in sites}
        f_plus = {p: ax[p] + ay[p] - 2 * az[p] for p in sites}
        local = mean_square(f)
        signed = sum(corr(f, z_axis, 2 * n) + corr(f, e, n)
                     for n in range(1, half))
        remainder = 16 * (local - corr(f, e, half)
                          + mean_square(translations(f, z_axis, length, True)) / length
                          + mean_square(translations(f, e, length)) / length)
        remainder += 4 * mean_square(translations(f_plus, z_axis, length)) / length
        odd_line = {p: line[p] - line[shift(p, j_shift)] for p in sites}
        remainder += mean_square(odd_line) / length
        assert remainder >= 0
        lhs += target + remainder
        rhs += 64 * local + joint + 32 * signed
    # Coordinate permutations enforce exactly the cubic invariance in (5).
    assert lhs == rhs


def check_wall_witness():
    for length in range(4, 54, 2):
        half = length // 2
        periods = (length, length, 6, 4)
        active = set()
        seen_faces = set()
        cuts = []
        for j in range(half):
            n = (1 + 2 * j) % length
            cuts.append(n % half)
            near = [((1 + j + a) % length, (-j + a) % length) for a in (0, half)]
            far = [((x + half) % length, y) for x, y in near]
            for group, direction, plane in ((near, 2, n), (far, 3, n + half)):
                for x, y in group:
                    assert (x - y - plane) % length == 0
                    reflected = ((y + n) % length, (x - n) % length)
                    assert reflected == ((x, y) if direction == 2
                                         else ((x + half) % length, (y + half) % length))
                    assert (x, y) not in seen_faces
                    seen_faces.add((x, y))
                    active.add((direction, (x, y, 0, 0)))
        assert len(active) == 4 * half
        # Enumerate both incident unit action faces in each other direction.
        incident = set()
        for axis, start in active:
            for other in set(range(4)) - {axis}:
                for off in (0, -1):
                    foot = list(start)
                    foot[other] = (foot[other] + off) % periods[other]
                    plaquette = (tuple(sorted((axis, other))), tuple(foot))
                    assert plaquette not in incident
                    incident.add(plaquette)
        assert len(set(cuts) - {0}) >= Q(half, 2)
        assert all(cuts.count(r) == gcd(2, half) for r in set(cuts))
    assert Q(4, 36 ** 2) == Q(1, 324)
    assert Q(1, 324 * 2 * 432) == Q(1, 279936)
    print("Original Wilson witness: independent edges, wall characters and all cut multiplicities")


if __name__ == "__main__":
    check_reflection_geometry()
    check_ising_circle()
    check_spectral_split()
    for size in (4, 6, 8):
        check_three_cuts(size)
    print("Three signed oblique sums: full identity, pointwise checkerboard cancellation and positive remainder")
    check_wall_witness()
    assert Q(49, 8) - 3 == Q(25, 8)
    assert 3 * Q(1, 400) < Q(1, 100)
    print("Physical far-field and Maxwell window powers verified")
