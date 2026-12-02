"""Exact Maxwell exterior-variance limits for the physical plaquette footprints."""

from fractions import Fraction as F
from math import cos, fsum, isqrt, pi


ORIGIN = (0, 0, 0, 0)


def move(site, axis, amount=1):
    return tuple(x + (amount if j == axis else 0) for j, x in enumerate(site))


def oriented_boundary(face):
    site, a, b = face
    return (((site, a), 1), ((move(site, a), b), 1),
            ((move(site, b), a), -1), ((site, b), -1))


CENTRE = (ORIGIN, 0, 1)
FOUR = [edge for edge, _ in oriented_boundary(CENTRE)]
RIGHT = move(ORIGIN, 0)


def solve(matrix, vector):
    """Eliminate in a positive definite Gram matrix over the rationals."""
    rows = [list(map(F, row)) + [F(value)] for row, value in zip(matrix, vector)]
    for j, pivot_row in enumerate(rows):
        pivot = pivot_row[j]
        assert pivot > 0
        rows[j] = [x / pivot for x in pivot_row]
        for i in range(len(rows)):
            if i != j:
                coefficient = rows[i][j]
                rows[i] = [x - coefficient * y for x, y in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def touched_faces(interior):
    return {(root, min(a, b), max(a, b)) for site, a in interior
            for b in range(4) if a != b for root in (site, move(site, b, -1))}


def gram_matrix(rows):
    columns = list(zip(*rows))
    return [[sum(x*y for x, y in zip(left, right)) for right in columns]
            for left in columns]


def curvature_left(interior):
    """Build all physical incidence rows, including each exterior staple."""
    rows = {}
    for face in touched_faces(interior):
        signs = dict(oriented_boundary(face))
        row = [signs.get(edge, 0) for edge in interior]
        rows[face] = row
    # At five neighbours the original right edge shares all its staples.
    # The others have private faces, after which a shared face controls it.
    anchored = set()
    while len(anchored) < len(interior):
        before = len(anchored)
        for row in rows.values():
            remaining = {j for j, x in enumerate(row) if x} - anchored
            if len(remaining) == 1:
                anchored.update(remaining)
        assert len(anchored) > before
    gram = gram_matrix(rows.values())
    centre = rows[CENTRE]
    coefficient = solve(gram, centre)
    return F(1, 2) - sum(x * y for x, y in zip(centre, coefficient))


def variance(left):
    return F(3, 2) * left**2


def check_detours():
    for period in (12, 17):
        def wrap(edge):
            site, axis = edge
            return (site[:3] + (site[3] % period,), axis)

        for depth in (1, 3):
            for signs in ((1,), (-1, 1)):
                inside = FOUR + [(move(RIGHT, 3, sign*j), 1)
                                 for sign in signs for j in range(1, depth + 1)]
                sites = [move(RIGHT, 3, sign*(depth + 1)) for sign in signs]
                tips = {wrap((site, 1)) for site in sites}
                used = {wrap(edge) for face in touched_faces(inside)
                        for edge, _ in oriented_boundary(face)}
                detours = {wrap(edge) for site in sites for edge in
                           ((site, 2), (move(site, 2), 1), (move(site, 1), 2))}
                used = (used - {wrap(edge) for edge in inside} - tips) | detours
                lengths = range(depth, period - 1) if signs == (1,) else [period - 1]
                for length in lengths:
                    long = FOUR + [(move(RIGHT, 3, j), 1) for j in range(1, length + 1)]
                    assert not used.intersection(wrap(edge) for edge in long)


def plaquette_edges_at(time):
    return [(move(site, 3, time), axis) for site, axis in FOUR]


def periodic_site(site, periods):
    return tuple(x % period for x, period in zip(site, periods))


def periodic_edge(edge, periods):
    site, axis = edge
    return periodic_site(site, periods), axis


def periodic_faces_and_boundaries(interior, periods):
    faces = {(periodic_site(site, periods), a, b) for site, a, b in touched_faces(interior)}
    return {face: {periodic_edge(edge, periods): sign for edge, sign in oriented_boundary(face)}
            for face in faces}


def tridiagonal_recurrence(index, first, second):
    for _ in range(index):
        first, second = second, 9*second - first
    return first


def check_four_edge_tube():
    signs = [sign for _, sign in oriented_boundary(CENTRE)]
    for period in (3, 4, 5, 8):
        periods = (6, 7, 8, period)
        tube = [edge for time in range(period) for edge in plaquette_edges_at(time)]
        boundaries = periodic_faces_and_boundaries(tube, periods)
        gram = gram_matrix([[boundary.get(edge, 0) for edge in tube]
                            for boundary in boundaries.values()])
        for i, row in enumerate(gram):
            t, a = divmod(i, 4)
            for j, entry in enumerate(row):
                u, b = divmod(j, 4)
                if t == u:
                    expected = 5*(a == b) + signs[a]*signs[b]
                elif (t-u) % period in (1, period-1):
                    expected = -int(a == b)
                else:
                    expected = 0
                assert entry == expected
        source = [boundaries[CENTRE].get(edge, 0) for edge in tube]
        kappa = sum(x*y for x, y in zip(source, solve(gram, source)))
        # The diagonal minor is an open path. The cyclic determinant is the
        # sum of the two characteristic roots to power N, less two.
        open_minor = tridiagonal_recurrence(period - 1, 1, 9)
        cyclic_determinant = tridiagonal_recurrence(period, 2, 9) - 2
        assert kappa == F(4*open_minor, cyclic_determinant)
        spectral = 4/period * fsum(1/(9 - 2*cos(2*pi*k/period)) for k in range(period))
        assert abs(float(kappa) - spectral) < 1e-14
        print("four edges per time, periodic extent", period, "curvature variance", kappa)

    for depth in (0, 1, 3, 5):
        inside = [edge for t in range(-depth, depth + 1) for edge in plaquette_edges_at(t)]
        half_minor = tridiagonal_recurrence(depth, 1, 9)
        determinant = tridiagonal_recurrence(2*depth + 1, 1, 9)
        assert curvature_left(inside) == F(1, 2) - F(4*half_minor**2, determinant)
        for period in (14, 17):
            periods = (6, 7, 8, period)
            tube = {edge for time in range(period) for edge in plaquette_edges_at(time)}
            inside_set = {periodic_edge(edge, periods) for edge in inside}
            tips = {periodic_edge(edge, periods) for time in (-depth-1, depth+1)
                    for edge in plaquette_edges_at(time)}
            boundaries = periodic_faces_and_boundaries(inside_set, periods)
            used = set().union(*boundaries.values())
            assert len(tips) == 8 and used & (tube - inside_set) == tips
            assert all(sum(edge in face for face in boundaries.values()) == 1 for edge in tips)
            detours = {periodic_edge(edge, periods) for site, axis in tips for edge in
                       ((site, 2), (move(site, 2), axis), (move(site, axis), 2))}
            assert not ((used - inside_set - tips) | detours) & tube

    scale = 10**18
    root_low = F(isqrt(77*scale**2), scale)
    root_high = root_low + F(1, scale)
    assert root_low**2 < 77 < root_high**2
    for root in (root_low, root_high):
        left = F(1, 2) - 4/root
        assert F(".63176823298454") < (18*left)**2 < F(".63176823298455")
        assert F(".00292485293048") < variance(left) < F(".00292485293049")
    print("four edges per time, full period, retained fraction in .63176823298454 .63176823298455")


def main():
    check_detours()
    check_four_edge_tube()
    neighbours = [(move(RIGHT, axis, sign), 1)
                  for axis, sign in ((3, 1), (3, -1), (2, 1), (2, -1), (0, 1))]
    initial = curvature_left(FOUR)
    assert initial == F(1, 18) and variance(initial) == F(1, 216)
    for count in range(6):
        left = curvature_left(FOUR + neighbours[:count])
        assert left == F(15 - count, 270 - 8*count)
        fraction = 1 - (left / initial)**2
        if count in (1, 2, 5):
            print("neighbours", count, "remaining colour variance", left,
                  "removed fraction", fraction, float(fraction))
    first = curvature_left(FOUR + neighbours[:1])
    assert variance(initial) - variance(first) == F(1285, 216*17161)
    precision_inverse = F(8, 45)
    coupling = F(1, 9)
    left = initial
    line = FOUR.copy()
    for j in range(1, 13):
        previous = left
        precision_inverse = 1 / (6 - precision_inverse)
        left -= coupling**2 * precision_inverse
        coupling *= precision_inverse
        line.append((move(RIGHT, 3, j), 1))
        assert curvature_left(line) == left
        assert left >= F(103, 1944) and 0 < precision_inverse < F(1, 5)
        relative = 1 - (left / previous)**2
        if j <= 3:
            print("time column", j, "remaining colour variance", left,
                  "relative step loss", relative, float(relative))
        if j == 2:
            assert left == F(163, 3054)
            assert relative == 1 - F(21353, 21378)**2
    tau_low = F("0.35330586")
    c_low = (4 * tau_low - 1) / 6
    assert 6 * c_low**4 / variance(initial) > F("0.029156")
    theta = F(0)
    for depth in range(1, 7):
        theta = 1 / (6 - theta)
        for signs in [(1,), (-1, 1)]:
            branches = [(move(RIGHT, 3, sign*j), 1)
                        for sign in signs for j in range(1, depth + 1)]
            s = len(signs) * theta
            expected = initial * (1 - F(2, 5)*s) / (1 - F(8, 45)*s)
            assert curvature_left(FOUR + branches) == expected

    root_low, root_high = F("1.4142135623730950"), F("1.4142135623730951")
    assert root_low**2 < 2 < root_high**2
    for count, lo, hi in ((1, ".9228929069", ".9228929070"),
                          (2, ".8441775674", ".8441775675")):
        for root in (root_low, root_high):
            s = count * (3 - 2 * root)
            retained = ((1 - F(2, 5)*s) / (1 - F(8, 45)*s))**2
            assert F(lo) < retained < F(hi)
        print("long time column, branches", count, "retained fraction in", lo, hi)


if __name__ == "__main__":
    main()
