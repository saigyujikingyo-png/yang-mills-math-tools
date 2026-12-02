"""Exact rational certificates for a local observable on full four-dimensional Wilson boxes."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def sqrt_bounds(value, bits=112):
    scale = 1 << bits
    lower = isqrt((value.numerator * scale**2) // value.denominator)
    return Q(lower, scale), Q(lower + 1, scale)


def cube_geometry(side, periodic):
    """Check the actual plaquettes, smallest electric loop and Haar cross terms."""
    points = list(product(range(side), repeat=3))
    edges = {}
    graph = {point: set() for point in points}
    for point in points:
        for axis in range(3):
            if not periodic and point[axis] + 1 == side:
                continue
            other = list(point)
            other[axis] = (other[axis] + 1) % side
            other = tuple(other)
            edges[point, axis] = len(edges)
            assert other != point and other not in graph[point]
            graph[point].add(other)
            graph[other].add(point)
    for a in graph:
        for b in graph[a]:
            assert not (graph[a] & graph[b])
    faces, cube = [], []
    for p in points:
        for i in range(3):
            for j in range(i + 1, 3):
                if not periodic and (p[i] + 1 == side or p[j] + 1 == side):
                    continue
                pi, pj = list(p), list(p)
                pi[i] = (pi[i] + 1) % side
                pj[j] = (pj[j] + 1) % side
                support = frozenset(
                    edges[key] for key in ((p, i), (tuple(pi), j), (tuple(pj), i), (p, j))
                )
                assert len(support) == 4
                faces.append(support)
                if p[i] == p[j] == 0 and p[3 - i - j] <= 1:
                    cube.append(support)
    assert len(set(faces)) == len(faces) and len(cube) == 6
    return len(edges), len(faces)


def finite_box(side, periodic, beta):
    edges, faces = cube_geometry(side, periodic)
    one = Q(1)
    A = faces * beta
    assert A + edges * beta < 1
    # e^x <= 1/(1-x), e^-x >= 1-x, for the small nonnegative x used here.
    max_m = one / (1 - A / 2)
    min_m = 1 - A / 2
    exp_A = one / (1 - A)
    d0 = (beta / 4)**4
    d_lower = d0 * (1 - beta**2 / 8)**4
    R = exp_A * d0
    S1 = one / (1 - A - edges * beta) - 1
    b = Q(3, 2) * d0

    f_lower, f_upper = sqrt_bounds(Q(1, 24))
    _, root_faces = sqrt_bounds(Q(faces))
    ground_distance = max_m * beta * root_faces / 4 + Q(3, 2) * R
    mean_bound = (2 * f_upper + ground_distance) * ground_distance
    v_lower = (f_lower - ground_distance)**2 - mean_bound**2
    v_upper = (f_upper + ground_distance)**2
    lambda_upper = 1 + exp_A * beta**2 * faces / 8 + R
    projection_lower = min_m * f_lower - max_m * (ground_distance + mean_bound)
    assert f_lower > ground_distance and projection_lower > 0 and v_lower > 0
    x_lower = d_lower * projection_lower**2 / (lambda_upper * v_upper)
    assert 0 < x_lower < R < b < 1

    # Ordered vacuum/excited pair contribution. Both-excited terms are bounded separately.
    L6 = 2 * (1 - R)**2 * x_lower - b * (1 + R**2)
    L7 = b - R * (1 + R)
    assert L6 > 0 and L7 > 0
    pos6 = v_lower * x_lower * L6 - 2 * b * S1 * R**5
    upper6 = 2 * v_upper * R**2 - b * (1 - R)**2 * v_lower * x_lower + 2 * S1 * R**5
    neg7 = v_lower * x_lower * (1 - R)**2 * L7 - 2 * S1 * R**6
    lower7 = (1 - R)**2 * v_lower * x_lower**2 - b * v_upper * R * (1 + R**3) - 2 * b * S1 * R**6
    assert pos6 > 0 and neg7 > 0 and lower7 < 0
    low6 = pos6 / (1 + S1 * R**5)
    high7 = -neg7 / (1 + S1 * R**6)

    # The signs and gap hold for every n >= 7. Use 8 for the local shell comparison.
    E = (3 + 4 * b) * (v_upper * (R**3 + R**5) + S1 * (R**5 + R**7))
    return {
        "edges": edges, "faces": faces, "beta": beta,
        "d0": d0, "b": b, "R_over_d0": R / d0, "mean_x_over_d0": x_lower / d0,
        "six_lower": low6, "six_upper": upper6,
        "long_lower": lower7, "long_upper": high7, "shell_error": E,
        "shell_relative_error": E / (low6 - high7),
    }


def uniform_certificate(beta):
    radius, source_radius = Q(1, 448), Q(1, 2048)
    # All faces have complex coupling at most radius + source_radius < 1/360.
    zeta = Q(1, 360)
    const_error = zeta**2 / (2 * (1 - zeta))
    face_error = (zeta / (1 - zeta) + const_error) / (1 - const_error)
    assert radius + source_radius < zeta and face_error < Q(1, 128) / Q(11, 4)
    z = beta / radius
    assert 0 < z < 1
    ell = Q(1, 48 * 4**8) * beta**8
    # At ninth order adding the two face insertions gives at most 11 faces.
    # A mod-2 two-cycle with odd area on these tori has at least 5*5 faces.
    sign_error = z**10 / (6 * source_radius**2 * (1 - z))
    proxy_error = 14 * z**12 / (source_radius**2 * (1 - z))
    assert sign_error < ell
    # A two-step separation threshold below the previously certified global gap.
    # Slightly enlarge 128e(e^beta-1) by 360 beta.
    assert 128 * Q(11, 4) / (1 - beta) < 360
    theta = (360 * beta)**4
    d0, v0 = (beta / 4)**4, Q(1, 24)
    def local_error(degree):
        return z**(degree + 2) / (12 * source_radius**2 * (1 - z))
    d1_lower, d1_upper = v0 * d0 - local_error(4), v0 * d0 + local_error(4)
    short = v0 * d0**2 - local_error(8) - theta**2 * d1_upper
    long = 2 * v0 * d0**3 + local_error(12) - theta**2 * d1_lower
    assert short > 0 and long < 0
    return {
        "beta": beta, "leading_abs": ell, "relative_tail": sign_error / ell,
        "shell_relative_error": proxy_error / (2 * (ell - sign_error)),
        "global_step_threshold": theta, "two_step_seven_lower": short,
        "two_step_all_n_ge_eight_upper": long,
        "two_step_shell_relative_error": proxy_error / (short - long),
    }


def check_trace_formula():
    # Independent rational 3-state spectral trace; include an excited-excited pair.
    t = [Q(1), Q(2, 9), Q(1, 13)]
    f = [[Q(1, 8), Q(2, 7), Q(-1, 9)], [Q(2, 7), Q(-1, 3), Q(1, 7)],
         [Q(-1, 9), Q(1, 7), Q(1, 5)]]
    for n in (6, 7, 8, 25):
        for h in (1, 2):
            def raw(k):
                return sum(t[i]**k * t[j]**(n - k) * f[i][j]**2
                           for i in range(3) for j in range(3))
            folded = sum(f[i][j]**2 * (t[i] - t[j])**2 *
                         (t[j]**h * t[i]**(n-2-h) + t[i]**h * t[j]**(n-2-h))
                         for i in range(3) for j in range(i + 1, 3))
            assert raw(h) - 2 * raw(h + 1) + raw(h + 2) == folded


if __name__ == "__main__":
    check_trace_formula()
    for label, values in (
        ("periodic 4^3", finite_box(4, True, Q(1, 2000))),
        ("open unit cube", finite_box(2, False, Q(1, 100))),
        ("all periodic side lengths >=4", uniform_certificate(Q(1, 10**20))),
    ):
        print(label)
        for name, value in values.items():
            with localcontext() as ctx:
                ctx.prec = 12
                number = Decimal(value.numerator) / Decimal(value.denominator)
                print(f"  {name}: {number}")
