"""A four-link Wilson plaquette integral and an uncalibrated shear midpoint bound."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import json
from itertools import combinations, product
from math import floor

from columns.certificate import bessel, lower, upper
from .window_six_time import bernstein, kernel


BETA = Q("2.299188")
FIELD_LIMIT = 5 * BETA
DEGREE = 18
FACE_LOW = Q("-.287416142")
FACE_HIGH = Q(".727738011")
VOLUME = 64


@lru_cache(maxsize=None)
def ratio(n, t):
    if n == 0:
        return Q(1), Q(1)
    if n < 0 or t == 0:
        return Q(0), Q(0)
    lo, hi = bessel(n + 1, t)
    den_lo, den_hi = bessel(1, t)
    return lower(lo / den_hi), min(Q(1), upper(hi / den_lo))


def coefficient(n, fields):
    """Wilson weight and its central-plaquette derivative, divided by z(beta)."""
    den, num = [], []
    for i in (0, 1):
        radial = Q(1)
        for strength in fields:
            radial *= ratio(n, strength)[i]
        den.append((n + 1) * ratio(n, BETA)[i] * radial)
        num.append((n * ratio(n - 1, BETA)[i] +
                    (n + 2) * ratio(n + 1, BETA)[i]) * radial / 2)
    return den, num


def poly_model(fields):
    assert len(fields) == 4 and all(0 <= strength <= FIELD_LIMIT for strength in fields)
    # Characters U_n of SU(2) in their half-trace coordinate.
    prev, current = [], [1]
    z_poly, m_poly = [Q(0)] * (DEGREE + 1), [Q(0)] * (DEGREE + 1)
    z_error = m_error = Q(0)
    for n in range(DEGREE + 1):
        den, num = coefficient(n, fields)
        for i, c in enumerate(current):
            z_poly[i] += c * sum(den) / 2
            m_poly[i] += c * sum(num) / 2
        z_error += (n + 1) * (den[1] - den[0]) / 2
        m_error += (n + 1) * (num[1] - num[0]) / 2
        next_row = [0] + [2 * c for c in current]
        for i, c in enumerate(prev):
            next_row[i] -= c
        prev, current = current, next_row

    n = DEGREE + 1
    successive = Q(n + 2, n + 1)**2 * (FIELD_LIMIT / (2 * (n + 2)))**4
    assert successive < 1
    tail = (n + 1)**2 * ratio(n, FIELD_LIMIT)[1]**4 / (1 - successive)
    return z_poly, m_poly, z_error + tail, m_error + tail


def show_lower(x, scale):
    return str(Q(floor(x * scale), scale))


def conditional_mean_interval(fields, direction):
    """A true conditional mean at any rational field radii and product half-trace."""
    assert -1 <= direction <= 1
    z, m, ez, em = poly_model(fields)
    denominator = sum(v * direction**i for i, v in enumerate(z))
    numerator = sum(v * direction**i for i, v in enumerate(m))
    assert denominator > ez
    ends = [(numerator + dn) / (denominator + dd)
            for dn in (-em, em) for dd in (-ez, ez)]
    return lower(min(ends)), upper(max(ends))


def slab_bound():
    z, m, ez, em = poly_model((FIELD_LIMIT,) * 4)
    lower_margin, upper_margin = [], []
    for left, right in ((Q(-1), Q(0)), (Q(0), Q(1))):
        for sign, face, record in ((1, FACE_LOW, lower_margin), (-1, FACE_HIGH, upper_margin)):
            row = {k: sign*(n - face*d) for k, (n, d) in enumerate(zip(m, z))}
            bound = min(bernstein(row, left, right)) - (em + abs(face)*ez)
            record.append(bound)
            assert bound > 0
    range_cap = Q(8*VOLUME, 9) * (FACE_HIGH - FACE_LOW)**2
    mean_floor = ratio(1, BETA)[0]
    cap = upper(2*VOLUME * (FACE_HIGH - FACE_LOW) * (FACE_HIGH - mean_floor))
    q6 = kernel(Q(5, 9), 6)
    return {"degree": DEGREE, "face_lower": str(FACE_LOW), "face_upper": str(FACE_HIGH),
            "certified_lower_comparison_margin_above": show_lower(min(lower_margin), 10**15),
            "certified_upper_comparison_margin_above": show_lower(min(upper_margin), 10**15),
            "W6_range_only_upper": str(range_cap), "W6_range_only_decimal": float(range_cap),
            "single_face_mean_lower": str(mean_floor), "W5_W6_upper": str(cap),
            "W5_W6_upper_decimal": float(cap),
            "required_W6_over_W1": str(q6 / 64), "required_ratio_decimal": float(q6 / 64)}


def finite_control():
    # Uniform three-state cubic orbit with transition 3I/4 + J/12.
    electric = [Q(3, 5) + Q(1, 10)*(int(i == 0) - Q(1, 3)) for i in range(3)]
    assert FACE_LOW < min(electric) and max(electric) < FACE_HIGH
    assert sum(electric) / 3 > ratio(1, BETA)[1]
    positive_eigenvalues = (Q(1), Q(3, 4), Q(3, 4))
    assert min(a/b for a in positive_eigenvalues for b in positive_eigenvalues) > Q(5, 9)
    no_field = conditional_mean_interval((Q(0), FIELD_LIMIT, FIELD_LIMIT, FIELD_LIMIT), Q(-1))
    haar_mean = ratio(1, BETA)
    assert no_field[0] <= haar_mean[0] <= haar_mean[1] <= no_field[1]
    return {"cubic_three_state_slow_mass": 1,
            "one_missing_external_field_conditional_mean": [float(x) for x in no_field]}


def slab_face_support():
    """Enumerate all four-link supports, their incident Wilson faces and the two cuts."""
    from .wilson_shear_force_range import face_edges

    side = (12, 4, 4, 4)
    faces, incident = {}, defaultdict(set)
    for site in product(*(range(n) for n in side)):
        for a, b in combinations(range(4), 2):
            face = (site, a, b)
            faces[face] = face_edges(site, a, b, 1, side)
            for edge in faces[face]:
                incident[edge].add(face)

    report = {}
    for label, bond in (("left", 2), ("W6_right", 8), ("W5_right", 9), ("W1_left", 0)):
        read_counts = [0, 0, 0]
        frozen_counts = [set(), set(), set()]
        electric_steps, magnetic_slices = set(), set()
        for face, edges in faces.items():
            site, a, _ = face
            if site[0] == bond:
                counts_as = 0 if a == 0 else 1
            elif site[0] == bond + 1 and a != 0:
                counts_as = 2
            else:
                continue
            read_counts[counts_as] += 1
            frozen_counts[counts_as].add(sum(axis != 0 and p[0] in (0, 6) for p, axis in edges))
            touched = set.union(*(incident[edge] for edge in edges))
            assert len(touched) == 21 and all(len(incident[edge]) == 6 for edge in edges)
            assert all(len(faces[other] & edges) == 1 for other in touched - {face})
            for origin, first_axis, _ in touched:
                times = electric_steps if first_axis == 0 else magnetic_slices
                times.add(origin[0])
        assert read_counts == [3 * VOLUME] * 3
        assert electric_steps == {(bond + k) % 12 for k in (-1, 0, 1)}
        assert magnetic_slices == {bond, bond + 1}
        expected_frozen = [{1}, {4}, {0}] if label == "W1_left" else [{0}] * 3
        assert frozen_counts == expected_frozen
        if label in ("left", "W6_right"):
            assert electric_steps.isdisjoint((11, 5))
        report[label] = {"electric_steps": sorted(electric_steps), "magnetic_slices": sorted(magnetic_slices),
                         "read_faces": read_counts, "integer_cut_frozen_edges": [min(s) for s in frozen_counts]}
    return report


def endpoint_quadrature():
    """Separate positive quadrature using the explicit convolution of each pair of links."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.special import iv, roots_chebyu

    angular, weights = roots_chebyu(48)
    axis, axis_weight = leggauss(24)
    pair_field = float(FIELD_LIMIT) * np.sqrt(2 + 2*angular)
    pair_weight = weights * 2 * iv(1, pair_field) / pair_field
    pair_weight /= pair_weight.sum()
    transverse = np.sqrt(1 - angular**2)
    value = (angular[:, None, None] * angular[None, :, None] -
             transverse[:, None, None] * transverse[None, :, None] * axis[None, None, :])
    base = pair_weight[:, None, None] * pair_weight[None, :, None] * axis_weight[None, None, :] / 2
    ends = []
    z_poly, m_poly, _, _ = poly_model((FIELD_LIMIT,) * 4)
    z_beta = 2 * iv(1, float(BETA)) / float(BETA)
    for sign in (-1, 1):
        probability = base * np.exp(sign * float(BETA) * value)
        den_q = np.sum(probability)
        num_q = np.sum(sign * value * probability)
        for polynomial, integral in ((z_poly, den_q), (m_poly, num_q)):
            expansion = z_beta * float(sum(c * sign**i for i, c in enumerate(polynomial)))
            assert abs(expansion - integral) < 3e-13
        mean = float(num_q / den_q)
        assert float(FACE_LOW) < mean < float(FACE_HIGH)
        ends.append(mean)
    return ends


if __name__ == "__main__":
    result = slab_bound()
    result["checks"] = finite_control()
    result["face_incidence"] = slab_face_support()
    result["endpoint_quadrature_only"] = endpoint_quadrature()
    print(json.dumps(result, indent=2))
