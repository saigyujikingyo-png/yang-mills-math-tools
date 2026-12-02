"""Spatial shells for the Wilson midpoint and the conditional O(4) time layer."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
import json

from columns.certificate import bessel, lower
from .shear_four_link_midpoint import BETA, FACE_HIGH, FACE_LOW, ratio
from .wilson_shear_force_range import face_edges


def spatial_shells():
    side = (12, 4, 4, 4)
    incident = defaultdict(set)
    faces = {}
    for site in product(*(range(n) for n in side)):
        for i, j in combinations(range(4), 2):
            key = (site, i, j)
            faces[key] = face_edges(site, i, j, 1, side)
            for e in faces[key]:
                incident[e].add(key)
    zero, next_time = (0, 0, 0, 0), (1, 0, 0, 0)
    read = [(zero, 0, i) for i in (1, 2, 3)]
    read += [(site, i, j) for site in (zero, next_time) for i, j in combinations((1, 2, 3), 2)]
    start = set.union(*(faces[key] for key in read))
    dist = dict.fromkeys(start, 0)
    todo = deque(start)
    while todo:
        edge = todo.popleft()
        for face in incident[edge]:
            for other in faces[face]:
                if other not in dist:
                    dist[other] = dist[edge] + 1
                    todo.append(other)

    def move(edge, shift):
        site, axis = edge
        return tuple((c + s) % n for c, s, n in zip(site, shift, side)), axis

    distances, radii = Counter(), Counter()
    for spatial in product(range(4), repeat=3):
        shift = (6, *spatial)
        distance = min(dist[move(e, shift)] for e in start)
        radius = (distance - 2) // 2
        assert radius >= 0
        block = [e for e, d in dist.items() if d <= radius]
        first = set.union(*(incident[e] for e in block))
        second = set.union(*(incident[move(e, shift)] for e in block))
        assert first.isdisjoint(second)
        distances[distance] += 1
        radii[radius] += 1
    assert len(dist) == 4 * 12 * 4**3 and sum(radii.values()) == 4**3
    blocks = {}
    for radius in range(1 + max(distances) // 2):
        block = {e for e, d in dist.items() if d <= radius}
        crossing = sum(bool(block & edges) and not edges <= block for edges in faces.values())
        blocks[radius] = {"links": len(block), "crossing_faces": crossing}
    return {"raw_source_links": len(start), "distance_counts": dict(sorted(distances.items())),
            "radius_counts": dict(sorted(radii.items())), "blocks": blocks}


def flat_time_layer():
    # For L=4 the eigenvalues 2 - 2 cos(pi*j/2) are exact integers.
    axis = (0, 2, 4, 2)
    modes = Counter(sum(v) for v in product(axis, repeat=3))
    green = sum(F(count, 64 * eigenvalue) for eigenvalue, count in modes.items() if eigenvalue)
    flat_lower = 1 - 4 * green / BETA
    # Equal-volume ball with R^3 = 6*pi^2, using pi < 22/7.
    assert 6 * F(22, 7)**2 < F(39, 10)**3
    infinite_lower = 1 - F(39, 20) / BETA
    assert infinite_lower > 0
    thermal_z_upper = 2 * bessel(1, BETA)[1] / BETA
    j = F(1, 3)
    sinh_integral = F(0)
    for k in range(12):
        sinh_integral += j * BETA**(2*k+1) / factorial(2*k+1)
        j *= F(2*k+2, 2*k+5)
    tv = lower(4 * F(7, 22) * sinh_integral / thermal_z_upper)
    assert 6 * tv > 1
    return {"laplacian_multiplicities": dict(sorted(modes.items())), "green": str(green),
            "magnetization_squared_lower": str(flat_lower), "finite_decimal": float(flat_lower),
            "summed_spin_covariance_lower": float(64 * flat_lower),
            "thermodynamic_liminf_lower": str(infinite_lower), "liminf_decimal": float(infinite_lower),
            "one_neighbour_tv_lower": str(tv), "tv_decimal": float(tv),
            "time_link_sheet_row_lower": float(6 * tv), "spatial_link_sheet_row_lower": float(12 * tv)}


if __name__ == "__main__":
    root = 2 * (FACE_HIGH - FACE_LOW) * (FACE_HIGH - ratio(1, BETA)[0])
    print(json.dumps({"pair_blocks": spatial_shells(), "b_zero_upper": float(root),
                      "flat_conditional": flat_time_layer()}, indent=2))
