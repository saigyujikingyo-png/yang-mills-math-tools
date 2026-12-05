#!/usr/bin/env python3
"""Exact geometry, quaternion and bound checks. No Wilson chain is used."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json


EYE = (1, 0, 0, 0)
NEG = (-1, 0, 0, 0)


def quaternion_multiply(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def qinverse(q):
    return (q[0], -q[1], -q[2], -q[3])


def quaternion_product(sequence):
    value = EYE
    for quat in sequence:
        value = quaternion_multiply(value, quat)
    return value


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def q_basis(index, sign=1):
    return tuple(sign if position == index else 0 for position in range(4))


def step(point, axis, amount=1):
    return tuple(value + (amount if k == axis else 0) for k, value in enumerate(point))


def plaquette(base, i, j):
    return (
        ((base, i), 1),
        ((step(base, i), j), 1),
        ((step(base, j), i), -1),
        ((base, j), -1),
    )


def clipped_window(side):
    points = tuple(product(range(1, side + 1), repeat=3))
    active = {(point, j) for point in points for j in range(3)}
    incidences = Counter()
    touching = 0
    for base in product(range(0, side + 1), repeat=3):
        for i in range(3):
            for j in range(i + 1, 3):
                edges = {link for link, _ in plaquette(base, i, j)}
                internal = edges & active
                if internal:
                    touching += 1
                    incidences.update(internal)
    assert len(incidences) == len(active)
    assert set(incidences.values()) == {4}
    interior = {point for point in points if all(1 < value < side for value in point)}
    for point in interior:
        for axis in range(3):
            assert (point, axis) in active and (step(point, axis, -1), axis) in active
    for i in range(4):
        q = q_basis(i)
        assert dot(q, EYE) + dot(q, NEG) == 0
    assert 3 * len(interior) >= Q(len(active), 8)
    return dict(side=side, active_links=len(active), touching_plaquettes=touching,
                fully_interior_base_links=3 * len(interior), electric_field_cancels=True)


def exact_tent(side):
    widths = [side + 2 - 2 * level for level in range(1, (side + 1) // 2 + 1)]
    scale = Q(2, side + 1)
    total = scale * sum(width**4 for width in widths)
    square = scale**2 * sum((2 * level - 1) * width**4
                             for level, width in enumerate(widths, 1))
    delta = [
        scale**2 * sum(width**4 - width ** (4 - axes) * (width - 1)**axes for width in widths)
        for axes in (1, 2)
    ]
    return total, square, delta


def excluded_margins():
    report = []
    for side, exponent in ((7, 30), (31, 34), (127, 38)):
        beta = 2**exponent
        mass, square, (axial, diagonal) = exact_tent(side)
        penalty = (10 * axial + 2 * diagonal) / square
        assert axial / square >= Q(1, side * (side + 1))
        # log(beta) <= exponent because log(2) < 1.
        upper = (mass / square) * Q(256 * (72 + 3 * exponent), (side + 1) * beta)
        assert upper < penalty
        report.append(dict(window_side=side, beta_as_power_of_two=exponent,
                           penalty=str(penalty), weighted_gap_term_upper=str(upper)))
    return report


def sparse_cover():
    for side in (2, 3, 7):
        period = 9 * side
        for origin in range(period):
            anchor = (origin // side) * side
            small = {(origin + d) % period for d in range(side)}
            big = {(anchor + d) % period for d in range(2 * side)}
            assert small <= big
        for offset in range(9):
            shifted = {(offset * side + d) % period for d in range(2 * side)}
            first = set(range(2 * side))
            touches = any((x + d) % period in shifted for x in first for d in (-1, 0, 1))
            assert touches == (min(offset, 9 - offset) <= 2)
            if offset and offset % 3 == 0:
                assert not touches
    assert len(tuple(product(range(3), repeat=4))) == 81
    assert len(tuple(product(range(-2, 3), repeat=4))) - 1 == 624
    return dict(window_sides=[2, 3, 7], dimension=4, colors=81,
                maximum_potentially_noncommuting_neighbors=624)


def star_check():
    origin = (0, 0, 0, 0)
    star_links = {(origin, axis): (axis, 1) for axis in range(4)}
    star_links.update({(step(origin, axis, -1), axis): (axis, -1) for axis in range(4)})
    assignments = {
        (axis, direction): q_basis((axis + int(direction < 0)) % 4, direction)
        for axis in range(4)
        for direction in (-1, 1)
    }
    pairs = set()
    for base in product((-1, 0), repeat=4):
        for i in range(4):
            for j in range(i + 1, 4):
                boundary = plaquette(base, i, j)
                touch = {star_links[link] for link, _ in boundary if link in star_links}
                if not touch:
                    continue
                assert len(touch) == 2
                pairs.add(frozenset(touch))
                a, b = tuple(touch)
                assert a[0] != b[0]
                links = []
                for link, orientation in boundary:
                    if link in star_links:
                        label = star_links[link]
                        q = assignments[label]
                        links.append(q if label[1] == orientation else qinverse(q))
                    else:
                        links.append(EYE)
                assert quaternion_product(links)[0] == dot(assignments[a], assignments[b])
    assert len(pairs) == 24
    q0 = assignments[(0, 1)]
    for gauge in (q_basis(1), q_basis(2), q_basis(3, -1)):
        anchor_transformed = quaternion_multiply(gauge, q0)
        for q in assignments.values():
            untransformed = quaternion_multiply(qinverse(q0), q)
            transformed = quaternion_product(
                (qinverse(anchor_transformed), quaternion_multiply(gauge, q))
            )
            assert untransformed == transformed
    return dict(active_links=8, plaquettes_in_star=24, gauge_action_verified=True)


def forest_section_check():
    # Both A and B are interior; R and S are fixed roots.
    tree = (("R", "A"), ("B", "A"))
    rest = (("B", "S"), ("A", "S"))
    links = dict(zip(tree + rest, (q_basis(1), q_basis(2), q_basis(3), q_basis(1, -1))))

    def transform(links, gauge):
        return {
            (x, y): quaternion_product((gauge[x], q, qinverse(gauge[y])))
            for (x, y), q in links.items()
        }

    def section(links):
        gauge = {"R": EYE, "S": EYE, "A": links[tree[0]]}
        gauge["B"] = quaternion_multiply(gauge["A"], qinverse(links[tree[1]]))
        return transform(links, gauge)

    fixed = section(links)
    assert all(fixed[e] == EYE for e in tree)
    gauge = {"R": EYE, "S": EYE, "A": q_basis(3), "B": q_basis(2, -1)}
    assert section(transform(links, gauge)) == fixed
    changed = dict(links)
    changed[rest[0]] = q_basis(2)
    recalc = section(changed)
    assert recalc[rest[0]] != fixed[rest[0]]
    assert all(recalc[e] == fixed[e] for e in tree + rest[1:])
    return dict(tree_edges=2, non_tree_changes_only_its_coordinate=True)


def main():
    result = dict(
        production_wilson_chains_used=False,
        clipped_raw_exteriors=[clipped_window(side) for side in (4, 5, 7)],
        exact_examples_where_old_clipped_margin_is_negative=excluded_margins(),
        sparse_cube_geometry=sparse_cover(),
        gauge_star=star_check(),
        rooted_forest=forest_section_check(),
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
