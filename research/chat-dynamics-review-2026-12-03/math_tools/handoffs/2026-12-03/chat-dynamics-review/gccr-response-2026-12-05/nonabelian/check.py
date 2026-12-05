#!/usr/bin/env python3
"""Exact quaternion, Wilson plane and oscillator arithmetic with a radial diagnostic."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np


ONE = (Q(1), Q(0), Q(0), Q(0))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return tuple(x[(k + 1) % 3] * y[(k + 2) % 3] - x[(k + 2) % 3] * y[(k + 1) % 3]
                 for k in range(3))


def qmul(a, b):
    u, v = a[1:], b[1:]
    return (a[0] * b[0] - dot(u, v),
            *(a[0] * v[k] + b[0] * u[k] + w for k, w in enumerate(cross(u, v))))


def qconj(q):
    return (q[0], *(-x for x in q[1:]))


def qdistance_squared(x, y):
    return sum((a - b)**2 for a, b in zip(x, y, strict=True))


def sphere(stereographic):
    square = dot(stereographic, stereographic)
    q = ((1 - square) / (1 + square), *(2 * x / (1 + square) for x in stereographic))
    assert dot(q, q) == 1
    return q


def fricke_controls():
    quaternions = [sphere(tuple(Q(x, 7) for x in values))
                   for values in ((0, 0, 0), (1, 0, 0), (-3, 0, 0), (2, 5, 0), (0, 1, -3))]
    noncommuting = 0
    for u, v in product(quaternions, repeat=2):
        uv, vu = qmul(u, v), qmul(v, u)
        commutator = qmul(uv, qconj(vu))
        cross_square = dot(cross(u[1:], v[1:]), cross(u[1:], v[1:]))
        a, b, c = u[0], v[0], uv[0]
        assert a**2 + b**2 + c**2 - 2 * a * b * c == 1 - cross_square
        assert 1 - commutator[0] == 2 * cross_square == qdistance_squared(uv, vu) / 2
        assert a**2 + b**2 + c**2 >= (1 - cross_square) / 2
        noncommuting += cross_square > 0
    assert noncommuting > 0
    return {"quaternion_pairs": len(quaternions)**2, "noncommuting_pairs": noncommuting}


def wilson_plane_controls(side=4):
    vertices = tuple(product(range(side), repeat=3))
    axes = tuple(range(3))

    def step(vertex, axis):
        return tuple((value + int(k == axis)) % side for k, value in enumerate(vertex))

    signal = {}
    for (x, y, z), axis in product(vertices, axes):
        values = ((3*x + y + 2*z + axis) % 7 - 3,
                  (5*x + 2*y + z + 2*axis) % 11 - 5,
                  (x + 3*y + 2*z + 3*axis) % 13 - 6)
        signal[((x, y, z), axis)] = sphere(tuple(Q(v, 8) for v in values))

    def route(field, base, directions):
        value, vertex = ONE, base
        for axis in directions:
            value = qmul(value, field[(vertex, axis)])
            vertex = step(vertex, axis)
        return value, vertex

    def plaquette(field, vertex, a, b):
        ab, _ = route(field, vertex, [a, b])
        ba, _ = route(field, vertex, [b, a])
        return qmul(ab, qconj(ba))

    base = (1, 2, 0)
    first, _ = route(signal, base, [0] * side)
    second, _ = route(signal, base, [1] * side)
    initial = qmul(first, second)
    final = qmul(second, first)
    route_order = [0] * side + [1] * side
    current, destination = route(signal, base, route_order)
    assert current == initial and destination == base

    crossed = set()
    accumulated_defect = Q(0)
    for _ in range(side**2):
        i = next(j for j in range(len(route_order) - 1) if route_order[j:j+2] == [0, 1])
        _, lower = route(signal, base, route_order[:i])
        assert lower not in crossed
        crossed.add(lower)
        route_order[i:i+2] = [1, 0]
        updated, destination = route(signal, base, route_order)
        defect = 1 - plaquette(signal, lower, 0, 1)[0]
        assert qdistance_squared(current, updated) == 2 * defect
        accumulated_defect += defect
        current = updated
    assert current == final and destination == base
    assert len(crossed) == side**2
    assert crossed == {v for v in vertices if v[2] == base[2]}
    cross_square = dot(cross(first[1:], second[1:]), cross(first[1:], second[1:]))
    assert cross_square > 0
    assert cross_square == qdistance_squared(initial, final) / 4
    assert cross_square <= Q(side**2, 2) * accumulated_defect

    original_probes = (first[0], second[0], initial[0])
    assert all(s != 0 for s in original_probes)
    twist_checks = 0
    for axis, signs in enumerate(((-1, 1, -1), (1, -1, -1), (1, 1, 1))):
        twisted = {key: tuple(-c for c in q) if key[1] == axis and key[0][axis] == side - 1 else q
                   for key, q in signal.items()}
        for vertex, (a, b) in product(vertices, tuple(combinations(axes, 2))):
            assert plaquette(twisted, vertex, a, b) == plaquette(signal, vertex, a, b)
            twist_checks += 1
        t1, _ = route(twisted, base, [0] * side)
        t2, _ = route(twisted, base, [1] * side)
        assert (t1[0], t2[0], qmul(t1, t2)[0]) == tuple(s * f for s, f in zip(signs, original_probes))
    return {
        "cubic_side": side,
        "raw_spatial_links": len(signal),
        "plaquette_swaps_with_exact_chord_identity": len(crossed),
        "exact_center_twist_plaquette_checks": twist_checks,
        "plane_commutator_cross_square_float_preview": float(cross_square),
        "plane_bound_float_preview": float(Q(side**2, 2) * accumulated_defect),
    }


def oscillator_controls():
    terms = 0
    for dimension in range(2, 9):
        for beta_root in (2, 3, 5):
            beta = Q(beta_root**3)
            kappa, nu = 1 / beta, beta
            dilation = Q(1, beta_root)
            assert kappa / dilation**2 == nu * dilation**4 == Q(1, beta_root)
            kinetic_budget = [Q(0)] * dimension
            potential_budget = {pair: Q(0) for pair in combinations(range(dimension), 2)}
            for i, j in product(range(dimension), repeat=2):
                if i == j:
                    continue
                kinetic = kappa / (2 * (dimension - 1))
                potential = nu / 2
                kinetic_budget[j] += kinetic
                potential_budget[tuple(sorted((i, j)))] += potential
                assert 4 * kinetic * potential == kappa * nu / (dimension - 1)
                terms += 1
            assert kinetic_budget == [kappa / 2] * dimension
            assert set(potential_budget.values()) == {nu}
    assert (Q(8, 3))**4 > 48
    assert Q(1) + 1 + Q(1, 2) + Q(1, 6) + Q(1, 24) > Q(8, 3)
    return {"ordered_pair_form_allocations": terms, "tested_dimension_range": [2, 8]}


def radial_diagnostics():
    nodes, weights = np.polynomial.legendre.leggauss(180)

    def normalizer(beta):
        endpoint = min(sqrt(2 * beta), 14)
        x = (nodes + 1) * endpoint / 2
        integrand = 2 * x**2 * np.exp(-x**2) * np.sqrt(1 - x**2 / (2 * beta))
        return (2 * sqrt(2) / pi) * beta**-1.5 * endpoint / 2 * (weights @ integrand)

    controls = []
    for beta in (1.0, 2.0, 16.0, 256.0):
        current = normalizer(beta)
        scaled = current * beta**1.5
        log_half_ratio = log(normalizer(beta / 2) / current)
        assert exp(-0.5) / 48 < scaled < sqrt(2 / pi)
        assert log_half_ratio < 6
        controls.append({
            "bare_beta": beta,
            "scaled_radial_normalizer": float(scaled),
            "log_half_to_full_normalizer_ratio": float(log_half_ratio),
        })
    return controls


def main():
    output = {
        "scope": "Exact quaternion and lattice arithmetic, plus standalone deterministic radial quadrature. No Wilson sampling.",
        "fricke_and_commutator": fricke_controls(),
        "original_cubic_spatial_planes": wilson_plane_controls(),
        "oscillator_form_and_scaling": oscillator_controls(),
        "electric_radial_diagnostic": radial_diagnostics(),
    }
    Path(__file__).with_name("CHECKS.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
