#!/usr/bin/env python3
"""Deterministic controls for the exact second spatial color and twisted traces."""

from fractions import Fraction as Q
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np


ONE = (Q(1), Q(0), Q(0), Q(0))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def qmul(a, b):
    scalar = a[0] * b[0] - dot(a[1:], b[1:])
    imag = [
        a[0] * b[i] + b[0] * a[i] + a[j] * b[k] - a[k] * b[j]
        for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2))
    ]
    return (scalar, *imag)


def inverse(a):
    return (a[0], *(-x for x in a[1:]))


def conjugate(q, x):
    return qmul(qmul(q, x), inverse(q))


def sphere(v):
    r2 = dot(v, v)
    out = ((1 - r2) / (1 + r2), *(2 * x / (1 + r2) for x in v))
    assert dot(out, out) == 1
    return out


def exact_strip():
    L1, L2, L3, time = 4, 4, 4, 4
    periods = (L1, L2, L3)
    vertices = tuple(product(*(range(n) for n in periods)))
    axes = (0, 1, 2)
    U = ((Q(3, 5), Q(4, 5), Q(0), Q(0)),
         (Q(5, 13), Q(12, 13), Q(0), Q(0)),
         (Q(8, 17), Q(15, 17), Q(0), Q(0)))

    def neighbor(v, axis):
        return tuple((x + int(k == axis)) % periods[k] for k, x in enumerate(v))

    def active(v, axis):
        return axis == 0 and v[2] % 2 == 0

    def color(v, axis):
        return 1 + v[1] % 2 if active(v, axis) else 0

    raw, normalized = {}, {}
    for t, v, axis in product(range(time), vertices, axes):
        if active(v, axis):
            x, y, z = v
            tup = (Q((x + 2*y + t) % 9 - 4, 8),
                   Q((3*x + y + z + t) % 11 - 5, 9),
                   Q((z + 2*y + 3*t) % 13 - 6, 10))
            normalized[t, v] = sphere(tup)
            raw[t, v, axis] = qmul(normalized[t, v], U[0])
        else:
            raw[t, v, axis] = U[axis]

    counts = {"twisted_12_plaquettes": 0, "single_active_13_plaquettes": 0,
              "untouched_plaquettes": 0, "active_electric_bonds": 0,
              "open_time_boundary_fields": 0, "opposite_exterior_cancellations": 0}
    scores = Q(0)
    for t, v, (i, j) in product(range(time), vertices, ((0, 1), (0, 2), (1, 2))):
        vi, vj = neighbor(v, i), neighbor(v, j)
        edges = ((v, i), (vi, j), (vj, i), (v, j))
        values = [raw[t, u, k] for u, k in edges]
        p = qmul(qmul(values[0], values[1]), inverse(qmul(values[3], values[2])))
        colored = [color(*edge) for edge in edges]
        assert colored.count(1) <= 1 and colored.count(2) <= 1
        if i == 0 and j == 1 and active(v, i):
            assert p[0] == dot(normalized[t, v], conjugate(U[1], normalized[t, vj]))
            counts["twisted_12_plaquettes"] += 1
            scores += p[0]
        elif i == 0 and j == 2:
            source = v if active(v, i) else vj
            assert p[0] == normalized[t, source][0]
            counts["single_active_13_plaquettes"] += 1
            scores += p[0]
        else:
            assert p == ONE
            counts["untouched_plaquettes"] += 1

    powers = [ONE]
    for _ in range(L2):
        powers.append(qmul(powers[-1], U[1]))
    holonomy = powers[-1]
    assert holonomy[1:] != ONE[1:]
    opposite_center = tuple(-x for x in holonomy)

    seam_score = Q(0)
    for t, v in product(range(time), vertices):
        if not active(v, 0):
            continue
        time_next = (t + 1) % time
        x, y, z = v
        nxt = neighbor(v, 1)
        b = conjugate(powers[y], normalized[t, v])
        b_next = conjugate(powers[nxt[1]], normalized[t, nxt])
        if y == L2 - 1:
            assert conjugate(holonomy, b_next) == conjugate(opposite_center, b_next)
            b_next = conjugate(holonomy, b_next)
        b_time = conjugate(powers[y], normalized[time_next, v])
        raw_electric = dot(raw[t, v, 0], raw[time_next, v, 0])
        assert raw_electric == dot(normalized[t, v], normalized[time_next, v])
        assert b[0] == normalized[t, v][0]
        assert dot(b, b_time) == raw_electric
        assert dot(b, b_next) == dot(normalized[t, v], conjugate(U[1], normalized[t, nxt]))
        counts["active_electric_bonds"] += 1
        scores += raw_electric
        seam_score += dot(b, b_next) + dot(b, b_time) + 2 * b[0]
        if t in (0, time - 1):
            assert dot(raw[t, v, 0], U[0]) == b[0]
            counts["open_time_boundary_fields"] += 1
    exterior_direction_two = U[2]
    opposite_exterior = tuple(-x for x in exterior_direction_two)
    for v in vertices:
        first = raw[0, v, 1]
        last = raw[time - 1, v, 1]
        assert dot(exterior_direction_two, first) + dot(last, opposite_exterior) == 0
        counts["opposite_exterior_cancellations"] += 1
    assert scores == seam_score
    return {"shape": [L1, L2, L3, time], "strips": L1 * L3 // 2, **counts,
            "exact_action_equality": scores == seam_score}


def mul(a, b):
    return [[dot(row, col) for col in zip(*b, strict=True)] for row in a]


def power(a, n):
    result = [[int(i == j) for j in range(len(a))] for i in range(len(a))]
    for _ in range(n):
        result = mul(result, a)
    return result


def twisted_trace():
    examples = [
        ([[4, 1, 2], [1, 4, 2], [2, 2, 5]], (1, 0, 2)),
        ([[6, 1, 1], [1, 6, 1], [1, 1, 6]], (1, 2, 0)),
    ]
    outputs = []
    for matrix, rotation in examples:
        u = [[int(i == rotation[j]) for j in range(3)] for i in range(3)]
        assert mul(matrix, u) == mul(u, matrix)
        # Strict diagonal dominance and symmetry certify positive definiteness.
        assert all(matrix[i][i] > sum(abs(matrix[i][j]) for j in range(3) if i != j) for i in range(3))
        for L in (4, 6, 8):
            full = power(matrix, L)
            trace = sum(full[i][i] for i in range(3))
            twist = sum(full[i][rotation[i]] for i in range(3))
            half = power(matrix, L // 2)
            moved = mul(u, half)
            square = sum((half[i][j] - moved[i][j])**2 for i, j in product(range(3), repeat=2))
            assert 0 < trace - twist == Q(square, 2)
            squared = mul(matrix, matrix)
            odd_ring = sum(
                prod(squared[path[j]][path[j+1]] for j in range(len(path)-1))
                * squared[path[-1]][rotation[path[0]]]
                for path in product(range(3), repeat=L // 2)
            )
            assert odd_ring == twist
            outputs.append({"ring_length": L, "permutation": list(rotation),
                            "exact_trace_decrease": trace - twist})
    return outputs


def determinant_controls():
    controls = []
    for L, time, phi in product((4, 6), (4, 5), (0, np.pi / 3, np.pi)):
        temporal = np.roll(np.eye(time), -1, axis=0)
        laplace_t = 2 * np.eye(time) - temporal - temporal.T
        logdet = []
        for angle in (0.0, phi):
            spatial = np.zeros((L, L), dtype=complex)
            spatial[np.arange(L - 1), np.arange(1, L)] = 1
            spatial[-1, 0] = np.exp(1j * angle)
            laplace_s = 2 * np.eye(L) - spatial - spatial.conj().T
            matrix = 2 * np.eye(L * time) + np.kron(laplace_t, np.eye(L)) + np.kron(np.eye(time), laplace_s)
            sign, logarithm = np.linalg.slogdet(matrix)
            assert abs(sign - 1) < 1e-10
            real = np.block([[matrix.real, -matrix.imag], [matrix.imag, matrix.real]])
            sign_r, logarithm_r = np.linalg.slogdet(real)
            assert sign_r == 1 and abs(logarithm_r - 2 * logarithm) < 1e-10
            logdet.append(logarithm)
        gaps = 2 - 2 * np.cos(2 * np.pi * np.arange(time) / time)
        cosh = np.cosh(L * np.arccosh(2 + gaps / 2))
        formula = np.sum(np.log((cosh - np.cos(phi)) / (cosh - 1)))
        error = abs(logdet[1] - logdet[0] - formula)
        assert error < 1e-10
        controls.append({"L": L, "time": time, "twist_over_pi": float(phi / np.pi),
                         "log_ratio": float(formula), "identity_error": float(error)})
    return controls


def main():
    result = {
        "scope": "Exact rational quaternion strip and finite trace arithmetic, plus deterministic Gaussian determinant diagnostics. No Wilson sampling.",
        "original_spatial_strip": exact_strip(),
        "positive_twisted_trace": twisted_trace(),
        "fixed_strip_gaussian_determinants": determinant_controls(),
    }
    Path(__file__).with_name("LATEST-CHECKS.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
