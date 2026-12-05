#!/usr/bin/env python3
"""Deterministic orbit-score algebra and finite gauge geometry checks."""

from itertools import product
import json
from pathlib import Path

import numpy as np


def qmul(a, b):
    scalar = a[0] * b[0] - a[1:] @ b[1:]
    imaginary = a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])
    return np.concatenate(([scalar], imaginary))


def action_matrices():
    basis = np.eye(4)
    imag = basis[1:]
    left = np.array([np.column_stack([qmul(a, b) for b in basis]) for a in imag])
    right = np.array([np.column_stack([-qmul(b, a) for b in basis]) for a in imag])
    return left, right


def sphere_rule():
    nodes, weights = np.polynomial.legendre.leggauss(24)
    u = (nodes + 1) / 2
    angles = 2 * np.pi * np.arange(32) / 32
    s, theta, psi = np.meshgrid(u, angles, angles, indexing="ij")
    q = np.array([
        np.sqrt(s) * np.cos(theta),
        np.sqrt(s) * np.sin(theta),
        np.sqrt(1 - s) * np.cos(psi),
        np.sqrt(1 - s) * np.sin(psi),
    ]).reshape(4, -1).T
    weights = np.repeat(weights / (2 * len(angles) ** 2), len(angles) ** 2)
    return q, weights


def quaternion_scores():
    left, right = action_matrices()
    actions = np.concatenate([left, right])
    q, weights = sphere_rule()
    z = np.array([2.25, 0, 0, 0])
    c = np.array([0.8, -0.2, 0.5, -0.3])
    a = np.array([2, 0, -1, 1, 0, -0.5])
    b = np.array([-1, 1, -1, 0, 0, 1])
    weights *= np.exp(q @ z)
    weights /= weights.sum()
    m = weights @ q
    f = q @ c
    var_f = weights @ ((f - weights @ f) ** 2)
    frame = np.arange(36).reshape(6, 6)
    M = np.remainder(frame + frame.T, 7) / 11 - 0.2
    N = np.remainder((frame + 1) * (frame.T + 1), 9) / 13 - 0.3

    def derivative(index, linear_form):
        vector = linear_form
        for i in reversed(index):
            vector = actions[i].T @ vector
        return vector

    pairs = tuple(product(range(6), repeat=2))
    first_vectors = np.array([derivative((i,), z) for i in range(6)])
    second_vectors = np.array([derivative(ij, z) for ij in pairs]).reshape(6, 6, 4)
    first = q @ first_vectors.T
    second = np.einsum("na,ija->nij", q, second_vectors)
    K = -second
    S_a = -first @ a
    S_b = -first @ b

    def second_score(matrix):
        return np.einsum("ij,nij->n", matrix, second) + np.einsum(
            "ij,ni,nj->n", matrix, first, first
        )

    G_M, G_N = second_score(M), second_score(N)
    tests = np.array([S_a, S_b, G_M, G_N]).T
    scores_means = weights @ tests
    direct_gram = (tests.T * weights) @ tests
    expected_first = -np.einsum("i,j,ij->", a, b, np.einsum("ija,a->ij", second_vectors, m))

    def cross_formula(vector, matrix):
        return sum(
            vector[i] * matrix[k, l]
            * ((derivative((i, k, l), z) - 2 * derivative((l, i, k), z)) @ m)
            for i, k, l in product(range(6), repeat=3)
        )

    def fourth_formula(matrix, other):
        return sum(
            matrix[i, j] * other[k, l]
            * ((derivative((i, j, k, l), z) - 2 * derivative((l, i, j, k), z)) @ m)
            for i, j, k, l in product(range(6), repeat=4)
        )

    first_second = cross_formula(a, N)
    second_second = 2 * np.einsum("n,ij,kl,nik,njl->", weights, M, N, K, K)
    second_second += fourth_formula(M, N)
    response = (weights * f) @ tests
    D_m = np.array([A @ m for A in actions]).T
    D_c = np.array([A @ c for A in actions]).T
    B = D_m.T @ D_c
    exact_response = np.array([a @ (D_m.T @ c), b @ (D_m.T @ c), -np.sum(M * B), -np.sum(N * B)])
    errors = [
        np.max(np.abs(scores_means)),
        abs(direct_gram[0, 1] - expected_first),
        abs(direct_gram[0, 3] - first_second),
        abs(direct_gram[2, 3] - second_second),
        np.max(np.abs(response - exact_response)),
    ]
    certificate = response @ np.linalg.pinv(direct_gram) @ response
    edge_b = np.linalg.norm(z)
    local_lower = 8 * (m @ m) * (c @ c) / (16 * edge_b**2 + 108 * edge_b)
    local_cross_square = np.sum(B[:3, 3:] ** 2)
    qbar = m * np.array([1, -1, -1, -1])
    relative = qmul(c, qbar) / (m @ m)
    expected_square = (m @ m) ** 2 * (3 * relative[0] ** 2 + 2 * (relative[1:] @ relative[1:]))
    noncommuting_gap = np.linalg.norm(second_vectors[0, 1] - second_vectors[1, 0])
    assert max(errors) < 2e-11
    assert noncommuting_gap > 1
    assert abs(local_cross_square - expected_square) < 1e-12
    assert 0 < local_lower < certificate <= var_f + 1e-12
    gram_eigenvalues = np.linalg.eigvalsh(direct_gram)
    assert gram_eigenvalues[0] > -1e-12
    gram_rank = int(np.count_nonzero(gram_eigenvalues > 1e-10))
    assert gram_rank >= 2

    return {
        "haar_quadrature_nodes": len(q),
        "maximum_identity_error": float(max(errors)),
        "noncommuting_derivative_coefficient_gap": float(noncommuting_gap),
        "orbit_variance": float(var_f),
        "joint_score_certificate": float(certificate),
        "gram_rank": gram_rank,
        "local_lower_bound": float(local_lower),
        "quaternion_off_diagonal_identity_error": float(abs(local_cross_square - expected_square)),
    }


def circle_precision():
    theta = 2 * np.pi * np.arange(2**16) / 2**16
    x, v = np.cos(theta), np.sin(theta)
    output = []
    for t in (0.001, 1.0, 10.0, 100.0, 10000.0):
        weights = np.exp(t * (x - 1))
        weights /= weights.sum()
        f = x - weights @ x
        second = -t * x + t**2 * v**2
        variance = weights @ (f**2)
        gram = weights @ (second**2)
        alternative_gram = weights @ (2 * t**2 * x**2 - t * x)
        response = weights @ (f * second)
        lower = response**2 / gram
        assert abs(gram - alternative_gram) < 1e-8 * max(1, gram)
        assert abs(response + weights @ x) < 1e-9
        assert lower <= variance + 1e-14
        output.append({
            "precision": t,
            "twice_scaled_orbit_variance": float(2 * t**2 * variance),
            "twice_scaled_second_score_bound": float(2 * t**2 * lower),
        })
    assert output[0]["twice_scaled_orbit_variance"] < 1e-5
    assert abs(output[-1]["twice_scaled_orbit_variance"] - 1) < 1e-3
    assert abs(output[-1]["twice_scaled_second_score_bound"] - 1) < 1e-3
    return output


def cubic_mixed_gap():
    vertices = list(product(range(4), repeat=3))
    labels = {v: i for i, v in enumerate(vertices)}
    basis = np.eye(4)

    def step(v, axis):
        return tuple((x + int(i == axis)) % 4 for i, x in enumerate(v))

    edges = [(v, a) for v in vertices for a in range(3)]
    excised_edge = ((3, 3, 3), 0)
    excised_index = edges.index(excised_edge)
    twisted_edges = {(step((0, 0, 0), 0), 1): basis[1],
                     (step((0, 0, 0), 1), 2): basis[2]}

    def orbit_differential(edge_vectors):
        differential = np.zeros((4 * len(edges), 3 * len(vertices)))
        for k, ((v, axis), signal) in enumerate(zip(edges, edge_vectors, strict=True)):
            u = step(v, axis)
            row = slice(4 * k, 4 * k + 4)
            differential[row, 3 * labels[v]:3 * labels[v] + 3] = np.column_stack(
                [qmul(a, signal) for a in basis[1:]]
            )
            differential[row, 3 * labels[u]:3 * labels[u] + 3] = np.column_stack(
                [-qmul(signal, a) for a in basis[1:]]
            )
        return differential

    c_vectors = np.zeros((len(edges), 4))
    c_vectors[excised_index] = basis[0]
    D_c = orbit_differential(c_vectors)
    output = []
    for epsilon in (0, 1e-3, 1e-2):
        s_vectors = np.array([twisted_edges.get(e, basis[0]) for e in edges])
        s_vectors[excised_index] = epsilon * basis[0]
        D_s = orbit_differential(s_vectors)
        assert np.linalg.norm(D_s.T @ c_vectors.ravel()) < 1e-14
        Q, R = np.linalg.qr(D_s, mode="reduced")
        assert np.min(np.abs(np.diag(R))) > 0.1
        whitened = np.linalg.solve(R.T, D_c.T).T
        vertical = Q.T @ whitened
        full = np.linalg.norm(whitened) ** 2
        vv = np.linalg.norm(vertical) ** 2
        output.append({
            "excised_link_radius": epsilon,
            "vertical_input_energy": float(full),
            "vertical_output_energy": float(vv),
            "vertical_output_share": float(vv / full),
        })
    assert output[0]["vertical_input_energy"] > 0
    assert output[0]["vertical_output_energy"] == 0
    assert output[1]["vertical_output_share"] < output[2]["vertical_output_share"] < 0.01
    s_vectors = np.tile(basis[0], (len(edges), 1))
    b_vectors = np.array([basis[a + 1] if a < 2 else np.zeros(4) for _, a in edges])
    D_s = orbit_differential(s_vectors)
    D_b = orbit_differential(b_vectors)
    constant_parameters = np.tile(np.eye(3), (len(vertices), 1))
    assert np.linalg.matrix_rank(D_s) == 3 * len(vertices) - 3
    assert np.linalg.norm(D_s.T @ b_vectors.ravel()) == 0
    assert np.linalg.norm(D_s @ constant_parameters) == 0
    W, _ = np.linalg.qr(D_b @ constant_parameters, mode="reduced")
    singular_controls = []
    for t in (16.0, 64.0):
        D_z = t * D_s + np.sqrt(t) * D_b
        assert np.linalg.norm(D_z.T @ b_vectors.ravel()) == 0
        Q, R = np.linalg.qr(D_z, mode="reduced")
        assert np.min(np.abs(np.diag(R))) > 0.1
        ward_on_w = D_b @ np.linalg.solve(R, Q.T @ W)
        constant_mode_error = np.linalg.norm(ward_on_w - W / np.sqrt(t))
        vertical_ward = Q.T @ np.linalg.solve(R.T, D_b.T).T
        scaled_vv = t**2 * np.linalg.norm(vertical_ward) ** 2
        assert constant_mode_error < 1e-11
        assert scaled_vv >= 3 * t
        singular_controls.append({
            "precision": t,
            "constant_mode_error": float(constant_mode_error),
            "three_mode_scaled_lower_bound": 3 * t,
            "scaled_vertical_output_energy": float(scaled_vv),
        })
    return {
        "vertices": len(vertices),
        "links": len(edges),
        "rank": 3 * len(vertices),
        "mixed_output_controls": output,
        "singular_shape_controls": singular_controls,
    }


def main():
    output = {
        "scope": "Deterministic floating-point orbit quadrature and cubic geometry. No Wilson sampling.",
        "noncommuting_quaternion_scores": quaternion_scores(),
        "circle_precision": circle_precision(),
        "cubic_mixed_output": cubic_mixed_gap(),
    }
    destination = Path(__file__).with_name("CHECKS.json")
    destination.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
