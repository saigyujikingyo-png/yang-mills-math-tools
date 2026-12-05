#!/usr/bin/env python3
"""Deterministic checks of the conditional orbit and transported conjugation geometry."""

from collections import deque
from itertools import product
import json
from pathlib import Path

import numpy as np


def spectrum_geometry(q):
    eigenvalues, eigenvectors = np.linalg.eigh(q.T @ q)
    leading_axis = eigenvectors[:, -1]
    total = np.sum(eigenvalues)
    alpha = total - eigenvalues[-1]
    perpendicular = q - np.outer(q @ leading_axis, leading_axis)
    return eigenvalues, total, alpha, perpendicular


def vector_field(q):
    eigenvalues, total, alpha, perpendicular = spectrum_geometry(q)
    ratio = alpha / total
    cutoff = np.clip(2 - 8 * ratio, 0, 1)
    field = cutoff * perpendicular / alpha + q / total
    divergence = (3 * len(q) - 2) / total
    if cutoff:
        divergence_u = 2 * len(q) - np.sum(
            (eigenvalues[-1] + eigenvalues[:-1]) / (eigenvalues[-1] - eigenvalues[:-1])
        )
        divergence += cutoff * (divergence_u - 2) / alpha
    if 0 < cutoff < 1:
        divergence -= 16 * (1 - ratio) / total
    return field, divergence


def horizontal_controls():
    count = 129
    anchor = np.arange(1, count + 1)
    raw = np.column_stack([np.sin(anchor), np.cos(2 * anchor), np.sin(3 * anchor) + 0.3])
    orthogonal, _ = np.linalg.qr(raw)
    controls = []
    for ratio in (0.04, 0.17, 0.27, 0.61):
        q = orthogonal * np.sqrt([1 - ratio, 0.6 * ratio, 0.4 * ratio])
        eigenvalues, total, alpha, perpendicular = spectrum_geometry(q)
        axes = q / np.linalg.norm(q, axis=1)[:, None]
        weights = np.sum(q**2, axis=1) / total
        distances = total - np.einsum("ni,ij,nj->n", axes, q.T @ q, axes)
        anchor_average = weights @ distances
        anchor_identity = total - np.sum(eigenvalues**2) / total
        assert abs(anchor_average - anchor_identity) < 1e-13
        assert alpha <= anchor_average <= 2 * alpha
        assert 1 / alpha <= 2 * (weights @ (1 / distances))
        assert np.linalg.norm(np.cross(q, perpendicular).sum(axis=0)) < 1e-13

        field, divergence = vector_field(q)
        perturbation = 3e-6
        approximation = 0.0
        for flat_index in range(q.size):
            other = np.zeros_like(q)
            other.flat[flat_index] = perturbation
            plus, _ = vector_field(q + other)
            minus, _ = vector_field(q - other)
            approximation += (plus.flat[flat_index] - minus.flat[flat_index]) / (2 * perturbation)
        divergence_error = abs(divergence - approximation)
        assert divergence_error < 2e-5
        assert alpha * divergence >= (3 * count - 18) / 8
        assert alpha * np.linalg.norm(field)**2 <= 7 / 4
        tangent_pairing = np.linalg.norm(np.cross(q, field).sum(axis=0))
        assert tangent_pairing < 1e-13
        assert 0 < np.sum(q * field) <= 2 + 1e-13

        controls.append({
            "near_collinearity_ratio": ratio,
            "anchor_identity_error": float(abs(anchor_average - anchor_identity)),
            "anchor_average_over_alpha": float(anchor_average / alpha),
            "horizontal_pairing_error": float(tangent_pairing),
            "vector_field_divergence_error": float(divergence_error),
            "alpha_times_divergence": float(alpha * divergence),
        })
    return controls


def qmul(a, b):
    real = a[0] * b[0] - a[1:] @ b[1:]
    imaginary = a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])
    return np.concatenate(([real], imaginary))


def tree_controls():
    vertices = list(product(range(4), repeat=3))
    labels = {v: i for i, v in enumerate(vertices)}
    links = []
    for vertex in vertices:
        for axis in range(3):
            neighbour = tuple((x + int(j == axis)) % 4 for j, x in enumerate(vertex))
            links.append((labels[vertex], labels[neighbour]))
    adjacency = [[] for _ in vertices]
    for edge, (u, v) in enumerate(links):
        adjacency[u].append((edge, v))
        adjacency[v].append((edge, u))
    tree = []
    visited = {0}
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for edge, v in adjacency[u]:
            if v not in visited:
                visited.add(v)
                queue.append(v)
                tree.append(edge)
    assert len(tree) == len(vertices) - 1
    off_tree = sorted(set(range(len(links))) - set(tree))
    assert len(off_tree) == 129

    basis = np.eye(4)
    raw_z = np.zeros((len(links), 4))
    radii = np.linspace(0.7, 1.8, len(tree))
    raw_z[tree, 0] = radii
    count = np.arange(1, len(off_tree) + 1)
    raw_z[off_tree] = np.column_stack(
        [np.ones(len(count)), np.sin(count), np.cos(2 * count), np.sin(3 * count)]
    )

    frame = np.column_stack(
        [np.ones(len(vertices)), np.sin(np.arange(len(vertices))), np.ones(len(vertices)), np.zeros(len(vertices))]
    )
    frame /= np.linalg.norm(frame, axis=1)[:, None]
    lab_z = np.array([
        qmul(qmul(frame[u], q), frame[v] * [1, -1, -1, -1])
        for (u, v), q in zip(links, raw_z, strict=True)
    ])
    transported_z = np.array([
        qmul(qmul(frame[u] * [1, -1, -1, -1], q), frame[v])
        for (u, v), q in zip(links, lab_z, strict=True)
    ])
    transport_error = np.linalg.norm(transported_z - raw_z)
    assert transport_error < 1e-12

    D = np.zeros((4 * len(links), 3 * len(vertices)))
    for edge, ((u, v), q) in enumerate(zip(links, transported_z, strict=True)):
        row = slice(4 * edge, 4 * edge + 4)
        D[row, 3 * u:3 * u + 3] = np.column_stack([qmul(a, q) for a in basis[1:]])
        D[row, 3 * v:3 * v + 3] = np.column_stack([-qmul(q, a) for a in basis[1:]])
    tree_rows = [(4 * e + k) for e in tree for k in range(4)]
    constant = np.tile(np.eye(3), (len(vertices), 1))
    conjugation = D @ constant
    assert np.linalg.norm(conjugation[tree_rows]) < 1e-12
    assert np.linalg.matrix_rank(conjugation) == 3
    Q_k, _ = np.linalg.qr(conjugation, mode="reduced")
    reference = np.vstack([np.eye(len(vertices) - 1), -np.ones(len(vertices) - 1)])
    orthogonal, _ = np.linalg.qr(reference, mode="reduced")
    complement = np.kron(orthogonal, np.eye(3))
    raw = D @ complement
    residual = raw - Q_k @ (Q_k.T @ raw)
    lower_matrix = raw[tree_rows].T @ raw[tree_rows]
    metric_margin = np.linalg.eigvalsh(residual.T @ residual - lower_matrix)[0]
    assert metric_margin > -1e-11
    assert np.linalg.eigvalsh(lower_matrix)[0] > 0
    Q_r, _ = np.linalg.qr(residual, mode="reduced")
    Q_f, R_f = np.linalg.qr(D, mode="reduced")
    assert np.min(np.abs(np.diag(R_f))) > 0.01
    projector_error = np.linalg.norm(Q_f @ Q_f.T - Q_k @ Q_k.T - Q_r @ Q_r.T)
    assert projector_error < 1e-10

    incidence = np.zeros((len(tree), len(vertices)))
    for index, edge in enumerate(tree):
        u, v = links[edge]
        incidence[index, u] = 1
        incidence[index, v] = -1
    cut_vectors = np.linalg.pinv(incidence)
    exact_inverse = (cut_vectors / radii[None, :] ** 2) @ cut_vectors.T
    laplacian = incidence.T @ ((radii**2)[:, None] * incidence)
    inverse_error = np.linalg.norm(exact_inverse - np.linalg.pinv(laplacian))
    assert inverse_error < 1e-9

    return {
        "vertices": len(vertices),
        "tree_links": len(tree),
        "off_tree_links": len(off_tree),
        "transport_error": float(transport_error),
        "tree_metric_residual_lower_eigenvalue": float(metric_margin),
        "full_projection_split_error": float(projector_error),
        "weighted_tree_inverse_error": float(inverse_error),
    }


def tilted_sphere_orbit():
    axial, weights = np.polynomial.legendre.leggauss(56)
    radii = np.array([0.7, 1.3, 1.9])
    probabilities = np.array([0.2, 0.3, 0.5])
    shape_source = radii**2
    precision = 0.9
    coordinate = np.array([0.7, -0.3, 0.5])

    def posterior(z):
        length = np.linalg.norm(z)
        axis = z / length
        orbits, means, covariances = [], [], []
        for radius in radii:
            axial_weights = weights * np.exp(radius * length * axial) / 2
            orbits.append(axial_weights.sum())
            axial_weights /= axial_weights.sum()
            average = axial_weights @ axial
            second = axial_weights @ (axial**2)
            mean = radius * average * axis
            axial_cov = (second - average**2) * np.outer(axis, axis)
            transverse_cov = (1 - second) * (np.eye(3) - np.outer(axis, axis)) / 2
            means.append(mean)
            covariances.append(radius**2 * (axial_cov + transverse_cov))
        posterior_weights = probabilities * orbits * np.exp(-precision * radii**2 / 2)
        posterior_weights /= posterior_weights.sum()
        centered = shape_source - posterior_weights @ shape_source
        c = (posterior_weights * centered) @ np.array(means)
        shape_covariance_response = np.einsum("n,n,nij->ij", posterior_weights, centered, covariances)
        return means, covariances, c, shape_covariance_response

    means, covariances, c, shape_response = posterior(coordinate)
    generator = np.array([1.0, 0.0, 0.0])
    vertical = np.cross(generator, coordinate)
    errors = [
        np.linalg.norm(np.cross(generator, mean) - cov @ vertical)
        for mean, cov in zip(means, covariances, strict=True)
    ]
    epsilon = 1e-6
    _, _, plus, _ = posterior(coordinate + epsilon * vertical)
    _, _, minus, _ = posterior(coordinate - epsilon * vertical)
    ward = (plus - minus) / (2 * epsilon)
    errors += [np.linalg.norm(ward - np.cross(generator, c)),
               np.linalg.norm(ward - shape_response @ vertical)]
    assert max(errors) < 1e-8
    return {"shape_radii": radii.tolist(), "maximum_ward_error": float(max(errors))}


def main():
    output = {
        "scope": "Deterministic floating-point Ward, spectral, and lattice geometry controls. No Wilson sampling.",
        "horizontal_vector_field": horizontal_controls(),
        "transported_tree": tree_controls(),
        "tilted_sphere_shape_scores": tilted_sphere_orbit(),
        "minimum_box_initial_time_coefficient": "64/369",
    }
    Path(__file__).with_name("CHECKS.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
