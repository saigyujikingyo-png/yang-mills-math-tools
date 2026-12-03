"""Check the finite Dirichlet Maxwell problem for a four-dimensional Wilson box."""

import argparse
from itertools import product

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu


def shifted(x, axis, amount=1):
    return tuple(v + (amount if j == axis else 0) for j, v in enumerate(x))


def face_boundary(face):
    x, i, j = face
    return (((x, i), 1), ((shifted(x, i), j), 1),
            ((shifted(x, j), i), -1), ((x, j), -1))


def box_geometry(width):
    sites = product(range(-width, width + 1), repeat=4)
    inner = [(x, i) for x in sites for i in range(4) if x[i] < width]
    faces = set()
    for x, i in inner:
        for j in range(4):
            if j != i:
                lo, hi = sorted((i, j))
                faces.add((x, lo, hi))
                faces.add((shifted(x, j, -1), lo, hi))
    faces = sorted(faces)
    edges = {edge for f in faces for edge, _ in face_boundary(f)}
    outer = sorted(edges.difference(inner))
    return inner, outer, faces


def incidence(faces, edges):
    index = {edge: j for j, edge in enumerate(edges)}
    rows, columns, signs = [], [], []
    for i, face in enumerate(faces):
        for edge, sign in face_boundary(face):
            if edge in index:
                rows.append(i)
                columns.append(index[edge])
                signs.append(float(sign))
    return coo_matrix((signs, (rows, columns)), shape=(len(faces), len(edges))).tocsr()


def forest_chords(inner, width, axis):
    """Eliminate one edge ending at each strictly interior vertex."""
    interior = product(range(1 - width, width), repeat=4)
    forest = {(shifted(x, axis, -1), axis) for x in interior}
    return [i for i, edge in enumerate(inner) if edge not in forest]


def check_box(width):
    inner, outer, faces = box_geometry(width)
    full_curl, shell_curl = incidence(faces, inner), incidence(faces, outer)
    side = 2 * width + 1
    expected_inner = 4 * (side - 1) * side**3
    expected_pure = 6 * (side - 1)**2 * side**2
    expected_mixed = 24 * (side - 1) * side**2
    face_degrees = np.diff(full_curl.indptr)
    assert len(inner) == expected_inner
    assert len(faces) == expected_pure + expected_mixed
    assert np.count_nonzero(face_degrees == 4) == expected_pure
    assert np.count_nonzero(face_degrees == 1) == expected_mixed
    assert np.all(np.asarray(abs(full_curl).sum(axis=0)) == 6)

    center = faces.index(((0, 0, 0, 0), 0, 1))
    unit_face = np.zeros(len(faces))
    unit_face[center] = 1
    flux = 1 / (width + 1)
    landau = np.array([flux * x[0] if i == 1 else 0 for x, i in outer])
    expected = np.array([flux if (i, j) == (0, 1) else 0 for _, i, j in faces])
    assert np.max(np.abs(landau)) == 1

    def potential(x):
        return x[0] * x[1] + x[2] * x[3] + sum(t * t for t in x)

    gradient = np.array([potential(shifted(x, i)) - potential(x) for x, i in outer])
    coefficients = np.column_stack((landau, gradient))
    reference = None
    for axis in (0, 3):
        chord_indices = forest_chords(inner, width, axis)
        assert len(chord_indices) == expected_inner - (side - 2)**4
        curl = full_curl[:, chord_indices]
        normal = splu((curl.T @ curl).tocsc())
        source = shell_curl @ coefficients
        residual = source - curl @ normal.solve(curl.T @ source)
        np.testing.assert_allclose(residual[:, 0], expected, atol=1e-10)
        np.testing.assert_allclose(residual[:, 1], 0, atol=1e-10)
        np.testing.assert_allclose(full_curl.T @ residual, 0, atol=1e-10)

        projected = curl @ normal.solve(curl.T @ unit_face)
        pcc = projected[center]
        np.testing.assert_allclose(projected @ projected, pcc, atol=1e-11)
        shell_row = shell_curl.T @ (unit_face - projected)
        np.testing.assert_allclose(shell_row @ landau, flux, atol=1e-11)
        extremal = shell_curl @ np.sign(shell_row)
        center_extremal = (extremal - curl @ normal.solve(curl.T @ extremal))[center]
        row_norm = np.linalg.norm(shell_row, 1)
        np.testing.assert_allclose(center_extremal, row_norm, atol=1e-10)
        if reference is not None:
            np.testing.assert_allclose(shell_row, reference[0], atol=1e-10)
            np.testing.assert_allclose(pcc, reference[1], atol=1e-11)
        reference = (shell_row, pcc)

    print(f"{width:2d} {len(inner):5d} {expected_mixed:5d} {len(chord_indices):5d} "
          f"{pcc:.12f} {1.5 * pcc:.12f} {flux**2 / 2:.12f} {row_norm:.12f}")
    return pcc, shell_row @ shell_row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=int, nargs="*", default=[1, 2])
    widths = parser.parse_args().widths
    if any(w < 1 for w in widths):
        parser.error("each half-width must be positive")
    print(" w inner mixed chord P_cc flat_limit bounded_Landau_shift shell_row_l1")
    measurements = {w: check_box(w) for w in widths}
    for w, (pcc, shell_norm_sq) in measurements.items():
        if w + 1 in measurements:
            next_pcc = measurements[w + 1][0]
            assert shell_norm_sq <= 24 * (next_pcc - pcc) + 1e-12
