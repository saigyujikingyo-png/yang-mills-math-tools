#!/usr/bin/env python3
"""Independent finite checks for the ETD43 actual-window audit.

Combinatorial checks use original periodic links/faces and exact sets.
The scalar envelope checks use exact rational arithmetic.
Matrix checks are floating algebra diagnostics, not Wilson spectra or proof.
No random or deterministic sample is presented as an asymptotic proof.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import ive

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(430039)


def vertices(dims):
    return list(itertools.product(*(range(n) for n in dims)))


def plus(x, j, dims):
    y = list(x)
    y[j] = (y[j] + 1) % dims[j]
    return tuple(y)


def face_edges(p, dims):
    x, mu, nu = p
    return {
        (x, mu),
        (plus(x, mu, dims), nu),
        (plus(x, nu, dims), mu),
        (x, nu),
    }


def lift_edge(e):
    x, j = e
    return ((0,) + x, j + 1)


def lift_face(p):
    x, mu, nu = p
    return ((0,) + x, mu + 1, nu + 1)


def periodic_tree(dims):
    """Return a gauge tree, original selected faces and elimination (edge,face) pairs."""
    d = len(dims)
    if d == 1:
        return {((t,), 0) for t in range(dims[0] - 1)}, set(), []

    base_dims = dims[1:]
    base_v = vertices(base_dims)
    base_tree, base_faces, base_order = periodic_tree(base_dims)
    tree = {
        ((t,) + y, 0)
        for y in base_v
        for t in range(dims[0] - 1)
    } | {lift_edge(e) for e in base_tree}

    faces = {
        ((t,) + y, 0, j + 1)
        for t in range(dims[0] - 1)
        for y in base_v
        for j in range(d - 1)
    }
    faces |= {((dims[0] - 1,) + y, 0, j + 1) for y, j in base_tree}
    faces |= {lift_face(p) for p in base_faces}

    root = (0,) * (d - 1)
    adjacency = {y: [] for y in base_v}
    for edge in base_tree:
        y, j = edge
        z = plus(y, j, base_dims)
        adjacency[y].append((z, edge))
        adjacency[z].append((y, edge))
    traversal = [root]
    parents = {}
    seen = {root}
    for y in traversal:
        for z, edge in adjacency[y]:
            if z not in seen:
                seen.add(z)
                parents[z] = edge
                traversal.append(z)
    assert len(seen) == len(base_v)

    order = []
    for y in reversed(traversal[1:]):
        z, j = parents[y]
        order.append(
            (((dims[0] - 1,) + y, 0), ((dims[0] - 1,) + z, 0, j + 1))
        )
    for y in base_v:
        for j in range(d - 1):
            for t in range(dims[0] - 1, 0, -1):
                order.append((((t,) + y, j + 1), ((t - 1,) + y, 0, j + 1)))
    order += [(lift_edge(e), lift_face(p)) for e, p in base_order]
    return tree, faces, order


def check_tree(dims):
    d, vs = len(dims), vertices(dims)
    volume = math.prod(dims)
    all_edges = {(x, j) for x in vs for j in range(d)}
    all_faces = {(x, j, k) for x in vs for j in range(d) for k in range(j + 1, d)}
    tree, selected, order = periodic_tree(dims)
    assert tree <= all_edges and len(tree) == volume - 1
    assert selected <= all_faces
    assert len(selected) == (d - 1) * (volume - 1)
    residual = all_edges - tree
    assert len(residual) == (d - 1) * volume + 1

    support = {p: face_edges(p, dims) - tree for p in selected}
    incidence = {e: set() for e in residual}
    for p, supp in support.items():
        assert len(face_edges(p, dims)) == 4
        for e in supp:
            incidence[e].add(p)
    remaining = set(selected)
    eliminated = set()
    for e, p in order:
        assert e in residual and e not in eliminated
        assert p in remaining
        assert incidence[e] == {p}, (dims, e, incidence[e], p)
        for link in support[p]:
            incidence[link].remove(p)
        remaining.remove(p)
        eliminated.add(e)
    assert not remaining
    assert len(residual - eliminated) == d
    assert len(order) == len(selected)
    return {
        "periods": dims,
        "dimension": d,
        "vertices": volume,
        "original_faces": len(all_faces),
        "selected_original_faces": len(selected),
        "exact_private_eliminations": len(order),
        "free_holonomies": d,
    }


def cube_faces(x, dims):
    out = set()
    for mu in range(3):
        for nu in range(mu + 1, 3):
            missing = next(j for j in range(3) if j not in (mu, nu))
            out.add((x, mu, nu))
            out.add((plus(x, missing, dims), mu, nu))
    return out


def reflect_face(p, axis, c, dims):
    x, mu, nu = p
    y = list(x)
    y[axis] = (2 * c - y[axis] - int(axis in (mu, nu))) % dims[axis]
    return tuple(y), mu, nu


def reflect_cube(x, axis, c, dims):
    y = list(x)
    y[axis] = (2 * c - y[axis] - 1) % dims[axis]
    return tuple(y)


def check_closed_cubes(dims):
    vs = vertices(dims)
    all_faces = {(x, mu, nu) for x in vs for mu in range(3) for nu in range(mu + 1, 3)}
    incidence = {p: [] for p in all_faces}
    reflection_checks = 0
    for x in vs:
        faces = cube_faces(x, dims)
        assert len(faces) == 6 and faces <= all_faces
        for p in faces:
            incidence[p].append(x)
        for axis in range(3):
            for c in (0, 1):
                mapped = {reflect_face(p, axis, c, dims) for p in faces}
                assert mapped == cube_faces(reflect_cube(x, axis, c, dims), dims)
                reflection_checks += 1
    assert all(len(cubes) == 2 for cubes in incidence.values())

    subset_checks = 0
    for _ in range(12):
        selected = {x for x in vs if RNG.integers(0, 2)}
        for p, adjacent in incidence.items():
            multiplicity = sum(x in selected for x in adjacent)
            assert 0 <= multiplicity <= 2
            # Exact selected-coupling range, in units of beta.
            coupling = Fraction(1) - Fraction(multiplicity, 4)
            assert Fraction(1, 2) <= coupling <= 1
            subset_checks += 1

    # Check every original spacetime face against each pair of spatial site planes.
    spacetime_dims = (4,) + tuple(dims)
    face_half_checks = 0
    for p in (
        (x, mu, nu)
        for x in vertices(spacetime_dims)
        for mu in range(4)
        for nu in range(mu + 1, 4)
    ):
        x, mu, nu = p
        corners = (x, plus(x, mu, spacetime_dims), plus(x, nu, spacetime_dims),
                   plus(plus(x, mu, spacetime_dims), nu, spacetime_dims))
        for axis in (1, 2, 3):
            for c in (0, 1):
                length = spacetime_dims[axis]
                normal = {(y[axis] - c) % length for y in corners}
                pos = any(0 < z < length // 2 for z in normal)
                neg = any(length // 2 < z < length for z in normal)
                assert not (pos and neg)
                face_half_checks += 1
    return {
        "periods": dims,
        "cubes": len(vs),
        "original_spatial_faces": len(all_faces),
        "six_face_incidence_total": 6 * len(vs),
        "every_face_multiplicity": 2,
        "reflected_cube_identities": reflection_checks,
        "selected_face_coupling_checks": subset_checks,
        "original_spacetime_face_half_checks": face_half_checks,
    }


def exact_envelope_checks():
    count = 0
    max_ratio = Fraction(0)
    for beta in (Fraction(1), Fraction(3, 2), Fraction(2), Fraction(4), Fraction(16), Fraction(256)):
        for x in range(3, 204):
            y = 1 + 2 * Fraction(x) / beta
            coefficient = (y - 1 / y) ** 2 / 2
            cap = 8 * (Fraction(x) / beta) ** 2
            assert 0 <= coefficient <= cap
            max_ratio = max(max_ratio, coefficient / cap)
            count += 1
    return {"exact_rational_cases": count, "largest_envelope_ratio": float(max_ratio)}


def random_unitary(n):
    a = RNG.normal(size=(n, n)) + 1j * RNG.normal(size=(n, n))
    q, _ = np.linalg.qr(a)
    return q


def matrix_admission_checks():
    max_admission_violation = 0.0
    max_logform_violation = 0.0
    count = 0
    for size in (3, 7, 13):
        for _ in range(24):
            d = RNG.uniform(0, 2, size)
            s = RNG.uniform(0.1, 2.2)
            c = np.exp(-s * d / 2)
            u = random_unitary(size)
            b = (u * RNG.uniform(0.05, 1.0, size)) @ u.conj().T
            a = c[:, None] * b * c[None, :]
            vals, vecs = eigh(a)
            lam = vals[-1]
            big = np.linalg.eigvalsh(b)[-1]
            loga = (vecs * np.log(vals)) @ vecs.conj().T
            logform = loga - (math.log(big) * np.eye(size) - s * np.diag(d))
            violation = float(np.linalg.eigvalsh(logform)[-1])
            max_logform_violation = max(max_logform_violation, violation)
            assert violation < 2e-11
            for theta in (0.2, 0.55, 0.9):
                e = vecs[:, vals >= theta * lam]
                compressed = e.conj().T @ (np.exp(s * d)[:, None] * e)
                violation = float(np.linalg.eigvalsh(compressed)[-1] - big / (theta * lam))
                max_admission_violation = max(max_admission_violation, violation)
                assert violation < 2e-11
                count += 1
    return {
        "synthetic_complex_window_cases": count,
        "synthetic_complex_logform_cases": 72,
        "maximum_positive_window_violation": max_admission_violation,
        "maximum_positive_logform_violation": max_logform_violation,
        "scope": "floating finite SPD algebra, not Wilson spectrum",
    }


def commutator_checks():
    labels = list(itertools.product(range(3), repeat=4))
    size = len(labels)
    pairs = [(r, s) for r in range(size) for s in range(r + 1, size)
             if all(abs(a - b) == 1 for a, b in zip(labels[r], labels[s]))]
    max_identity_error = 0.0
    max_remainder_ratio = 0.0
    max_bessel_envelope_ratio = 0.0
    cases = 0
    for beta in (1.0, 2.0, 4.0, 16.0, 64.0, 256.0):
        c = ive(np.arange(1, 4), beta) / ive(1, beta)
        kval = np.array([math.prod(c[n] for n in r) for r in labels])
        logk = np.log(kval)
        xval = np.array([max(r) + 3 for r in labels], dtype=float)
        coeff = np.cosh((logk[:, None] - logk[None, :]) / 2) - 1
        for r, s in pairs:
            ratio = coeff[r, s] / (8 * xval[r] ** 2 / beta ** 2)
            max_bessel_envelope_ratio = max(max_bessel_envelope_ratio, float(ratio))
            assert ratio <= 1 + 1e-11
        for _ in range(20):
            w = np.zeros((size, size), dtype=complex)
            for r, s in pairs:
                z = RNG.normal() + 1j * RNG.normal()
                w[r, s], w[s, r] = z, np.conj(z)
            w /= np.linalg.norm(w, "fro")  # rigorously bounds spectral norm by one.
            h = RNG.normal(size=size) + 1j * RNG.normal(size=size)
            h /= np.linalg.norm(np.sqrt(kval) * h)
            psi = np.sqrt(kval) * h
            lhs = np.vdot(psi, w @ psi).real - np.vdot(h, w @ (kval * h)).real
            rhs = -np.vdot(psi, (coeff * w) @ psi).real
            err = abs(lhs - rhs)
            max_identity_error = max(max_identity_error, float(err))
            assert err < 2e-11 * (1 + abs(lhs))
            bound = 128 / beta ** 2 * np.dot(xval ** 2, np.abs(psi) ** 2)
            ratio = abs(rhs) / bound
            max_remainder_ratio = max(max_remainder_ratio, float(ratio))
            assert ratio <= 1 + 1e-11
            cases += 1
    return {
        "complex_neighbor_block_cases": cases,
        "four_link_labels_per_case": size,
        "neighbor_pairs_per_case": len(pairs),
        "max_exact_identity_float_error": max_identity_error,
        "max_scalar_bessel_envelope_ratio": max_bessel_envelope_ratio,
        "max_second_moment_remainder_ratio": max_remainder_ratio,
        "scope": "actual Bessel coefficients and SU2 selection pattern; synthetic W matrix",
    }


def main():
    tree_dims = [(4, 4), (4, 6), (6, 10), (4, 4, 4), (4, 6, 8), (6, 8, 10),
                 (4, 4, 4, 4), (4, 4, 6, 8), (4, 6, 8, 10)]
    cube_dims = [(4, 4, 4), (4, 6, 8), (6, 8, 10), (4, 4, 10)]
    result = {
        "status": "ALL_CHECKS_PASS",
        "seed": 430039,
        "baseline": "09b434494a4fb1aa8c26fca410f9e54113dd3ead",
        "tree_elimination": [check_tree(dims) for dims in tree_dims],
        "closed_cube_geometry": [check_closed_cubes(dims) for dims in cube_dims],
        "exact_scalar_envelope": exact_envelope_checks(),
        "full_window_algebra": matrix_admission_checks(),
        "kinetic_commutator": commutator_checks(),
    }
    result["totals"] = {
        "selected_original_face_eliminations": sum(x["exact_private_eliminations"] for x in result["tree_elimination"]),
        "original_spacetime_face_half_checks": sum(x["original_spacetime_face_half_checks"] for x in result["closed_cube_geometry"]),
        "reflected_cube_identities": sum(x["reflected_cube_identities"] for x in result["closed_cube_geometry"]),
        "selected_face_coupling_checks": sum(x["selected_face_coupling_checks"] for x in result["closed_cube_geometry"]),
    }
    result["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (ROOT / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
