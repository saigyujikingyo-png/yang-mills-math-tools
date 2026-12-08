#!/usr/bin/env python3
"""Finite 4D quaternion checks of ETD28-T1/T2/T3.

Floating diagnostics, not interval certificates or Gibbs samples.
The orbit-parity check uses integer arithmetic. No random state is used for
the exact plaquette constructions; random paths only challenge the T2 bound.
"""

from __future__ import annotations

import itertools
import json
import math

import numpy as np
from scipy.special import ive


IDENTITY = np.array([1.0, 0.0, 0.0, 0.0])
QI = np.array([0.0, 1.0, 0.0, 0.0])
QJ = np.array([0.0, 0.0, 1.0, 0.0])


def multiply(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.r_[
        a[0] * b[0] - a[1:] @ b[1:],
        a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:]),
    ]


def inverse(a: np.ndarray) -> np.ndarray:
    return a * np.array([1, -1, -1, -1])


def one_face_trace(periods, links, x, a, b):
    xa = list(x)
    xa[a] = (xa[a] + 1) % periods[a]
    xb = list(x)
    xb[b] = (xb[b] + 1) % periods[b]
    return multiply(
        multiply(
            multiply(links[x + (a,)], links[tuple(xa) + (b,)]),
            inverse(links[tuple(xb) + (a,)]),
        ),
        inverse(links[x + (b,)]),
    )[0]


def actual_staples(periods, links, x, direction):
    """Probe actual oriented faces at four quaternion basis values of u."""
    faces = []
    for other in range(4):
        if other == direction:
            continue
        previous = list(x)
        previous[other] = (previous[other] - 1) % periods[other]
        a, b = sorted([direction, other])
        faces.extend([(x, a, b), (tuple(previous), a, b)])
    original = links[x + (direction,)].copy()
    vectors = []
    for anchor, a, b in faces:
        components = []
        for basis in np.eye(4):
            links[x + (direction,)] = basis
            components.append(one_face_trace(periods, links, anchor, a, b))
        vectors.append(components)
    links[x + (direction,)] = original
    result = np.asarray(vectors)
    assert np.allclose(np.linalg.norm(result, axis=1), 1, atol=1e-12)
    return result


def loop_holonomy(periods, links, base, direction):
    result = IDENTITY.copy()
    x = list(base)
    for _ in range(periods[direction]):
        result = multiply(result, links[tuple(x) + (direction,)])
        x[direction] = (x[direction] + 1) % periods[direction]
    return result


def retained_commutator_trace(periods, links, base=(0, 0, 0, 0)):
    p = loop_holonomy(periods, links, base, 2)
    q = loop_holonomy(periods, links, base, 3)
    return float(multiply(multiply(multiply(p, q), inverse(p)), inverse(q))[0])


def log_f0(h):
    if h == 0:
        return 0.0
    return math.log(2) + math.log(float(ive(1, h))) + h - math.log(h)


def plaquette_deficits(periods, links, target):
    deficits = []
    for x in itertools.product(*[range(n) for n in periods]):
        for a in range(4):
            for b in range(a + 1, 4):
                xa = list(x)
                xa[a] = (xa[a] + 1) % periods[a]
                xb = list(x)
                xb[b] = (xb[b] + 1) % periods[b]
                q = multiply(
                    multiply(
                        multiply(links[x + (a,)], links[tuple(xa) + (b,)]),
                        inverse(links[tuple(xb) + (a,)]),
                    ),
                    inverse(links[x + (b,)]),
                )
                correction = (
                    -1
                    if target
                    and a == 2
                    and b == 3
                    and x[2] == periods[2] - 1
                    and x[3] == periods[3] - 1
                    else 1
                )
                deficits.append(1 - correction * q[0])
    return np.asarray(deficits)


def band_angle(z, starts, widths, epsilon):
    return sum(
        math.pi * e * min(max((z - a) / w, 0), 1)
        for a, w, e in zip(starts, widths, epsilon)
    )


def main():
    face_checks = 0
    band_configurations = 0
    orbit_integer_checks = 0
    retained_loop_checks = 0
    curved_loop_decoder_counterexamples = 0
    max_action_error = 0.0
    for widths in [(3,), (4,), (3, 5)]:
        periods = (4, 4, 4, sum(widths) + len(widths) + 3)
        starts = []
        position = 1
        for width in widths:
            starts.append(position)
            position += width + 1
        for epsilon in itertools.product([0, 1], repeat=len(widths)):
            links = np.tile(IDENTITY, periods + (4, 1))
            for x in itertools.product(*[range(n) for n in periods]):
                if x[2] == periods[2] - 1:
                    theta = band_angle(x[3], starts, widths, epsilon)
                    links[x + (2,)] = [math.cos(theta), math.sin(theta), 0, 0]
            target = sum(epsilon) % 2
            # z=0 and x2=0 stay outside every erased band; both based loops
            # are therefore fully retained. Every T1 completion has P3=I.
            commutator_trace = retained_commutator_trace(periods, links)
            assert abs(commutator_trace - 1) < 1e-12
            retained_loop_checks += 1
            if target:
                assert commutator_trace != (-1) ** target
                curved_loop_decoder_counterexamples += 1
            deficits = plaquette_deficits(periods, links, target)
            expected = periods[0] * periods[1] * sum(
                e * w * (1 - math.cos(math.pi / w))
                for e, w in zip(epsilon, widths)
            )
            error = abs(float(deficits.sum()) - expected)
            max_action_error = max(max_action_error, error)
            assert error < 1e-10
            expected_max = max(
                [e * (1 - math.cos(math.pi / w)) for e, w in zip(epsilon, widths)]
                + [0]
            )
            assert float(deficits.max()) <= expected_max + 1e-12
            assert float(deficits.min()) >= -1e-12
            face_checks += len(deficits)
            band_configurations += 1

            # Exact T-orbit signs on every retained slice, including endpoints.
            # A band flip starts at its upper endpoint. The direct signs below
            # use integer completed winding numbers, not rounded quaternions.
            for z in range(periods[3]):
                erased = any(a < z < a + w for a, w in zip(starts, widths))
                if erased:
                    continue
                completed = sum(
                    e for a, w, e in zip(starts, widths, epsilon) if z >= a + w
                )
                direct_sign = (-1) ** completed
                orbit_sign = 1
                orbit_target = 0
                for a, w, e in zip(starts, widths, epsilon):
                    if e:
                        orbit_target ^= 1
                        if z >= a + w:
                            orbit_sign *= -1
                assert direct_sign == orbit_sign
                assert orbit_target == target
                theta = band_angle(z, starts, widths, epsilon)
                assert abs(math.cos(theta) - direct_sign) < 1e-12
                assert abs(math.sin(theta)) < 1e-12
                orbit_integer_checks += 1

    double_seam = []
    periods = (4, 4, 4, 6)
    for group in ("SU2", "U1"):
        links = np.tile(IDENTITY, periods + (4, 1))
        length = periods[2] + periods[3] - 1
        phi = math.pi / length
        for x in itertools.product(*[range(n) for n in periods]):
            if x[2] == periods[2] - 1:
                links[x + (2,)] = (
                    QI
                    if group == "SU2"
                    else [math.cos(-x[3] * phi), math.sin(-x[3] * phi), 0, 0]
                )
            if x[3] == periods[3] - 1:
                links[x + (3,)] = (
                    QJ
                    if group == "SU2"
                    else [math.cos(x[2] * phi), math.sin(x[2] * phi), 0, 0]
                )
        deficits = plaquette_deficits(periods, links, 1)
        expected = (
            0.0
            if group == "SU2"
            else periods[0] * periods[1] * length * (1 - math.cos(phi))
        )
        error = abs(float(deficits.sum()) - expected)
        max_action_error = max(max_action_error, error)
        assert error < 1e-10
        assert float(deficits.min()) >= -1e-12
        commutator_trace = retained_commutator_trace(periods, links)
        expected_commutator = -1 if group == "SU2" else 1
        assert abs(commutator_trace - expected_commutator) < 1e-12
        retained_loop_checks += 1
        face_checks += len(deficits)
        double_seam.append(
            {
                "group": group,
                "actual_deficit": float(deficits.sum()),
                "analytic_deficit": expected,
                "max_face_deficit": float(deficits.max()),
            }
        )

    rng = np.random.default_rng(20261208)
    # Stronger flat-toron hybrid: the actual six staple vectors are exactly
    # I in BOTH replicas, while a constituent-link hybrid has defect five.
    periods = (4, 4, 4, 6)
    first = np.tile(IDENTITY, periods + (4, 1))
    second = first.copy()
    for x in itertools.product(*[range(n) for n in periods]):
        if x[0] == periods[0] - 1:
            second[x + (0,)] = QI
    for links in (first, second):
        deficits = plaquette_deficits(periods, links, 0)
        assert np.array_equal(deficits, np.zeros_like(deficits))
        face_checks += len(deficits)
    assert loop_holonomy(periods, first, (0, 0, 0, 0), 0)[0] == 1
    assert loop_holonomy(periods, second, (0, 0, 0, 0), 0)[0] == 0
    # Both central e and exchanged f are non-tree wrap coordinates. e is a
    # checkerboard-private X seam edge; f is a retained direction-0 edge.
    center = (3, 1, 3, 2)
    exchanged = (3, 1, 0, 2)
    assert (center[0] + center[1] + center[3]) % 2 == 0
    actual_first = actual_staples(periods, first, center, 2)
    actual_second = actual_staples(periods, second, center, 2)
    assert np.array_equal(actual_first, np.tile(IDENTITY, (6, 1)))
    assert np.array_equal(actual_second, np.tile(IDENTITY, (6, 1)))
    first[exchanged + (0,)], second[exchanged + (0,)] = (
        second[exchanged + (0,)].copy(),
        first[exchanged + (0,)].copy(),
    )
    hybrid_first = actual_staples(periods, first, center, 2)
    hybrid_second = actual_staples(periods, second, center, 2)
    hybrid_minorities = []
    for vectors in (hybrid_first, hybrid_second):
        assert sum(np.array_equal(v, IDENTITY) for v in vectors) == 5
        minority = next(v for v in vectors if not np.array_equal(v, IDENTITY))
        assert np.array_equal(minority, QI) or np.array_equal(minority, -QI)
        hybrid_minorities.append(minority.tolist())
        defect = sum(1 - float(vectors[i] @ vectors[j]) for i in range(6) for j in range(i + 1, 6))
        assert defect == 5.0
        assert abs(float(np.linalg.norm(vectors.sum(axis=0))) - math.sqrt(26)) < 1e-12
    root_checks = 64
    for _ in range(root_checks):
        root = rng.normal(size=4)
        root /= np.linalg.norm(root)
        conjugated = multiply(multiply(root, QI), inverse(root))
        assert abs(conjugated[0]) < 1e-12
        assert abs(float(np.linalg.norm(5 * IDENTITY + conjugated)) - math.sqrt(26)) < 1e-12
        assert abs(float(np.linalg.norm(5 * IDENTITY - conjugated)) - math.sqrt(26)) < 1e-12
    toron_scores = []
    for beta in [1, 4, 16, 64, 256, 1024]:
        psi = log_f0(6 * beta) - log_f0(math.sqrt(26) * beta)
        assert psi > 0
        toron_scores.append({"beta": beta, "psi": psi, "log_inactivity_upper_bound": -2 * psi})
    assert abs(toron_scores[-1]["psi"] / 1024 - (6 - math.sqrt(26))) < 0.001

    path_checks = 0
    geodesic_checks = 0
    max_geodesic_error = 0.0
    max_spectral_error = 0.0
    for width in [2, 3, 4, 5, 8, 16, 31, 64, 127]:
        lower_bound = width * (1 - math.cos(math.pi / width))
        for _ in range(80):
            # Uniform-speed great-circle paths attain the lower bound in any
            # orthonormal two-plane of quaternion space.
            basis, _ = np.linalg.qr(rng.normal(size=(4, 4)))
            theta = np.linspace(0, math.pi, width + 1)
            path = np.cos(theta[:, None]) * basis[:, 0] + np.sin(theta[:, None]) * basis[:, 1]
            deficit = float(np.sum(1 - np.sum(path[:-1] * path[1:], axis=1)))
            error = abs(deficit - lower_bound)
            max_geodesic_error = max(max_geodesic_error, error)
            assert error < 1e-10
            geodesic_checks += 1

            # Arbitrary paths with exactly antipodal endpoints.
            path = rng.normal(size=(width + 1, 4))
            path /= np.linalg.norm(path, axis=1, keepdims=True)
            path[-1] = -path[0]
            deficit = float(np.sum(1 - np.sum(path[:-1] * path[1:], axis=1)))
            assert deficit >= lower_bound - 1e-10
            periodic = np.concatenate([path[:-1], -path[:-1]], axis=0)
            difference_energy = float(np.sum((np.roll(periodic, -1, axis=0) - periodic) ** 2))
            assert abs(difference_energy - 4 * deficit) < 1e-10
            smallest_eigenvalue = 4 * math.sin(math.pi / (2 * width)) ** 2
            assert difference_energy >= smallest_eigenvalue * float(np.sum(periodic**2)) - 1e-10
            spectrum = np.fft.fft(periodic, axis=0, norm="ortho")
            assert float(np.max(np.abs(spectrum[::2]))) < 1e-11
            frequencies = np.arange(2 * width)
            eigenvalues = 4 * np.sin(math.pi * frequencies / (2 * width)) ** 2
            spectral_energy = float(np.sum(eigenvalues[:, None] * np.abs(spectrum) ** 2))
            max_spectral_error = max(max_spectral_error, abs(spectral_energy - difference_energy))
            assert abs(spectral_energy - difference_energy) < 1e-9
            path_checks += 1

    print(
        json.dumps(
            {
                "status": "PASS",
                "scope": "finite floating geometry diagnostics; integer orbit parity; no Gibbs sampling",
                "original_4d_plaquette_checks": face_checks,
                "band_configurations": band_configurations,
                "integer_orbit_slice_checks": orbit_integer_checks,
                "retained_loop_checks": retained_loop_checks,
                "curved_loop_decoder_counterexamples": curved_loop_decoder_counterexamples,
                "random_antiperiodic_path_checks": path_checks,
                "great_circle_equality_checks": geodesic_checks,
                "max_plaquette_action_error": max_action_error,
                "max_geodesic_error": max_geodesic_error,
                "max_fourier_identity_error": max_spectral_error,
                "double_seam_controls": double_seam,
                "toron_hybrid_stars": 2,
                "toron_root_conjugation_checks": root_checks,
                "toron_hybrid_minorities": hybrid_minorities,
                "toron_hybrid_scores": toron_scores,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
