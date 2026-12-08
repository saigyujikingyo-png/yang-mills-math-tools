#!/usr/bin/env python3
"""Exact F2 erasure certificates for ETD27's completely integrated seam bands.

No Gibbs sample and no numerical evidence of a physical mass gap.  All geometry,
boundary, syndrome, and rank checks below use exact integers / F2 arithmetic.
The optional coherent-collar checks only verify the elementary explicit filling.
"""

from __future__ import annotations

import itertools
import json
import math
import random
from dataclasses import dataclass


PAIRS = tuple(itertools.combinations(range(4), 2))
TARGET = PAIRS.index((2, 3))


@dataclass
class Torus:
    periods: tuple[int, int, int, int]

    def __post_init__(self):
        assert min(self.periods) >= 4
        self.vertices = tuple(itertools.product(*(range(n) for n in self.periods)))
        self.links = tuple((x, mu) for x in self.vertices for mu in range(4))
        self.link_index = {e: i for i, e in enumerate(self.links)}
        self.faces = tuple((x, mu, nu) for x in self.vertices for mu, nu in PAIRS)
        self.face_index = {p: i for i, p in enumerate(self.faces)}
        self.boundaries = tuple(self.boundary(p) for p in self.faces)
        self.twists = tuple(self.twist_labels(p) for p in self.faces)

    def shift(self, x, mu):
        y = list(x)
        y[mu] = (y[mu] + 1) % self.periods[mu]
        return tuple(y)

    def boundary(self, p):
        x, mu, nu = p
        result = 0
        for e in ((x, mu), (self.shift(x, mu), nu),
                  (self.shift(x, nu), mu), (x, nu)):
            result ^= 1 << self.link_index[e]
        assert result.bit_count() == 4
        return result

    def twist_labels(self, p):
        x, mu, nu = p
        if x[mu] == self.periods[mu] - 1 and x[nu] == self.periods[nu] - 1:
            return 1 << PAIRS.index((mu, nu))
        return 0

    def private_band(self, seam_mu, bands, transverse_subset=None):
        """X: seam_mu=2, longitudinal=3; Y reverses these.

        (a,b) denotes retained endpoint slices; only a<t<b is integrated.
        Each selected endpoint pair lies strictly away from the seam junction.
        """
        assert seam_mu in (2, 3)
        longitudinal = 5 - seam_mu
        slices = set()
        for a, b in bands:
            assert 0 < a < b < self.periods[longitudinal] - 1
            assert b - a >= 2
            new = set(range(a + 1, b))
            assert not slices.intersection(new)
            slices.update(new)
        result = 0
        for (x, mu), i in self.link_index.items():
            if (mu == seam_mu and x[seam_mu] == self.periods[seam_mu] - 1
                    and x[longitudinal] in slices
                    and (transverse_subset is None or x[:2] in transverse_subset)):
                result |= 1 << i
        return result

    def shift_cochain(self, seam_mu, z_star):
        """c with delta c = original target sheet + shifted target sheet."""
        longitudinal = 5 - seam_mu
        result = 0
        for (x, mu), i in self.link_index.items():
            if (mu == seam_mu and x[seam_mu] == self.periods[seam_mu] - 1
                    and x[longitudinal] >= z_star + 1):
                result |= 1 << i
        return result

    def shifted_target(self, seam_mu, z_star, p):
        x, mu, nu = p
        longitudinal = 5 - seam_mu
        return int((mu, nu) == (2, 3)
                   and x[seam_mu] == self.periods[seam_mu] - 1
                   and x[longitudinal] == z_star)

    def coordinate_cycle(self, mu, nu, fixed):
        """Full oriented (mu,nu) coordinate 2-torus, as a face-index list."""
        result = []
        for j, (x, i, k) in enumerate(self.faces):
            if (i, k) == (mu, nu) and all(x[d] == value for d, value in fixed.items()):
                result.append(j)
        assert len(result) == self.periods[mu] * self.periods[nu]
        return result


def parity(x):
    return x.bit_count() & 1


def rank_f2(vectors):
    basis = {}
    for row in vectors:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def observable_class_kernel(torus, private):
    """Kernel of h -> [tau_h|P_ret] in C^2(P_ret)/im(delta_1).

    Gaussian elimination on face boundaries carries all six cohomology labels.
    Every zero-boundary row is an actual retained two-cycle; its label vector
    is its six intersection pairings. The annihilator of their span is exactly
    the hidden-class kernel. This independently checks the explicit cochain.
    """
    basis = {}
    cycle_pairings = []
    retained_count = 0
    for row, labels in zip(torus.boundaries, torus.twists):
        if row & private:
            continue
        retained_count += 1
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (row, labels)
                break
            other_row, other_labels = basis[pivot]
            row ^= other_row
            labels ^= other_labels
        if not row:
            cycle_pairings.append(labels)
    kernel = [h for h in range(1 << len(PAIRS))
              if all(parity(h & labels) == 0 for labels in cycle_pairings)]
    detected_rank = rank_f2(cycle_pairings)
    assert len(kernel) == (1 << (len(PAIRS) - detected_rank))
    return {
        "retained_faces": retained_count,
        "boundary_matrix_rank": len(basis),
        "observable_twist_rank": detected_rank,
        "hidden_class_kernel": kernel,
    }


def check_cochain(torus, private, seam_mu, z_star):
    c = torus.shift_cochain(seam_mu, z_star)
    shifted_count = 0
    corner_count = 0
    for p, boundary, labels in zip(torus.faces, torus.boundaries, torus.twists):
        target = (labels >> TARGET) & 1
        shifted = torus.shifted_target(seam_mu, z_star, p)
        assert parity(boundary & c) == (target ^ shifted)
        if shifted:
            shifted_count += 1
            assert boundary & private, "The relocated twist must be erased."
        if target:
            corner_count += 1
            assert not boundary & private, "Original corner stays retained."
            assert parity(boundary & c) == 1, "Bare corner is orbit-odd."
        if not boundary & private:
            assert parity(boundary & c) == target
    assert shifted_count == corner_count == torus.periods[0] * torus.periods[1]
    return {"shifted_sheet_faces": shifted_count, "bare_corner_is_orbit_odd": True}


def check_retained_cycle(torus, private, cycle, target_pair):
    boundary = labels = 0
    for j in cycle:
        assert not torus.boundaries[j] & private
        boundary ^= torus.boundaries[j]
        labels ^= torus.twists[j]
    assert boundary == 0
    assert labels == 1 << PAIRS.index(target_pair)
    return len(cycle)


def run_geometry():
    outputs = []
    cases = [
        ("no-erasure-control", (4, 4, 4, 4), (), (), False),
        ("one-X-band", (4, 4, 4, 6), ((1, 4),), (), False),
        ("one-Y-band", (4, 4, 6, 4), (), ((1, 4),), False),
        ("two-X-bands", (4, 4, 4, 8), ((1, 3), (4, 6)), (), False),
        ("two-Y-bands", (4, 4, 8, 4), (), ((1, 3), (4, 6)), False),
        ("two-X-and-two-Y", (4, 4, 8, 8), ((1, 3), (4, 6)), ((1, 3), (4, 6)), False),
        ("X-band-one-transverse-column-unerased", (4, 4, 4, 6), ((1, 4),), (), True),
    ]
    for name, periods, xbands, ybands, partial in cases:
        torus = Torus(periods)
        subset = None
        if partial:
            subset = set(itertools.product(range(periods[0]), range(periods[1]))) - {(0, 0)}
        private = torus.private_band(2, xbands, subset) | torus.private_band(3, ybands)
        report = {"name": name, "periods": periods, "private_links": private.bit_count()}
        report.update(observable_class_kernel(torus, private))
        if (xbands or ybands) and not partial:
            assert report["observable_twist_rank"] == 5
            assert report["hidden_class_kernel"] == [0, 1 << TARGET]
            certificates = []
            for seam_mu, bands in ((2, xbands), (3, ybands)):
                for a, _ in bands:
                    certificates.append(check_cochain(torus, private, seam_mu, a + 1))
            report["cochain_certificates"] = len(certificates)
            # Each of the five other original coordinate classes remains visible.
            for mu, nu in PAIRS:
                if (mu, nu) == (2, 3):
                    continue
                fixed = {d: 0 for d in range(4) if d not in (mu, nu)}
                cycle = torus.coordinate_cycle(mu, nu, fixed)
                check_retained_cycle(torus, private, cycle, (mu, nu))
        else:
            assert report["observable_twist_rank"] == 6
            assert report["hidden_class_kernel"] == [0]
            cycle = torus.coordinate_cycle(2, 3, {0: 0, 1: 0})
            report["surviving_target_cycle_faces"] = check_retained_cycle(torus, private, cycle, (2, 3))
        outputs.append(report)
    return outputs


def run_coherent_filling():
    # These trigonometric evaluations are diagnostics, not interval certificates.
    outputs = []
    for w in (2, 3, 4, 8, 16, 32, 64, 128):
        spins = [(math.cos(math.pi * t / w), math.sin(math.pi * t / w), 0.0, 0.0)
                 for t in range(w + 1)]
        edge_deficits = [1 - sum(a * b for a, b in zip(spins[t], spins[t + 1]))
                         for t in range(w)]
        exact_formula = 2 * w * math.sin(math.pi / (2 * w)) ** 2
        assert abs(sum(edge_deficits) - exact_formula) < 5e-13
        assert max(edge_deficits) <= math.pi ** 2 / (2 * w * w) + 1e-14
        assert exact_formula >= 2.0 / w - 1e-14
        assert exact_formula <= math.pi ** 2 / (2.0 * w) + 1e-14
        outputs.append({"width": w, "minimum_deficit_per_column": exact_formula,
                        "maximum_face_deficit": max(edge_deficits)})
    return outputs


def qmul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (aw * bw - ax * bx - ay * by - az * bz,
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw)


def qinv(a):
    return (a[0], -a[1], -a[2], -a[3])


def qprod(*qs):
    result = (1.0, 0.0, 0.0, 0.0)
    for q in qs:
        result = qmul(result, q)
    return result


def haar(rng):
    q = [rng.gauss(0, 1) for _ in range(4)]
    scale = math.sqrt(sum(x * x for x in q))
    return tuple(x / scale for x in q)


def perturb(rng, angle):
    axis = [rng.gauss(0, 1) for _ in range(3)]
    scale = math.sqrt(sum(x * x for x in axis))
    return (math.cos(angle), *(math.sin(angle) * x / scale for x in axis))


def flat_plane(n2, n3, m):
    q2 = (0.0, 1.0, 0.0, 0.0) if m else (1.0, 0.0, 0.0, 0.0)
    q3 = (0.0, 0.0, 1.0, 0.0) if m else (1.0, 0.0, 0.0, 0.0)
    return {((i, j), mu): q2 if mu == 2 and i == n2 - 1
            else q3 if mu == 3 and j == n3 - 1
            else (1.0, 0.0, 0.0, 0.0)
            for i in range(n2) for j in range(n3) for mu in (2, 3)}


def plane_metrics(links, n2, n3, m):
    p2 = qprod(*(links[((i, 0), 2)] for i in range(n2)))
    p3 = qprod(*(links[((0, j), 3)] for j in range(n3)))
    comm = qprod(p2, p3, qinv(p2), qinv(p3))
    deficits = []
    faces = {}
    for i in range(n2):
        for j in range(n3):
            p = qprod(links[((i, j), 2)], links[(((i + 1) % n2, j), 3)],
                      qinv(links[((i, (j + 1) % n3), 2)]), qinv(links[((i, j), 3)]))
            faces[(i, j)] = p
            corrected = (-1 if m and (i, j) == (n2 - 1, n3 - 1) else 1) * p[0]
            deficits.append(max(0.0, 1 - corrected))
    # Independent constructive Stokes calculation: multiply each row's
    # conjugated faces right-to-left, and then conjugated rows bottom-to-top.
    stokes = vertical_prefix = (1.0, 0.0, 0.0, 0.0)
    for j in range(n3):
        horizontal_prefix = (1.0, 0.0, 0.0, 0.0)
        conjugated_faces = []
        for i in range(n2):
            conjugated_faces.append(qprod(horizontal_prefix, faces[(i, j)], qinv(horizontal_prefix)))
            horizontal_prefix = qmul(horizontal_prefix, links[((i, j), 2)])
        row = qprod(*reversed(conjugated_faces))
        stokes = qmul(stokes, qprod(vertical_prefix, row, qinv(vertical_prefix)))
        vertical_prefix = qmul(vertical_prefix, links[((0, j), 3)])
    assert max(abs(a - b) for a, b in zip(comm, stokes)) < 2e-10
    s = 1 - 2 * m
    distance = math.sqrt(max(0.0, 2 * (1 - s * comm[0])))
    return comm, deficits, distance


def run_holonomy():
    rng = random.Random(280023)
    cases = 0
    max_stokes_ratio = 0.0
    for n2, n3 in ((4, 4), (4, 6), (6, 4), (6, 8)):
        for m in (0, 1):
            links = flat_plane(n2, n3, m)
            comm, deficits, distance = plane_metrics(links, n2, n3, m)
            assert comm == (float(1 - 2 * m), 0.0, 0.0, 0.0)
            assert sum(deficits) == distance == 0.0
            for angle in (0.0001, 0.001, 0.01, 0.04, 0.2):
                for _ in range(10):
                    sample = {key: qmul(perturb(rng, angle), q) for key, q in links.items()}
                    comm, deficits, distance = plane_metrics(sample, n2, n3, m)
                    bound = sum(math.sqrt(2 * d) for d in deficits)
                    assert distance <= bound + 2e-11
                    assert distance <= math.sqrt(2 * n2 * n3 * sum(deficits)) + 2e-11
                    if (1 - 2 * m) * comm[0] <= 0:
                        assert n2 * n3 * sum(deficits) >= 1 - 2e-11
                    if bound:
                        max_stokes_ratio = max(max_stokes_ratio, distance / bound)
                    # Center lift choices on every retained or unretained link
                    # leave the commutator exactly unchanged up to roundoff.
                    lifts = {}
                    for key, q in sample.items():
                        sign = -1 if rng.randrange(2) else 1
                        lifts[key] = tuple(sign * x for x in q)
                    lifted_comm, _, _ = plane_metrics(lifts, n2, n3, m)
                    assert max(abs(a - b) for a, b in zip(comm, lifted_comm)) < 2e-12
                    # Independent site gauge rotations do not alter its trace
                    # or the corrected plaquette deficits.
                    gauges = {(i, j): haar(rng) for i in range(n2) for j in range(n3)}
                    gauged = {}
                    for ((i, j), mu), q in sample.items():
                        y = ((i + 1) % n2, j) if mu == 2 else (i, (j + 1) % n3)
                        gauged[((i, j), mu)] = qprod(gauges[(i, j)], q, qinv(gauges[y]))
                    gauge_comm, gauge_deficits, _ = plane_metrics(gauged, n2, n3, m)
                    assert abs(comm[0] - gauge_comm[0]) < 3e-12
                    assert max(abs(a - b) for a, b in zip(deficits, gauge_deficits)) < 3e-12
                    cases += 1
    return {"exact_flat_twist_eater_planes": 8, "perturbed_and_gauge_controls": cases,
            "maximum_observed_stokes_ratio": max_stokes_ratio}


if __name__ == "__main__":
    data = {"geometry": run_geometry(), "coherent_filling": run_coherent_filling(),
            "holonomy": run_holonomy()}
    print(json.dumps(data, indent=2))
    print("PASS: exact F2 geometry/ranks; explicit coherent SU2 collar and holonomy diagnostics")
