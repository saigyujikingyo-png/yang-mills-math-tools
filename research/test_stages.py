"""Independent checks of the full slabs, time-column estimates and scalar expansion."""

import csv
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, log
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import eigh, expm
from scipy.special import ive

from columns.certificate import comparison, endpoint_ratio, report
from columns.hamiltonian import magnetic_curvatures, temporal_witness
from scalar.electric import adjacent_cumulant, bulk_log_curvature, finite_window, fourth, ratios, slope_enclosure
from scalar.spin_tail import block_cutoff, single_square, spin_tail, trace_power
from scalar.two_faces import (enclosure, forms, fundamental_boundary, inertia_below,
                              open_line_bounds, single_enclosure, transitions)
from slabs.estimates import center_oscillations, classical_center, incident_types, strong_bound
from slabs.sample import summarize


ROOT = Path(__file__).resolve().parent


def face_edges(x, i, j, length):
    def shift(axis):
        y = list(x)
        y[axis] = (y[axis] + 1) % length
        return tuple(y)
    return {(x, i), (shift(i), j), (shift(j), i), (x, j)}


def character_cumulant(beta, times):
    times = sorted(times)
    # Four multiplications by chi_1/2 starting in spin zero never reach n>4.
    multiplication = (np.eye(5, k=1) + np.eye(5, k=-1)) / 2
    r = ive(np.arange(1, 6), beta) / ive(1, beta)
    state = multiplication[:, 0]
    for left, right in zip(times, times[1:]):
        state = multiplication @ (r**(4 * (right - left)) * state)
    pair_products = 0.0
    for mate in (1, 2, 3):
        other = [j for j in (1, 2, 3) if j != mate]
        exponent = times[mate] - times[0] + times[other[1]] - times[other[0]]
        pair_products += r[1]**(4 * exponent) / 16
    return state[0] - pair_products


def quaternion_tensor_cumulant(beta, first, second):
    # Left multiplication by each of the four unit quaternion basis elements.
    matrices = np.array([
        np.eye(4),
        [[0,-1,0,0], [1,0,0,0], [0,0,0,-1], [0,0,1,0]],
        [[0,0,-1,0], [0,0,0,1], [1,0,0,0], [0,-1,0,0]],
        [[0,0,0,-1], [0,0,-1,0], [0,1,0,0], [1,0,0,0]],
    ])
    # Quadrature for the single-increment second moments on Haar S^3,
    # independent of the code's expression in terms of the adjoint Bessel ratio.
    quadrature_t, w = np.polynomial.legendre.leggauss(80)
    theta = np.pi * (quadrature_t + 1) / 2
    q0 = np.cos(theta)
    weight = w * np.sin(theta)**2 * np.exp(beta * (q0 - 1))
    weight /= weight.sum()
    A = weight @ q0
    q0sq = weight @ (q0**2)
    moments = [q0sq, *((1 - q0sq) / 3 for _ in range(3))]
    paired = sum(w * np.kron(m, m) for w, m in zip(moments, matrices))
    intervals = [set(range(min(pair), max(pair))) for pair in (first, second)]
    v = np.eye(16)[0]
    for t in sorted(intervals[0] | intervals[1]):
        if t in intervals[0] and t in intervals[1]:
            v = paired @ v
        else:
            v = A * v
    total = sum(map(len, intervals))
    return (v[0] - A**total) * A**(3 * total) / 16


class SlabChecks(unittest.TestCase):
    def test_probe_and_walk_bound(self):
        self.assertEqual(sum(center_oscillations(10).values()), 8)
        for mu in range(4):
            self.assertEqual(sum(incident_types(3, mu).values()), 18)
        bounds = [min(strong_bound(4, t, Q(1, 32))) for t in (6, 10, 18)]
        self.assertTrue(0 < bounds[2] < bounds[1] < bounds[0] < Q(573, 10**6))
        self.assertAlmostEqual(classical_center(4, 1000, 2) * 1000**2, 1 / 48, places=8)

    def test_archived_chains_reproduce_all_intervals(self):
        for directory in (ROOT / "slabs", ROOT / "slabs" / "replication"):
            with (directory / "chains.csv").open() as handle:
                repeated = summarize(list(csv.DictReader(handle)))
            with (directory / "responses.csv").open() as handle:
                recorded = list(csv.DictReader(handle))
            self.assertEqual(len(recorded), len(repeated))
            for row, new in zip(recorded, repeated):
                self.assertEqual(row["field"], new["field"])
                for key in ("ci95_lo", "ci95_hi", "difference", "se", "split_rhat_base"):
                    self.assertAlmostEqual(float(row[key]), new[key], places=13)


class ColumnChecks(unittest.TestCase):
    def test_character_endpoint_ratio(self):
        for t, b in ((1, 2), (2.6, 4), (12, 20)):
            n = np.arange(60)
            weights = (n + 1)**2 * (ive(n + 1, t) / ive(1, t))**b
            exact_float = weights.sum() / (weights * (-1.0)**n).sum()
            bound = float(endpoint_ratio(Q(str(t)), b))
            self.assertGreaterEqual(bound + 2e-13, exact_float)
            self.assertAlmostEqual(bound, exact_float, places=10)
            for angle in np.linspace(0.01, np.pi - 0.01, 33):
                value = np.sum(weights * np.sin((n + 1) * angle) / ((n + 1) * np.sin(angle)))
                self.assertLessEqual(value, weights.sum() + 2e-13)
                self.assertGreaterEqual(value, (weights * (-1.0)**n).sum() - 2e-13)

    def test_witnesses_and_failure_at_isotropic_parameters(self):
        all_rows = list(report())
        self.assertEqual(len(all_rows), 9)
        self.assertTrue(all(0 < r[-1] < 1 for r in all_rows))
        _, alpha = comparison(Q("2.6"), Q("2.6"), 4, Q(1,32))
        self.assertTrue(alpha is None or alpha >= 1)


class ElectricChecks(unittest.TestCase):
    def test_lattice_parity_and_neighbours(self):
        length = 4
        origin = (0, 0, 0)
        seed = face_edges(origin, 0, 1, length)
        adjacent_orientations = []
        for x in product(range(length), repeat=3):
            for i, j in combinations(range(3), 2):
                face = face_edges(x, i, j, length)
                exponent = sum(sum(v[:k]) for v, k in face)
                self.assertEqual(exponent % 2, 1)
                if face != seed:
                    self.assertLessEqual(len(face & seed), 1)
                    if face & seed:
                        adjacent_orientations.append((i, j))
        self.assertEqual(len(adjacent_orientations), 12)
        for plane in combinations(range(3), 2):
            self.assertEqual(adjacent_orientations.count(plane), 4)

    def test_same_face_from_character_multiplication(self):
        for beta in (1, 2.6, 12):
            A, B = ratios(beta)
            for s, t in product((-2, 0, 1, 2, 4, 5), repeat=2):
                value, _ = fourth(A, B, 3, s, t)
                self.assertAlmostEqual(value, character_cumulant(beta, (0, 3, s, t)), places=13)

    def test_neighbour_from_quaternion_tensor(self):
        cases = [((0, 4), (1, 3)), ((2, 6), (0, 3)), ((3, 0), (3, 0)),
                 ((-2, 0), (0, 4)), ((-3, 0), (2, -1)), ((2, 2), (-1, 3))]
        for beta in (1, 2.6, 12):
            A, B = ratios(beta)
            for first, second in cases:
                self.assertAlmostEqual(adjacent_cumulant(A, B, first, second),
                                       quaternion_tensor_cumulant(beta, first, second), places=13)

    def test_ordered_insertions_against_closed_sum(self):
        for beta, padding in ((1, 10), (2.6, 18), (12, 68)):
            for d in (0, 1, 5):
                for projected in (False, True):
                    observed = finite_window(beta, d, -padding, d + padding, projected=projected)
                    expected = bulk_log_curvature(beta, d, projected=projected)
                    self.assertAlmostEqual(observed, expected, places=10)

    def test_long_time_slope_and_rational_signs(self):
        for beta in (1, 2.6, 12):
            for projected in (False, True):
                lo, hi = slope_enclosure(Q(str(beta)), projected=projected)
                self.assertLess(hi - lo, Q(1, 10**22))
                self.assertEqual(lo > 0, beta > 1)
                increment = (bulk_log_curvature(beta, 201, projected=projected)
                             - bulk_log_curvature(beta, 200, projected=projected))
                self.assertAlmostEqual(increment, float((lo + hi) / 2), places=10)


class HamiltonianChecks(unittest.TestCase):
    def test_time_scaling_with_fixed_spatial_lattice(self):
        bound = 3 / (4 * log(32))
        step = Q(1, 128)
        _, rate, ok = temporal_witness(step, 1, Q(1, 1000))
        self.assertTrue(ok)
        self.assertLess(float(rate), bound)
        self.assertLess(bound - float(rate), 0.002)
        self.assertFalse(temporal_witness(step, 1, Q(1, 2))[2])
        A, _ = ratios(1 / float(step))
        self.assertAlmostEqual(A**(4 * 128), exp(-6), delta=0.00008)

    def test_perturbation_in_electric_basis(self):
        diagonal, hopping, scalar = magnetic_curvatures()
        self.assertEqual((diagonal, hopping, scalar), (-Q(11, 840), -Q(1, 168), -Q(71, 840)))
        # Independent large-beta limit of the geometric time sums.
        beta = 10000
        A, B = ratios(beta)
        h, x, y, a = (B / A)**4, A**2, A**2 * B, A**4
        geom = lambda z: z / (1 - z)
        common = -0.25 + 0.5 * geom(h)
        local = common + 1.5 * geom(x) + 4.5 * geom(y) - 7 * geom(a)
        cubic = common + 3 * geom(x) + 9 * geom(y) - 13 * geom(a)
        self.assertAlmostEqual(-local / (2 * beta), float(diagonal), delta=2e-5)
        self.assertAlmostEqual(-cubic / (2 * beta), float(scalar), delta=2e-5)


class SpinCutoffChecks(unittest.TestCase):
    def test_fusion_against_haar_quadrature(self):
        points, weights = np.polynomial.legendre.leggauss(100)
        theta = np.pi * (points + 1) / 2
        for k in (2, 4, 7):
            coeff = trace_power(k)
            for n in range(k + 2):
                # sin^2 theta cancels the character denominator and normalizes Haar.
                observed = np.sum(weights * np.sin(theta) * np.sin((n + 1) * theta) * np.cos(theta)**k)
                self.assertAlmostEqual(observed, float(coeff.get(n, 0)), places=13)
        coeff = trace_power(4)
        self.assertEqual(coeff[4]**2 / sum(v**2 for v in coeff.values()), Q(1, 14))

    def test_entire_spectral_window_on_square(self):
        for coupling, energy in ((1, 8), (4, 6), (12, 18)):
            values, states = single_square(coupling, 52, energy)
            values2, _ = single_square(coupling, 64, energy)
            np.testing.assert_allclose(values[:4], values2[:4], atol=1e-11, rtol=0)
            for n in (3, 5, 7, 9, 11):
                spectral_norm = np.linalg.norm(states[n:, :], 2)
                upper = spin_tail(coupling, energy, n, faces=1)
                self.assertLessEqual(spectral_norm, float(upper) + 3e-14)
        self.assertGreater(single_square(12, 52, 18)[1].shape[1], 1)

    def test_block_cutoff_is_minimal_for_the_bound(self):
        for coupling in (Q(1, 10), 1, 4, 16, 64):
            n = block_cutoff(coupling, 2, 192, Q(1, 10000))
            self.assertLessEqual(192 * spin_tail(coupling, 2, n)**2, Q(1, 10**8))
            self.assertGreater(192 * spin_tail(coupling, 2, n - 1)**2, Q(1, 10**8))


class TwoFaceChecks(unittest.TestCase):
    def test_recoupling_as_group_functions(self):
        # Construct trivalent invariants independently as the spin-zero eigenvector
        # of total angular momentum. Compare recoupling at noncommuting group elements.
        axes = np.array([[1.,2.,-1.], [2.,-1.,3.], [1.,3.,2.]])
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        angles = (.75, 1.2, -.9)
        @lru_cache(None)
        def generators(n):
            m = np.arange(n + 1) - n / 2
            raising = np.diag(np.sqrt((n / 2-m[:-1]) * (n / 2+m[:-1]+1)), k=-1)
            return ((raising + raising.T) / 2, (raising - raising.T) / (2j), np.diag(m))
        def tensor(ops):
            return np.kron(np.kron(ops[0], ops[1]), ops[2])
        @lru_cache(None)
        def rotation(n, arm):
            J = generators(n)
            return expm(-1j * angles[arm] * sum(axes[arm][i] * J[i] for i in range(3)))
        @lru_cache(None)
        def value(state):
            identity = [np.eye(n + 1) for n in state]
            casimir = 0
            for axis in range(3):
                terms = []
                for i, n in enumerate(state):
                    ops = identity.copy()
                    ops[i] = generators(n)[axis]
                    terms.append(tensor(ops))
                total = sum(terms)
                casimir = casimir + total @ total
            vals, vec = eigh(casimir, subset_by_index=(0,0))
            self.assertAlmostEqual(vals[0], 0, places=11)
            v = vec[:,0]
            return np.vdot(v, tensor([rotation(n,i) for i,n in enumerate(state)]) @ v)
        for state in ((0,0,0), (1,0,1), (1,1,0), (2,1,3), (2,2,2)):
            for arm in (0,1):
                magnetic = np.trace(rotation(1,arm) @ rotation(1,2).conj().T) / 2
                updated = list(transitions(state, arm))
                self.assertEqual(sum(w for _,w in updated), 1)
                rhs = sum(float(w)*value(dest) for dest,w in updated)
                self.assertLess(abs(magnetic * value(state) - rhs), 8e-13)

    def test_small_cutoff_and_integer_inertia(self):
        energy, gram = forms(2, Q(1), even=False)
        matrix = np.array(energy, dtype=float) / np.sqrt(np.outer(gram, gram).astype(float))
        np.testing.assert_allclose(np.diag(matrix), [0,6,6,9])
        self.assertAlmostEqual(matrix[0,1], -0.5)
        self.assertAlmostEqual(matrix[1,3], -0.25)
        eigenvalues = np.linalg.eigvalsh(matrix)
        for z in map(Q, ("-0.2", "0.1", "5.9", "6.01", "8", "10")):
            self.assertEqual(inertia_below(energy,gram,z), np.sum(eigenvalues < float(z)))

    def test_gap_before_and_after_gluing(self):
        size, levels, joined = enclosure()
        _, _, disjoint = single_enclosure()
        self.assertEqual(size, 90)
        self.assertTrue(all(lo < hi and u < Q(1,1000) for lo,hi,u in levels))
        self.assertLess(Q("6.04614"), joined[0])
        self.assertLess(joined[1], Q("6.04636"))
        self.assertLess(joined[1], disjoint[0])

    def test_charged_boundary_temple_window(self):
        self.assertEqual(fundamental_boundary(0), (Q(3,2), Q(3,2)))
        self.assertEqual(fundamental_boundary(1), (Q(1), Q(3,2)))
        with self.assertRaises(ValueError):
            fundamental_boundary(Q(3,2))
        # Haar-character check of the variance in the open-string trial state.
        # At fixed common edge the two staples are independent Haar matrices.
        theta, w = np.polynomial.legendre.leggauss(40)
        theta = np.pi * (1 + theta) / 2
        w *= np.sin(theta)**2
        traces = np.cos(theta)
        self.assertAlmostEqual(np.sum(np.outer(w,w)*(traces[:,None]+traces[None,:])**2), 0.5)

    def test_open_link_isometry_and_energy(self):
        pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
        U = expm(0.36j*pauli[0]) @ expm(-0.71j*pauli[1])
        gradients = 1j * pauli @ U
        self.assertAlmostEqual(np.vdot(U,U).real/2, 1.)
        self.assertLess(max(abs(np.vdot(U,g)) for g in gradients), 1e-14)
        self.assertAlmostEqual(sum(np.vdot(g,g).real for g in gradients)/2, 3.)
        cost, overlap = open_line_bounds((Q("-0.083006"), Q("-0.082970")), 1)
        self.assertEqual(cost, (Q("1.082970"), Q("1.5")))
        self.assertEqual(overlap, Q("0.721980"))


if __name__ == "__main__":
    unittest.main()
