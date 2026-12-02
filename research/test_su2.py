import unittest
from fractions import Fraction
from itertools import combinations, product

import numpy as np

from scipy.optimize import brentq

from certify import difference, enclosure, full_plaquette_enclosure, outward_decimals
from su2_blocks import bad_cell_log_bound, collinear_crosscheck, loop_radial, mean_length, plaquette, sphere_rule


class BlockTests(unittest.TestCase):
    def test_haar_rule(self):
        nodes, weights = sphere_rule(48)
        np.testing.assert_allclose([weights.sum(), weights @ nodes**2, weights @ nodes**4],
                                   [1, 1/4, 1/8], atol=1e-14)

    def test_free_end_and_zero_coupling(self):
        for beta in (0, .3, 2.6, 40, 128):
            self.assertAlmostEqual(plaquette(beta, 3, 4, 0), mean_length(beta), places=12)
            self.assertAlmostEqual(plaquette(beta, 0, 0, 5), mean_length(beta), places=12)
        self.assertAlmostEqual(plaquette(0, -3, 2, 4), 0, places=12)

    def test_exchange_of_links_and_quadrature_refinement(self):
        for beta, ap, at, b in ((.8, -2, 1, 3), (2.6, 2, 2, 1), (8, -3, .2, 5),
                                (32, -2, 1, 4.3), (128, 1, 2, 3)):
            a = np.hypot(ap, at)
            original = plaquette(beta, ap, at, b, 128)
            self.assertAlmostEqual(original, plaquette(beta, b*ap/a, b*at/a, a, 192), places=11)
            self.assertAlmostEqual(original, plaquette(beta, ap, at, b, 256), places=11)

    def test_independent_integration(self):
        for beta in (.2, 2.6, 8, 32, 128):
            for a in (-2, 0, 3, 5):
                self.assertAlmostEqual(plaquette(beta, a, 0, 5),
                                       collinear_crosscheck(beta, a, 5, 192), places=11)

    def test_rational_certificates(self):
        cases = {a: enclosure(Fraction(13, 5), a, 5) for a in (-2, 0, 3, 5)}
        expected = {a: outward_decimals(v) for a, v in cases.items()}
        for a, (lo, hi) in expected.items():
            self.assertLess(float(lo), plaquette(2.6, a, 0, 5))
            self.assertLess(plaquette(2.6, a, 0, 5), float(hi))
        self.assertEqual(outward_decimals(difference(cases[0], cases[-2])),
                         ("0.8736738900", "0.8736738901"))
        self.assertEqual(outward_decimals(difference(cases[5], cases[3])),
                         ("0.0337738111", "0.0337738112"))
        self.assertEqual(enclosure(0, 3, 5, degree=4), (0, 0))

    def test_boundary_witness(self):
        u, v, w = np.eye(4)[:3]
        background = [v, -v, -u/2 + np.sqrt(3)*w/2, -u/2 - np.sqrt(3)*w/2]
        np.testing.assert_allclose(np.linalg.norm(background, axis=1), 1)
        np.testing.assert_allclose(np.sum(background, axis=0) + u, 0)
        np.testing.assert_allclose(np.sum(background, axis=0) - u, -2*u)
        # Three transverse coordinates of the positions of parallel links.
        axes = np.eye(3, dtype=int)
        outside = lambda x: {tuple(x + sign*d) for sign in (-1, 1) for d in axes}
        left = outside(0*axes[0]) - {tuple(axes[0])}
        right = outside(axes[0]) - {tuple(0*axes[0])}
        self.assertEqual((len(left), len(right), len(left & right)), (5, 5, 0))

    def test_full_loop_certificates_and_large_beta(self):
        beta = Fraction(13, 5)
        cases = {a: full_plaquette_enclosure(beta, (a, 5, 5, 5)) for a in (0, -2, 5, 3)}
        self.assertEqual(outward_decimals(difference(cases[0], cases[-2])),
                         ("0.5946283258", "0.5946283259"))
        for a, interval in cases.items():
            lo, hi = map(float, outward_decimals(interval))
            estimate = loop_radial(float(beta), (a, 5, 5, 5))
            self.assertLess(lo, estimate)
            self.assertLess(estimate, hi)
            self.assertAlmostEqual(estimate, loop_radial(float(beta), (5, a, 5, 5)), places=12)
        theta = brentq(lambda s: np.arcsin(np.sin(s)/2) + 3*np.arcsin(np.sin(s)/5) - s,
                       .1, 1.5)
        self.assertAlmostEqual(1 + np.cos(theta), 1.7011111705, places=9)
        actual = loop_radial(128, (-2, 5, 5, 5))
        self.assertAlmostEqual(actual, loop_radial(128, (-2, 5, 5, 5), 256), places=10)
        self.assertLess(abs(actual + np.cos(theta)), .06)

    def test_full_loop_against_the_4d_wilson_action(self):
        steps = np.eye(4, dtype=int)
        origin = np.zeros(4, dtype=int)
        unit, v, w = np.eye(4)[:3]
        inverse = np.array([1, -1, -1, -1])
        rng = np.random.default_rng(2811)
        dynamic = [(origin, 0), (steps[0], 1), (steps[1], 0), (origin, 1)]
        plaquettes = set()
        for start, direction in dynamic:
            for other in range(4):
                if other != direction:
                    axes = tuple(sorted((other, direction)))
                    for base in (start, start - steps[other]):
                        plaquettes.add((tuple(base), axes))
        self.assertEqual(len(plaquettes), 21)

        def multiply(q, r):
            return np.r_[q[0]*r[0] - q[1:] @ r[1:],
                         q[0]*r[1:] + r[0]*q[1:] + np.cross(q[1:], r[1:])]

        for sign in (-1, 1):
            links = {(tuple(-steps[1]), 0): sign * unit}
            for point, value in zip((steps[2], -steps[2], steps[3], -steps[3]),
                                    (v, -v, -unit/2 + np.sqrt(3)*w/2, -unit/2 - np.sqrt(3)*w/2)):
                links[(tuple(point), 0)] = value
            g = rng.normal(size=(4, 4))
            g /= np.linalg.norm(g, axis=1)[:, None]
            for i, (point, axis) in enumerate(dynamic):
                links[(tuple(point), axis)] = g[i] if i < 2 else g[i]*inverse
            def edge(point, axis):
                return links.get((tuple(point), axis), unit)

            action = 0.
            for base, (i, j) in plaquettes:
                z = np.array(base)
                first = multiply(edge(z, i), edge(z + steps[i], j))
                last = multiply(edge(z + steps[j], i)*inverse, edge(z, j)*inverse)
                action += multiply(first, last)[0]
            central = multiply(multiply(g[0], g[1]), multiply(g[2], g[3]))[0]
            expected = central + (sign-1)*g[0, 0] + 5*g[1:, 0].sum()
            self.assertAlmostEqual(action, expected, places=12)

    def test_chessboard_multiplicity_and_bound(self):
        size = 4
        counts = {}
        for cell in product(range(size), repeat=4):
            for axes in combinations(range(4), 2):
                other = sorted(set(range(4)) - set(axes))
                for offsets in product((0, 1), repeat=2):
                    start = list(cell)
                    for d, offset in zip(other, offsets):
                        start[d] = (start[d] + offset) % size
                    key = tuple(start), axes
                    counts[key] = counts.get(key, 0) + 1
        self.assertEqual(len(counts), 6*size**4)
        self.assertEqual(set(counts.values()), {4})
        self.assertEqual(bad_cell_log_bound(2.6, 1), 0)
        self.assertLess(4*np.exp(bad_cell_log_bound(512, 1)), 1)


if __name__ == "__main__":
    unittest.main()
