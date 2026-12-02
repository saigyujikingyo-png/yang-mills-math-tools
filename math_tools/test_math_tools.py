import json
import subprocess
import sys
import unittest
from fractions import Fraction as F
from itertools import combinations, product
from math import acos, comb, cos, exp, factorial, log, pi, prod, sin
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import library
import release
import tool

CLI = [sys.executable, "-B", str(library.HERE / "tool.py")]


def call(*args, source=None):
    return subprocess.run(CLI + list(args), input=source, text=True, capture_output=True)


class CertificateTests(unittest.TestCase):
    def test_importing_a_workspace_module_checks_its_current_source(self):
        with TemporaryDirectory() as temp:
            module = Path(temp) / "LocalWitness.lean"
            module.write_text("import YMTools\nnamespace LocalWitness\ndef cap : Rat := 3/5\nend LocalWitness\n")
            proof = "import YMTools\nimport LocalWitness\nexample : LocalWitness.cap = 3/5 := by decide +kernel\n"
            good = call("explore", "--with-module", str(module), "-", source=proof)
            self.assertEqual(good.returncode, 0, good.stdout + good.stderr)
            module.write_text(module.read_text().replace("3/5", "2/5"))
            bad = call("explore", "--with-module", str(module), "-", source=proof)
            self.assertNotEqual(bad.returncode, 0)
            self.assertFalse(module.with_suffix(".olean").exists())

    def test_kernel_accepts_all_budget_modes_and_clipped_endpoint(self):
        for args, expected in [
            (["--blocks", "10", "--per-block", "1/2240", "--k", "3"], "2/343"),
            (["--delta", "1/10", "--cut-error", "1/100", "--k", "4"], "81/117128"),
            (["--delta", "2/5", "--k", "1"], "1"),
            (["--delta", "0", "--k", "1"], "0"),
        ]:
            with self.subTest(args=args):
                number = call("bound", *args)
                self.assertEqual(number.returncode, 0, number.stderr)
                self.assertEqual(json.loads(number.stdout)["long_deficit_bound"], expected)
                emitted = call("bound", *args, "--emit-lean")
                self.assertEqual(emitted.returncode, 0, emitted.stderr)
                checked = call("explore", "-", source=emitted.stdout)
                self.assertEqual(checked.returncode, 0, checked.stdout + checked.stderr)

    def test_threshold_and_incompatible_measure(self):
        result = call("bound", "--delta", "1/2", "--k", "2")
        self.assertFalse(json.loads(result.stdout)["contraction"])
        result = call("bound", "--blocks", "1", "--per-block", "1/100",
                      "--cut-error", "1/100", "--k", "2")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("原正路径律", result.stderr)


class ExchangeParityTests(unittest.TestCase):
    def test_one_time_neighbor_has_volume_independent_variance_loss(self):
        radius = F(1, 30000)
        for beta, gap in [(F("2.299188"), F("0.0235390642")), (F("2.510363"), F("0.0217469430"))]:
            original = tool.wilson_face_moments(beta, [5*beta]*4, 1)
            switched = tool.wilson_face_moments(beta, [5*beta, 3*beta, 5*beta, 5*beta], 1)
            self.assertGreaterEqual(F(original["mean"][0]) - F(switched["mean"][1]), gap)
            self.assertGreater(gap-120*beta*radius, F(1, 100))
            self.assertLess(12*beta, 31)
        self.assertLess(3**31, 10**15)
        self.assertGreater(radius**3/16, F(1, 10**15))
        self.assertGreater(F(1, 2)*F(1, 100)**2 * F(1, 10**30)**61, F(1, 10**1835))

    def test_four_link_conditional_moments_against_angular_quadrature(self):
        self.assertEqual(tool.wilson_face_moments(0, [0]*4, 0), {"mean": ["0", "0"], "second_moment": ["1/4", "1/4"]})
        beta, strengths, alignment = 2, [2, 4, 5, 6], F(-2, 3)
        grid = [pi*(i+.5)/128 for i in range(128)]
        chars = [[sin((n+1)*t)/sin(t) for t in grid] for n in range(25)]
        moments = []
        for n, values in enumerate(chars):
            moment = sin((n+1)*acos(alignment))/sin(acos(alignment))
            for h in strengths:
                density = [sin(t)**2*exp(h*cos(t)) for t in grid]
                moment *= sum(w*c for w, c in zip(density, values))/((n+1)*sum(density))
            moments.append(moment)
        weights = [sin(t)**2*exp(beta*cos(t))*sum(m*ch[i] for m, ch in zip(moments, chars))
                   for i, t in enumerate(grid)]
        result = call("wilson-face-moments", "--beta", "2", "--strengths", "2", "4", "5", "6",
                      "--alignment=-2/3")
        self.assertEqual(result.returncode, 0, result.stderr)
        bounds = json.loads(result.stdout)
        for power, key in enumerate(("mean", "second_moment"), 1):
            value = sum(w*cos(t)**power for w, t in zip(weights, grid))/sum(weights)
            lo, hi = map(F, bounds[key])
            self.assertLessEqual(float(lo), value)
            self.assertLessEqual(value, float(hi))
            self.assertLessEqual(hi-lo, F(2, 10**10))
        with self.assertRaises(ValueError):
            tool.wilson_face_moments(2, [11, 2, 3, 4], 0)

    def test_walsh_reconstructs_every_four_link_table(self):
        weights = list(map(F, ("2/7", "-3", "11/5", "4", "19/11", "-7/2", "1", "0")))
        terms = tool.plaquette_exchange_terms(weights)
        self.assertEqual(len(terms), 8)
        for state in range(16):
            predicted = sum((-v if (state & mask).bit_count() % 2 else v) for mask, v in terms.items())
            self.assertEqual(predicted, weights[min(state, state ^ 15)])
        pure = call("exchange-plaquette", "1", "-1", "-1", "1", "-1", "1", "1", "-1")
        self.assertEqual(pure.returncode, 0, pure.stderr)
        self.assertEqual({k: v for k, v in json.loads(pure.stdout).items() if v != "0"}, {"15": "1"})

    def test_projection_and_flip_against_affine_enumeration(self):
        for selection in range(16):
            masks = [3, 5, 6, 15]
            for state in range(16):
                rows = [(-r if (r & state).bit_count() % 2 else r)
                        for j, r in enumerate(masks) if selection & (1 << j)]
                compatible = [x for x in range(16) if all(
                    (x & abs(r)).bit_count() % 2 == (r < 0) for r in rows)]
                basis = tool.exchange_basis(rows)
                for source in range(16):
                    mean, flip = tool.exchange_character(basis, source, witness=True)
                    self.assertEqual(mean * len(compatible), sum(
                        (-1)**((x & source).bit_count() % 2) for x in compatible))
                    if mean == 0:
                        self.assertEqual((source & flip).bit_count() % 2, 1)
                        self.assertTrue(all((abs(r) & flip).bit_count() % 2 == 0 for r in rows))
                    else:
                        self.assertIsNone(flip)
        with self.assertRaises(ValueError):
            tool.exchange_basis([3, 5, -6])
        invalid = call("exchange-parity", "--source", "3", "--rows", "15", "-15")
        self.assertNotEqual(invalid.returncode, 0)
        trial = call("exchange-parity", "--source", "3", "--rows", "15")
        self.assertEqual(trial.returncode, 0, trial.stderr)
        self.assertEqual(json.loads(trial.stdout)["conditional_sign_mean"], 0)

    @staticmethod
    def cube_moments():
        # Six faces of the cube after fixing four vertical and three lower edges on a tree.
        faces = [15, 16, 1, 2, 4, 24]
        def flux(state, face):
            return (-1)**((state & face).bit_count() % 2)
        weights = [2**sum(flux(x, face) > 0 for face in faces) for x in range(32)]
        norm = sum(weights)**2 * 4**len(faces)
        total = 0
        means = [0, 0, 0]
        squares = [0, 0, 0]
        for x, y in product(range(32), repeat=2):
            diff = x ^ y
            raw = (flux(x, 1) - flux(y, 1)) * (flux(x, 4) - flux(y, 4)) // 2
            eligible = [diff & face for face in faces
                        if diff & face and flux(x, face) == flux(y, face) == 1]
            for event in range(1 << len(eligible)):
                rows = [r for j, r in enumerate(eligible) if event & (1 << j)]
                weight = weights[x] * weights[y] * 3**event.bit_count() * 4**(len(faces)-len(eligible))
                total += weight
                if raw == 0:
                    continue
                # Orient the unordered pairs by their value in the actual first copy.
                # The sampled label vector becomes zero and all open rows have even parity.
                reachable = 1
                while True:
                    before = reachable
                    for r in rows:
                        if r & reachable:
                            reachable |= r
                    if reachable == before:
                        break
                fixed, _ = tool.exchange_character(tool.exchange_basis(rows), 1 ^ 4)
                for j, score in enumerate((raw, raw * bool(reachable & 4), raw * fixed)):
                    means[j] += weight * score
                    squares[j] += weight * score**2
        assert total == norm
        return tuple(F(x, norm) for x in means), tuple(F(x, norm) for x in squares)

    def test_closed_cube_correlator_and_noise(self):
        # Six independent flux weights conditioned on the product of all faces being one.
        t = F(1, 3)
        cov = t**4 * (1-t**2)**2 / (1+t**6)**2
        means, squares = self.cube_moments()
        self.assertEqual(means, (cov, cov, cov))
        self.assertEqual(squares, (F(104992, 133225), F(96, 365), F(3936, 26645)))
        self.assertGreater(squares[0], squares[1])
        self.assertGreater(squares[1], squares[2])


class OrbitMergeTests(unittest.TestCase):
    def test_common_macro_block_budget_on_three_boxes(self):
        # Rounded exterior endpoints of the six-input working event. The first
        # two purities are recovered from the calibration's alpha / xi relation.
        rows = [(3, F("0.008225759")/F("0.103422637"), 4*F("0.103422637"), 4),
                (3, F("0.010977014")/F("0.104269924"), 4*F("0.104269924"), 4),
                (6, F("0.665889616"), 2*(1-F("0.942176046"))/F("0.665889616"), 2)]
        norm = F(656, 1000)
        for order, purity, gamma, numerator in rows:
            self.assertLessEqual(gamma**numerator, (2*norm-1)**3)
            self.assertLessEqual(order / purity, 38)
        self.assertLessEqual(38*norm**20, F("0.008277"))

    def test_matched_third_block_with_integer_power_witnesses(self):
        # Each radical is bounded directly by raising both sides to integer powers.
        # The first two inputs are the archived short-circle event, independent of
        # the direct three-block bridge event. Values in these rows are exact decimals.
        rows = [
            ("0.08047508836654603", "0.901290885261", "0.112815201450", "0.017559876063",
             "0.002733224277", "2.197762673183", "0.974729063507", "0.74769565", "0.74933567"),
            ("0.10815921120497521", "0.868275820873", "0.116857073016", "0.018620889136",
             "0.002967193199", "2.003803600876", "0.974580294330", "0.74768462", "0.74931040"),
        ]
        for row in rows:
            purity, shift, e1, e2, e3, thermal, orbit, claimed, stronger_claim = map(F, row)
            alpha = (1-shift)/12
            self.assertLessEqual(4*alpha, F(10, 13)*purity)
            self.assertLess(alpha, F(1, 16))
            self.assertGreater(purity, 8*alpha**2)
            cap16 = alpha**16*(1-8*alpha)**10/(purity-8*alpha**2)**13
            for end, en in [(3, e1), (5, e2), (7, e3)]:
                self.assertGreaterEqual(en**48, F(27, 8)**24 * cap16**end)
            self.assertGreaterEqual(thermal**16 * purity**5, 1)
            self.assertGreaterEqual((9*orbit**2-8)**3, (4*alpha/purity)**2)
            predecessor = (thermal+e1+2*e2)/4
            cross = F(5, 6)*e3**2 + F(25, 144)*e3*predecessor
            self.assertGreaterEqual(F(3, 4)-4*(2*cross+(e3*orbit)**2), claimed)
            # The main study then expands the previous positive update and
            # bounds the cubic remainder on the true middle segment.
            improved = F(7, 5)*e3**2 + e3*((thermal+e1)/100 + F(49, 400)*e2)
            self.assertGreaterEqual(F(3, 4)-4*(2*improved+(e3*orbit)**2), stronger_claim)

    def test_concentrated_pairs_attain_the_cyclic_envelope(self):
        for weights in [(1, 1, 0), (5, 2, 1), (1, 0, 0, 0), (3, 2, 1, 5, 4)]:
            n = len(weights)
            p = [F(w, sum(weights)) for w in weights]
            worst = F(0)
            for shift in range(1, n):
                # Equal opposite signs on two inputs at this relative displacement.
                a = [p[(i+shift) % n] for i in range(n)]
                energy = sum((x-y)**2/(2*(x+y)) for x, y in zip(p, a) if x+y)
                worst = max(worst, (1+energy)/2)
            self.assertEqual(F(tool.orbit_merge(weights)["one_arm_retention_upper"]), worst)
        result = call("orbit-merge", "1", "1", "0")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["one_arm_retention_upper"], "3/4")
        for bad in [[], [1], [0, 0], [-1, 2]]:
            with self.assertRaises(ValueError):
                tool.orbit_merge(bad)

    def test_three_label_bound_and_mixed_orbit_iteration(self):
        for weights in product(range(4), repeat=3):
            if not sum(weights):
                continue
            p = [F(w, sum(weights)) for w in weights]
            kappa = 2*F(tool.orbit_merge(weights)["one_arm_retention_upper"]) - 1
            fourier_modulus_sq = 1 - 3*sum(x*y for x, y in combinations(p, 2))
            self.assertLessEqual(kappa**2, fourier_modulus_sq)

        # Each row is one unnormalized block between two base orbits. The
        # off-diagonal pair has its shifts reversed to make the full kernel symmetric.
        blocks = [[(6, 1, 1), (1, 2, 3)], [(1, 3, 2), (4, 3, 3)]]
        f = [[F(7), F(4), F(5)], [F(6), F(4), F(2)]]
        d = [[F(5), F(-3), F(-2)], [F(-2), F(1), F(1)]]
        upper = [sum(row)/3 for row in f]
        def propagate(rows):
            return [[sum(F(blocks[x][y][(j-i) % 3], 16)*rows[y][j]
                         for y in range(2) for j in range(3)) for i in range(3)] for x in range(2)]
        for _ in range(3):
            c, d = propagate(f), propagate(d)
            f = [[(a+b*b/a)/2 for a, b in zip(aa, bb)] for aa, bb in zip(c, d)]
            upper = [sum(F(sum(w), 16)*F(tool.orbit_merge(w)["one_arm_retention_upper"])*u
                         for w, u in zip(row, upper)) for row in blocks]
            for row, bound in zip(f, upper):
                self.assertLessEqual(sum(row)/3, bound)
                self.assertLessEqual(sum(x*x for x in row)/3, 3*bound**2)


class WeightedLocalBlockTests(unittest.TestCase):
    def test_wilson_distance_and_acceptance_inputs(self):
        q = F(279, 400)
        for suffix, acceptance in [((), F(1)), (("--next-acceptance-lower", "1/2"), F(1, 2))]:
            result = call("local-block-contraction", "--beta", "31/400", "--links", "4",
                          "--distance", "6", *suffix)
            self.assertEqual(result.returncode, 0, result.stderr)
            bounds = json.loads(result.stdout)
            self.assertEqual(F(bounds["row_sum_upper"]), q)
            self.assertEqual(F(bounds["channel_tv_upper"]), 4*q**6)
            self.assertEqual(F(bounds["weighted_rho_squared_upper"]), 4*q**6/acceptance)
        for row, expected in [(0, "0"), (1, "1"), (F(20692692, 1000000), "1")]:
            self.assertEqual(tool.local_block_contraction(row, 6, 4)["weighted_rho_squared_upper"], expected)
        # For the positive-trace plaquette filter the link flip gives acceptance > 1/4.
        positive_trace = tool.local_block_contraction(q, 8, 4, F(1, 4))
        self.assertEqual(F(positive_trace["weighted_rho_squared_upper"]), 16*q**8)
        self.assertLess(16*q**8, F(897, 1000))
        for invalid in [(-1, 1, 1, 1), (q, 0, 4, 1), (q, 1, 0, 1), (q, 1, 1, 0), (q, 1, 1, 2)]:
            with self.assertRaises(ValueError):
                tool.local_block_contraction(*invalid)

    def test_exact_output_filter_cost_in_an_erasure_channel(self):
        reveal = F(1, 4)
        for accept_erasure in [0, F(1, 3), 1]:
            acceptance = reveal + (1-reveal)*accept_erasure
            for prior in [F(1, 9), F(1, 2), F(8, 9)]:
                # Output either reveals X or is erased. Given an erasure the prior is unchanged.
                outputs = [(reveal*prior/acceptance, 1), (reveal*(1-prior)/acceptance, 0),
                           ((1-reveal)*accept_erasure/acceptance, prior)]
                var_cond_mean = sum(mass*(mean-prior)**2 for mass, mean in outputs)
                exact_rho_squared = var_cond_mean / (prior*(1-prior))
                computed = tool.local_block_contraction(reveal, 1, 1, acceptance)
                self.assertEqual(F(computed["weighted_rho_squared_upper"]), exact_rho_squared)


class SpectralWindowTests(unittest.TestCase):
    def test_positive_curvature_bounds_the_gibbs_weighted_vacuum_band(self):
        band = (F(2, 3), F(3, 4))
        for x, y in ((F(3, 4), F(1, 8)), (F(2, 3), F(1, 2)), (F(5, 7), F(2, 3))):
            levels = (F(1), x, y)
            # A real symmetric contraction with both vacuum and excited transitions.
            probe = ((0, F(1, 2), F(-1, 4)), (F(1, 2), 0, F(1, 4)), (F(-1, 4), F(1, 4), 0))
            weight = sum(probe[0][j]**2 for j in (1, 2) if band[0] <= levels[j] <= band[1])
            for period in (4, 6, 9):
                partition = sum(v**period for v in levels)
                ground = 1/partition
                c = [sum(levels[i]**(period-k)*levels[j]**k*probe[i][j]**2
                         for i, j in product(range(3), repeat=2))/partition for k in range(period)]
                for start in range(period-2):
                    curvature = c[start] - 2*c[start+1] + c[start+2]
                    given = tool.spectral_band_upper(band, start, period, curvature, ground)
                    self.assertGreaterEqual(F(given["gibbs_weighted_vacuum_band_upper"]), ground*weight)
                    self.assertGreaterEqual(F(given["vacuum_band_upper"]), weight)
        saturated = call("spectral-band-upper", "--transfer-band", "3/4", "3/4", "--start-step", "1",
                         "--period-steps", "6", "--curvature-upper", "3/772", "--vacuum-prob-lower", "4096/4825")
        self.assertEqual(saturated.returncode, 0, saturated.stderr)
        self.assertEqual(json.loads(saturated.stdout), {"paired_kernel_lower": "75/1024",
                         "gibbs_weighted_vacuum_band_upper": "256/4825", "vacuum_band_upper": "1/16"})
        no_purity = tool.spectral_band_upper(band, 1, 6, F(1, 1000))
        self.assertIsNone(no_purity["vacuum_band_upper"])
        self.assertEqual(no_purity["paired_kernel_lower"], "13/216")
        for bad in [((0, 1), 1, 6, 0), (band, F(1, 2), 6, 0), (band, 4, 6, 0),
                    (band, 1, 6, -1), (band, 1, 6, 0, 0)]:
            with self.assertRaises(ValueError):
                tool.spectral_band_upper(*bad)

    def test_sharp_band_floor_including_both_possible_endpoints(self):
        band = (F(2, 3), F(3, 4))
        for start, period in [(0, 3), (1, 6), (5, 12), (7, 20), (1, 22)]:
            other = period - start - 2
            def kernel(x):
                return (x**start + x**other) * (1-x)**2
            given = tool.spectral_band_upper(band, start, period, 0, sharp=True)
            floor = F(given["paired_kernel_lower"])
            self.assertEqual(floor, min(map(kernel, band)))
            for j in range(61):
                self.assertLessEqual(floor, kernel(band[0] + (band[1]-band[0])*j/60))
        report = call("spectral-band-upper", "--transfer-band", "2/3", "3/4", "--start-step", "1",
                      "--period-steps", "6", "--curvature-upper", "0.0004345217", "--sharp")
        self.assertEqual(report.returncode, 0, report.stderr)
        self.assertEqual(json.loads(report.stdout)["paired_kernel_lower"], "75/1024")

    def test_time_reflection_blocks_short_circles(self):
        report = call("thermal-geometry", "--q", "1/2", "--period-over-h", "6", "--start-over-h", "1")
        self.assertEqual(report.returncode, 0, report.stderr)
        self.assertEqual(json.loads(report.stdout), {"q_ceiling_exclusive": "1/3",
                         "minimum_period_over_h_exclusive": "7", "positive_score_possible": False})
        for period in range(3, 16):
            for start in range(period-2):
                for q in (F(1, 4), F(1, 3), F(1, 2), F(3, 4)):
                    possible = tool.thermal_geometry(q, period, start)["positive_score_possible"]
                    self.assertEqual(possible, period > 2*start + 1 + 2/(1-q))
                    for x in (F(1, 8), F(3, 4), F(999, 1000)):
                        early, middle, late = (x**s + x**(period-s) for s in range(start, start+3))
                        score = (1+q)*middle - q*early - late
                        if not possible:
                            self.assertLessEqual(score, 0)
                        elif x == F(999, 1000):
                            self.assertGreater(score, 0)
        for args in [(F(1, 2), 3, 1), (F(1, 2), 3, -1), (1, 6, 1)]:
            with self.assertRaises(ValueError):
                tool.thermal_geometry(*args)

    def test_midpoint_resolves_a_light_transition_on_six_steps(self):
        q = F(1, 2)
        for weights, pair, should_detect in [
            ([F(1), F(3, 4)], (0, 1), True),
            ([F(1), F(1, 4), F(3, 16)], (1, 2), False),
            ([F(1), q], (0, 1), False),
        ]:
            partition = sum(x**6 for x in weights)
            purity = sum(x**12 for x in weights) / partition**2
            x, y = (weights[i] for i in pair)
            moments = [(x**(6-k)*y**k + y**(6-k)*x**k) / partition for k in (1, 2, 3)]
            original = tool.spectral_window(q, purity, correlator_bounds=moments)
            self.assertLessEqual(F(original["thermal_combination_lower"]), 0)
            result = call("spectral-window", "--midpoint", "--q", str(q), "--purity-lower",
                          str(purity), "--correlator-bounds", *map(str, moments))
            self.assertEqual(result.returncode, 0, result.stderr)
            midpoint = json.loads(result.stdout)
            self.assertEqual(F(midpoint["kernel_cap"]), F(1, 64))
            self.assertEqual(F(midpoint["window_weight_lower"]) > 0, should_detect)
            if weights[-1] == q:
                self.assertEqual(F(midpoint["thermal_combination_lower"]), 0)

    def test_midpoint_bound_against_exact_three_level_spectra(self):
        levels = [F(1, 8), F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(3, 4), F(7, 8)]
        # Entries give (i, j, O_ij) of a symmetric contraction, i ≤ j.
        probes = [[(0, 1, 1)], [(1, 2, 1)],
                  [(0, 0, F(1, 4)), (0, 1, F(1, 2)), (0, 2, F(-1, 4)), (1, 2, F(1, 4))]]
        detected = thermal_only = cases = 0
        for lo, hi in combinations(levels, 2):
            weights = (F(1), hi, lo)
            for edges, period in product(probes, (4, 6, 8, 12, 16)):
                partition = sum(x**period for x in weights)
                purity = sum(x**(2*period) for x in weights) / partition**2
                entries = edges + [(j, i, v) for i, j, v in edges if i != j]
                moments = [sum(weights[i]**(period-s)*weights[j]**s*v**2 for i, j, v in entries)
                           / partition for s in range(period//2-2, period//2+1)]
                for q in (F(1, 4), F(1, 2), F(2, 3), F(3, 4)):
                    truth = sum(v**2 for i, j, v in edges if i == 0 and q < weights[j] < 1)
                    result = tool.spectral_window(q, purity, correlator_bounds=moments, midpoint=True)
                    bound = F(result["window_weight_lower"])
                    self.assertTrue(0 <= bound <= truth)
                    cases += 1
                    detected += bound > 0
                    thermal_only += truth == 0 and F(result["thermal_combination_lower"]) > 0
        self.assertEqual((cases, detected, thermal_only), (1260, 199, 165))

    def test_vacuum_transition_and_thermal_impostor(self):
        # x_i = exp(-h E_i). O exchanges just the two indicated states.
        for weights, transition, period, exact_weight in [
            ([F(1), F(3, 4)], (0, 1), 16, 1),
            ([F(1), F(1, 4), F(3, 16)], (1, 2), 8, 0),
        ]:
            partition = sum(x**period for x in weights)
            purity = sum(x**(2*period) for x in weights) / partition**2
            x, y = (weights[i] for i in transition)
            moments = [(x**(period-k)*y**k + y**(period-k)*x**k) / partition
                       for k in (1, 2, 3)]
            combo = F(3, 2)*moments[1] - moments[0]/2 - moments[2]
            self.assertGreater(combo, 0)
            via_cli = call("spectral-window", "--q", "1/2", "--purity-lower", str(purity),
                           "--correlator-bounds", *map(str, moments))
            self.assertEqual(via_cli.returncode, 0, via_cli.stderr)
            result = json.loads(via_cli.stdout)
            self.assertEqual(result, tool.spectral_window(F(1, 2), purity, combo))
            bound = F(result["window_weight_lower"])
            self.assertEqual(bound > 0, bool(exact_weight))
            self.assertLessEqual(bound, exact_weight)
        with self.assertRaises(ValueError):
            tool.spectral_window(F(1, 2), F(1), F(1, 8))
        at_edge = tool.spectral_window(F(1, 2), F(7, 8), F(1, 128))
        self.assertEqual(at_edge["window_weight_lower"], "0")

    def test_different_phases_supply_successive_windows(self):
        # In the dyadic mixture the light mass and its residue are both 2^-j.
        for n in (1, 3, 6):
            mean = F(1, 6*4**n)
            second = F(1, 14*8**n)
            result = call("phase-coverage", "--mean-lower", str(mean),
                          "--same-phase-second-upper", str(second))
            self.assertEqual(result.returncode, 0, result.stderr)
            lower = F(json.loads(result.stdout)["phase_probability_lower"])
            self.assertEqual(lower, F(7, 18*2**n))
            self.assertLessEqual(lower, F(1, 2**(n+1)))
            # Independent phase draws would supply the wrong second moment.
            self.assertEqual(tool.phase_coverage(mean, mean**2)["phase_probability_lower"], "1")
        self.assertEqual(tool.phase_coverage(-1, 0)["phase_probability_lower"], "0")
        with self.assertRaises(ValueError):
            tool.phase_coverage(F(1, 4), F(1, 17))


class PairedBlockTests(unittest.TestCase):
    def test_permutation_scores_match_exact_trivalent_law(self):
        for plus, minus in [(F(0), F(0)), (F(1), F(0)), (F(1, 4), F(1, 4)),
                            (F(1, 5), F(1, 2)), (F(1, 3), F(2, 3))]:
            for n in (2, 3, 5):
                sums = [F(0), F(0), F(0)]
                for marks in product(range(3), repeat=n):
                    counts = [marks.count(s) for s in range(3)]
                    probability = prod((plus, minus, 1-plus-minus)[s] for s in marks)
                    scores = tool.paired_count_scores(counts)
                    self.assertTrue(0 <= scores[1] <= scores[2] <= scores[0] <= 1)
                    for k in range(3):
                        sums[k] += probability * scores[k]
                arm = tool.paired_law_scores([plus, minus], n)
                self.assertEqual(tuple(sums), arm[:3])
                self.assertLessEqual(arm[1], arm[3])
                self.assertLessEqual(arm[3], arm[2])

    def test_shell_affinity_projection_and_tail(self):
        # All fourteen real modes have squared correlation in [1/64, 1/50].
        rows = [{"multiplicity": 14, "rho2_lower": "1/64", "rho2_upper": "1/50"}]
        missing = tool.shell_affinity(rows)
        self.assertEqual(missing["full_squared_affinity_interval"], ["0", "32/39"])
        trial = call("shell-affinity", "--tail-sum-upper", "1/10", source=json.dumps(rows))
        self.assertEqual(trial.returncode, 0, trial.stderr)
        bounds = json.loads(trial.stdout)
        self.assertEqual(bounds["full_squared_affinity_interval"], ["31/50", "32/39"])
        lower = prod(F(term["factor"])**term["power"] for term in bounds["full_squared_lower_product"])
        upper = prod(F(term["factor"])**term["power"] for term in bounds["full_squared_upper_product"])
        self.assertEqual((lower, upper), (F(9,10)*F(49,50)**14, F(63,64)**14))
        exact_zero = [{"multiplicity": 1, "rho2_lower": "1", "rho2_upper": "1"}]
        self.assertEqual(tool.shell_affinity(exact_zero)["full_squared_affinity_interval"], ["0", "0"])
        self.assertEqual(tool.shell_affinity([], F(0))["full_squared_affinity_interval"], ["1", "1"])
        with self.assertRaises(ValueError):
            tool.shell_affinity([{**rows[0], "multiplicity": True}])

    def test_offcenter_drift_and_terminal_identity(self):
        # Independent fair endpoint signs have zero cross moment and drift two;
        # their conditional signs are fully determined and no conflict occurs.
        self.assertEqual(tool.offcenter_block(F(0), F(2))["mismatch_lower"], "0")
        diagonal = tool.offcenter_block(F(1, 5), F(0))
        self.assertEqual(diagonal["mismatch_lower"], "2/5")
        self.assertEqual(diagonal["retention_upper"], "2/5")
        for left, right in product([F(-1), F(-1,3), F(0), F(1,2), F(1)], repeat=2):
            mismatch = (2-left**2-right**2)/4
            self.assertEqual(4*mismatch + 2*left*right + (left-right)**2, 2)
        left, right = F(1, 3), F(-1, 2)
        drift = F(0)
        for a, b, c, d in product((-1,1), repeat=4):
            prob = prod((1+sign*bias)/2 for sign,bias in zip((a,b,c,d),(left,right,left,right)))
            drift += prob * (a-b)*(c-d)
        self.assertEqual(drift,(left-right)**2)
        coupled = [(1,1,F(1,4)), (1,-1,F(5,12)), (-1,-1,F(1,3))]
        shared = sum((a-b)*(c-d)*w*v for a,b,w in coupled for c,d,v in coupled)
        self.assertEqual(shared, (left-right)**2)
        self.assertEqual(tool.offcenter_block(F("0.103576"),target=F(1,10))["max_drift_upper"],"87053/62500")
        self.assertFalse(tool.offcenter_block(F(1),target=F(1,10))["feasible_with_this_cap"])
        result = call("offcenter-block","--signed-upper","1/5","--drift-upper","2/5")
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(json.loads(result.stdout)["mismatch_lower"],"3/10")
        with self.assertRaises(ValueError):
            tool.offcenter_block(F(1,5), F(-1))

    def test_heterogeneous_endpoint_weights_and_increasing_draws(self):
        # Equal raw endpoint weights, sharply unequal survival and sign overlap.
        law = [{"weight": 1, "left": ["1/4","1/4"], "right": ["1/4","1/4"]},
               {"weight": 1, "left": [1,0], "right": [1,0]},
               {"weight": 5, "left": [0,0], "right": [0,1]}]
        prev_lo, prev_hi = F(0), F(1)
        for n in (2, 4, 8, 16):
            result = tool.paired_block(law, draws=n)
            lo, hi = map(F, result["retention_interval"])
            self.assertEqual(F(result["exact_retention"]), F(17, 20))
            self.assertEqual(F(result["active_pair_mass"]), F(5, 28))
            self.assertTrue(prev_lo <= lo <= F(17,20) <= hi <= prev_hi)
            prev_lo, prev_hi = lo, hi
        rare = [{"weight": 1, "left": ["1/200","1/200"], "right": ["1/200","1/200"]}]
        case = tool.paired_block(rare, draws=2)
        self.assertEqual(case["exact_retention"], "1/4")
        self.assertEqual(case["retention_interval"][1], "39601/40000")
        raw = json.dumps([law[0]])
        cli = call("paired-block", "--exact-draws", "2", source=raw)
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertEqual(json.loads(cli.stdout)["retention_interval"], ["1/4", "9/16"])
        for malformed in ([law[2]], [{"weight": True, "left":[1,0], "right":[1,0]}],
                          [{"weight":1, "left":[1,1], "right":[1,0]}]):
            with self.assertRaises(ValueError):
                tool.paired_block(malformed, draws=2)

    def test_iid_ratio_uses_independent_outer_rows_and_handles_no_survivors(self):
        row = {"left": [2, 0, 0], "right": [1, 1, 0]}
        n = 80
        good = {"left": [0, 2, 0], "right": [0, 2, 0]}
        coverage = F(0)
        # Both arms always live and have fair independent signs; with two draws
        # on each side, the row numerator is Bernoulli(1/4), denominator one.
        for successes in range(n+1):
            result = tool.paired_block([good]*successes + [row]*(n-successes), risk=F(1,20))
            lo, hi = map(F, result["retention_interval"])
            if lo <= F(1,4) <= hi:
                coverage += comb(n,successes) * F(1,4)**successes * F(3,4)**(n-successes)
        self.assertGreaterEqual(coverage, F(19,20))
        self.assertLess(F(tool.paired_block([row]*72 + [good]*8, risk=F(1,20))["retention_interval"][1]), 1)
        empty = tool.paired_block([{"left":[0,0,2],"right":[1,1,0]}], risk=F(1,20))
        self.assertEqual(empty["status"], "no_observed_joint_activity")
        self.assertEqual(empty["retention_interval"], ["1/4", "1"])
        with self.assertRaises(ValueError):
            tool.paired_block([{"left":[0,1,0],"right":[1,0,1]}], risk=F(1,20))


class TiltTests(unittest.TestCase):
    def test_levels_require_the_correct_tilted_population(self):
        levels = [{"s": 0, "h": "1/2", "mean_lower": "1/2"},
                  {"s": "1/4", "h": "1/2", "mean_lower": "1/4"}]
        result = call("tilt-blocks", "--blocks", "2", source=json.dumps(levels))
        self.assertEqual(result.returncode, 0, result.stderr)
        summary = json.loads(result.stdout)
        self.assertEqual(summary["tilt_reached"], "1/2")
        self.assertEqual(summary["per_block_log_rate_lower"], "15/104")
        factors = summary["ratio_upper_product"]
        self.assertEqual(prod(F(t["factor"])**t["power"] for t in factors), F(987,1352))
        for bad in ([levels[0], levels[0]], [{**levels[0], "h": 2}],
                    [{**levels[0], "mean_lower": 2}], [{**levels[0], "h": 0}]):
            with self.assertRaises(ValueError):
                tool.tilt_blocks(bad, 2)

    def test_correlated_circle_cannot_reuse_untilted_mean(self):
        # Y is either 0 or 1 for the entire circle. A constant ordinary mean
        # would predict a false positive limiting rate for this example.
        for blocks in (2, 8, 32):
            levels = []
            for j in range(blocks):
                mean = 1 / (1 + exp(j/2))
                levels.append({"s": F(j, 2*blocks), "h": F(1,2),
                               "mean_lower": F(int(mean*10**9), 10**9)})
            result = tool.tilt_blocks(levels, blocks)
            upper = prod(F(t["factor"])**t["power"] for t in result["ratio_upper_product"])
            true_ratio = (1+exp(-blocks/2))/2
            self.assertLessEqual(true_ratio, float(upper)+1e-14)
            self.assertLessEqual(float(F(result["per_block_log_rate_lower"])), -log(true_ratio)/blocks)
        self.assertLess((1-F(5,26))**32, F(1,2))


class VacuumTransferTests(unittest.TestCase):
    def test_casimir_relative_cone_cap(self):
        check = tool.casimir_coercivity(F(1,10))
        self.assertEqual(F(check["relative_gain_lower"]), F(75020,10**7))
        self.assertEqual(F(check["relative_gain_upper"]), F(75025,10**7))
        self.assertEqual(F(check["time_defect_lower_if_uniform_margin"]), F(40000,403001))
        self.assertGreater(check["certified_cells"], 1)

    @staticmethod
    def semicircle(radius, order):
        return [F(comb(2*k+2,k+1), k+2)*(radius/4)**k for k in range(order+1)]

    def test_exact_semicircle_and_factor_bounds(self):
        moments = self.semicircle(F(3,4), 24)
        proof = tool.transfer_hardy(moments, growth=9, uniform_upper=2, block_length=2,
                                    factor_bounds=[F(9,16), F(1,3), F(1,9)])
        self.assertEqual(proof["data_status"], "finite_prefix")
        self.assertEqual(F(proof["defect_lower_if_all_factor_bounds_hold"]), F(1,4))
        self.assertEqual(F(proof["defect_lower_if_all_windows_bounded"]), F(1,9))
        self.assertNotIn("defect_lower_finite_support", proof)
        for window in proof["windows"]:
            self.assertTrue(window["closed"])
            self.assertEqual(window["end_exclusive"], window["start"]+1)
        massless = self.semicircle(F(1), 52)
        check = tool.transfer_hardy(massless, block_length=5)
        for w in check["windows"]:
            n, end = w["start"], w["end_exclusive"]
            m = F((n+1)*(n+2)*(2*n+3), 6)
            self.assertEqual(F(w["budget_seen"]), 4*m*(F(1,n+1)-F(1,end+1)))
        self.assertEqual(F(check["factor_windows"]["block_ratio_squared_max_seen"]), F(22,27)**2)
        self.assertLess(F(check["defect_upper"]), F(1,30))
        with self.assertRaisesRegex(ValueError, "有限前缀"):
            tool.transfer_hardy(massless, uniform_upper=3)
        with self.assertRaisesRegex(ValueError, "有限前缀"):
            tool.transfer_hardy(massless, block_length=5, factor_bounds=[F(1,4), 1, F(1,2)])
        # The same transfer and ratios are invariant under rescaling the entire law.
        self.assertEqual(check, tool.transfer_hardy([s*7 for s in massless], block_length=5))

    def test_truncated_moment_cone_and_exact_terminal_edge(self):
        points = [F(0), F(1,3), F(4,5)]
        moments = [sum((i+1)*x**k for i,x in enumerate(points)) for k in range(8)]
        result = tool.transfer_hardy(moments)
        self.assertEqual(result["data_status"], "finite_support_forced")
        self.assertEqual(result["edges"], 3)
        self.assertLessEqual(F(result["defect_lower_finite_support"]), F(1,5))
        self.assertGreaterEqual(F(result["defect_upper"]), F(1,5))
        self.assertEqual(tool.transfer_hardy([2,0,0])["data_status"], "finite_support_forced")
        for bad in ([1,1,1], [1,F(1,2),F(1,8)], [1,F(1,2),F(3,4)], [1,F(1,2),F(1,2),0],
                    [1,F(1,2),F(1,2),F(1,2),F(1,2)]):
            with self.assertRaises(ValueError):
                tool.transfer_hardy(bad)
        cmd = call("transfer-hardy", "1", "1/2", "5/16", "--block-length", "1")
        self.assertEqual(cmd.returncode, 0, cmd.stderr)
        self.assertEqual(json.loads(cmd.stdout)["factor_windows"]["step_ratio_squared_max_seen"], "1/4")

    def test_matching_moment_prefix_can_hide_a_gapless_tail(self):
        cut = 10
        def moments(tail):
            path = [F(1)]
            out = []
            def link(n):
                return F(1,8) if n <= cut else tail
            for _ in range(2*cut+3):
                out.append(path[0])
                next_path = [F(0)]*(len(path)+1)
                for j, value in enumerate(path):
                    next_path[j] += value/2
                    next_path[j+1] += link(j+1)*value
                    if j:
                        next_path[j-1] += link(j)*value
                path = next_path
            return out
        gapped, gapless = moments(F(1,8)), moments(F(1,4))
        self.assertEqual(gapped[:-1], gapless[:-1])
        self.assertEqual(gapless[-1]-gapped[-1], F(1,8)**(2*cut)*(F(1,4)**2-F(1,8)**2))
        self.assertEqual(tool.transfer_hardy(gapped[:-1]), tool.transfer_hardy(gapless[:-1]))

    def test_interval_strip_returns_a_contraction_a_soft_word_or_an_unresolved_box(self):
        probe = [0, 1, -13, 36]
        s = [F(1,(k+1)**5)-2*F(1,(k+2)**5)+F(1,(k+3)**5) for k in range(8)]
        s = [x/s[0] for x in s]
        def boxes(values, error):
            return [(v-error,v+error) if k else (v,v) for k,v in enumerate(values)]
        fixed = tool.transfer_strip(boxes(s[:6], F(0)), F(77,200))
        self.assertEqual(fixed["status"], "finite_strip_upper")
        self.assertEqual(F(fixed["visible_step_squared_upper_if_independent"]), F(5929,98400))
        exact = tool.transfer_strip(boxes(s, F(0)), F(51,100), probe)
        trial = tool.transfer_strip(boxes(s, F(1,10**12)), F(51,100), probe)
        self.assertEqual(trial["status"], "soft_word")
        self.assertEqual(trial["polynomial"], ["0","1","-13","36"])
        self.assertLess(F(trial["transfer_mean_lower"]), F(exact["transfer_mean_lower"]))
        self.assertEqual(F(exact["transfer_mean_lower"]), F(13053865051075,25585906031784))
        self.assertEqual(tool.transfer_strip([(1,1),(0,1)], F(1,2))["status"], "unresolved")
        # A proof at all vertices can succeed when the entrywise row bound loses the margin.
        rectangle = [(1,1),(F(249,1000),F(251,1000)),(F(203,2000),F(207,2000)),
                     (F(309,8000),F(421,8000))]
        proof = tool.transfer_strip(rectangle,F(3,5))
        self.assertEqual(proof["status"], "finite_strip_upper")
        self.assertEqual(proof["certificate"], "all_box_vertices")
        self.assertEqual(tool.transfer_strip(rectangle,F(3,5),vertex_budget=0)["status"], "unresolved")
        # The normalized two-point law has positive tail and gives a known conditional word count.
        s = [(F(1,4)**k+F(3,4)**k)/2 for k in range(4)]
        small = tool.transfer_strip([(v,v) for v in s], F(1,2), [0,1])
        self.assertEqual(F(small["soft_weight_lower"]), F(1,8))
        self.assertEqual(small["sufficient_prefix_if_geometric_dense_mixture"], 4)
        self.assertEqual(F(small["transfer_mean_lower"]), F(7,10))
        with self.assertRaises(ValueError):
            tool.transfer_strip([(1,1),(0,0),(1,1),(0,0)], F(1,2))
        cli = call("transfer-strip", "-", "--threshold", "1/2", source='[[1,1],["1/4","1/4"]]')
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertEqual(json.loads(cli.stdout)["status"], "finite_strip_upper")

    def test_chebyshev_detects_rare_soft_spectrum_and_budgets_missing_sources(self):
        edge, rare = F(3,4), F(1,2**40)
        detected = []
        for n in (2, 5, 10, 16):
            rigid = self.semicircle(edge, 2*n)
            # A tiny continuous component on [7/8,1] has a gapless endpoint and no atom at one.
            mixed = [(1-rare)*v + rare*8*(1-F(7,8)**(k+1))/(k+1) for k,v in enumerate(rigid)]
            gapped = tool.transfer_chebyshev(n,edge,moments=[(v,v) for v in rigid])
            check = tool.transfer_chebyshev(n,edge,moments=[(v,v) for v in mixed])
            self.assertEqual(list(map(F,gapped["normalized_square_interval"])), [F(1,2)]*2)
            self.assertEqual(F(gapped["max_square_on_unit_interval"]), ((3**n+F(1,3**n))/2)**2)
            self.assertLessEqual(F(check["weight_above_comparison_lower"]), rare)
            detected.append(check["single_order_excludes_comparison_edge"])
            design = tool.transfer_chebyshev(n,edge,missing_mass=F(1,2**(4*n)))
            self.assertLessEqual(F(design["missing_square_upper"]), F(9,16)**n)
            self.assertLessEqual(F(design["ordinary_moment_error_amplification"])/2**(6*n), F(121,144)**n)
            matched = tool.transfer_chebyshev(n,edge,square=check["normalized_square_interval"],
                                              source_mass=(1,1))
            self.assertEqual(matched, check)
        self.assertEqual(detected, [False,False,False,True])
        cmd = call("transfer-chebyshev","2","--edge","3/4","--square","1","1","--source-mass","2","2")
        self.assertEqual(cmd.returncode, 0, cmd.stderr)
        self.assertEqual(json.loads(cmd.stdout)["normalized_square_interval"], ["1/2","1/2"])
        with self.assertRaises(ValueError):
            tool.transfer_chebyshev(2,edge,square=(200,200),source_mass=(1,1))

    def test_point_energy_density_depths_and_critical_rate(self):
        for depth, end in ((0,11),(1,13),(2,16),(3,19),(4,21),(6,27),(8,32),(12,42)):
            rows = tool.energy_square_depth(depth,end+1)["orders"]
            self.assertTrue(all(row["certifies_physical_square_below_one"] for row in rows[:-1]))
            self.assertGreater(F(rows[-1]["comparison_square"]),1)
        n,d = 14,2
        moments = [sum(F((-1)**i*comb(2*d,i),(1+j+i)**6) for i in range(2*d+1))
                   for j in range(2*n+1)]
        independent = tool.transfer_chebyshev(n,F(3,4),moments=[(v,v) for v in moments])
        row = tool.energy_square_depth(d,n)["orders"][-1]
        self.assertEqual(independent["normalized_square_interval"], [row["comparison_square"]]*2)
        calibrated = tool.energy_depth_rate(F(3,4),F(1,4),F(12,5),F(4,3))
        self.assertTrue(calibrated["excludes_point_if_asymptotic_bound_proved"])
        self.assertEqual(F(calibrated["trial_transfer_point"]),F(289,320))
        self.assertEqual(F(calibrated["required_growth_power_if_point_in_support"]),F(10044,3125))
        self.assertFalse(tool.energy_depth_rate(F(3,4),1,F(12,5),1)["excludes_point_if_asymptotic_bound_proved"])
        # The very same gapless uniform law can mimic a subexponential square at d=n.
        for n in (2,4,8):
            # Beta(1,2n+1) = normalized (1-x)^(2n) dx.
            s = [F(1,comb(2*n+1+k,k)) for k in range(2*n+1)]
            square = tool.transfer_chebyshev(n,F(3,4),moments=[(v,v) for v in s])
            self.assertLessEqual(F(square["normalized_square_interval"][1]),1+(2*n+1)*F(3,4)**(2*n))
        cli = call("energy-depth-rate","--slope","1/4","--radius","12/5","--rate-upper","4/3")
        self.assertEqual(cli.returncode, 0, cli.stderr)
        self.assertEqual(json.loads(cli.stdout),calibrated)


class EnergyRangeTests(unittest.TestCase):
    @staticmethod
    def reference(order, eps=F(0)):
        s = [F(1,(j+1)**6)-2*F(1,(j+2)**6)+F(1,(j+3)**6) for j in range(order+1)]
        return [(F(1),F(1))]+[(m/s[0]-eps,m/s[0]+eps) for m in s[1:]]

    def test_five_readings_catch_a_gapless_reference_with_a_small_primal_residual(self):
        self.assertEqual(tool.energy_range_test(self.reference(2))["status"],"finite_matrix_positive")
        out = tool.energy_range_test(self.reference(4),probe=[1,6])
        self.assertEqual(out["status"],"budget_excluded")
        self.assertEqual(out["linear_moment_coefficients"],["-33/500","4","8","96","-144"])
        self.assertGreater(F(out["relative_residual_squared_lower"]),F(235,100000)**2)
        self.assertGreater(F(out["optimal_finite_cost_lower_rounded"][1]),F(107144,100000))
        tight = tool.energy_range_test(self.reference(4,F(1,100000)),probe=[1,6])
        self.assertEqual(tight["status"],"budget_excluded")
        wide = tool.energy_range_test(self.reference(4,F(3,100000)),probe=[1,6])
        self.assertEqual(wide["status"],"unresolved")
        self.assertEqual(tool.energy_range_test([(lo*7,hi*7) for lo,hi in self.reference(4)],
                                                probe=[1,6]),out)

    def test_finite_singular_projection_and_positive_penalty(self):
        law = [F(1,3)*F(1,4)**j+F(2,3)*F(1,8)**j for j in range(7)]
        s = [(x,x) for x in law]
        needed = F(4,3)+F(2,3)*F(16,9)
        exact = tool.energy_range_test(s,needed)
        self.assertEqual(exact["status"],"finite_matrix_positive")
        self.assertEqual(tool.energy_range_test(s,needed-F(1,1000))["status"],"budget_excluded")
        singular = tool.energy_range_test([(1,1),(F(1,2),F(1,2)),(F(1,4),F(1,4))],100)
        self.assertTrue(singular["annihilating_probe_with_nonzero_mean"])
        self.assertEqual(singular["status"],"budget_excluded")
        lower = tool.energy_range_test(self.reference(22),penalty=F(1,196))
        self.assertGreater(F(lower["relative_residual_squared_lower"]),F(66,10000)**2)
        with self.assertRaises(ValueError):
            tool.energy_range_test([(1,1),(F(1,2),F(1,2)),(0,0)])
        cmd = call("energy-range-test","-","--probe","1","6",source=json.dumps(
            [[str(lo),str(hi)] for lo,hi in self.reference(4)]))
        self.assertEqual(cmd.returncode,0,cmd.stderr)
        self.assertEqual(json.loads(cmd.stdout)["status"],"budget_excluded")

    def test_reference_floor_and_original_shell_upper_are_independently_certified(self):
        out = tool.energy_range_trial()
        self.assertEqual(out["finite_translate_degree"],159)
        self.assertEqual(F(out["relative_residual_upper_for_finite_trial"]),F(3,400))
        self.assertEqual(F(out["reference_relative_residual_lower_for_any_trial"]),F(73,10000))
        self.assertLess(F(out["relative_residual_upper_for_rational_function"]),F(3,400))

    def test_trace_pair_can_set_a_physical_lower_residual(self):
        out = tool.energy_range_trace(2,readings=(1,F(1,256)))
        self.assertEqual(out,tool.energy_range_trace(2,contrast_lower=F(7,2048)))
        self.assertEqual(F(out["relative_residual_squared_lower"]), (F(7,4096)/32)**2/F(533,500))
        self.assertIsNone(tool.energy_range_trace(2,contrast_lower=-1)["strict_upper_h_gap_if_positive"])
        with self.assertRaises(ValueError):
            tool.energy_range_trace(1,readings=(F(1,4),F(1,2)))
        cmd = call("energy-range-trace","--energy-norm-upper","2","--trace-readings","1","1/256")
        self.assertEqual(cmd.returncode,0,cmd.stderr)
        self.assertEqual(json.loads(cmd.stdout),out)


class PhysicalTimeDoublingTests(unittest.TestCase):
    @staticmethod
    def readings(values):
        return [(value,value) for value in values]

    def test_conditional_mass_and_delayed_gapless_failure(self):
        power = [F(1,2**(8*j)) for j in range(6)]
        gapless = tool.energy_dyadic(self.readings(power),tail=(256,1))
        self.assertTrue(all(row["curvature_ratio_lower"]=="256" for row in gapless["levels"][:-1]))
        self.assertEqual(gapless["status"],"no_positive_margin")
        massive = [p*F(1,2)**(2**j) for j,p in enumerate(power)]
        bound = tool.energy_dyadic(self.readings(massive),tail=(256,1))
        self.assertEqual(bound["conditional_lower_bounds"][0]["exp_time_times_source_edge_lower"],"2")
        self.assertEqual(bound["conditional_lower_bounds"][-1]["exp_time_times_source_edge_lower"],str(2**16))
        soft = F(1,2**32)
        hidden = [(soft+(1-soft)*F(1,2)**(2**j))*p for j,p in enumerate(power)]
        self.assertEqual(tool.energy_dyadic(self.readings(hidden[:5]),tail=(300,1))["status"],
                         "positive_if_all_future_curvatures_obey_tail")
        blocked = tool.energy_dyadic(self.readings(hidden),tail=(300,1))
        self.assertEqual(blocked["excluded_tail_at"],[3])
        self.assertEqual(blocked["conditional_lower_bounds"],[])
        self.assertEqual(tool.energy_dyadic(self.readings(hidden),tail=(10**10,2),tail_start=3)["status"],
                         "no_positive_margin")
        self.assertEqual(tool.energy_dyadic(self.readings(massive))["status"],"finite_readings_only")

    def test_bounds_thermal_geometry_and_unknown_denominator(self):
        finite = tool.energy_dyadic([(0,2),(0,3),(0,1)],thermal=True)
        self.assertIsNone(finite["levels"][0]["ratio_upper"])
        self.assertEqual(finite["status"],"finite_readings_only")
        with self.assertRaises(ValueError):
            tool.energy_dyadic([(1,1),(2,2)])
        with self.assertRaises(ValueError):
            tool.energy_dyadic([(1,1),(1,1),(F(1,3),F(1,3))])
        with self.assertRaises(ValueError):
            tool.energy_dyadic([(1,1),(2,2)],thermal=True,tail=(1,1))
        got = call("energy-dyadic","-","--tail","1","1",source='[[1,1],["1/2","1/2"]]')
        self.assertEqual(json.loads(got.stdout)["conditional_lower_bounds"][0]["time"],"1")

    def test_replicas_and_folded_paths(self):
        obj = tool.energy_dyadic_objective(1,1,256,2,period=12,plaquette=True)
        self.assertEqual(obj["anchor_require_strictly_positive"][1]["coefficient"],"-512")
        self.assertEqual(obj["propagation_require_upper_at_most_zero"][0]["independent_copy_delays"],[1,1,4])
        self.assertEqual(obj["source_factors"]["4"]["raw_time_coefficients"],{"5":1,"6":-2,"7":1})
        self.assertTrue(all(sum(i==4 for i in term["path"])==sum(i==-4 for i in term["path"])
                            for f in obj["source_factors"].values() for term in f["single_traces"]))
        moments = {k:(F(1,3)**k+F(4,5)**k)/2 for k in range(8)}
        pairs = {int(d):sum(c*moments[int(k)] for k,c in factor["raw_time_coefficients"].items())
                 for d,factor in obj["source_factors"].items()}
        value = sum(F(term["coefficient"])*prod(pairs[k] for k in term["independent_copy_delays"])
                    for term in obj["propagation_require_upper_at_most_zero"])
        self.assertEqual(value,pairs[1]**2*pairs[4]-256*pairs[2]**3)
        table = {str(k):[{"path":[],"coefficient":moments[k]}] for k in range(2,8)}
        via = tool.energy_dyadic_objective(1,1,256,loop_table=table)
        self.assertTrue(all(F(f["single_traces"][0]["coefficient"])==pairs[int(k)]
                            for k,f in via["source_factors"].items()))
        with self.assertRaises(ValueError):
            tool.energy_dyadic_objective(2,1,2,period=11)
        with self.assertRaises(ValueError):
            tool.energy_dyadic_objective(1,1,2,loop_table={})

    def test_certified_wilson_input(self):
        for beta, ceiling in ((F(1,8),F("0.056669910")), (F("2.299188"),F("0.445528232")),
                              (F("2.510363"),F("0.453597288"))):
            out = tool.wilson_dyadic_anchor(beta)
            self.assertLessEqual(F(out["unnormalized_gain_one_upper"]),ceiling)
            self.assertGreater(F(out["unnormalized_gain_one_upper"]),ceiling-F(1,10**8))
        self.assertEqual(tool.wilson_dyadic_anchor(0)["unnormalized_gain_one_upper"],"0")
        self.assertEqual(tool.wilson_dyadic_anchor(2,10,2)["difference_upper"],"0")
        with self.assertRaises(ValueError):
            tool.wilson_dyadic_anchor(2,9,2)
        for n,k in ((12,1),(12,2),(20,3)):
            for x in (F(0),F(2,5),F(1)):
                corr=lambda i: (x**i+x**(n-i))/(1+x**n)
                src=lambda j: corr(j+1)-2*corr(j+2)+corr(j+3)
                self.assertEqual(src(k)-src(2*k),x**(k+1)*(1-x)**2*(1-x**k)*
                                 (1-x**(n-3*k-4))/(1+x**n))

    def test_casimir_gram_and_two_single_shells(self):
        # The two-shell distribution m=0,2 with probabilities 3/4,1/4 attains the moment bound.
        two = tool.energy_casimir_propagation(2,1,1,3,[1,1,1,1,4,4])
        self.assertEqual(two["mixing_variance_times_time_squared_upper"],"3")
        self.assertTrue(two["local_mixing_budget_proved"])
        self.assertGreater(F(two["local_linear_upper"]),0)
        # Physical single massive shell, fixed unit buffer, anchor t=4.
        # exp(4)>48 and (9/5)^(7/2)>(9/5)^3*(4/3), giving C(4)/C(8)>373.
        self.assertGreater(sum(F(4**j,factorial(j)) for j in range(10)),48)
        self.assertGreater(48*F(9,5)**3*F(4,3),373)
        positive = tool.energy_casimir_propagation(4,1,1,0,[1]*6,0,373)
        self.assertEqual(positive["local_linear_upper"],"0")
        self.assertGreater(F(positive["exp_two_den_time_gap_lower_if_uniform"]),3)
        gapless = lambda t:F(1,(t+1)**6)-2*F(1,(t+2)**6)+F(1,(t+3)**6)
        negative = tool.energy_casimir_propagation(4,1,0,0,[1,1,0,0,0,0],0,gapless(4)/gapless(8))
        self.assertFalse(negative["anchor_has_strict_margin"])
        self.assertEqual(negative["exp_two_den_time_gap_lower_if_uniform"],"1")
        with self.assertRaises(ValueError):
            tool.energy_casimir_propagation(1,1,0,1,[1,1,2,2,1,1])

    def test_two_copy_slab_and_mass_center_search(self):
        # Two positive mass-squared atoms 1 and 4, at energies log(4) and log(16).
        def moments(s):
            p,q = F(1,4)**s,F(1,16)**s
            return (p+q,p+4*q,p+16*q)

        cu,bu,du = moments(2)
        _,bm,_ = moments(4)
        cv,bv,dv = moments(6)
        fit = [cu,bu,bu,du,bm,cv,bv,bv,dv]
        auto = tool.energy_casimir_slab(2,6,5,fit=fit)
        center = F(auto["center"])
        ru,rv = (d-2*b*center+c*center**2 for c,b,d in (moments(2),moments(6)))
        readings = [bu,bm,bv,ru,rv]
        actual = tool.energy_casimir_slab(2,6,5,center,readings)
        upper = F(auto["mixing_budget_upper"])
        self.assertEqual(auto["mixing_budget_upper"],actual["mixing_budget_upper"])
        self.assertEqual(auto["status"],"whole_slab_certified")
        self.assertTrue(all(F(x)<=0 for x in auto["one_copy_objective_uppers"]))
        lo,hi = map(F,auto["quadratic_minimizer_bracket"])
        self.assertLessEqual(hi-lo,(bu/cu-bv/cv)/2**40)
        for j in range(101):
            x = bv/cv+(bu/cu-bv/cv)*F(j,100)
            trial = [bu,bm,bv,*[d-2*b*x+c*x*x for c,b,d in (moments(2),moments(6))]]
            endpoint_bound = F(tool.energy_casimir_slab(2,6,5,x,trial)["mixing_budget_upper"])
            self.assertLessEqual(upper,endpoint_bound)
        for s in range(2,7):
            p,q = F(1,4)**s,F(1,16)**s
            self.assertLessEqual(s*s*p*q/(p+q)**2,upper)
        delayed = [number*F(1,2)**s for number,s in zip(readings,[2,4,6,2,6])]
        self.assertEqual(tool.energy_casimir_slab(2,6,5,center,delayed)["mixing_budget_upper"],str(upper))
        factors = auto["two_copy_objectives_require_upper_at_most_zero"]
        self.assertEqual(factors[0][0]["independent_factors"],[["R","2"],["B","6"]])
        self.assertEqual(factors[1][1]["independent_factors"],[["B","4"],["B","4"]])
        self.assertEqual(tool.energy_casimir_slab(2,6,0,center,readings)["status"],"readings_inconclusive")
        self.assertEqual(tool.energy_casimir_slab(2,6,0,1,[F(1,16),F(1,256),F(1,4096),1,0])["mixing_budget_upper"],"0")
        for bad in ([1,2,1,0,0],[1,0,1,1,1],[1,1,F(1,2),0,0]):
            with self.assertRaises(ValueError):
                tool.energy_casimir_slab(2,6,0,1,bad)

    def test_single_copy_wilson_target_for_nonsquare_budget(self):
        cap = F(3,2)
        z = [F(2,3),F(4,5)]
        out = tool.energy_casimir_slab(4,8,cap,1,spacing=1,buffer=1,rulers=z)
        for j,terms in enumerate(out["one_copy_objectives_require_upper_at_most_zero"]):
            time,other = [(4,8),(8,4)][j]
            self.assertEqual([t["factor"] for t in terms],[["B",str(other)],["R",str(time)],["B","6"]])
            self.assertEqual(list(map(lambda a:F(a["coefficient"]),terms)),
                             [z[j],F(6**4)/(z[j]*cap*other**2),-2])
            expanded = {tuple(t["offset"]):F(t["coefficient"]) for t in out["one_copy_raw_objectives"][j]}
            expected = {}
            for item in terms:
                name,delay = item["factor"]
                for raw in out["raw_pair_stencils"][name][delay]:
                    point = tuple(raw["offset"])
                    expected[point] = expected.get(point,0)+F(item["coefficient"])*F(raw["coefficient"])
            self.assertEqual(expanded,{p:v for p,v in expected.items() if v})

    def test_raw_four_axis_stencil(self):
        out = tool.energy_casimir_slab(4,8,0,2,spacing=1,buffer=1)
        # Evaluate on a Euclidean time exponential and a spatial Fourier mode at momentum pi.
        # Their centered difference eigenvalues are 1/2 and -4, respectively.
        eigen = F(-7,2)
        for name,times in out["raw_pair_stencils"].items():
            for time,terms in times.items():
                value = 0
                for row in terms:
                    x,_,_,s = map(int,row["offset"])
                    value += F(row["coefficient"])*(-1 if x%2 else 1)*F(1,2)**s
                c = F(1,2)**(int(time)+1) * F(1,2)**2
                self.assertEqual(value,c*(eigen if name == "B" else (eigen-2)**2))
                self.assertEqual(sum(F(row["coefficient"]) for row in terms),0)
        with self.assertRaises(ValueError):
            tool.energy_casimir_slab(1,2,0,1,spacing=1,buffer=1)

    def test_diagonal_source_and_growing_budget(self):
        for source in ("t00","diagonal"):
            massive = tool.energy_casimir_propagation(4,1,1,0,ratio_lower=373,source=source)
            self.assertGreater(F(massive["exp_two_den_time_gap_lower_if_uniform"]),3)
            massless = lambda t: F(1,(t+1)**6)-2*F(1,(t+2)**6)+F(1,(t+3)**6)
            out = tool.energy_casimir_propagation(4,1,0,0,ratio_lower=massless(4)/massless(8),source=source)
            self.assertFalse(out["anchor_has_strict_margin"])
        r = F(2)**22
        growing = tool.energy_casimir_propagation(4,1,1,3,ratio_lower=r,growth=2,source="diagonal")
        self.assertEqual(growing["root_mean_budget_upper"],"2")
        self.assertEqual(growing["exponent_denominator"],2)
        self.assertEqual(F(growing["exp_two_den_time_gap_lower_if_uniform"]),(r*F(5,9)**8/2)**2/2**19)
        zero = tool.energy_casimir_slab(1,3,0,fit=[F(1,4)]*4+[F(1,16)]+[F(1,64)]*4)
        self.assertEqual((zero["center"],zero["mixing_budget_upper"]),("1","0"))

    def test_frozen_buffer_anchor_search_with_unmeasured_or_imprecise_middle(self):
        b = F(1,4)
        mass = [(F(1)/(s+b))**10 for s in (1,2,4)]
        early,mid,late = mass
        for unknown in (None,[late,early]):
            search = tool.energy_anchor_search(1,b,3,[[early,early],unknown,[late,late]])
            self.assertEqual(search["status"],"anchor_in_block")
            self.assertEqual(search["next_midpoint_reading"],"2")
            self.assertEqual(F(search["product_lower"]),((4+b)/(1+b))**2)
        found = tool.energy_anchor_search(1,b,3,[[x,x] for x in mass])
        self.assertEqual((found["status"],found["first_candidate_time"]),("anchor_located","1"))
        self.assertEqual(tool.energy_anchor_search(1,b,4,[[x,x] for x in mass])["status"],"no_certified_block")
        with self.assertRaises(ValueError):
            tool.energy_anchor_search(1,b,3,[[1,1],None,[2,2]])

    def test_gapless_stress_control_with_a_large_uv_anchor(self):
        b = F(1,128)
        def derivative_pair(s,n):
            # Integral of E^(7+n) against the fixed, differenced time weight.
            return factorial(7+n)*sum(f*(s+k*b)**(-8-n) for k,f in ((1,1),(2,-2),(3,1)))
        near,far = derivative_pair(1,0),derivative_pair(2,0)
        a = near/far*((1+b)/(2+b))**8
        self.assertLess(F("3.8211316153"),a)
        self.assertLess(a,F("3.8211316154"))
        located = tool.energy_anchor_search(1,b,F(19,5),[[near,near],[far,far]])
        self.assertEqual(located["status"],"anchor_located")
        s = F(200)
        c = derivative_pair(s,0)
        p = F(2,9)*derivative_pair(s,2)/c
        d = F(8,99)*derivative_pair(s,4)/c
        cap = F(3196,99)
        self.assertEqual(cap,12*13*F(8,99)/F(2,9)-10*11*F(2,9))
        self.assertLess(abs(s*s*(d-p*p)/p-cap),F(1,100))


class LongDistanceOverlapTests(unittest.TestCase):
    def test_optimal_positive_row_correction_and_scope(self):
        result=tool.positive_row_correction({"a":-5,"b":3},{"a":1,"b":1},{"a":2,"b":1})
        self.assertEqual(result,(5,13,8))
        self.assertEqual(tool.positive_row_correction({"a":2},{"a":1},{"a":3}),(0,6,6))
        self.assertEqual(tool.positive_row_correction({"a":-1},{"b":1},{"a":1,"b":1}),(0,1,1))
        with self.assertRaises(ValueError):
            tool.positive_row_correction({"a":2},{"b":1},{"a":1})

    def test_windows_compile_the_correct_nonconsecutive_recursion(self):
        out = tool.ward_window_rows([0,2,3],F(1,4),scale=64)
        self.assertEqual(out["scope"],"finite_vacuum_targets_only")
        first, second = out["rows"]
        self.assertEqual((first["time_multiplier"], F(first["cap"])), (4,F(128)))
        self.assertEqual(second["time_multiplier"],2)
        for i, row in enumerate(out["rows"]):
            j, end, k = row["from_level"], row["to_level"], row["time_multiplier"]
            cap = F(row["cap"])
            self.assertEqual(cap*64*(i+2)*2**(5*end), (64*(i+1)*2**(5*j))**k)
            raw = {int(t):F(v) for t,v in row["raw_W_coefficients"].items()}
            coeff = {int(t):F(v) for t,v in row["C_coefficients"].items()}
            x = F(3,5)
            self.assertEqual(sum(v*x**t for t,v in raw.items()),
                             x*(1-x)**2*sum(v*x**t for t,v in coeff.items()))
        self.assertFalse(tool.ward_window_rows([0,1],1,scale=1)["rows"][0]["cap_allows_a_positive_spectrum"])
        with self.assertRaises(ValueError):
            tool.ward_window_rows([0,2,1],1)

    def test_ward_rows_critical_tail_and_hidden_continuum(self):
        levels = [0,1,6]
        times = {0,*[2**(j+k) for j in levels for k in range(3)]}
        mass = {s:[F(1,2)**s]*2 for s in times}
        out = tool.ward_ir_rows(levels,readings=mass,cycle=[2,F(1,2)])
        self.assertTrue(all(row["status"]=="level_proved_from_bounds" for row in out["rows"]))
        for row in out["rows"]:
            self.assertEqual((row["product_ratio_lower"],row["product_ratio_upper"]),("1","1"))
            trial = row["linear_trials"][0]
            self.assertLessEqual(F(trial["row_upper"]),0)
            raw = sum(F(x)*F(1,2)**int(t) for t,x in trial["raw_W_upper_target"].items())
            self.assertEqual(raw,F(trial["row_upper"])*F(1,8))
        last = next(row for row in out["rows"] if row["level"]==6 and row["family"]=="overlap")
        self.assertEqual(F(last["exp_s_times_source_edge_lower_if_overlap_tail"]),2**26)
        s=2**20
        gapless={i:[F(1,(1+i)**6)]*2 for i in (0,s,2*s,4*s)}
        rows=tool.ward_ir_rows([20],readings=gapless)["rows"]
        self.assertTrue(all(row["status"]=="level_excluded_from_bounds" for row in rows))
        harmonic=tool.ward_ir_rows([1],harmonic=True)["rows"]
        self.assertEqual(F(harmonic[0]["cap"]),96)
        self.assertEqual(F(harmonic[1]["cap"]),F(176,3))
        for bad in ([2],[0,2]):
            with self.assertRaises(ValueError):
                tool.ward_ir_rows([1],cycle=bad)

    def test_thermal_scope_and_nonnegative_return_branch(self):
        report=tool.ward_ir_rows([0,2],origin=1,prefactor=32,rulers=[F(1,64),1],thermal_period=12)
        self.assertIsNone(report["tail_implication"])
        for row in report["rows"]:
            if row["level"]==2:
                self.assertEqual(row["status"],"outside_separated_thermal_circle")
                continue
            self.assertTrue(row["linear_trials"][0]["reverse_branch_nonnegative_on_X_ge_one"])
            self.assertFalse(row["linear_trials"][1]["reverse_branch_nonnegative_on_X_ge_one"])

    def test_interpolate_action_and_reassemble_channels(self):
        out=tool.ir_action_budget(5,[0,0,0],[[1,1,3,1],[2,0,1,0]])
        self.assertTrue(out["implies_positive_edge_if_uniform"])
        self.assertEqual(out["distance_power_upper"],"5")
        self.assertFalse(tool.ir_action_budget(5,[0,5,1],[[1,0,0,F(1,100)]])["implies_positive_edge_if_uniform"])
        self.assertTrue(tool.ir_action_budget(5,[0,4,0],[[1,0,0,99]])["implies_positive_edge_if_uniform"])
        w=[F(2,3),F(1,3)]; c=[F(1,4),F(1,8)]
        mix=sum(wi*ci for wi,ci in zip(w,c))
        posterior=[wi*ci/mix for wi,ci in zip(w,c)]
        combined=tool.ir_channel_envelope(w,[1,1],posterior)
        self.assertEqual(F(combined["with_measured_channel_shares_upper"]),sum(wi*ci**2 for wi,ci in zip(w,c))/mix**2)
        self.assertEqual(combined["mixed_overlap_upper"],"3")

    def test_electric_haar_and_disconnected_cancellation(self):
        # Independent Haar transports on the two unshared staples have covariance I/4.
        # For these quadratic averages their axes can use the uniform signed coordinate basis.
        total=sum(F((2*(a==u)*(b==u))**2,64) for a,b,u in product(range(4),repeat=3))
        singlet=sum(F((a==b)**2,64) for a,b in product(range(4),repeat=2))
        self.assertEqual((total,singlet,total-singlet),(F(1,4),F(1,16),F(3,16)))
        x=F(1,7)
        dressing=(1+x)/(2*(1-x))
        for y in (x*x,F(1,21),F(1,49**2)):
            for k in (0,1,3,8):
                # Differentiate the k transfer factors separately before normalizing the angle.
                direct=(y**k/x**k-1)*dressing+sum(y**i*x**(k-i-1) for i in range(k))*(x+y)/(2*x**k)
                analytic=(1-(y/x)**k)*(y-x*x)/((x-y)*(1-x))
                self.assertEqual(direct,analytic)
                if y==x*x: self.assertEqual(direct,0)

    def test_electric_response_from_independent_bessel_series(self):
        beta=F("2.299188")
        def bessel(order):
            return sum((beta/2)**(2*k+order)/(factorial(k)*factorial(k+order)) for k in range(18))
        r,q=bessel(2)/bessel(1),bessel(3)/bessel(1)
        x=r**4
        modes=[q**4,r**6,r**6*q]
        pole=lambda y:(x+y)/(2*(x-y))
        j=(pole(modes[1])+3*pole(modes[2])-4*pole(x*x))/16
        for channel,neighbors,mult in (("mixed",20,32),("shear",12,0),("scalar",24,0)):
            for k in (0,2,None):
                out=tool.electric_overlap_response(beta,channel,k)
                coeff=[]
                for y in modes:
                    extra=(1-(y/x)**k)**2 if k is not None else 1
                    wt=(y/x)*((1-y)*(1+y)/((1-x)*(1+x)))**2
                    coeff.append(wt*extra*(pole(y)-pole(x*x))**2)
                second=coeff[0]/4+F(neighbors,16)*(coeff[1]+3*coeff[2])
                for name,actual in (("log_overlap_lambda_squared_coefficient",second),
                                    ("log_transfer_scalar_minus_shear_lambda_squared_coefficient",12*j),
                                    ("limiting_log_overlap_lambda_fourth_coefficient_divided_by_lag_squared",mult*j*j)):
                    l,u=map(F,out[name])
                    self.assertLessEqual(l,actual)
                    self.assertLessEqual(actual,u)
        out=tool.electric_overlap_response(2,"shear",0)
        self.assertEqual(out["log_overlap_lambda_squared_coefficient"],["0","0"])


class InventoryTests(unittest.TestCase):
    def test_sparse_stage_numbers_keep_cited_tools_separate_from_reviewed_cards(self):
        rows = [{"id": "七", "scope": "模型", "paths": ["a.md"]},
                {"id": "一百五十六", "scope": "总体", "paths": ["b.md"]}]
        notes = {"a.md": {"cards": ["sample"], "related": [], "code": []},
                 "b.md": {"cards": [], "related": ["sample"], "code": []}}
        catalog = {"cards": {"sample": {"code": [], "open": "真实热核"}},
                   "routes": {"test": {"check": "sample", "need": "物理厚度"}}}
        latest = library.stage_tools(catalog, notes, rows)
        self.assertEqual(latest, library.stage_tools(catalog, notes, rows, "156"))
        self.assertEqual(latest["cards"], {})
        self.assertEqual(latest["cited_cards"], ["sample"])
        self.assertEqual(latest["awaiting_card"], ["b.md"])
        self.assertEqual(latest["routes"]["test"]["basis"], "由稿件引用找到的候选")
        self.assertEqual(library.stage_tools(catalog, notes, rows, "七")["routes"]["test"]["basis"],
                         "本阶段工具卡")
        with self.assertRaisesRegex(ValueError, "没有登记"):
            library.stage_tools(catalog, notes, rows, "2")
        catalog["routes"]["test"]["stage_groups"] = [[120, 140, "换圆代价"]]
        sparse = library.stage_tools(catalog, notes, rows, "一百三十")
        self.assertFalse(sparse["in_stage_table"])
        self.assertEqual(sparse["cards"], {})
        self.assertEqual(sparse["routes"]["test"]["basis"], "按主索引摘要编排")
        self.assertEqual(library.stage_tools(catalog, notes, rows, "156")["routes"], {})
        notes["a.md"]["stages"] = ["一百三十"]
        notes["b.md"]["local"] = {"a.md": "上一步"}
        late = library.stage_tools(catalog, notes, rows, "156")
        self.assertEqual(late["routes"]["test"]["basis"], "由稿件引用找到的候选")

    def test_new_draft_gets_cross_references_without_changing_curated_revision(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            here = root / "math_tools"
            here.mkdir()
            (root / "README.md").write_text("| 一百零五 | [甲](a.md) | 有限谱 |")
            note = root / "a.md"
            note.write_text("# 甲\n")
            (here / "catalog.json").write_text(json.dumps({
                "sources": {}, "cards": {"a": {"notes": ["a.md"], "code": []}}}))
            old = library.digest(note.read_bytes())
            (here / "revisions.json").write_text(json.dumps({"a.md": old}))
            with patch.multiple(library, ROOT=root, HERE=here, CATALOG=here / "catalog.json"):
                cards, notes, stages = library.inventory()
                self.assertEqual(cards["cards"]["a"]["changed"], [])
                self.assertEqual(stages[-1]["id"], "一百零五")
                (root / "new.md").write_text("# 乙\n\n来自[甲](a.md#新节)。")
                note.write_text("# 甲\n\n## 新节\n")
                cards, notes, _ = library.inventory()
                self.assertEqual(cards["cards"]["a"]["changed"], ["a.md"])
                self.assertEqual(notes["new.md"]["related"], ["a"])
                self.assertIn("new.md", notes["a.md"]["cited_by"])
                self.assertEqual(json.loads((here / "revisions.json").read_text())["a.md"], old)


class ReleaseTests(unittest.TestCase):
    def test_new_card_and_dependent_route_stay_local(self):
        catalog = {
            "cards": {"known": {"refs": ["paper"]}, "candidate": {"refs": ["preprint"]}},
            "routes": {"usable": {"cards": ["known"]}, "next": {"cards": ["known", "candidate"]}},
            "sources": {"paper": [], "preprint": []},
        }
        pending = release.select_public_methods(catalog, {"methods/known.md"})
        self.assertEqual(pending, ["methods/candidate.md"])
        self.assertEqual(list(catalog["cards"]), ["known"])
        self.assertEqual(list(catalog["routes"]), ["usable"])
        self.assertEqual(list(catalog["sources"]), ["paper"])

    def test_update_checks_files_removed_from_intermediate_history(self):
        with TemporaryDirectory() as temp:
            repo = Path(temp)
            command = release.command

            def here(args, **kw):
                return command(args, cwd=repo, **kw)

            def commit():
                here(["git", "add", "-A"])
                here(["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                      "commit", "-qm", "fixture"])
                return here(["git", "rev-parse", "HEAD"]).stdout.strip()

            with patch.object(release, "command", side_effect=here):
                here(["git", "init", "-q"])
                (repo / "method.md").write_text("initial")
                base = commit()
                allowed = release.tree_paths(base)
                (repo / "method.md").write_text("verified update")
                good = commit()
                release.check_update_history(base, base, good, allowed)
                candidate = repo / "new-method.md"
                candidate.write_text("local candidate")
                commit()
                candidate.unlink()
                head = commit()
                self.assertEqual(release.tree_paths(head), allowed)
                with self.assertRaisesRegex(RuntimeError, "new-method.md"):
                    release.check_update_history(base, good, head, allowed)
                with self.assertRaisesRegex(RuntimeError, "分叉"):
                    release.check_update_history(base, good, base, allowed)

    def test_unconfigured_monitor_and_local_only_mode_keep_remote_idle(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            target, receipt, catalog = (root / n for n in ("target", "receipt", "catalog"))
            target.write_text('{"name":"example","owner":"test"}')
            catalog.write_text('{"cards":{},"routes":{},"sources":{}}')
            with patch.multiple(release, STATE=root, TARGET=target, RECEIPT=receipt, CATALOG=catalog), \
                    patch.object(release, "payload", return_value=({}, "hash")), \
                    patch.object(release, "local_commit", return_value="head"), \
                    patch.object(release, "publish") as publish:
                self.assertNotIn("error", release.sync(force=True, automatic=True))
                target.write_text('{"name":"example","owner":"test","updates_from":"base"}')
                with patch.object(release, "tree_paths", return_value={"README.md"}):
                    self.assertNotIn("error", release.sync(force=True, local_only=True))
                publish.assert_not_called()


if __name__ == "__main__":
    unittest.main()
