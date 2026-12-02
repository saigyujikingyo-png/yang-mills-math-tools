"""Check capped pair scores on the main study's finite Gauss-projected Z2 model.

Run from the project root with python3 -B math_tools/check_paired_wilson.py.
The transfer calculation uses floating point. The toolbox regression suite also
enumerates trivalent draws using exact rational probabilities.
"""

import json
import sys
from fractions import Fraction
from math import comb, prod
from pathlib import Path

import numpy as np

from tool import offcenter_block, paired_count_scores, tilt_blocks

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scalar.mixed_odd_paired_blocks import norm
from scalar.mixed_odd_replica import arm, z2_wilson


def enumerate_arm(plus, minus, draws):
    """Average the implemented count statistics over all multinomial outcomes."""
    zero = 1 - plus - minus
    if min(plus.min(), minus.min(), zero.min()) < -2e-12:
        raise ArithmeticError("Invalid trivalent proposal probabilities")
    masses = np.zeros((3,) + plus.shape)
    for i in range(draws + 1):
        for j in range(draws - i + 1):
            k = draws - i - j
            probability = comb(draws, i) * comb(draws-i, j) * plus**i * minus**j * zero**k
            scores = np.asarray(paired_count_scores([i, j, k]), dtype=float)
            masses += scores[:, None, None] * probability
    return masses


def check():
    data = ROOT / "scalar/mixed_odd_paired_blocks.json"
    reference = json.loads(data.read_text())["z2_circles"]["8"]
    transfer, shifts, _ = z2_wilson()
    t = np.asarray(transfer, dtype=float)
    t /= np.linalg.eigvalsh(t)[-1]
    live = [arm(t, shifts, r)[0] for r in range(3)]
    results = []
    for b, expected in zip(range(2, 5), reference, strict=True):
        step = np.linalg.matrix_power(t, b)
        rest = np.linalg.matrix_power(t, 4-b)
        before = [t @ f for f in live]
        source = [arm(step, shifts, r) for r in range(3)]
        live = [(c + d**2/c)/2 for c, (_, d) in zip(before, source)]
        normalizer = norm(before, rest)
        signed = [d for _, d in source]
        cross = norm(signed, rest) / normalizer
        middle = rest.T @ rest
        drift = 0.
        for c, d in zip(before, signed):
            for active, amplitude in zip(c.T, d.T):
                bias = amplitude/active
                weights = middle * active[:,None] * active[None,:]
                drift += np.sum(weights * (bias[:,None]-bias[None,:])**2)
        drift /= normalizer
        conflict = (1-cross)/2 - drift/4
        np.testing.assert_allclose(conflict, expected["mean_conflict"], atol=4e-13, rtol=0)
        exact_transfer = norm(live, rest) / normalizer
        np.testing.assert_allclose(exact_transfer, expected["envelope_ratio"], atol=3e-13, rtol=0)
        prev_lower, prev_upper = 0, 1
        for n in (2, 4, 8):
            sums = [[], [], []]
            for c, (s, d) in zip(before, source):
                averaged = enumerate_arm((c+d)/(2*s), (c-d)/(2*s), n)
                for terms, mass in zip(sums, averaged):
                    terms.append(mass * s)
            active, lower, upper = (norm(terms, rest)/normalizer for terms in sums)
            np.testing.assert_allclose(active, 1, atol=3e-13, rtol=0)
            tol = 3e-12
            assert prev_lower-tol <= lower <= exact_transfer+tol
            assert exact_transfer-tol <= upper <= prev_upper+tol
            results.append({"slice": b, "draws": n, "lower": lower,
                            "transfer_ratio": exact_transfer, "upper": upper,
                            "cross_moment": cross, "squared_drift": drift, "conflict": conflict})
            prev_lower, prev_upper = lower, upper
    return results


def check_tilts():
    """Tilt whole finite circles by the known label overlap on each interface."""
    cases = json.loads((ROOT / "scalar/mixed_character_blocks.json").read_text())
    transfer, shifts, _ = z2_wilson()
    t = np.asarray(transfer, dtype=float)
    t /= np.linalg.eigvalsh(t)[-1]
    tags = list(shifts)
    shifted = [tags.index(((x+1) % 3, y)) for x, y in tags]
    results = []
    for case in cases:
        steps, blocks = case["k"], case["J"]
        block = np.linalg.matrix_power(t, steps)
        kernels = np.stack([block[:, shifts[g]] for g in tags])
        base = kernels.mean(axis=0)
        overlap = np.minimum(kernels, kernels[shifted]).mean(axis=0) / base
        levels = []
        for j in range(blocks+1):
            start = Fraction(j, 2*blocks)
            tilted = base * np.exp(-float(start)*overlap)
            rest = np.linalg.matrix_power(tilted, blocks-1)
            mass = np.sum(tilted * rest.T)
            mean = np.sum(overlap * tilted * rest.T) / mass
            if j == 0:
                original_mass = mass
                np.testing.assert_allclose(mean, case["mean_overlap"], atol=5e-13, rtol=0)
            if j != blocks:
                # The transfer check is numerical. Exact rational arithmetic starts at this input.
                lo = Fraction(int(np.floor(mean * 10**8)), 10**8)
                levels.append({"s": start, "h": Fraction(1, 2), "mean_lower": lo})
        certificate = tilt_blocks(levels, blocks)
        bound = prod(Fraction(term["factor"])**term["power"] for term in certificate["ratio_upper_product"])
        transform = mass / original_mass
        assert case["positive_product"] <= transform + 3e-12
        assert transform <= float(bound) + 3e-12
        results.append({"steps": steps, "blocks": blocks, "laplace_ratio": transform,
                        "product_upper": float(bound),
                        "per_block_log_rate_lower": float(Fraction(certificate["per_block_log_rate_lower"]))})
    return results


def check_wilson_circle():
    """Use only the existing ordinary-law working interval for a single tilt."""
    archive = ROOT / "scalar/mixed_character_overlap_data/summary.json"
    data = json.loads(archive.read_text())
    results = []
    for name, period in data["periods"].items():
        blocks = int(name)
        record = period["combined"]
        usual_lower = Fraction(str(record["primary_working_intervals"][data["columns"].index("A")][0]))
        summary = tilt_blocks([{"s": 0, "h": Fraction(blocks,2), "mean_lower": usual_lower}], blocks)
        upper = Fraction(summary["ratio_upper_product"][0]["factor"])
        observed = record["tilt"]
        results.append({"spatial_side": data["L"], "steps": blocks,
                        "one_level_upper_from_ordinary_working_bound": float(upper),
                        "measured_laplace_working_interval": observed["working_intervals"][0],
                        "rate_from_terminal_tilt_working_lower": observed["lower_log_sector_ratio_per_step_from_tilt"]})
    return results


def check_terminal_identity():
    records = json.loads((ROOT / "scalar/mixed_odd_paired_terminal.json").read_text())
    results = []
    for item in records:
        upper = Fraction(str(item["terminal_u_upper"]))
        floor = Fraction(str(item["previous_envelope_over_W_lower"]))
        terminal = offcenter_block(min(Fraction(1),upper/floor), energy_upper=Fraction(0))
        np.testing.assert_allclose(float(Fraction(terminal["mismatch_lower"])),
                                   item["last_mismatch_lower"], atol=1e-13, rtol=0)
        if item["side"] == 2 and item["period"] == 8:
            means = [Fraction(str(v)) for v in item["mismatch_lowers"]]
            np.testing.assert_allclose(float(sum(means)/len(means)), item["mean_mismatch_lower"], atol=1e-13, rtol=0)
            results.append({"side": 2, "period": 8, "consecutive_working_lowers": list(map(float,means)),
                            "mean_working_lower": item["mean_mismatch_lower"]})
        if item["side"] == 6 and item["unit_blocks"] == 2:
            plan = offcenter_block(upper, target=Fraction(1,10))
            results.append({"period": item["period"],
                            "terminal_mismatch_working_lower": item["last_mismatch_lower"],
                            "first_noncentral_drift_needed_for_10_percent":
                                float(Fraction(plan["max_drift_upper"]))})
    return results


if __name__ == "__main__":
    print(json.dumps({"paired_blocks": check(), "character_tilts": check_tilts(), "su2_working": check_wilson_circle(), "terminal": check_terminal_identity()}, indent=2))
