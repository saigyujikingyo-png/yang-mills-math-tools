#!/usr/bin/env python3
"""Complete continuous SU(2) cycle native+MR1 interval validation, zero ETD.

Reuses the frozen ETD36 rational Bessel enclosures and interval arithmetic.
No magnetic plaquette occurs in this four-link cycle control. The one global
electric Z2 has both even/odd sectors; it is not an eight-sector 3D torus.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
OLD = BASE / "etd36-low-energy-residual-20261208" / "thermal_checks"
HELPER = OLD / "rigorous_su2_intervals.py"
INPUT = OLD / "SU2-INTERVALS.json"
spec = importlib.util.spec_from_file_location("pk39_su2_interval_helper", HELPER)
mod = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)
I = mod.I


def read_i(rec):
    return I(F(rec["lower"]), F(rec["upper"]))


def run():
    inherited = json.loads(INPUT.read_text())
    rows = []
    for bundle in inherited["bessel_series"]:
        beta = F(bundle["beta"])
        coeffs = [read_i(c["c_n"]) for c in bundle["coefficient_intervals"]]
        cutoff = len(coeffs) - 1
        power = 8  # Four kinetic links, same N=2 as the inherited short-time test.
        traces = {r: I.point(0) for r in (1, 2, 3)}
        grams = {s: {r: I.point(0) for r in (1, 2, 3)} for s in (0, 1)}
        for n, cn in enumerate(coeffs):
            for r in (1, 2, 3):
                ar = cn ** (power * r)
                traces[r] += ar
                if mod.character_square(n):
                    grams[n % 2][r] += ar
        tails = {}
        for r in (1, 2, 3):
            tail, record = mod.tail_bound(beta, cutoff, power * r)
            tails[r] = record
            traces[r] += tail
            for s in (0, 1):
                # Full tail used separately for each parity is conservative.
                grams[s][r] += tail
        mu = {s: grams[s][2] / grams[s][1] for s in (0, 1)}
        remainder_trace = traces[1] - mu[0] - mu[1]
        assert remainder_trace.hi >= 0, "negative complete residual upper bound rejected"
        tau = remainder_trace.hi
        neutral_rayleigh = grams[0][3] / grams[0][2]
        uodd_raw = grams[1][3] / grams[1][2] - mu[1]
        assert uodd_raw.hi >= 0
        uodd = I(max(F(0), uodd_raw.lo), uodd_raw.hi)
        disc = (mu[1] - tau).square() + 4 * mu[1] * uodd
        root = (mu[1] + tau + disc.sqrt()) / 2
        x = mod.up(max(tau, root.hi) + F(1, 10 ** 30))
        c = x - tau
        t, b, j = (grams[1][r] for r in (1, 2, 3))
        charged_pencil = j + c * b - b.square() / t - x * c * t
        charged_pass = charged_pencil.hi < 0
        rayleigh_pass = neutral_rayleigh.lo > x
        qbound = I.point(x) / neutral_rayleigh
        # Complete independent physical eigenvalue check, no all-spin monotonicity assumed.
        for n in range(2, cutoff + 1):
            assert coeffs[n].hi < coeffs[1].lo
        assert F(tails[1]["first_coefficient_upper"]) < coeffs[1].lo
        true_q = coeffs[1] ** power
        assert true_q.hi < 1
        assert true_q.lo <= qbound.hi
        old_row = next(r for r in inherited["certificates"]
                       if F(r["beta"]) == beta and r["block_steps_N"] == 2)
        passed = charged_pass and rayleigh_pass and qbound.hi < 1
        assert passed, "complete native Schur certificate did not pass at stipulated row"
        rows.append({
            "beta": str(beta), "N": 2, "cycle_links": 4,
            "nodes": ["pi/3", "2pi/3"],
            "actual_electric_sectors": ["even", "odd"],
            "native_rank": 2, "character_cutoff": cutoff,
            "native_eigenvalue_even": mu[0].record(),
            "native_eigenvalue_odd": mu[1].record(),
            "complete_positive_residual_trace": remainder_trace.record(),
            "tau_upper": mod.fixed(tau),
            "neutral_rayleigh": neutral_rayleigh.record(),
            "charged_low_residual": uodd.record(),
            "x": mod.fixed(x), "charged_sharp_pencil": charged_pencil.record(),
            "certified_q": qbound.record(), "true_q": true_q.record(),
            "native_schur_pass": passed,
            "inherited_TC4_pass": old_row["gate_q_less_than_one"],
            "inherited_TC4_q": old_row["certificate_q"],
            "representation_tails": tails,
        })
    return {
        "status": "EXACT-FINITE-CERTIFICATE_WITH_COMPLETE_CONTINUOUS_TAILS",
        "scope": "Actual continuous Haar SU2 four-link Gauss cycle, full infinite physical character spectrum; no spatial magnetic plaquette; not 4D Wilson",
        "new_ETD_event_count": 0,
        "grid_digits": mod.DIGITS,
        "inherited_helper_sha256": hashlib.sha256(HELPER.read_bytes()).hexdigest(),
        "inherited_input_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
        "certificates": rows,
        "limits": [
            "One-cycle true electric group is Z2; eight-sector torus theorem is analytic PK1--PK5.",
            "Every positive spectral tail is enclosed, not omitted by a representation cutoff.",
            "Same beta, nodes and N=2 as TC4 comparison; no time extension is hidden.",
            "Finite beta grid is not a refinement-uniform continuum claim.",
            "Displays use floats only after exact Fraction interval acceptance.",
        ],
    }


if __name__ == "__main__":
    result = run()
    result["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE / "NATIVE-SU2-CYCLE.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": result["status"], "new_ETD_event_count": 0,
                     "display_only": [{"beta": r["beta"], "native_q": r["certified_q"]["display_midpoint"],
                                       "TC4_q": r["inherited_TC4_q"]["display_midpoint"],
                                       "true_q": r["true_q"]["display_midpoint"],
                                       "pass": r["native_schur_pass"]}
                                      for r in result["certificates"]]}, indent=2))
