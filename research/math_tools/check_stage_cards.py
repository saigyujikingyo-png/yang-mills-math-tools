"""Read-only exact controls and saved certificates for stages 323 through 328."""

import argparse
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from scalar.uv_rest_anchor import anchor_ratio, starting_variance

from math_tools.library import CARD_REVIEW, inventory, stage_tools


def point_anchor():
    a = F(1, 32)
    adjusted = anchor_ratio(8, 1, a) * ((1 + a) / (2 + a))**8
    assert F(33727, 10000) < adjusted < F(33728, 10000)
    return {"gapless_corrected_point_anchor": float(adjusted)}


def rest_anchor():
    # W(t) = t^-5 is the Laplace transform of m^4 dm / 24. In terms of
    # dβ = 2m dμ the low inverse moment is ∫_0^1 m dm / 12.
    value = anchor_ratio(5, 1, F(1, 32))
    assert F(10417, 100) < value < F(104171, 1000)
    return {"gapless_rest_anchor": float(value), "beta_low_inverse_moment": str(F(1, 24))}


def variance_floor():
    # For the same b, set s/b to 32 at the start and 4096 at the late time.
    start = starting_variance(5, 1, F(1, 32))
    late = starting_variance(5, 1, F(1, 4096))
    assert start < F(13, 2) < F(699, 100) < late < 7
    return {"start_scaled_variance": float(start), "late_scaled_variance_same_b": float(late)}


def endpoint_failure():
    # For C(s)=2^-s+2^9·4^-s, divide the variance by (log 2)^2.
    def scaled_variance(s):
        ratio = F(2)**(9 - s)
        return s*s*ratio/(1 + ratio)**2

    # Integral bounds for log 2 from the lower rectangle and upper trapezoid.
    endpoints_upper = max(scaled_variance(s) for s in (1, 17)) * F(3, 4)**2
    center_lower = scaled_variance(9) * F(1, 2)**2
    assert endpoints_upper < 1 < center_lower
    return {"endpoints_below": str(endpoints_upper), "midpoint_above": str(center_lower)}


def ward_tail():
    from scalar import ward_overlap_checks

    ward_overlap_checks.check()
    return {"harmonic_and_two_level_thermal_controls": True}


def wilson_overlap():
    from scalar.ward_overlap_attack.attack import anchored_control, gapless_tail
    from scalar.ward_overlap_attack.local_sd import objective_for, primal_certificate

    data = Path(__file__).resolve().parents[1] / "scalar" / "ward_overlap_attack"
    archive = json.loads((data / "rows.json").read_text())
    rows = archive["rows"]
    valid = [r for r in rows if r["two_strictly_free_arcs"]]
    opposite = [r for r in valid if r["full_bare_Wilson_certificate"]
                ["strictly_opposite_for_nonzero_energy_difference_weight"]]
    assert (len(rows), len(valid), len(opposite)) == (117, 71, 14)
    assert all(s["all_rulers_on_these_times"]["origin_strictly_interior"]
               for s in archive["sources"].values())
    folded = [r for r in opposite if (r["circumference_ell"], r["kind"], r["j"], r["cap"], r["z"])
              == (12, "curvature", 0, "64", "1/16")]
    assert len(folded) == 2
    assert all(r["thermal_folded_C_coefficients"] == {"2": "1/8", "3": "1"} for r in folded)
    controls = archive["gapless_control"]
    assert anchored_control() == controls["additional_104_anchor_gapless_control"]
    assert gapless_tail() == controls["dyadic_vacuum_products_through_j8"]

    compressed = (data / "local_loop_certificates.json.gz").read_bytes()
    assert sha256(compressed).hexdigest() == json.loads((data / "local_loops.json").read_text())["gzip_sha256"]
    certificates = json.loads(gzip.decompress(compressed))
    assert len(certificates) == 8
    for case in certificates:
        objective = objective_for(case["reader"], {int(k): F(v) for k, v in case["raw_W_coefficients"].items()})
        assert objective["objective_by_loop"] == case["objective"]["objective_by_loop"]
        assert primal_certificate(objective, case["dual"]) == case["primal"]
    return {"rows": len(rows), "two_free_arcs": len(valid), "strict_thermal_obstructions": len(opposite),
            "signed_gapless_controls": True, "exact_single_site_certificates": len(certificates)}


CHECKS = {323: point_anchor, 324: rest_anchor, 325: variance_floor, 326: endpoint_failure,
          327: ward_tail, 328: wilson_overlap}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=int, choices=CHECKS, nargs="?")
    args = parser.parse_args()
    catalog, notes, stages = inventory()
    result = {}
    for stage in (args.stage,) if args.stage is not None else CHECKS:
        item = stage_tools(catalog, notes, stages, str(stage))
        cards = [v for k, v in item["cards"].items() if catalog["cards"][k].get("stage") == stage]
        assert not item["awaiting_card"] and len(cards) == 1, stage
        assert all(cards[0].get(field) for field in CARD_REVIEW), stage
        result[stage] = CHECKS[stage]()
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
