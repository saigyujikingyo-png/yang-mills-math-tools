"""Recompute the two matched Wilson third-block bounds from their short-circle event."""
import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path

from scalar.paired_survival_matched_bounds import decimal, finite_cap, orbit_factor, power_upper, slope_at_cut


def matched_bounds(row):
    period = F(16, 3)
    purity = F(row["ordinary_purity_lower"])
    alpha = (1 - F(row["axis_seam_lower"])) / 12
    cap = min(finite_cap(alpha, purity, period), F(row["packed_group_ratio_upper"]))
    e1, e2, e3 = (slope_at_cut(cap, cut) for cut in [F(1), F(5, 3), F(7, 3)])
    late = e3 * orbit_factor(4*alpha/purity, period, F(7, 3))
    predecessor = (power_upper(purity, F(-5, 16)) + e1 + 2*e2) / 4
    cross = F(5, 6)*e3**2 + F(25, 144)*e3*predecessor
    loss = max(F(0), 1-(1+4*late)**2/4, F(3, 4)-4*(2*cross+late**2))
    # A single axis of order three has ordinary nontrivial character weight (1-R_x)/3.
    gamma = 4*alpha/purity
    norm = min(F(1), (1+power_upper(gamma, F(2, 3)))/2)
    return {"side": row["side"], "calibration_ratio_upper": decimal(cap, True),
            "middle_cross_upper": decimal(cross, True), "late_amplitude_upper": decimal(late, True),
            "third_conditional_loss": [decimal(loss, False), "0.750000000000"],
            "quotient_block_norm_over_vacuum_upper": decimal(norm, True)}


def common_three_boxes(directory):
    archive = json.loads((directory/"mixed_paired_expansion.json").read_text(), parse_float=F)
    data_dir = directory / "mixed_paired_expansion_data"
    hashes = {name: sha256((data_dir/name).read_bytes()).hexdigest() for name in archive["raw_files_sha256"]}
    joined_hash = sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    if hashes != archive["raw_files_sha256"] or joined_hash != archive["raw_set_sha256"]:
        raise ValueError("The archived expansion ladders do not match the shared calibration.")
    family = archive["three_boxes_union_family"]
    result = {}
    # Take outward decimal endpoints of the reported shared working event.
    scale = 10**9
    for key in ("matched_3", "matched_6", "expanded"):
        row = family[key]
        if key == "expanded":
            order, macro_over_n = 6, F(2, 3)
            purity = F(floor(row["purity_lower"]*scale), scale)
            shift = F(floor(row["axis_lower"]*scale), scale)
            gamma = 2*(1-shift)/purity
        else:
            order, macro_over_n = 3, F(4, 3)
            side = row["side"]
            data = json.loads((directory/"mixed_paired_matched_data"/f"l{side}.json").read_text(), parse_float=F)
            xi_upper = F(ceil(row["xi"]*scale), scale)
            alpha_lower = F(floor(data["character_weight_upper"]*scale), scale)
            # The joint calibration defines xi = this reported alpha / its purity floor.
            purity, gamma = alpha_lower/xi_upper, 4*xi_upper
        norm = (1+power_upper(gamma, macro_over_n))/2
        assert norm <= F(656, 1000) and order/purity <= 38
        result[key] = {"norm_upper": decimal(norm, True), "initial_cost_upper": decimal(order/purity, True)}
    return {"raw_expansion_sha256": archive["raw_set_sha256"], "boxes": result,
            "original_21_blocks_survival_upper": decimal(38*F(656, 1000)**20, True)}


if __name__ == "__main__":
    source = Path(__file__).with_name("paired_survival_matched_bounds.json")
    archive = json.loads(source.read_text())
    print(json.dumps({"raw_ladders_sha256": archive["original_ladders_sha256"],
                      "event_nominal_failure": archive["input_event_nominal_failure"],
                      "rows": [matched_bounds(row) for row in archive["rows"]],
                      "common_event": common_three_boxes(source.parent)}, indent=2))
