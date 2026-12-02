"""Compile and certify the fifth-time thermal inequality in the original joint dictionary."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as F

from scalar.energy_range_loop_bound import round_up
from scalar.ir_two_link_window import moment_twins
from scalar.thermal_fifth_envelope import integer_time_row
from scalar.ward_overlap_attack.indirect import BETA, PERIODS, RAW
from scalar.ward_overlap_attack.indirect_thermal import combination, compile_times, dual_run
from scalar.ward_overlap_attack.shared_dictionary import HERE, pairs, read_gzip, unpack
from scalar.ward_overlap_attack.shared_joint import check_duals
from scalar.ward_overlap_attack.twin_native import AMPLITUDE, dot, full_moments, load_model


INTEGER_TIMES = {2: 7023616, 3: -18582720, 5: 15787961}
FIFTH = INTEGER_TIMES[5]
LABELS = {"M": "mixed", "E": "shear"}
LOWER = -(F(INTEGER_TIMES[2], 40) + F(INTEGER_TIMES[3], 72)) / FIFTH
CERTIFICATE = "fifth_thermal_row.certificate.json.gz"


def thermal_row(w, center=F(19, 8)):
    """Return the native inequality in the orientation row >= 0, with W5 coefficient one."""
    coefficients = integer_time_row(center)
    return combination([(F(c, coefficients[5]), w[k]) for k, c in coefficients.items()])


def check_kernel():
    """Expand the square-times-positive-polynomial certificate in increasing powers of x."""
    assert integer_time_row(F(19, 8)) == INTEGER_TIMES
    factored = [0, 1]
    for factor in ([8, -19, 8], [8, -19, 8], [109744, 230929, 258400, 230929, 109744]):
        product = [0] * (len(factored) + len(factor) - 1)
        for i, x in enumerate(factored):
            for j, y in enumerate(factor):
                product[i+j] += x*y
        factored = product
    original = [0] * len(factored)
    for k, c in INTEGER_TIMES.items():
        original[k-1] += c
        original[11-k] += c
    assert factored == original
    return original


def compile_in_dictionary(w, native, radii):
    result = {}
    cuts = []
    for channel, name in LABELS.items():
        geometrical = compile_times(name)
        for k in INTEGER_TIMES:
            assert {native(i): v for i, v in w[channel][k].items()} == geometrical[k]
        row = thermal_row(w[channel])
        word_row = {native(i): v for i, v in row.items()}
        assert word_row == thermal_row(geometrical) and row.keys() <= radii.keys()
        assert sum(row.values()) == 0
        packed = pairs(row)
        digest = hashlib.sha256(json.dumps(packed, separators=(",", ":")).encode()).hexdigest()
        label = f"fifth_thermal/{channel}"
        result[channel] = {"positive_row_label": label, "right_side": "0", "native_coefficients": packed,
                           "readout_word_counts": {str(k): len(w[channel][k]) for k in INTEGER_TIMES},
                           "native_row_size": len(row), "coefficient_sum": "0",
                           "coefficient_l1": str(sum(map(abs, row.values()))), "row_sha256": digest}
        cuts.append((label, row, F(0)))
        print("compiled", channel, len(row), digest, flush=True)
    return result, cuts


def twin_checks(cuts):
    atom_cases = moment_twins()["thermal_measures"]
    values = []
    for case in atom_cases:
        ratios = full_moments(case)
        assert ratios[2] == F(1, 40) and ratios[3] == F(1, 72)
        slack = sum(F(c, FIFTH) * ratios[k] for k, c in INTEGER_TIMES.items())
        assert slack == ratios[5] - LOWER and slack > 0
        values.append({"atoms": case["atoms"], "normalized_slack": str(slack),
                       "E_row": str(AMPLITUDE * slack), "M_row": str(2 * AMPLITUDE * slack)})
    for name in ("twin_native_certificate.json.gz", "twin_native_translated_certificate.json.gz"):
        for stored, expected in zip(read_gzip(name)["cases"], values, strict=True):
            assert stored["atoms"] == expected["atoms"]
            field = unpack(stored["nonzero_native_words"])
            for channel, (_, row, _) in zip(LABELS, cuts, strict=True):
                assert dot(row, field) == F(expected[channel + "_row"])
    return values


def algebraic_lower():
    """Dual certificate for the calibrated lower bound using the E row and three fixed readings."""
    e = F(INTEGER_TIMES[2], FIFTH)
    d = F(INTEGER_TIMES[3], FIFTH)
    return {"upper_exact": str(-LOWER), "upper_round_up": round_up(-LOWER), "offset_exact": str(-LOWER),
            "residual_word_count": 0, "raw_loop_equality_multipliers": [],
            "mirror_equality_multipliers": {"calibration_W2": str(-e/AMPLITUDE),
                                            "calibration_W3": str(-d/AMPLITUDE)},
            "positive_cut_multipliers": {"fifth_thermal/E": str(1/AMPLITUDE),
                                         "amplitude_lower": str(LOWER/AMPLITUDE)}}


def supports(raw, mirrors, radii, w, cuts, cached):
    joint = read_gzip("shared_joint_certificate.json.gz")
    layers = read_gzip("shared_transverse_certificate.json.gz")
    targets = {ch: combination([(v, w[ch][k]) for k, v in RAW.items()]) for ch in LABELS}
    for ch, t in targets.items():
        assert t == unpack(joint["readouts"][ch + "L"])
    objectives = {"L_M": targets["M"], "L_E": targets["E"],
                  "L_M+L_E": combination([(1, targets["M"]), (1, targets["E"])])}
    extra_mirrors = [(f"calibration_W{k}", combination([(1, w["E"][k]), (-ratio, w["E"][1])]))
                     for k, ratio in ((2, F(1, 40)), (3, F(1, 72)))]
    extra_cuts = [("amplitude_lower", w["E"][1], AMPLITUDE),
                  ("amplitude_upper", combination([(-1, w["E"][1])]), -AMPLITUDE)]
    fifth_target = combination([(1 / AMPLITUDE, w["E"][5])])
    calibrated = {"upper_W5_over_W1": fifth_target,
                  "upper_minus_W5_over_W1": combination([(-1, fifth_target)])}
    old = layers["support_duals"]
    old_calibrated = read_gzip("twin_native_certificate.json.gz")["support_duals"]
    projection = [(unpack(q["row"]), unpack(q["from_raw"]), q["direct"]) for q in joint["joint_projection"]]
    assert len(projection) == 3919
    result = {}
    for t, m, c, previous, tag in ((objectives, mirrors, cuts, old, "native"),
                                    (calibrated, mirrors+extra_mirrors, cuts+extra_cuts, old_calibrated, "calibrated")):
        result[tag] = {}
        for key, target in t.items():
            if cached is None:
                proposal = dual_run(target, radii, raw, projection, m, c, 2**29)
            else:
                record = cached[tag][key]
                proposal = record["new_lp_if_different"] or record["certificate"]
            options = {"archived": previous[key]}
            if key == "upper_minus_W5_over_W1":
                options["analytic_lower"] = algebraic_lower()
            options["new_lp"] = proposal
            best_key = min(options, key=lambda label: F(options[label]["upper_exact"]))
            best = options[best_key]
            record = {"selected_certificate": best_key, "certificate": best,
                      "new_lp_if_different": proposal if best_key != "new_lp" else None}
            check_duals({"selected": best, "lp": proposal}, {"selected": {key: 1}, "lp": {key: 1}},
                        {key: target}, radii, raw, m, c)
            result[tag][key] = record
            print(tag, key, previous[key]["upper_round_up"], best["upper_round_up"], record["selected_certificate"], flush=True)
    check_duals({"fifth": algebraic_lower()}, {"fifth": {"fifth": 1}},
                {"fifth": calibrated["upper_minus_W5_over_W1"]}, radii, raw, mirrors+extra_mirrors, cuts+extra_cuts)
    assert -F(result["calibrated"]["upper_minus_W5_over_W1"]["certificate"]["upper_exact"]) >= LOWER > 0
    return result


def run(verify):
    stored = read_gzip(CERTIFICATE) if verify else None
    raw, existing_cuts, mirrors, radii, w, _, _, native, count = load_model()
    kernel = check_kernel()
    compiled, additional = compile_in_dictionary(w, native, radii)
    witnesses = twin_checks(additional)
    result = {"geometry": PERIODS, "beta": str(BETA), "native_word_count": count,
              "active_words": len(radii), "original_loop_equations": len(raw), "mirror_equalities": len(mirrors),
              "old_positive_rows": len(existing_cuts), "new_positive_rows": len(existing_cuts)+len(additional),
              "common_words_in_new_rows": len(additional[0][1].keys() & additional[1][1].keys()),
              "integer_time_coefficients": {str(k): c for k,c in INTEGER_TIMES.items()},
              "normalized_by": FIFTH, "kernel_numerator": kernel, "compiled": compiled, "twins": witnesses,
              "calibrated_lower_normalized": str(LOWER)}
    assert (count, len(raw), len(existing_cuts), len(mirrors), len(radii)) == (751292,105704,3978,8,17068)
    result["supports"] = supports(raw, mirrors, radii, w, existing_cuts+additional, stored["supports"] if stored else None)
    if verify:
        assert stored == result
    else:
        (HERE/CERTIFICATE).write_bytes(gzip.compress(json.dumps(result, separators=(",", ":")).encode(),mtime=0))
    summary = {k: v for k, v in result.items() if k not in ("compiled","supports")}
    summary["compiled"] = {ch: {k: v for k, v in info.items() if k != "native_coefficients"}
                           for ch, info in compiled.items()}
    summary["supports"] = {}
    for tag, rows in result["supports"].items():
        summary["supports"][tag] = {}
        for name, obj in rows.items():
            proposal = obj["new_lp_if_different"] or obj["certificate"]
            summary["supports"][tag][name] = {
                "upper_round_up": obj["certificate"]["upper_round_up"], "selected": obj["selected_certificate"],
                "new_lp_fifth_multipliers": {k: v for k, v in proposal["positive_cut_multipliers"].items()
                                              if k.startswith("fifth_thermal/")}}
    summary_file = HERE/"fifth_thermal_row.json"
    if verify:
        assert json.loads(summary_file.read_text()) == summary
    else:
        summary_file.write_text(json.dumps(summary, indent=2)+"\n")
    print("verified native row, original and repaired twins, and five joint supports", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="read and verify the exact certificates without a new LP")
    run(parser.parse_args().verify)
