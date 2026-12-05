"""Audit outward endpoints against the exact published decimal source file."""
from fractions import Fraction as F
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def main():
    original = json.loads((ROOT / "upstream/signed47/signed47json.json").read_text(), parse_float=F)
    source = json.loads((ROOT / "sol_latest/SOURCES.json").read_text())
    z = dict(source["bridge_outward"])
    z["raw_contact_h_lower"] = z["unconditioned_contact_h_lower"]
    z["raw_contact_g_lower"] = z["unconditioned_contact_g_lower"]
    z["raw_cross_upper"] = z["unconditioned_reader_cross_upper"]
    checks = []

    def require(label, condition):
        if not condition:
            raise AssertionError(label)
        checks.append(label)

    require("old contact outward lower", F(z["raw_contact_h_lower"]) <= original["prior_H"]["lower"])
    require("new contact outward lower", F(z["raw_contact_g_lower"]) <= original["contact_lower"])
    require("same registered source upper", F(z["source_norm_upper"]) == original["original_source_cap"])
    require("old unconditioned cost upper", F(z["cost_h_upper"]) >= original["old_h_supplement"]["h_cost"]["upper"])
    require("negative cross upper preserved", 0 > F(z["raw_cross_upper"]) >= original["old_h_supplement"]["h_times_original_g"]["upper"])
    require("new layout cost upper", F(z["cost_g_upper"]) >= original["layouts"]["innovation41_new_new"]["fixed_forward_cost"]["upper"])
    require("frozen positive rational combination", F(z["reader_coefficient"]) == F(5, 8))
    require("componentwise nominal union", sum(F(v) for v in z["nominal_marginal_risks"].values()) == F(35, 1000))
    trace = F(z["purity_trace_upper_at_8"]) ** 24
    h_error = 16 * F(z["sup_f"]) * F(z["sup_h"]) * trace
    g_error = 16 * F(z["sup_f"]) * F(z["sup_g"]) * trace
    require("old endpoint cost conservative display", h_error < F("0.0000021860"))
    require("new endpoint cost conservative display", g_error < F("0.000003279"))
    t = F(5, 8)
    contact = F(z["raw_contact_h_lower"]) - h_error + t * (F(z["raw_contact_g_lower"]) - g_error)
    cost = F(z["cost_h_upper"]) + 2 * t * F(z["raw_cross_upper"]) + t * t * F(z["cost_g_upper"])
    bridge = contact * contact / cost
    relative = bridge / F(z["source_norm_upper"])
    require("positive original-contact bridge", contact > 0 and cost > 0)
    require("absolute bridge outward claim", bridge > F("0.000000017305005"))
    require("relative bridge outward claim", relative > F("0.0031372"))
    # Endpoint-domain validity is a separate analytical proof recorded in the reports.
    require("physical orbit domain explicitly recorded", "individual_gauge_orbits_of_both_true_endpoints" in json.dumps(source))
    require("physical trace scope explicitly recorded", "physical_gauge_invariant_transfer" in json.dumps(source))
    translated_bridge = F("0.0614543")
    conservative_tanh_price = F("0.82842712")
    require("rational lower for 2(sqrt(2)-1)", (1 + conservative_tanh_price / 2) ** 2 < 2)
    require("post-cutoff b96 consequence", translated_bridge * conservative_tanh_price > F("0.0509104"))
    require("post-cutoff b1 consequence", translated_bridge / 97 > F("0.00063354"))
    print(json.dumps({"checks": len(checks), "passed": checks,
                      "scope": "Exact decimal readback and source contract only; not a statistical certification",
                      "relative_bridge_exact": str(relative)}, indent=2))


if __name__ == "__main__":
    main()
