"""Budget diagnostics after the frozen six-cube analysis. These are raw winding contacts."""
from math import sqrt


def diagnostic(report):
    contacts = report["time"]["contacts"]
    a = report["time"]["A"]["vacuum_high"]
    b = report["space"]["costs"]["far"]["high"]
    h4, g4 = 91.4789e-6, 3.7199e-5  # both checked against the raw fourth-volume sources in upstream.four
    t4 = g4 + (7/16)*h4
    cap = lambda x: max(abs(x["low"]), abs(x["high"]))
    h6, t6 = cap(contacts["H"]), cap(contacts["far"])
    return {"four_H_lower": h4, "four_Q_minus_h16_lower": t4,
            "absolute_H6_over_H4_upper": h6/h4, "absolute_T6_over_T4_upper": t6/t4,
            "joint_risk_raw_comparison": .015+.005+.0005+.015+.005+.005,
            "six_error_to_largest_allowed_raw_contact": sqrt(a*b)/t6,
            "six_max_permissible_A_if_contact_resolved_at_its_extreme": t6**2/b,
            "six_max_permissible_B_if_contact_resolved_at_its_extreme": t6**2/a,
            "applies_to": "The frozen Cauchy test, neglecting its positive endpoint fee in the allowance ceilings."}
