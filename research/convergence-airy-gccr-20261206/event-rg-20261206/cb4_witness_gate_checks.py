"""Exact-rational replay of CB4 section 6's original-Wilson witness gate.

This checks the displayed numerical gate, not the other CB4 sections, the
physical weak-coupling regime, or a continuum mass gap. Run with Python 3.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path


def exp_enclosure(x, degree=80):
    """For rational x >= 0: partial sum <= exp(x) <= partial + geometric tail."""
    assert x >= 0 and x < degree + 2
    term = F(1)
    partial = term
    for k in range(1, degree + 1):
        term *= x / k
        partial += term
    first_omitted = term * x / (degree + 1)
    upper = partial + first_omitted / (1 - x / (degree + 2))
    return partial, upper


def decimal_display(x):
    """Display only; acceptance assertions below use exact fractions."""
    with localcontext() as ctx:
        ctx.prec = 50
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def main():
    beta, alpha, kappa = F(77, 2500), F(21, 50), F(129, 200)
    w = alpha + kappa
    terms = (
        (F(5) * beta**2 / 2, 4 * beta + beta**2 / 3 + 2 * w),
        (F(10) * beta**4, 2 * beta + 2 * beta**2 / 3 + 4 * w),
        (F(5, 2) * beta**6, beta**2 + 6 * w),
    )
    lower_l = 6 * sum(c * exp_enclosure(x)[0] for c, x in terms)
    upper_l = 6 * sum(c * exp_enclosure(x)[1] for c, x in terms)
    n0, n1, area = 8, 4, 16
    decay_denominator_lower, _ = exp_enclosure(kappa * area)
    upper_b = F(n0 * n1, 6) * upper_l / decay_denominator_lower
    upper_p = upper_b / (1 + upper_b)
    advertised_l = F("0.139558759891071")
    advertised_b = F("0.00002453786520371453")
    advertised_p = F("0.00002453726311165983")
    assert 0 < lower_l <= upper_l < advertised_l < alpha / 3
    assert upper_b < advertised_b < F(1, 40000)
    assert upper_p < advertised_p
    source = Path(__file__).resolve().parent.parent / "CB4-AFFINE-BLOCK-PAIR.md"
    print(json.dumps({
        "status": "PASS",
        "scope": "CB4 section 6 rational gate only",
        "source_commit": "227cb1515d6c1362445c2c26eab530789e223a08",
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "arithmetic": "fractions.Fraction; Taylor degree 80; positive geometric remainder",
        "beta": str(beta), "alpha": str(alpha), "kappa": str(kappa),
        "geometry": {"N0": n0, "N1": n1, "N2": 4, "N3": 4},
        "L_upper_display_only": decimal_display(upper_l),
        "b_upper_display_only": decimal_display(upper_b),
        "p_upper_display_only": decimal_display(upper_p),
        "exact_acceptance": {
            "L_below_advertised_and_alpha_over_3": True,
            "b_below_advertised_and_one_over_40000": True,
            "p_below_advertised": True,
        },
        "not_checked": ["other CB4 sections", "production Monte Carlo", "Lean replay", "weak-coupling RG", "neutral purity", "continuum mass gap"],
    }, indent=2))


if __name__ == "__main__":
    main()
