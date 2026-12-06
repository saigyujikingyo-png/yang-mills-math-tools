"""Finite affine-entropy certificate, using rational arithmetic only.

The identities are proved in AFFINE-ENTROPY-CERTIFICATE.md. This file certifies
the chosen finite feasible set; it does not identify that set with a Wilson law.
No optimizer, floating logarithm, external package, or stochastic test is used.
"""

from fractions import Fraction as F
import json
from pathlib import Path


def _atanh_log_interval(r, terms):
    """For 1 <= r <= 2, bound log(r) by a finite positive series and tail."""
    if not F(1) <= r <= F(2) or terms < 1:
        raise ValueError("require 1 <= r <= 2 and a positive term count")
    z = (r - 1) / (r + 1)
    lower = 2 * sum((z ** (2 * j + 1) / (2 * j + 1)
                     for j in range(terms)), F(0))
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z*z))
    return lower, lower + tail


def log_interval(x, terms=40):
    """Certified rational bounds for log(x), for any positive Fraction x."""
    x = F(x)
    if x <= 0:
        raise ValueError("logarithm requires positive support")
    k = x.numerator.bit_length() - x.denominator.bit_length()
    scale = F(2 ** k) if k >= 0 else F(1, 2 ** (-k))
    r = x / scale
    if r < 1:
        k -= 1
        r *= 2
    if r >= 2:
        k += 1
        r /= 2
    lo, hi = _atanh_log_interval(r, terms)
    l2, u2 = _atanh_log_interval(F(2), terms)
    if k >= 0:
        return lo + k*l2, hi + k*u2
    return lo + k*u2, hi + k*l2


def certify(q, A, b, multipliers, constant=0, terms=40):
    """Certify sup H(p) over p>=0, sum(p)=1, A p=b.

    q must be an EXACT, strictly positive rational feasible point. All affine
    rows and right-hand sides are rational inputs. Fractional conversion of a
    float will not silently repair a marginal mismatch; exact checks still apply.
    """
    q = tuple(map(F, q))
    A = tuple(tuple(map(F, row)) for row in A)
    b = tuple(map(F, b))
    multipliers = tuple(map(F, multipliers))
    constant = F(constant)
    n = len(q)
    if not n or any(x <= 0 for x in q) or sum(q) != 1:
        raise ValueError("candidate must have full positive support and sum exactly to 1")
    if len(A) != len(b) or len(A) != len(multipliers):
        raise ValueError("affine row, target and multiplier dimensions disagree")
    if any(len(row) != n for row in A):
        raise ValueError("affine rows must have the candidate dimension")
    if any(sum((a*x for a, x in zip(row, q)), F(0)) != target
           for row, target in zip(A, b)):
        raise ValueError("candidate fails an exact affine constraint")
    logs = [log_interval(x, terms) for x in q]
    residual_intervals = []
    for i, (lo, hi) in enumerate(logs):
        affine = sum((multipliers[j]*A[j][i] for j in range(len(A))), F(0))
        residual_intervals.append((-1-hi-affine-constant, -1-lo-affine-constant))
    lower = min(x[0] for x in residual_intervals)
    upper = max(x[1] for x in residual_intervals)
    oscillation = upper-lower
    entropy_lower = -sum((p*hi for p, (_, hi) in zip(q, logs)), F(0))
    entropy_upper = -sum((p*lo for p, (lo, _) in zip(q, logs)), F(0))
    linear = oscillation
    quadratic = oscillation*oscillation/8
    return {
        "support_size": n,
        "affine_rows": len(A),
        "series_terms": terms,
        "residual_lower": lower,
        "residual_upper": upper,
        "oscillation_upper": oscillation,
        "entropy_lower": entropy_lower,
        "entropy_upper": entropy_upper,
        "linear_excess_upper": linear,
        "quadratic_excess_upper": quadratic,
        "maximum_entropy_upper": entropy_upper + min(linear, quadratic),
    }


def display(record):
    # Decimal values are convenience displays only; exact strings are the certificate.
    return {k: ({"exact": str(v), "approx": float(v)} if isinstance(v, F) else v)
            for k, v in record.items()}


def run_checks():
    # State order 00, 01, 10, 11. Both one-coordinate marginals are fixed at 1/2.
    A = [[0, 0, 1, 1], [0, 1, 0, 1]]
    b = [F(1, 2), F(1, 2)]
    q_uniform = [F(1, 4)]*4
    q_correlated = [F(3, 8), F(1, 8), F(1, 8), F(3, 8)]
    uniform = certify(q_uniform, A, b, [0, 0])
    correlated = certify(q_correlated, A, b, [0, 0])
    ln4_lo, ln4_hi = log_interval(F(4))
    # The exact maximum for these constraints is log(4), attained by uniform q.
    assert correlated["maximum_entropy_upper"] > ln4_hi
    assert correlated["quadratic_excess_upper"] < correlated["linear_excess_upper"]
    assert uniform["maximum_entropy_upper"] >= ln4_lo
    assert uniform["oscillation_upper"] < F(1, 10**36)
    rejected = []
    for name, q, bb in [
        ("zero_support", [F(1, 2), 0, 0, F(1, 2)], b),
        ("wrong_normalization", [F(1, 5)]*4, b),
        ("wrong_marginal", q_uniform, [F(1, 3), F(1, 2)]),
    ]:
        try:
            certify(q, A, bb, [0, 0])
        except ValueError:
            rejected.append(name)
        else:
            raise AssertionError(f"invalid candidate accepted: {name}")
    # Correlation is not fixed by the same marginals; these are exact expectations.
    parity = [1, -1, -1, 1]
    diagonal = [F(1, 2), F(0), F(0), F(1, 2)]
    antidiagonal = [F(0), F(1, 2), F(1, 2), F(0)]
    correlations = {name: sum((x*y for x, y in zip(p, parity)), F(0))
                    for name, p in [("uniform", q_uniform), ("diagonal", diagonal),
                                    ("antidiagonal", antidiagonal)]}
    assert correlations == {"uniform": 0, "diagonal": 1, "antidiagonal": -1}
    return {
        "status": "PASS",
        "arithmetic": "fractions.Fraction; exact affine checks; positive atanh series with rational tail",
        "uniform_candidate": display(uniform),
        "correlated_candidate": display(correlated),
        "invalid_candidates_rejected": rejected,
        "same_marginals_correlations": {k: str(v) for k, v in correlations.items()},
        "scope": "finite entropy certificate only; no Wilson identification or correlation bound",
    }


if __name__ == "__main__":
    result = run_checks()
    target = Path(__file__).with_name("AFFINE-ENTROPY-CHECKS.json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    concise = {"status": result["status"],
               "correlated_entropy_upper": result["correlated_candidate"]["maximum_entropy_upper"]["approx"],
               "quadratic_excess": result["correlated_candidate"]["quadratic_excess_upper"]["approx"],
               "rejected": result["invalid_candidates_rejected"],
               "correlations": result["same_marginals_correlations"],
               "output": str(target)}
    print(json.dumps(concise, indent=2))
