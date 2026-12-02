"""Exact three-shift conditional-variance certificates and centered-edge check."""

import argparse
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import sympy as sp


HANDOFF = Path(__file__).resolve().parents[1] / "math_tools/handoffs/2026-12-02"
METHOD_TOOL = HANDOFF / "model-methods-round2/tool.py"


def audit_form(matrix, expected):
    entries = [[str(x) for x in row] for row in matrix.tolist()]
    process = subprocess.run(
        [sys.executable, "-B", str(METHOD_TOOL), "gram", "--file", "-"],
        input=json.dumps(entries), text=True, capture_output=True, check=True,
    )
    result = json.loads(process.stdout)
    assert result["inertia"] == expected, result
    return {"inertia": result["inertia"], "negative_witness": result["negative_witness"]}


def shift_gram(t):
    return sp.Matrix([[1, 0, t], [0, 2 * (1 - t), 0], [t, 0, 1]])


def bridge_check():
    P = sp.Matrix([[6, 2, 0], [2, 5, 1], [0, 1, 7]]) / 8
    identity = sp.eye(3)
    two = P**2
    four = two**2
    bridge = identity / 3
    for left in range(3):
        for right in range(3):
            joint = sp.Matrix([P[left, i] * P[i, right] for i in range(3)])
            bridge -= joint * joint.T / (3 * two[left, right])
    envelope = (identity - two) * (identity + two).inv() / 3
    checks = {
        "transition": audit_form(P, [3, 0, 0]),
        "conditional_covariance": audit_form(bridge, [2, 0, 1]),
        "envelope_minus_covariance": audit_form(envelope - bridge, [2, 0, 1]),
    }
    x = sp.Symbol("x")
    t = sp.Symbol("t")
    shifts = sp.Matrix([1, x, x**2])
    assert sp.expand((shifts.T * shift_gram(t) * shifts)[0] - (1 + x**2)**2) == 0
    for t, inertia in [
        (-1, [2, 0, 1]), (0, [3, 0, 0]), (1, [1, 0, 2]),
        (sp.Rational(-5, 4), [2, 1, 0]), (sp.Rational(5, 4), [1, 2, 0]),
    ]:
        checks[f"coefficient_gram_{t}"] = audit_form(shift_gram(t), inertia)

    def cov(f, g):
        return (f.T * bridge * g)[0]

    examples = {}
    for a in range(1, 5):
        for b in range(-4, 5):
            v = sp.Matrix([a, b, -a-b])
            z = four * v - v * (v.dot(four * v) / v.dot(v))
            first, second = P * z, two * z
            diagonal = cov(z, z) + 2 * cov(first, first) + cov(second, second)
            cross = cov(z, second) - cov(first, first)
            if cross == 0:
                continue
            sharp = diagonal + 2 * abs(cross)
            loss = z.dot((identity - four) * z) / 3
            assert 0 < diagonal < sharp <= loss
            gain = 2 * abs(cross) / diagonal
            sign = "plus" if cross > 0 else "minus"
            if sign not in examples or gain > sp.Rational(examples[sign]["relative_gain"]):
                examples[sign] = {
                    "v": list(map(int, v)), "cross": str(cross),
                    "diagonal": str(diagonal), "best": str(sharp), "loss": str(loss),
                    "relative_gain": str(gain), "relative_gain_approx": float(gain),
                }
    assert set(examples) == {"plus", "minus"}
    return {"gram_audits": checks, "attained_gain": examples}


def centered_edge_check():
    raw = json.loads((HANDOFF / "wilson-return-review/return-box.json").read_text())
    limits = [tuple(map(Fraction, row["exact"])) for row in raw["moments"]]
    c = limits[0][0]
    cap = limits[2][1]
    q = Fraction(4, 5)
    assert 4 * limits[0][1] < q

    def third(edge):
        return c**3 + (edge - c) * (edge - q) * (2 * c + q)

    scale = 10**9
    lo, hi = int(q * scale), scale
    while hi - lo > 1:
        middle = (hi + lo) // 2
        if third(Fraction(middle, scale)) <= cap:
            lo = middle
        else:
            hi = middle
    lower, upper = Fraction(lo, scale), Fraction(hi, scale)
    other = c + q - lower
    mass = (lower - q) / (2 * lower - q - c)
    ms = [mass * lower**i + (1-mass) * other**i for i in range(1, 4)]
    assert 0 < mass < 1 and 0 <= other < lower <= 1
    assert (1-mass) * lower + mass * other == q
    assert ms[0] == c and ms[2] == third(lower) and cap < third(upper)
    assert all(low <= m <= high for m, (low, high) in zip(ms, limits))
    return {
        "q": str(q), "edge_bracket": [str(lower), str(upper)],
        "edge_bracket_approx": [float(lower), float(upper)],
        "two_atom_top_mass": str(mass), "other_atom": str(other),
        "witness_moments": list(map(str, ms)),
    }


def physical_score_row(responses, norm_score):
    """One boundary score shared by all shifts, with its unnormalized responses."""
    j = list(map(Fraction, responses))
    b = Fraction(norm_score)
    d = (len(j) - 1) // 2
    if len(j) != 2*d + 1 or d < 1 or d % 2 != 1 or b <= 0:
        raise ValueError("supply 2d+1 responses, odd positive d, and a positive score norm")
    m = (d - 1) // 2
    diagonal = (j[0]**2 + 2*sum(x**2 for x in j[1:-1]) + j[-1]**2) / b
    mixed = [(j[i]*j[i+d] - j[i+m]*j[i+m+1]) / b for i in range(d+1)]
    gain = sum(map(abs, mixed))
    return {"refinement": d, "diagonal": str(diagonal), "physical_gain": str(gain),
            "certified_loss_lower": str(diagonal + gain),
            "directions": [(c > 0) - (c < 0) for c in mixed]}


def late_variance_check():
    """Verify the sharp floor against rational spectra and its simultaneous equality cases."""
    from itertools import combinations

    grid = [Fraction(i, 7) for i in range(8)]
    count = 0
    sharp = 0
    for size in (2, 3):
        for points in combinations(grid, size):
            for weights in ([1]*size, list(range(1, size+1))):
                probabilities = [Fraction(w, sum(weights)) for w in weights]
                def moment(values):
                    return sum(p*v for p, v in zip(probabilities, values))
                mean = moment(points)
                variance = moment([(x-mean)**2 for x in points])
                fourth = moment([(x-mean)**4 for x in points])
                for n in range(1, 10):
                    actual = moment([x**(2*n) for x in points]) - moment([x**n for x in points])**2
                    floor = variance*(fourth/variance+3*variance)**(n-1)
                    sharp_floor = variance*(4*variance)**(n-1)
                    assert actual >= floor >= sharp_floor
                    if size == 2 and points[0] == 0 and weights == [1, 1]:
                        assert actual == sharp_floor
                        sharp += 1
                    count += 1
    return {"rational_spectrum_orders": count, "sharp_two_atom_orders": sharp}


def physical_pattern_check():
    for d in (1, 3, 5, 17):
        m = (d - 1) // 2
        available = [2] + [4]*(2*d-1) + [2]  # twice the diagonal weights
        for i in range(d+1):
            assert i+(i+d) == (i+m)+(i+m+1)
            for index in (i, i+d, i+m, i+m+1):
                available[index] -= 1
        assert min(available) >= 0
    half = Fraction(1, 2)
    # The second energy is twice the first; the outer leg has length log(4).
    outer_decay = half**2
    y, s = sp.symbols("y s", positive=True)
    alpha = lambda x: x + x**2
    gap = alpha(y)*alpha(y*s**2) - alpha(y*s)**2
    assert sp.expand(gap - y**3*(s-s**2)**2) == 0
    normalized_limit = (1-outer_decay**3)*(half-outer_decay)**2 / 12
    assert normalized_limit == Fraction(21, 4096)
    example = physical_score_row([2, 3, 2, -1, 1, 0, 2], 4)
    assert example["physical_gain"] == "4" and example["certified_loss_lower"] == "27/2"
    return {"tested_odd_refinements": [1, 3, 5, 17],
            "two_energy_normalized_gain_limit": str(normalized_limit), "score_example": example}


def midpoint_pair_check():
    """Check the two-leg scalar identity, including zero momentum in the transfer spectrum."""
    count = 0
    for d in (1, 2, 3, 5, 8):
        for b in (Fraction(1, 3), Fraction(3, 4), Fraction(1)):
            for j in range(12):
                t = Fraction(j, 11)
                p = b*t
                A = (1-p*p)/(1+p*p)
                assert 4*d*A*p**(2*d) <= 1-p**(4*d)
                error = 0
                for k in range(1, d+1):
                    indices = (d-k, d+k)
                    left = sum((p**i-b**(i-d)*p**d)**2 for i in indices)
                    assert left == p**(2*(d-k))*(1-t**k)**2*(1+b**(4*k)*t**(2*k))
                    assert left <= p**(2*(d-k))*(1-t**(4*d))**2
                    error += (1 if k == d else 2)*A*left
                    count += 1
                assert error <= (1-p**(4*d))*(1-t**(4*d))**2
    return {"rational_paired_legs": count}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--responses", nargs="+", help="exact responses from the same boundary score")
    parser.add_argument("--score-norm", help="its squared norm in the same normalization")
    args = parser.parse_args()
    if (args.responses is None) != (args.score_norm is None):
        parser.error("--responses and --score-norm must be supplied together")
    result = (physical_score_row(args.responses, args.score_norm) if args.responses is not None
              else {"bridge": bridge_check(), "edge": centered_edge_check(),
                    "physical_row": physical_pattern_check(), "late_variance": late_variance_check(),
                    "single_midpoint": midpoint_pair_check()})
    print(json.dumps(result, indent=2))
