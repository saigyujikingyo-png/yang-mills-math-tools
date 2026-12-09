#!/usr/bin/env python3
"""Rigorous rational TC4 control on the continuous SU(2) gauge cycle.

No floating-point special function enters any certificate. Endpoints are
Fractions rounded outwards to a fixed 90-decimal grid. Finite Bessel sums
have geometric positive-series remainders; all representation tails are
paid analytically. Floating conversion occurs only in display fields.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DIGITS = 90
GRID = 10 ** DIGITS
TOL = F(1, 10 ** 75)
COUNTS = {"bessel_intervals": 0, "positive_series_terms": 0,
          "physical_block_certificates": 0, "representation_order_checks": 0}


def down(x: F) -> F:
    return F((x.numerator * GRID) // x.denominator, GRID)


def up(x: F) -> F:
    return -down(-x)


@dataclass(frozen=True)
class I:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    @classmethod
    def point(cls, x):
        x = F(x)
        return cls(down(x), up(x))

    def __add__(self, other):
        other = to_i(other)
        return I(down(self.lo + other.lo), up(self.hi + other.hi))

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-to_i(other))

    def __rsub__(self, other):
        return to_i(other) - self

    def __mul__(self, other):
        other = to_i(other)
        values = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(down(min(values)), up(max(values)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = to_i(other)
        assert other.lo > 0 or other.hi < 0
        values = [a / b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(down(min(values)), up(max(values)))

    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        result, base = I.point(1), self
        while exponent:
            if exponent & 1:
                result = result * base
            exponent >>= 1
            if exponent:
                base = base * base
        return result

    def sqrt(self):
        assert self.hi >= 0
        # Clamping only the LOWER endpoint uses a proved nonnegativity.
        # A negative upper endpoint is rejected, never silently repaired.
        lo = max(F(0), self.lo)
        hi = self.hi
        al = lo.numerator * GRID * GRID
        ah = hi.numerator * GRID * GRID
        kl = math.isqrt(al // lo.denominator)
        kh = math.isqrt(ah // hi.denominator)
        if kh * kh * hi.denominator != ah:
            kh += 1
        result = I(F(kl, GRID), F(kh, GRID))
        assert result.lo ** 2 <= lo and result.hi ** 2 >= hi
        return result

    def square(self):
        low = F(0) if self.lo <= 0 <= self.hi else min(self.lo ** 2, self.hi ** 2)
        return I(down(low), up(max(self.lo ** 2, self.hi ** 2)))

    def record(self):
        return {"lower": fixed(self.lo), "upper": fixed(self.hi),
                "display_midpoint": float((self.lo + self.hi) / 2)}


def to_i(value):
    return value if isinstance(value, I) else I.point(value)


def fixed(value):
    scaled = value * GRID
    assert scaled.denominator == 1
    n = scaled.numerator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // GRID}.{n % GRID:0{DIGITS}d}"


def bessel_integer(nu: int, beta: F):
    """I_nu(beta)=sum (beta/2)^(2k+nu)/(k!(k+nu)!)."""
    assert nu >= 0 and beta > 0
    z = beta / 2
    term = I.point(z ** nu / math.factorial(nu))
    partial = term
    k = 0
    while True:
        ratio = z * z / ((k + 1) * (k + nu + 1))
        next_term = term * ratio
        if ratio < 1:
            # All later term ratios decrease, hence this dominates the
            # ENTIRE omitted positive tail after the current partial sum.
            remainder = next_term / (1 - ratio)
            if remainder.hi < TOL:
                enclosure = I(partial.lo, up(partial.hi + remainder.hi))
                COUNTS["bessel_intervals"] += 1
                COUNTS["positive_series_terms"] += k + 1
                return enclosure, {"nu": nu, "last_k": k,
                                   "geometric_ratio": str(ratio),
                                   "tail_upper": fixed(up(remainder.hi))}
        partial = partial + next_term
        term = next_term
        k += 1
        assert k < 2000, "Bessel positive-series termination budget exceeded"


def character_square(n):
    # chi_n(pi/3)=1,1,0,-1,-1,0,... exactly, not numerically evaluated.
    return 0 if n % 3 == 2 else 1


def tail_bound(beta, cutoff, power):
    z = beta / 2
    first_n = cutoff + 1
    first = z ** first_n / math.factorial(first_n + 1)
    ratio = z / (first_n + 2)
    assert ratio < 1
    value = first ** power / (1 - ratio ** power)
    return I(F(0), up(value)), {"first_n": first_n,
           "first_coefficient_upper": str(first), "geometric_ratio": str(ratio ** power),
           "tail_upper": fixed(up(value))}


def block_certificate(beta, coeffs, cutoff, N):
    ell = 4
    p = ell * N
    assert N % 2 == 0
    zs = I.point(0)
    z2s = I.point(0)
    he = I.point(0)
    ho = I.point(0)
    je = I.point(0)
    jo = I.point(0)
    cp_values = []
    for n, c in enumerate(coeffs):
        cp, cp2 = c ** p, c ** (2 * p)
        cp_values.append(cp)
        zs, z2s = zs + cp, z2s + cp2
        if character_square(n):
            if n % 2:
                ho, jo = ho + cp, jo + cp2
            else:
                he, je = he + cp, je + cp2
    tail, tail_record = tail_bound(beta, cutoff, p)
    tail2, tail2_record = tail_bound(beta, cutoff, 2 * p)
    Z, Z2 = zs + tail, z2s + tail2
    # A full tail upper bound is used separately for each parity. This
    # is conservative and valid; the exact tail need not be split evenly.
    he, ho, je, jo = he + tail, ho + tail, je + tail2, jo + tail2
    h, j = he + ho, je + jo
    ge, go = he / h, ho / h
    R_formula = ge ** 2 + go ** 2 - 2 * j / (Z * h) + Z2 / (Z ** 2)
    assert R_formula.hi >= 0, "Negative residual upper bound is inconsistent"

    # Independent complete-Hilbert-space computation: sum squared matrix
    # entries of C_w-C in the physical character basis. All summands are
    # nonnegative; the infinite complement has a separate rigorous bound.
    invh, invz = I.point(1) / h, I.point(1) / Z
    direct = I.point(0)
    for n, cp in enumerate(cp_values):
        diagonal = cp * (character_square(n) * invh - invz)
        direct = direct + diagonal.square()
    invh2 = invh.square()
    for n in range(cutoff + 1):
        if not character_square(n):
            continue
        for m in range(n + 1, cutoff + 1):
            if n % 2 == m % 2 and character_square(m):
                direct = direct + 2 * cp_values[n] * cp_values[m] * invh2
    # Outside the retained square, ||C_w||_HS² contributes at most2*eta
    # where eta is its omitted trace mass; (a-b)^2<=2a^2+2b^2 then gives
    # 4*eta+2*sum_tail c_n^(2p)/Z² for C_w-C.
    direct_tail_upper = up(4 * tail.hi / h.lo + 2 * tail2.hi / (Z.lo ** 2))
    R_direct = I(direct.lo, up(direct.hi + direct_tail_upper))
    R = I(max(F(0), R_formula.lo, R_direct.lo), min(R_formula.hi, R_direct.hi))
    epsilon = R.sqrt()
    denominator = ge - epsilon
    qbound = (go + epsilon) / denominator if denominator.lo > 0 else None
    passed = qbound is not None and qbound.hi < 1

    # Independently identify the largest nonvacuum eigenvalue, retaining
    # every representation. No unproved all-order monotonicity is used.
    assert coeffs[1].lo > 0
    for n in range(2, cutoff + 1):
        assert coeffs[n].hi < coeffs[1].lo
        COUNTS["representation_order_checks"] += 1
    z = beta / 2
    next_upper = z ** (cutoff + 1) / math.factorial(cutoff + 2)
    assert z / (cutoff + 3) < 1 and next_upper < coeffs[1].lo
    qtrue = coeffs[1] ** p
    assert qtrue.hi < 1
    if qbound is not None:
        assert qtrue.lo <= qbound.hi
    COUNTS["physical_block_certificates"] += 1
    return {"beta": str(beta), "cycle_links": ell, "block_steps_N": N,
            "spectral_power_p": p, "character_cutoff_n": cutoff,
            "nodes": ["pi/3", "2pi/3"], "weights": ["1/2", "1/2"],
            "Z": Z.record(), "Z2": Z2.record(), "h": h.record(), "j": j.record(),
            "gamma_even": ge.record(), "gamma_odd": go.record(),
            "residual_R": R.record(), "residual_formula": R_formula.record(),
            "residual_direct_character_sum": R_direct.record(),
            "direct_HS_tail_upper": fixed(direct_tail_upper),
            "residual_sqrt": epsilon.record(),
            "denominator": denominator.record(),
            "certificate_q": None if qbound is None else qbound.record(),
            "gate_q_less_than_one": passed,
            "gate_status": "CERTIFIED" if passed else "NOT_CERTIFIED_BY_THESE_TWO_NODES",
            "true_nonvacuum_q": qtrue.record(),
            "representation_tail": tail_record, "doubled_tail": tail2_record,
            "scope": "actual continuous-Haar Gauss-invariant SU2 four-link cycle; not 4D Wilson"}


def main():
    rows, bessel_records = [], []
    for beta_integer in (1, 4, 8, 16, 32):
        beta = F(beta_integer)
        cutoff = max(32, 2 * beta_integer + 24)
        bessels, termination = [], []
        for nu in range(1, cutoff + 2):
            value, info = bessel_integer(nu, beta)
            bessels.append(value)
            termination.append(info)
        coeffs = [I.point(1)] + [value / bessels[0] for value in bessels[1:]]
        rows.append(block_certificate(beta, coeffs, cutoff, 2))
        # A concrete sensitivity check after failure at short block time:
        # these are explicitly different physical times, not uniformity data.
        if beta_integer == 16:
            rows.append(block_certificate(beta, coeffs, cutoff, 4))
        if beta_integer == 32:
            rows.append(block_certificate(beta, coeffs, cutoff, 8))
        bessel_records.append({"beta": str(beta), "I1": bessels[0].record(),
                               "termination": termination,
                               "coefficient_intervals": [
                                   {"n": n, "I_n_plus_1": bessels[n].record(),
                                    "c_n": coeffs[n].record()} for n in range(cutoff + 1)]})
    result = {"status": "PASS_FOR_THE_STATED_INTERVAL_VERIFICATION",
              "grid_digits": DIGITS, "bessel_absolute_tail_target": str(TOL),
              "counts": COUNTS, "certificates": rows, "bessel_series": bessel_records,
              "limits": ["No floating-point special function is used in certificate arithmetic.",
                         "A failed two-node gate is not a proof of a gapless rotor.",
                         "Longer block controls change physical time explicitly.",
                         "This one-cycle Gauss model is not the four-dimensional interacting Wilson field.",
                         "Verification only; zero new ETD events."]}
    (ROOT / "SU2-INTERVALS.json").write_text(json.dumps(result, indent=2) + "\n")
    display = [{"beta": row["beta"], "N": row["block_steps_N"],
                "Z": row["Z"]["display_midpoint"],
                "sqrt_R": row["residual_sqrt"]["display_midpoint"],
                "certificate_q_display": None if row["certificate_q"] is None
                    else row["certificate_q"]["display_midpoint"],
                "true_q_display": row["true_nonvacuum_q"]["display_midpoint"],
                "status": row["gate_status"]} for row in rows]
    print(json.dumps({"status": result["status"], "counts": COUNTS,
                      "display_only": display, "limits": result["limits"]}, indent=2))


if __name__ == "__main__":
    main()
