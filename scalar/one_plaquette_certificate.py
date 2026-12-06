"""Exact rational upper bound on the excited/vacuum ratio of ONE SU(2) square.

The certificate uses positive Bessel series, an analytic infinite-rank trace tail,
and a fixed rational Rayleigh vector. It does not trust a numerical eigenvalue.
This is a finite spatial graph with its actual magnetic transfer and Perron
normalization; it does not certify any four-dimensional or continuum gap.

Run: python -I -B scalar/one_plaquette_certificate.py
"""
from fractions import Fraction as F
from math import factorial
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bessel_i_interval(order, argument, terms=64):
    """Enclose I_order(argument) using its positive power series, exactly."""
    require(order >= 0 and argument >= 0 and terms >= 1, "Bessel inputs")
    x = F(argument)
    if x == 0:
        value = F(int(order == 0))
        return value, value
    term = (x / 2) ** order / factorial(order)
    total = term
    for k in range(1, terms):
        term *= x * x / (4 * k * (k + order))
        total += term
    # The first omitted term is indexed by terms. All subsequent ratios
    # are bounded by the ratio between that term and its successor.
    first = term * x * x / (4 * terms * (terms + order))
    ratio = x * x / (4 * (terms + 1) * (terms + order + 1))
    require(ratio < 1, "increase the series length")
    return total, total + first / (1 - ratio)


def exp_interval(argument, terms=96):
    x = F(argument)
    require(x >= 0, "nonnegative exponential argument")
    term = F(1)
    total = term
    for k in range(1, terms):
        term *= x / k
        total += term
    first = term * x / terms
    ratio = x / (terms + 1)
    require(ratio < 1, "increase the exponential series length")
    return total, total + first / (1 - ratio)


def decimal_ceiling(value, places=12):
    """An exactly outward-rounded decimal string, without a float conversion."""
    scale = 10 ** places
    numerator = (value.numerator * scale + value.denominator - 1) // value.denominator
    return f"{numerator // scale}.{numerator % scale:0{places}d}"


def certify(beta, magnetic, cutoff, vector, threshold=F(1, 16)):
    """All spectral statements concern class functions of the square holonomy.

    B_mn = r_m^2 r_n^2 (I_|m-n|(magnetic)-I_(m+n+2)(magnetic))
    is unscaled by exp(-magnetic); common scale cancels in the ratio.
    Only nonnegative rational trial-vector entries are used, so entrywise lower
    bounds can be multiplied and summed without any sign ambiguity.
    """
    beta, magnetic = F(beta), F(magnetic)
    require(beta > 0 and magnetic >= 0 and cutoff >= 1, "model inputs")
    require(0 < len(vector) <= cutoff + 1, "trial vector length")
    require(all(v >= 0 for v in vector) and any(vector), "positive trial vector")
    vector = [F(v) for v in vector] + [F(0)] * (cutoff + 1 - len(vector))
    ib = [bessel_i_interval(n, beta) for n in range(cutoff + 3)]
    im = [bessel_i_interval(n, magnetic) for n in range(2 * cutoff + 3)]
    lower_r = [ib[n + 1][0] / ib[1][1] for n in range(cutoff + 2)]
    upper_r = [ib[n + 1][1] / ib[1][0] for n in range(cutoff + 2)]

    norm2 = sum(v * v for v in vector)
    rayleigh_numerator = F(0)
    trace_upper = F(0)
    for m in range(cutoff + 1):
        trace_upper += upper_r[m] ** 4 * (im[0][1] - im[2 * m + 2][0])
        if vector[m] == 0:
            continue
        for n in range(cutoff + 1):
            if vector[n] == 0:
                continue
            diff_lower = im[abs(m - n)][0] - im[m + n + 2][1]
            # Positivity also follows from the positive Clebsch--Gordan sum.
            diff_lower = max(F(0), diff_lower)
            entry_lower = lower_r[m] ** 2 * lower_r[n] ** 2 * diff_lower
            rayleigh_numerator += vector[m] * vector[n] * entry_lower
    rayleigh_lower = rayleigh_numerator / norm2

    # For n>=cutoff+1, r_(n+1)/r_n <= beta/[2(n+2)].
    q = beta / (2 * (cutoff + 3))
    require(q < 1, "cutoff too small for this elementary tail estimate")
    trace_tail_upper = exp_interval(magnetic)[1] * upper_r[cutoff + 1] ** 4 / (1 - q ** 4)
    trace_upper += trace_tail_upper
    require(rayleigh_lower > 0 and trace_upper >= rayleigh_lower, "spectral interval ordering")
    ratio_upper = (trace_upper - rayleigh_lower) / rayleigh_lower
    # Exact integer/rational comparison is the acceptance gate.
    require(ratio_upper < threshold, "requested ratio threshold was not certified")
    tv_upper = threshold + 2 * threshold ** 2
    require(tv_upper < F(1, 8), "one-step buffer TV target")
    return {
        "beta": str(beta), "magnetic": str(magnetic), "cutoff_n": cutoff,
        "trial_vector_integers": [str(v.numerator) for v in vector],
        "method": "positive Bessel series + exact rational Rayleigh/trace bounds",
        "ratio_upper_decimal_outward": decimal_ceiling(ratio_upper),
        "certified_ratio_threshold": str(threshold),
        "trace_tail_over_rayleigh_upper_decimal_outward": decimal_ceiling(trace_tail_upper / rayleigh_lower, 30),
        "dimensionless_gap_lower": f"log({1 / threshold})",
        "all_source_one_step_buffer_TV_upper": str(tv_upper),
        "scope": "one square, gauge-invariant class-function sector, actual magnetic transfer",
        "not_claimed": "four-dimensional uniformity, continuum limit, formal Lean proof",
    }


def main():
    # These short integer vectors were selected from exploratory numerical
    # eigenvectors; their exact verification below is independent of that search.
    cases = [
        (1, 1, 16, [1000000, 28000, 182]),
        (2, 2, 16, [986436, 163977, 7429, 138, 1]),
        (4, 4, 16, [852975, 509162, 114155, 12506, 764, 28, 1]),
        (8, 8, 20, [598195, 678011, 399337, 147075, 36371, 6303, 790, 73, 5]),
        (16, 16, 24, [382574, 581553, 552863, 390261, 216255, 96610, 35356, 10720, 2717, 580, 105, 16, 2]),
    ]
    print(json.dumps({"certificates": [certify(*case) for case in cases]}, indent=2))


if __name__ == "__main__":
    main()
