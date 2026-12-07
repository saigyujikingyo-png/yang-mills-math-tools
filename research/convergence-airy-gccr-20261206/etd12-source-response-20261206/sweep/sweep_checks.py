#!/usr/bin/env python3
"""Exact finite checks for SW1--SW3, not a Wilson Monte Carlo simulation.

No external dependencies. The proof of universal statements is in SW*-RESULT.md.
Fraction arithmetic certifies character identities, Bessel intervals and cutoff
budgets. Decimal displays are diagnostics; the inequalities are checked exactly.
"""
from fractions import Fraction as F
from math import comb, factorial
import hashlib
import json
from pathlib import Path


def fingerprint(q):
    h = hashlib.sha256()
    for a in (q.numerator, q.denominator):
        h.update(str(a).encode())
        h.update(b'/')
    return h.hexdigest()


def ceil_fraction(q):
    return -(-q.numerator // q.denominator)


def exp_partial(x, n):
    term = total = F(1)
    for k in range(1, n + 1):
        term *= x / k
        total += term
    return total


def poisson_tail_upper(lam, j, n=180):
    if lam == 0:
        return F(0)
    assert j + 2 > lam
    first = lam ** (j + 1) / factorial(j + 1)
    geometric = first / (1 - lam / (j + 2))
    return geometric / exp_partial(lam, n)


def certified_cutoff(beta, faces, delta):
    lam = 2 * beta
    j = max(0, ceil_fraction(lam) - 1)
    while True:
        tail = poisson_tail_upper(lam, j)
        if faces * tail <= delta:
            # Bernoulli's inequality supplies the product bound analytically;
            # do not construct an exponentially large rational power here.
            assert 0 <= tail < 1 and 1 - faces * tail >= 1 - delta
            return j, tail
        j += 1


def bessel_interval(n, beta, terms=100):
    term = (beta / 2) ** n / factorial(n)
    total = term
    for k in range(terms):
        term *= (beta / 2) ** 2 / ((k + 1) * (k + n + 1))
        total += term
    next_term = term * (beta / 2) ** 2 / ((terms + 1) * (terms + n + 1))
    max_later_ratio = (beta / 2) ** 2 / ((terms + 2) * (terms + n + 2))
    assert max_later_ratio < 1
    return total, total + next_term / (1 - max_later_ratio)


def times_one_plus_half_fundamental(a):
    out = [F(0)] * (len(a) + 1)
    for n, coefficient in enumerate(a):
        out[n] += coefficient
        out[n + 1] += coefficient / 2
        if n > 0:
            out[n - 1] += coefficient / 2
    return out


def character_polynomial(beta, degree):
    power = [F(1)]
    output = [F(0)] * (degree + 1)
    scale = F(1)
    for k in range(degree + 1):
        if k:
            power = times_one_plus_half_fundamental(power)
            scale *= beta / k
        for n, coefficient in enumerate(power):
            output[n] += scale * coefficient
    return output


def su2_characters(w, degree):
    if degree == 0:
        return [F(1)]
    values = [F(1), 2 * w]
    for n in range(2, degree + 1):
        values.append(2 * w * values[-1] - values[-2])
    return values


def main():
    import sys
    sys.set_int_max_str_digits(200000)
    result = {"status": "EXACT-FINITE-CHECKS", "physical_mass_gap": "OPEN"}
    rank_rows = []
    for beta in map(F, (4, 8, 16, 32)):
        i1_lo, i1_hi = bessel_interval(1, beta, 160)
        i2_lo, i2_hi = bessel_interval(2, beta, 160)
        c_lo, c_hi = i2_lo / i1_hi, i2_hi / i1_lo
        assert 0 < c_lo <= c_hi < 1
        assert c_hi - c_lo < F(1, 10**60)
        r = c_lo ** 4
        m = 16
        hs2 = (1 + r*r) ** m
        # Independently evaluate the same spectral mass by multiplicities.
        assert hs2 == sum(F(comb(m, k)) * r ** (2*k) for k in range(m+1))
        rank_bound = F(99, 100) * hs2
        rank_rows.append({
            "beta": int(beta), "loops": m,
            "c2_interval_width_upper": "1e-60",
            "c2_diagnostic": float(c_lo),
            "relative_HS_error": "1/10",
            "certified_rank_necessary_at_least": ceil_fraction(rank_bound),
            "exact_rank_bound_sha256": fingerprint(rank_bound),
        })
        if beta == 4:
            # Sharp truncation to j<=1/2 of the normalized Wilson kernel.
            assert 1 - 4*c_lo < 0
            result["sharp_low_spin_cutoff_negative_at_minus_identity"] = True
    result["electric_weighted_rank"] = rank_rows

    degree = 12
    beta = F(3, 2)
    coefficients = character_polynomial(beta, degree)
    assert all(c >= 0 for c in coefficients)
    assert coefficients[degree] > 0
    points = [F(k, 8) for k in range(-8, 9)]
    for w in points:
        characters = su2_characters(w, degree)
        expanded = sum(a*c for a, c in zip(coefficients, characters))
        expected = sum(beta**k * (1+w)**k / factorial(k) for k in range(degree+1))
        assert expanded == expected > 0
        twisted = sum((-1)**n*a*c for n, (a,c) in enumerate(zip(coefficients, characters)))
        twisted_expected = sum(beta**k * (1-w)**k / factorial(k) for k in range(degree+1))
        assert twisted == twisted_expected > 0
    result["positive_character_envelope"] = {
        "beta": "3/2", "polynomial_degree": degree,
        "exact_test_points": len(points), "both_twists_checked": True,
        "all_untwisted_character_coefficients_nonnegative": True,
    }

    cutoffs = []
    for beta, faces in ((F(4), 3072), (F(8), 24576), (F(16), 393216)):
        delta = F(1, 10**6)
        j, tail = certified_cutoff(beta, faces, delta)
        cutoffs.append({
            "beta": int(beta), "faces": faces,
            "target_delta": "1/1000000", "polynomial_degree_J": j,
            "max_plaquette_spin": str(F(j, 2)),
            "conservative_boundary_link_spin": 3*j,
            "P_times_tail_bound_diagnostic": float(faces*tail),
            "P_times_tail_le_delta_exact": faces*tail <= delta,
            "tail_bound_sha256": fingerprint(tail),
            "tail_bound_numerator": str(tail.numerator),
            "tail_bound_denominator": str(tail.denominator),
            "kappa_lower": "999999/1000000",
            "normalized_kernel_error_upper": "1/500000",
        })
    result["all_spin_cutoff_certificates"] = cutoffs
    result["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(__file__).with_name("SW-CHECKS.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "status": result["status"],
        "physical_mass_gap": "OPEN",
        "rank_rows": rank_rows,
        "cutoffs": [{k:v for k,v in row.items() if not k.startswith("tail_bound_")} for row in cutoffs],
        "positive_character_envelope": result["positive_character_envelope"],
        "script_sha256": result["script_sha256"],
    }, indent=2))


if __name__ == "__main__":
    main()
