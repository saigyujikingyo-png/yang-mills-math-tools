"""Bridge the frozen 8/16 Haar sign to sharp 8, 12 and 24 step spectral tests."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from .isotropic_gauss_count import TRACE_BOUND
from .midpoint_purity_haar import weight_ratio


ROOT = Path(__file__).resolve().parents[1]
PIN = "fac8a34e64464968607b3cbc6fe44e0f74ee4079"
HASHES = {
    "scalar/midpoint_purity_haar.py": "4aa79400ee82466eeb2d465b221effca65cf3c1f0b2b9befb0937e977d2e1726",
    "math_tools/frontier_2026/midpoint-purity-haar.json": "c17e00df18ddf3003be9e5afd66cdaec4ed02826573092deb7e44ca79bba3141",
}
TARGET = F(13, 18)


def sign_polynomial(n, numerator, denominator):
    a, b = numerator, denominator
    if n == 8:
        return 18*a**3-9*a**2*b+24*a*b**2-13*b**3
    if n == 12:
        return -4*a**2+18*a*b-9*b**2
    if n == 24:
        return 18*a-13*b
    raise ValueError("expected 8, 12 or 24 time steps")


def root_bracket(n):
    lo, hi = F(1, 2), F(1)
    for _ in range(88):
        mid = (lo+hi)/2
        if sign_polynomial(n, mid, 1) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def haar_factor(n):
    return weight_ratio(2*n)*weight_ratio(n)**2


def sqrt_interval(x):
    scale = 10**40
    lo = F(isqrt(x.numerator*scale**2//x.denominator), scale)
    return lo, lo if lo**2 == x else lo+F(1, scale)


def odds_interval(u):
    if not F(1, 2) < u <= 1:
        raise ValueError("a finite nonnegative effective gap requires purity > 1/2")
    s_lo, s_hi = sqrt_interval(2*u-1)
    return (1-s_hi)/(1+s_hi), (1-s_lo)/(1+s_lo)


def binary_purity(r):
    return (1+r*r)/(1+r)**2


def cooling_checks():
    # Enumerate 28 three-state spectra and retain those on the high-purity branch.
    compared = 0
    for m in range(1, 8):
        for j in range(1, m+1):
            spectrum = (F(1), F(m, 8), F(j, 8))
            def ordinary(n):
                return sum(t**(2*n) for t in spectrum)/sum(t**n for t in spectrum)**2
            u8, u12 = ordinary(8), ordinary(12)
            if u8 <= F(1, 2):
                continue
            assert odds_interval(u12)[1]**2 < odds_interval(u8)[0]**3
            compared += 1
    assert compared >= 25
    for r in (F(1, 3), F(3, 4), F(9, 10)):
        for n in (8, 12, 24):
            u = binary_purity(r**n)
            assert (1-r**n)**2 == (2*u-1)*(1+r**n)**2
    # Explicit rounded first-pass gates that also certify the next finite Haar signs.
    short_gate = F("0.534318350304")
    r_hi = odds_interval(short_gate)[1]
    r32_hi = sqrt_interval(r_hi**3)[1]
    next12 = binary_purity(r32_hi)/haar_factor(12)
    next24 = binary_purity(r_hi**3)/haar_factor(24)
    assert sign_polynomial(12, next12, 1) > 0 and next24 > TARGET
    mid_gate = F("0.572949016877")
    r_mid = odds_interval(mid_gate)[1]
    assert binary_purity(r_mid**2)/haar_factor(24) > TARGET
    return dict(three_state_comparisons=compared, finite_8_to_12_and_24_gate=str(short_gate),
                finite_12_to_24_gate=str(mid_gate))


def cutoff_budget():
    toler = F(1, 10000)
    cuts = {8:F("2.18e-7"), 12:F("5.76e-5"), 24:F("0.00938")}
    rows = {}
    for n, rho in cuts.items():
        amplitude = TRACE_BOUND*rho**(n-1)
        haar = 1-1/haar_factor(n)
        error = haar + 2*amplitude
        assert error < toler
        lo, hi = root_bracket(n)
        assert sign_polynomial(n, lo, 1) < 0 <= sign_polynomial(n, hi, 1)
        # The homogeneity in the common transfer scale is 48 time slices in every row.
        scale, a, b = F(17, 5), F(11, 8), F(13, 7)
        assert sign_polynomial(n, a*scale**(2*n), b*scale**(2*n)) == scale**48*sign_polynomial(n, a, b)
        rows[n] = dict(cut=str(rho), haar_width_upper=float(haar), total_error_upper=float(error),
                       seed_threshold=float(hi), links_single_circle=160*n+1,
                       links_doubled_circle=320*n+1)
    assert sign_polynomial(8, F(65, 121), 1) > 0
    return rows


def direction_controls():
    outputs = {}
    for at in (8, 12):
        t, copies = F(1, 128), 128**at
        assert 1+copies*t < TRACE_BOUND
        def purity(n):
            return (1+copies*t**(2*n))/(1+copies*t**n)**2
        for n in (8, 12, 24):
            up = purity(n)
            lo = up/haar_factor(n)
            if n <= at:
                assert sign_polynomial(n, up, 1) < 0
            else:
                assert sign_polynomial(n, lo, 1) > 0
        outputs[at] = dict(excited_copies=copies, excitation="1/128",
                           u8_approx=float(purity(8)), u12_approx=float(purity(12)),
                           u24_defect_exact=str(1-purity(24)),
                           thermal_tail_24=str(copies*t**24))
    u8 = binary_purity(F(57, 100))
    assert u8/haar_factor(8) > F(65, 121) and F(57, 100)**3 > F("0.17661")
    return outputs


def verify_frozen_files():
    for filename, expected in HASHES.items():
        assert sha256((ROOT/filename).read_bytes()).hexdigest() == expected
    data = json.loads((ROOT/"math_tools/frontier_2026/midpoint-purity-haar.json").read_text())
    assert F(data["beta"]) == F("2.299188")
    assert F(data["short_seed_extra_budget"]) == F(65, 121)*(weight_ratio(8)**2-1)
    return PIN


def trace_connection():
    # Common deterministic low/middle budget with the previously certified .0096 tail.
    tail24 = TRACE_BOUND*F("0.0096")**23
    w24 = 1/(haar_factor(24)*(1+F("0.17661")+tail24)**2)
    assert w24-TARGET > F("0.0000044600")
    seed_file = ROOT/"math_tools/frontier_2026/midpoint-purity-seam.json"
    direct_file = ROOT/"math_tools/frontier_2026/purity-direct-seam.json"
    seed = json.loads(seed_file.read_text(), parse_float=F)["one_sided_985_lower"]
    direct = json.loads(direct_file.read_text(), parse_float=F)["one_sided_985_lower"]
    p8, p24 = F("0.583473"), F("0.8417469")
    assert p8 <= seed and p24 <= direct
    short_tail = odds_interval(p8)[1]**3
    direct_tail = odds_interval(p24)[1]
    assert short_tail < F("0.074013575") and direct_tail < F("0.094848453")
    return dict(conditional_direct_haar_margin_lower=float(w24-TARGET),
                short_working_haar_margin_65_121=float(p8/haar_factor(8)-F(65, 121)),
                short_working_excited_trace24_upper=float(short_tail),
                independent_direct_haar_margin=float(p24/haar_factor(24)-TARGET),
                independent_direct_excited_trace24_upper=float(direct_tail))


if __name__ == "__main__":
    print(json.dumps(dict(frozen=verify_frozen_files(), cooling=cooling_checks(), cutoffs=cutoff_budget(),
                          controls=direction_controls(), trace=trace_connection()), indent=2))
