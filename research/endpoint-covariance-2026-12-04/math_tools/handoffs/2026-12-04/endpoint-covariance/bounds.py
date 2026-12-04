"""Rational bounds for the posterior of the winding reader given two time slices."""
from fractions import Fraction as F
from math import isqrt

HEAT = F(42, 100)
Y = F(804, 1000)
G = 8
EPS = F("8.28e-64")
INPUTS = {
    "original": (F(".000037199"), F(".000005516"), None),
    "original_with_cost": (F(".000037199"), F(".000005516"), F(".002330")),
    "second_cohort": (F(".000045117"), F(".000002932"), F(".002262")),
}


def sqrt_up(value):
    scale = 1 << 110
    floor = isqrt(value.numerator * scale**2 // value.denominator)
    return F(floor + 1, scale) if floor * floor * value.denominator != value.numerator * scale**2 else F(floor, scale)


def pow_quarter(value, numerator):
    # Only exponents with denominator four occur. Round both square roots upwards.
    exponent, remainder = divmod(numerator, 4)
    return value**exponent * sqrt_up(sqrt_up(value))**remainder


def certificate(ell, source, bins=256):
    response, energy, propagated_cost = INPUTS[source]
    assert ell >= 4
    thresholds = [F(i, 100) for i in range(1, 100)] + [F(1, 2**i) for i in range(1, 29)]
    maximum = F(0)
    worst = None
    for i in range(bins):
        low, high = HEAT * i / bins, HEAT * (i + 1) / bins
        std = min(Y**8, (HEAT-low)/2)
        heat4 = HEAT * pow_quarter(max(std, high), 2*ell-4)
        joint_factor = HEAT**2 * pow_quarter(max(std*std, std*high), ell-4)
        std_power = pow_quarter(std, ell)
        gh_arm = G**2 * std_power
        if propagated_cost is not None:
            gh_arm = min(gh_arm, propagated_cost * pow_quarter(std, ell-1))
        f_arm = energy * std_power
        f_infty = F(301,16)

        def split(good, bad):
            # Float search proposes a rational t. Only its exact bound is used.
            gf, bf = float(good), float(bad)
            def score(t):
                x = float(t)
                return gf/x + bf*x/(1-x)**2
            t = min(thresholds, key=score)
            return good/t + bad*t/(1-t)**2

        def posterior(arm, magnitude):
            return split(2*arm+magnitude**2*joint_factor, magnitude**2*heat4)

        def interaction(magnitude):
            residual = sqrt_up(joint_factor)+2*sqrt_up(heat4)
            return magnitude**2 * split(residual**2,9*heat4)

        f_post = min(energy,posterior(f_arm,f_infty))
        g_post = posterior(gh_arm,G)
        f_joint = min(f_post,interaction(f_infty))
        g_joint = min(g_post,interaction(G))
        direct = sqrt_up(f_post*g_post)
        additive = 2*sqrt_up(f_arm*gh_arm) + sqrt_up(f_joint*g_joint)
        bound = min(direct, additive)
        if bound > maximum:
            maximum = bound
            worst = [i, "two posteriors" if direct <= additive else "additive and interaction"]
    common = maximum
    signed = max(F(0), response-common)
    share = 2*EPS*signed**2/(3*12**2*energy)
    return dict(ell=ell, source=source, bins=bins, worst_cell_and_method=worst,
                common_upper=float(common), covariance_lower=float(signed), spatial_share_lower=float(share))


def checks():
    for ratio in (F(1,7), F(0), F(3,8), F(7,8), HEAT):
        for n in range(1,34):
            assert pow_quarter(ratio,n)**4 >= ratio**n
    rows = [certificate(ell,tag) for tag,ells in (
        ("original",(22,23,24,31,96)), ("original_with_cost",(18,19,20)),
        ("second_cohort",(16,17,18))) for ell in ells]
    assert rows[1]["spatial_share_lower"] > 4.08e-72
    assert rows[6]["spatial_share_lower"] > 7.96e-71
    assert rows[9]["spatial_share_lower"] > 4.43e-72
    return rows
