#!/usr/bin/env python3
"""Finite exact controls for the terminal-cap theorem, not Wilson data."""
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path

counts = Counter()


def check(name, value):
    if not value:
        raise AssertionError(name)
    counts[name] += 1


def main():
    for A in (Q(1,7), Q(1), Q(13,4)):
        for C in (Q(0), Q(1,13), Q(1), Q(3), Q(81)):
            x = C/A
            delta = Q(2) if x <= 1 else 2/x
            check("admissible_linear_cap", 0 < delta <= 2)
            scaled_derivative = C*delta/(2*A)-1
            check("linear_cap_optimality", scaled_derivative <= 0 if x <= 1 else scaled_derivative == 0)
            check("linear_prehit_cost", C*delta/(2*A) == (x if x <= 1 else 1))
    for A in (Q(1,3), Q(2), Q(7)):
        for y in (Q(1,9), Q(1,2), Q(1)):
            delta = y*y
            C = 4*A/y
            check("half_power_stationary_cap", C*y/(4*A) == 1)
            check("half_power_cost", C*y/(2*A) == 2)
            check("half_power_scale", (C/(2*A))**2*delta == 4)
    for A in (Q(1), Q(2,3), Q(11,7)):
        for y in (Q(1,5), Q(1,2), Q(1)):
            for share in (Q(0), Q(1,4), Q(3,4), Q(1)):
                C1 = 4*A*share/y
                C2 = 2*A*(1-share)/(y*y)
                check("mixed_cap_stationary_equation", 2*C2*y*y+C1*y == 4*A)
                square = C1*C1+32*A*C2
                root = 8*A/y-C1
                check("mixed_stable_root", root >= 0 and root*root == square)
                check("mixed_denominator_formula", y*(C1+root) == 8*A)
    for start in (Q(1,16), Q(1,3), Q(1), Q(3,2)):
        seq = [start, (start+2)/2, (start+6)/4, Q(2)]
        product = Q(1)
        for a,b in zip(seq,seq[1:]):
            check("monotone_q_control", 0<a<=b<=2)
            product *= b/a
        check("exact_terminal_ratio", product == 2/start)
    for g in (Q(0), Q(1,2), Q(4), Q(19)):
        for A in (Q(1,7), Q(1), Q(3)):
            for p_over_t in (Q(0), Q(1), Q(4608)):
                h = A+p_over_t/2
                if g >= h:
                    check("active_set_damping", g+h-p_over_t >= 2*A)
    for k in range(2,12):
        for ratio in (Q(1,2), Q(3,4), Q(1)):
            t = ratio/k
            g = k*k*t
            check("scalar_ramp_production", k*k+g*g <= 2*k*k)
        check("scalar_ramp_integral", Q(k*k,2)*Q(1,k*k)+k*(1-Q(1,k)) == k-Q(1,2))
    budget = Q(2,5)*2 + Q(1,20) + 4609*Q(1,100000) + Q(1,50)
    check("illustrative_slope_only", budget == Q(91609,100000) and budget < 1)
    result = {
        "passed": sum(counts.values()),
        "counts": dict(counts),
        "illustrative_slope_not_a_Wilson_estimate": str(budget),
        "scope": "Exact finite rational algebra for cap/initial/scale bookkeeping. No Wilson chain, "
                 "conditional-moment estimate, interval quadrature or mass-gap certification.",
    }
    path = Path(__file__).with_name("CHECKS.json")
    path.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
