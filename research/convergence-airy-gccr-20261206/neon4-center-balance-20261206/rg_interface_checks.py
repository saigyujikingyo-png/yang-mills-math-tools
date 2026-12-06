#!/usr/bin/env python3
"""Exact small controls for the RG interface; no gauge RG or Monte Carlo."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse
import json
import random


def product_fraction(values):
    out = F(1)
    for value in values:
        out *= value
    return out


def star_check():
    t = F(1, 2)
    w = {}
    for spins in product((-1, 1), repeat=4):
        w[spins] = sum(product_fraction(1 + t * y * s for s in spins)
                       for y in (-1, 1)) / 2
        polynomial = (1 + t*t*sum(spins[i]*spins[j]
                                  for i in range(4) for j in range(i+1, 4))
                      + t**4*product_fraction(spins))
        assert w[spins] == polynomial > 0
    ratio = (product_fraction(value for spins, value in w.items()
                              if product_fraction(spins) == 1)
             / product_fraction(value for spins, value in w.items()
                                if product_fraction(spins) == -1))
    assert ratio == F(41**2 * 9**6, 15**8) != 1
    return {"states": len(w), "exp_16_four_spin_log_coefficient": str(ratio),
            "nonzero_four_spin_log_coefficient": True}


def twist_only_check():
    t, u = F(1, 2), F(1, 3)
    z = [sum((1+t*y)*(1+u*y*((-1)**m)) for y in (-1, 1))/2
         for m in (0, 1)]
    b = (z[0]-z[1])/(z[0]+z[1])
    assert z == [F(7, 6), F(5, 6)] and b == F(1, 6)
    return {"partitions": list(map(str, z)), "actual_bias": str(b),
            "bias_if_twist_only_factor_dropped": "0"}


def error_budget_checks():
    rng = random.Random(2026120604)
    count = 512
    for _ in range(count):
        w = [[F(rng.randrange(1, 20), rng.randrange(1, 20)) for _ in range(4)]
             for m in (0, 1)]
        r = [[F(rng.randrange(1, 30), rng.randrange(1, 30)) for _ in range(4)]
             for m in (0, 1)]
        low, high = min(sum(r, [])), max(sum(r, []))
        zb = list(map(sum, w))
        z = [sum(a*c for a, c in zip(w[m], r[m])) for m in (0, 1)]
        quotient = (z[0]/z[1])/(zb[0]/zb[1])
        assert low/high <= quotient <= high/low
        bb = abs((zb[0]-zb[1])/(zb[0]+zb[1]))
        b = abs((z[0]-z[1])/(z[0]+z[1]))
        d = (high-low)/(high+low)
        bound = (bb+d)/(1+bb*d)
        assert b <= bound
    # Exact saturation with constant remainder in each sector.
    zb = [F(9), F(4)]
    z = [3*zb[0], F(1, 2)*zb[1]]
    bb = (zb[0]-zb[1])/sum(zb)
    d = (F(3)-F(1, 2))/(F(3)+F(1, 2))
    exact = (z[0]-z[1])/sum(z)
    assert exact == (bb+d)/(1+bb*d)
    bb, d, target = F(1, 100000), F(1, 200000), F(1, 40000)
    certificate = (bb+d)/(1+bb*d)
    assert certificate < target
    return {"random_exact_cases": count, "sharp_case": str(exact),
            "rational_example_bound": str(certificate),
            "illustrative_target": str(target), "passed": True}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = {"kind": "exact finite binary controls, not gauge RG",
              "arithmetic": "fractions.Fraction",
              "star_marginalization": star_check(),
              "generated_twist_only_term": twist_only_check(),
              "relative_error": error_budget_checks()}
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
