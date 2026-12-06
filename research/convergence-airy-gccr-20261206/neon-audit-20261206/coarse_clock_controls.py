#!/usr/bin/env python3
"""Exact algebraic H4 controls; no Wilson simulation or gap certificate."""

from fractions import Fraction as F
from itertools import product
import json
import sys


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def gaussian_controls():
    checks = 0
    samples = []
    for r in (F(0), F(1, 3), F(3, 4), F(99, 100), F(9999, 10000)):
        for t in (F(0), F(1, 10), F(1), F(7, 3), F(10)):
            s = 2 * (1 + r)
            q = 1 / (1 + t * s)
            d = 1 - r
            covariance_s = s * q
            variance_u = s * q / 4
            terminal = variance_u - d / 2
            require(covariance_s <= 4, "Gaussian covariance not bounded")
            require(variance_u == q * (1 - d / 2), "Initial variance mismatch")
            require(q - terminal == d * (1 + q) / 2, "Endpoint margin mismatch")
            require(2 * (q - terminal) / (1 + q) == d, "Gap normalization mismatch")
            # Exact derivative -V'=s^2 q^2/4 equals Cov(U,S|Z)^2.
            require(s * s * q * q / 4 == (covariance_s / 2) ** 2,
                    "Gaussian observation derivative mismatch")
            checks += 5
            if t == 1:
                samples.append({"r": str(r), "q": str(q),
                                "terminal_covariance": str(terminal),
                                "margin": str(q - terminal), "gap": str(d)})
    return {"arithmetic": "exact fractions", "checks": checks, "t_equals_one": samples}


def hidden_mode_controls():
    rv, rh = F(1, 3), F(99, 100)
    states = list(product((-1, 1), repeat=2))
    joint = {}
    for x, y in product(states, repeat=2):
        joint[x, y] = (1 + rv * x[0] * y[0]) * (1 + rh * x[1] * y[1]) / 16
    require(sum(joint.values()) == 1, "Not a probability law")
    require(all(p > 0 for p in joint.values()), "Kernel not strictly positive")
    require(all(p == joint[y, x] for (x, y), p in joint.items()), "Not reversible")
    groups = {}
    for (x, y), p in joint.items():
        key = x[0] + y[0]
        entry = groups.setdefault(key, [F(0), F(0), F(0), F(0)])
        for i, v in enumerate((1, x[1], y[1], x[1] * y[1])):
            entry[i] += p * v
    output = []
    for observed, (p, mx, my, cross) in sorted(groups.items()):
        require(mx == my == 0, "Hidden conditional mean detected")
        require(cross / p == rh, "Hidden residual correlation changed")
        output.append({"visible_sum": observed, "probability": str(p),
                       "hidden_mean_X": str(mx / p), "hidden_mean_Y": str(my / p),
                       "hidden_conditional_covariance": str(cross / p)})
    return {"arithmetic": "exact fractions", "spectrum": [str(x) for x in (1, rv, rh, rv * rh)],
            "noiseless_groups": output,
            "conclusion": "R w=0 and <w,C w>=99/100 even with exact visible observation"}


def block_control():
    # A concrete covariance block; eta I-C has a strictly positive Schur margin.
    a, d, c, eta = F(1, 8), F(1, 4), F(1, 8), F(1, 2)
    require(eta > d, "Schur denominator not positive")
    schur = eta - a - c * c / (eta - d)
    require(schur == F(5, 16), "Schur arithmetic mismatch")
    require((eta - a) * (eta - d) - c * c == F(5, 64), "Determinant mismatch")
    return {"arithmetic": "exact fractions", "a": str(a), "d": str(d),
            "c": str(c), "eta": str(eta), "schur_margin": str(schur)}


def main():
    require(not sys.flags.optimize, "Run without -O; exact audit mode required")
    print(json.dumps({"status": "PASS", "scope": "exact conditional-clock controls only",
                      "gaussian": gaussian_controls(), "hidden_mode": hidden_mode_controls(),
                      "retained_omitted": block_control()}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
