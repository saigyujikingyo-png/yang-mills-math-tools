#!/usr/bin/env python3
"""Reproduce exact law comparisons for the concurrent ETD08 review.

Standard library only. Acceptance decisions use fractions.Fraction only.
The logarithmic entropy numbers are diagnostic floats, never acceptance tests.
This is a finite normalization check, not a Wilson continuum certificate.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import json
import math

if not __debug__:
    raise SystemExit("Exact law checks require assertions; run Python without -O.")


def main():
    parser = ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("CONCURRENT-ETD08-LAW-CHECKS.json"),
    )
    args = parser.parse_args()

    Q = [
        [F(4, 5), F(1, 10), F(1, 10)],
        [F(1, 10), F(3, 5), F(3, 10)],
        [F(1, 10), F(3, 10), F(3, 5)],
    ]
    Q2 = [
        [sum((Q[i][k] * Q[k][j] for k in range(3)), F(0))
         for j in range(3)]
        for i in range(3)
    ]
    H2 = sum((Q2[i][i] for i in range(3)), F(0))
    thermal = [Q2[i][i] / H2 for i in range(3)]
    stationary_pair = [[Q[i][j] / 3 for j in range(3)] for i in range(3)]
    thermal_row_pair = [[thermal[i] * Q[i][j] for j in range(3)] for i in range(3)]
    reflected_pair = [[Q[i][j] ** 2 / H2 for j in range(3)] for i in range(3)]

    # Exact rational acceptance checks. No float or logarithm occurs here.
    assert H2 == F(79, 50)
    assert thermal == [F(33, 79), F(23, 79), F(23, 79)]
    assert [sum(row) for row in reflected_pair] == thermal
    assert thermal_row_pair[0][1] != thermal_row_pair[1][0]
    assert reflected_pair[0][1] == reflected_pair[1][0] == F(1, 158)
    assert thermal_row_pair[0][1] == F(33, 790)
    assert stationary_pair[0][1] == F(1, 30)

    # Diagnostic illustration only. The limiting entropy statements are proved
    # analytically in CONCURRENT-ETD08-ENTROPY-REVIEW.md, not by these samples.
    rare = []
    for epsilon in [F(1, 10), F(1, 100), F(1, 10000)]:
        q_bb = 1 - epsilon + epsilon * epsilon
        cost = -math.log(float(epsilon * (2 - epsilon))) / 2
        m = 2
        H = 1 + (1 - epsilon) ** m
        thermal_b = (epsilon + (1 - epsilon) ** m * (1 - epsilon)) / H
        rare.append({
            "epsilon": str(epsilon),
            "odd_norm": str((1 - epsilon) * q_bb),
            "stationary_cost_diagnostic": float(epsilon * q_bb) * cost,
            "thermal_cost_diagnostic": float(thermal_b * q_bb) * cost,
            "reflected_cost_diagnostic": float(q_bb ** 2 / H) * cost,
        })

    result = {
        "status": "PASS",
        "scope": "Exact law-normalization comparison; entropy decimals are diagnostics, asymptotic proof is in review",
        "H2": str(H2),
        "thermal_marginal_m2": list(map(str, thermal)),
        "stationary_pair_01": str(stationary_pair[0][1]),
        "thermal_row_pair_01": str(thermal_row_pair[0][1]),
        "reflected_pair_01": str(reflected_pair[0][1]),
        "rare_state": rare,
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "status": result["status"],
        "acceptance_arithmetic": "fractions.Fraction only",
        "entropy_floats_used_for_acceptance": False,
        "output": str(args.output),
    }, indent=2))


if __name__ == "__main__":
    main()
