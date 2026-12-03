#!/usr/bin/env python3
"""Exact checks for the collective-mode counterexample, not Wilson tests."""
from fractions import Fraction as F
import json
from pathlib import Path


def matmul(a, b):
    return [[sum((x*y for x,y in zip(row,col)),F()) for col in zip(*b)] for row in a]


def main():
    reports = []
    for n in (2, 4, 9, 25):
        k = [[F(1,n) for _ in range(n)] for _ in range(n)]
        assert matmul(k,k) == k
        assert all(sum(row) == 1 for row in k)
        assert all(k[i][i] == F(1,n) for i in range(n))
        # Rayleigh quotient of the all-ones vector: c^T K c / c^T c = 1.
        rq = sum((sum(row) for row in k),F()) / n
        assert rq == 1
        reports.append({"N":n, "single_word_prediction":str(F(1,n)),
                        "collective_prediction":str(rq), "projection_exact":True})
    result = {"scope":"finite-dimensional exact counterexample only",
              "checks":reports,"passed":True}
    dest = Path(__file__).with_name("gram_angle_check.json")
    dest.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
