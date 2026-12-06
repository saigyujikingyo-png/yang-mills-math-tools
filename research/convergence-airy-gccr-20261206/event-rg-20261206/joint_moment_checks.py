"""Exact controls for the local joint-moment certificate.

These are finite algebra/probability controls, not Wilson Monte Carlo or an
actual RG coefficient/tail calculation. Run without Python optimization.
"""
from fractions import Fraction as F
from itertools import combinations
import json
import math
import random


def determinant(a):
    a = [list(row) for row in a]
    result = F(1)
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            result = -result
        value = a[j][j]
        result *= value
        for i in range(j + 1, len(a)):
            factor = a[i][j] / value
            for k in range(j + 1, len(a)):
                a[i][k] -= factor * a[j][k]
            a[i][j] = F(0)
    return result


def gaussian_overlap_controls():
    rng = random.Random(20261206)
    count = 0
    for trial in range(16):
        dimension, number = 6, 6
        vector = [rng.randrange(-3, 4) for _ in range(dimension)]
        if not any(vector):
            vector[0] = 1
        norm2 = sum(v*v for v in vector)
        # C=I+vv*/||v||^2 has exact spectrum {1,...,1,2}: K=2.
        covariance = [[F(i == j) + F(vector[i]*vector[j], norm2)
                       for j in range(dimension)] for i in range(dimension)]
        patches = [set(rng.sample(range(dimension), rng.randrange(1, 4)))
                   for _ in range(number)]
        if trial == 0:
            patches = [{0} for _ in range(number)]  # maximally repeated read
        if trial == 1:
            patches = [{i} for i in range(number)]  # disjoint reads
        overlap = max(sum(i in patch for patch in patches)
                      for i in range(dimension))
        for size in range(1, number + 1):
            for selected in combinations(range(number), size):
                counts = [sum(i in patches[b] for b in selected)
                          for i in range(dimension)]
                rank_sum = sum(len(patches[b]) for b in selected)
                # s=1/2: 2t=1/(2 nu K)=1/(4 nu).
                precision = [[F(i == j) - covariance[i][j]*counts[j]/(4*overlap)
                              for j in range(dimension)] for i in range(dimension)]
                det = determinant(precision)
                assert det > 0
                # det^(-1/2) <= 2^(rank_sum/(2 nu)), without floats.
                assert det**overlap >= F(1, 2**rank_sum)
                count += 1
    return count


def probability_controls():
    rare = F(1, 16)
    assert rare > rare**2  # equal flags cannot use marginal-product prices
    global_bad = 1 - F(99, 100)**1000
    assert global_bad > F(9999, 10000)
    # Arbitrary uncapped joint bounds may be capped by discarding labels >1.
    outcomes = [((0, 0), F(2, 5)), ((1, 0), F(1, 10)),
                ((0, 1), F(1, 10)), ((1, 1), F(2, 5))]
    raw = [F(2), F(1, 2)]
    capped = [min(F(1), r) for r in raw]
    for subset in ((0,), (1,), (0, 1)):
        actual = sum(p for flags, p in outcomes if all(flags[b] for b in subset))
        assert actual <= math.prod(raw[b] for b in subset)
        assert actual <= math.prod(capped[b] for b in subset)
    return {"correlated_joint": str(rare), "false_product": str(rare**2),
            "independent_1000_bad_probability_exceeds": "9999/10000",
            "capped_joint_checks": 3}


def example_controls():
    # e^2 < 8 by a positive series and a geometric remainder.
    partial = sum(F(2**n, math.factorial(n)) for n in range(9))
    tail = F(2**9, math.factorial(9)) / (1-F(1, 5))
    assert partial + tail < 8
    # e > 8/3, so e^8 > 2500. Also (2^(3/4))^4=8<16=2^4.
    assert F(8, 3)**8 > 2500
    incidence = F(6, 250)*8 + F(12*2, 2500)
    imbalance = F(8, 2500**2)
    assert incidence < F(1, 4)
    assert imbalance < F(1, 40000)
    return {"incidence_rational_upper": str(incidence),
            "imbalance_rational_upper": str(imbalance),
            "target": "1/40000", "wilson_input_verified": False}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps({"exact_gaussian_determinant_controls": gaussian_overlap_controls(),
                      "probability_controls": probability_controls(),
                      "combined_example": example_controls(),
                      "scope": "Exact finite controls; no actual Wilson RG input"},
                     indent=2))
