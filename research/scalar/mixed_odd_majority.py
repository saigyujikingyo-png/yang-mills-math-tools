"""Short-arm replica bounds in a finite gauge model, with checks by enumeration."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import beta as beta_function, betainc

from scalar.mixed_odd_replica import arm, z2_wilson


def brackets(bias, pairs):
    magnitude = np.abs(bias)
    lower = magnitude*betainc(0.5, pairs, magnitude**2)
    tie = (1-magnitude**2)**pairs / (pairs*beta_function(0.5, pairs))
    return lower, lower+tie


def check_counting():
    grid = np.linspace(-1, 1, 41)
    for m in (1, 2, 4, 9, 16):
        n, p = 2*m, (1+grid)/2
        upper = np.zeros_like(grid)
        for j in range(n+1):
            upper += abs(2*j/n-1)*math.comb(n,j)*p**j*(1-p)**(n-j)
        lower, formula = brackets(grid, m)
        np.testing.assert_allclose(upper, formula, atol=5e-15, rtol=5e-14)
        assert np.all(lower <= np.abs(grid)+1e-14)
        assert np.all(np.abs(grid) <= formula+1e-14)


def circle(transfer, translations, half):
    matrices = [np.linalg.matrix_power(transfer, b) for b in range(half+1)]
    # Positive kernels and the source filters carry the same unnormalized tag count.
    denominator = sum(np.sum(arm(matrices[half], translations, r)[0]**2) for r in range(3))
    depths = []
    for b in range(1, half+1):
        arms = [arm(matrices[b], translations, r) for r in range(3)]
        rest = matrices[half-b]
        truth = sum(np.sum((rest@np.abs(d))**2) for _,d in arms)/denominator
        depths.append(dict(b=b, truth=truth, arms=arms, rest=rest))
    return denominator, depths


def interval(depth, m, denominator):
    low_sum, up_sum = 0., 0.
    for r,(s,d) in enumerate(depth["arms"]):
        lower, upper = brackets(np.clip(d/s, -1, 1), m)
        # r=0 has identically zero signed kernel, known exactly from its filter.
        # Zero rows from accidental numerical cancellation are kept for r=1,2.
        if r == 0:
            assert not np.any(d)
            continue
        low_sum += np.sum((depth["rest"]@(s*lower))**2)
        up_sum += np.sum((depth["rest"]@(s*upper))**2)
    return low_sum/denominator, up_sum/denominator


def analyze():
    check_counting()
    t_int, shifts, _ = z2_wilson()
    exact_powers = [np.eye(len(t_int), dtype=object)]
    for _ in range(5):
        exact_powers.append(t_int@exact_powers[-1])
    transfer = np.asarray(t_int, dtype=float)
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    result = {}
    for half in (2, 3, 4, 5):
        denom, depths = circle(transfer, shifts, half)
        exact_denom = sum(np.sum(arm(exact_powers[half], shifts, r)[0]**2) for r in range(3))
        pairs = [2**n for n in range(21)]
        bounds = []
        for depth in depths:
            b = depth["b"]
            exact_numer = sum(np.sum((exact_powers[half-b]@np.abs(
                arm(exact_powers[b], shifts, r)[1]))**2) for r in (1,2))
            np.testing.assert_allclose(depth["truth"], exact_numer/exact_denom, rtol=3e-9, atol=1e-22)
            depth["truth"] = exact_numer/exact_denom
            values = [interval(depth, m, denom) for m in pairs]
            low, up = np.array(values).T
            if not (np.all(low <= depth["truth"]+2e-14) and
                    np.all(up >= depth["truth"]-2e-14) and
                    np.all(np.diff(low)>=-2e-14) and np.all(np.diff(up)<=2e-14)):
                raise ArithmeticError("replica enclosure or monotonicity failed")
            bounds.append(values)
        stages = []
        for b in range(half-1):
            next_true = depths[b+1]["truth"]
            # At the middle the signed two-arm observable already gives H_B/W.
            certified = [1-(next_true if b+2 == half else hi[1])/lo[0]
                         for lo,hi in zip(bounds[b], bounds[b+1])]
            first = next((i for i,x in enumerate(certified) if x > 0), None)
            stages.append(dict(b=b+1, H_over_W=depths[b]["truth"],
                               true_relative_loss=1-next_true/depths[b]["truth"],
                               first_positive_pairs_on_dyadic_grid=pairs[first] if first is not None else None,
                               lower_at_first=certified[first] if first is not None else None))
        result[2*half] = dict(terminal_H_over_W=depths[-1]["truth"], stages=stages)
    return result


if __name__ == "__main__":
    result = analyze()
    target = Path(__file__).with_suffix(".json")
    target.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for n, value in result.items():
        print(n, [(q["b"],q["first_positive_pairs_on_dyadic_grid"],
                   round(q["true_relative_loss"],5)) for q in value["stages"]])
