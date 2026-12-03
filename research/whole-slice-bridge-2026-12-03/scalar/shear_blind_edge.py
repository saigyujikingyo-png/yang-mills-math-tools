"""Exact checks for a projected shear direction and full reversible bridges."""
from fractions import Fraction as F
import json
from math import log
from math import prod
from pathlib import Path
from runpy import run_path

import numpy as np


CARDS = Path(__file__).resolve().parents[1] / "math_tools/handoffs/2026-12-02"


def loss(x):
    return (1 - x) / (1 + x)


def edge_envelope(mean, edge):
    return loss(edge) * (1 - mean * edge) / (1 - 2 * mean + mean * edge)


def edge_floor(mean, kappa):
    lo, hi = mean, F(1)
    for _ in range(96):
        mid = (lo + hi) / 2
        if edge_envelope(mean, mid) > kappa:
            lo = mid
        else:
            hi = mid
    return -2 * log(float(hi))


def boxes():
    small = json.loads((CARDS / "wilson-return-review/return-box.json").read_text())
    large = json.loads((CARDS / "joint515-volume/volume.json").read_text())
    return [[[F(x) for x in row["exact"]] for row in small["moments"]],
            [[F(x) for x in row] for row in large["large_vacuum"]["moments"]]]


def bridge_ratio(pi, kernel, values, eigenvalue):
    """Expected midpoint conditional variance divided by stationary variance."""
    size = len(pi)
    mean = sum(x * p for x, p in zip(values, pi))
    variance = sum(p * (x - mean)**2 for x, p in zip(values, pi))
    for i, row in enumerate(kernel):
        assert min(row) > 0 and sum(row) == 1
        assert sum(p * (x - mean) for p, x in zip(row, values)) == eigenvalue * (values[i] - mean)
        assert all(pi[i] * row[j] == pi[j] * kernel[j][i] for j in range(size))
    residual = F(0)
    for left in range(size):
        for right in range(size):
            weights = [pi[i] * kernel[i][left] * kernel[i][right] for i in range(size)]
            first = sum(p * x for p, x in zip(weights, values))
            second = sum(p * x*x for p, x in zip(weights, values))
            residual += second - first**2 / sum(weights)
    return residual / variance


def product_upper(pi, kernel, values, lam, hold):
    """One symmetrized endpoint product, after removing all additive predictions."""
    def inner(x, y):
        return sum(p * a * b for p, a, b in zip(pi, x, y, strict=True))
    def apply(v):
        return [sum(a * b for a, b in zip(row, v, strict=True)) for row in kernel]
    one, phi = [1, 1, 1], [1, 1, 0]
    mean = inner(values, one)
    f = [z - mean for z in values]
    var = inner(f, f)
    pphi = apply(phi)
    j = [a * b for a, b in zip(phi, apply(pphi))]
    # Spectral calculus of D=(1+P^2)^-1 in its three eigenspaces.
    j0, j1 = inner(j, one), inner(j, f) / var
    dj = [j0 / 2 + j1 * z / (1+lam**2) + (value-j0-j1*z) / (1+hold**2)
          for value, z in zip(j, f)]
    cost = inner(j, one) - 2 * inner(j, dj)
    response = inner(f, [x*x for x in pphi]) - 2 * lam * inner(f, dj)
    assert cost > 0
    return loss(lam**2) - response**2 / (cost * var)


def paired_bridges(eigenvalue, u):
    """Each chain has the same strictly positive eigenvalues 1, eigenvalue, u^3."""
    hold = refresh = u**3
    theta = u**4
    initial = (eigenvalue - hold) / (1 - hold - refresh)
    fraction = (initial + (1 - initial) * theta - u) / (1 - u)
    z = [F(1), u, F(0)]
    pi = [fraction * theta, (1 - fraction) * theta / u]
    pi.append(1 - sum(pi))
    assert min(pi) > 0
    rare = [[(1 - hold - refresh) * pi[j] * (
                x * y / theta + (1 - x) * (1 - y) / (1 - theta))
             + refresh * pi[j] + hold * (i == j)
             for j, y in enumerate(z)] for i, x in enumerate(z)]
    rare_ratio = bridge_ratio(pi, rare, z, eigenvalue)
    # Squared risk of predicting 1 if both endpoints lie in the first two states.
    risk = F(0)
    for mass, value, row in zip(pi, z, rare):
        yes = sum(row[:2])**2
        risk += mass * (yes * (1 - value)**2 + (1 - yes) * value**2)
    rare_bound = risk / (theta * (1 - theta) * initial)
    row_upper = product_upper(pi, rare, z, eigenvalue, hold)
    assert 0 < rare_ratio <= row_upper <= rare_bound
    split = [F(1, 2), F(1, 4), F(1, 4)]
    signs = [1, -1, -1]
    spin = (eigenvalue - hold) / (1 - hold)
    common = [[(1 - hold) * split[j] * (1 + spin * x * y) + hold * (i == j)
               for j, y in enumerate(signs)] for i, x in enumerate(signs)]
    common_ratio = bridge_ratio(split, common, signs, eigenvalue)
    for kernel in (rare, common):
        assert sum(kernel[i][i] for i in range(3)) == 1 + eigenvalue + hold
    return common_ratio, rare_ratio, row_upper


NORM, J0, K0 = F(11, 200), F(63, 125), -F(231, 10000)
G11, G12, G22 = F(483, 50), -F(64, 125), F(143, 1000)


def chain_statistics():
    """Rational sums of the actual binary floating-point frame values."""
    parent = CARDS / "signed-shift-audit"
    with np.load(CARDS / "midpoint-gap-tools/extra-frames.npz") as extra, np.load(parent / "seam-frames.npz") as old:
        frames = np.concatenate((extra["extra"], old["frames"]), axis=2)
    labels = (["W1", "W3", "W5", "W7"] + [f"K{i}" for i in range(8)] + ["B12", "B22"]
              + json.loads((parent / "seam.json").read_text())["labels"])
    assert frames.shape == (16, 48, len(labels))
    stats = {}
    for name, column in zip(labels, frames.transpose(2, 0, 1), strict=True):
        chains = [sum(F(float(v)) for v in chain) / len(chain) for chain in column]
        center = sum(chains) / 16
        se_squared = sum((v - center)**2 for v in chains) / (15 * 16)
        stats[name] = center, se_squared
    return stats


def check_scores(moment, unit_cost, moment_boxes, rect, stats):
    """Two scores with responses proportional to w and a positive residual cost Gram."""
    scale = 1 / (NORM * (1 - moment(2)))
    leftover = [g - unit_cost * scale**2 * c for g, c in
                ((G11, J0**2), (G12, J0*K0), (G22, K0**2))]
    assert leftover[0] > 0 and leftover[0] * leftover[2] > leftover[1]**2
    observed = {"B": G11, "B12": G12, "B22": G22}
    observed.update({k: NORM * moment(int(k[1:])) for k in stats if k.startswith("W")})
    for j in range(8):
        response = (moment(j) - moment(j+2)) / (1 - moment(2))
        observed[f"J{j}"], observed[f"K{j}"] = J0 * response, K0 * response
    assert rect.keys() <= observed.keys()
    assert all(lo < observed[k] < hi for k, (lo, hi) in rect.items())
    assert observed.keys() == stats.keys()
    assert all((observed[k]-center)**2 < F(49, 4) * se2 for k, (center,se2) in stats.items())
    assert all(lo < moment(i) < hi for box in moment_boxes
               for i, (lo, hi) in enumerate(box, 1))


def data_control(u, moment_boxes, rect, stats):
    fast = [F(i, 1000) for i in (10, 18, 34, 42)]
    # The rare eigenfunction grows as u^-2. This weight also bounds both scores.
    slow, weight = F(1, 2), u**8
    weights = [F(1, 4) - weight * prod((slow-y)/(x-y) for y in fast if y != x) for x in fast]
    assert min(weights) > 0 and sum(weights) + weight == 1
    def moment(n):
        return sum(p * x**n for p, x in zip(weights, fast)) + weight * slow**n
    assert [moment(j) for j in (1, 2, 3)] == [F(13,500), F(209,250000), F(3757,125000000)]
    good, poor, row_upper = paired_bridges(slow, u)
    w_fast = [p*(1-x*x)**2 for p,x in zip(weights, fast)]
    w_slow = weight * (1 - slow**2)**2
    tilt = w_slow / (sum(w_fast) + w_slow)
    ratios = {}
    for branch, slow_ratio in (("good", good), ("poor", poor)):
        unit_cost = NORM * (w_slow/slow_ratio + sum(w/loss(x*x) for w,x in zip(w_fast, fast)))
        check_scores(moment, unit_cost, moment_boxes, rect, stats)
        fast_ratio = sum(w*loss(x*x) for w,x in zip(w_fast,fast)) / sum(w_fast)
        ratios[branch] = float((1-tilt)*slow_ratio + tilt*fast_ratio)
    return {"u": str(u), "columns": len(stats), **ratios,
            "poor_slow_upper_one_product": float(row_upper)}


def gaussian_controls(moment_boxes, rect, stats):
    side = run_path(str(CARDS / "midpoint-gap-tools/coverage.py"))
    _, _, _, points, weights, eps = side["matched_model"]()
    for masses, tail in (([F(1,4)]*4, F(0)), (weights, eps)):
        def moment(j):
            return sum(p*x**j for x,p in zip(points,masses)) + tail*side["slow_moment"](j)
        check_scores(moment, NORM * (1 - moment(4)), moment_boxes, rect, stats)


def run():
    moment_boxes = boxes()
    seam = json.loads((CARDS / "signed-shift-audit/seam.json").read_text(), parse_float=F)
    rect = dict(zip(seam["labels"], seam["same_data_two_sided_endpoints"], strict=True))
    stats = chain_statistics()
    gaussian_controls(moment_boxes, rect, stats)
    for lam in (F(1, 40), F(1, 2), F(4, 5)):
        for i in (2, 3, 4, 5):
            good, poor, _ = paired_bridges(lam, F(1, 10**i))
            assert 0 < poor < good <= loss(lam**2)
    for j in range(2, 11):
        edge = F(j, 12)
        for i in range(1, j):
            mean = F(i, 12)
            if mean > F(1, 2):
                continue
            mass = mean / edge
            overlap = mass * (1 - edge)**2 / (1 - mass + mass * (1 - edge)**2)
            assert loss(edge) + (1 - loss(edge)) * overlap == edge_envelope(mean, edge)
    return {"hypothetical_kappa_0.1_hm_lower": [edge_floor(box[1][1], F(1, 10)) for box in moment_boxes],
            "two_gaussian_models_columns": len(stats),
            "matched_pairs": [data_control(F(1, 10**j), moment_boxes, rect, stats) for j in (3, 4, 6)]}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
