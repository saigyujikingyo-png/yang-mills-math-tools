"""Finite momentum bounds for a localized third signed translation on the five-torus."""

import argparse
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import exp, log, pi, sqrt
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.stats import t as student


FILE = Path(__file__).with_name("mixed_volume_partition_data") / "combined.json"
ORBITS = tuple(combinations_with_replacement(range(3), 3))
SHIFTS = ORBITS
ONE = np.ones(len(ORBITS))


def build_rows():
    phases = [np.array(sorted(set(permutations(j)))) * (2 * pi / 5) for j in ORBITS]
    rows = {s: np.array([np.cos(modes * s).prod(axis=1).mean() for modes in phases])
            for s in SHIFTS}
    num = np.array([np.mean(np.sin(modes[:, 0] / 2) ** 4 * np.sin(modes[:, 1] / 2) ** 2)
                    for modes in phases])
    den = np.array([np.mean(np.cos(modes[:, 0] / 2) ** 4 * np.cos(modes[:, 1] / 2) ** 2)
                    for modes in phases])
    return rows, num, den


ROWS, NUM, DEN = build_rows()
X = ROWS[0, 0, 1]
Y = ROWS[0, 1, 1]
AXIS2 = ROWS[0, 0, 2]
FACE21 = ROWS[0, 1, 2]


def feasible_rows(axis_low, next_high=None):
    # All inequalities are homogeneous in orbit weights, including after rescaling.
    restrictions = [axis_low * ONE - X, *(-v for v in ROWS.values())]
    if next_high is not None:
        restrictions.append(Y - next_high * X)
    return np.array(restrictions)


def fraction_extreme(restrictions, sign):
    # Charnes-Cooper with t eliminated by sum p=1: y=p/(den.p).
    result = linprog(sign * NUM, A_ub=restrictions, b_ub=np.zeros(len(restrictions)),
                     A_eq=DEN[None, :], b_eq=[1.], bounds=(0., None), method="highs")
    assert result.success, result.message
    law = result.x / result.x.sum()
    return (NUM @ law) / (DEN @ law), law


def ratio_range(restrictions):
    feasible = linprog(np.zeros(len(ORBITS)), A_ub=restrictions, b_ub=np.zeros(len(restrictions)),
                       A_eq=ONE[None, :], b_eq=[1.], method="highs")
    if feasible.status == 2:
        return None
    assert feasible.success, feasible.message
    return tuple(fraction_extreme(restrictions, sign)[0] for sign in (1, -1))


def orbit_vertex_max(axis_low):
    """Independent upper from the nine origin-to-orbit line segments."""
    trials = []
    for i in range(1, len(ORBITS)):
        weight = (1 - axis_low) / (1 - X[i])
        assert 0 < weight < 1
        trials.append((weight * NUM[i] / (1 - weight + weight * DEN[i]), i, weight))
    return max(trials)


def simplex_vertices(axis_low, next_high):
    vertices = np.zeros((len(ORBITS), len(ORBITS)))
    vertices[0, 0] = 1.
    for i in range(1, len(ORBITS)):
        moving = (1 - axis_low) / (1 - X[i])
        vertices[i, 0] = 1 - moving
        vertices[i, i] = moving
    assert vertices.min() >= 0
    assert np.max((vertices @ Y) / (vertices @ X)) <= next_high
    assert min(np.min(vertices @ row) for row in ROWS.values()) > 0
    return vertices


class Segment(NamedTuple):
    lower: float
    upper: float
    n0: float
    d0: float
    nslope: float
    dslope: float

    def parts(self, value):
        diff = value - self.lower
        return self.n0 + diff * self.nslope, self.d0 + diff * self.dslope

    def ratio(self, value):
        n, d = self.parts(value)
        return n / d


def one_ratio_design(vertices, observed, reference):
    """Exact edge reduction of the worst identification width after one exact ratio."""
    ref = vertices @ reference
    assert min(ref) > 0
    values, nums, dens = (vertices @ row / ref for row in (observed, NUM, DEN))
    # Sampling the endpoints separately covers edges parallel to a ratio level.
    edges = [Segment(z, z, n, d, 0., 0.) for z, n, d in zip(values, nums, dens)]
    for i, j in combinations(np.argsort(values), 2):
        delta = values[j] - values[i]
        if delta > 2e-13:
            edges.append(Segment(values[i], values[j], nums[i], dens[i],
                                 (nums[j] - nums[i]) / delta, (dens[j] - dens[i]) / delta))
    best = (0., values[0], 0., 0.)
    for first, second in combinations(edges, 2):
        lo, hi = max(first.lower, second.lower), min(first.upper, second.upper)
        if lo > hi + 2e-13:
            continue
        trials = [lo, hi]
        n1, d1 = first.parts(lo)
        n2, d2 = second.parts(lo)
        a1 = first.nslope * d1 - n1 * first.dslope
        a2 = second.nslope * d2 - n2 * second.dslope
        if a1 * a2 > 0:
            s1, s2 = sqrt(abs(a1)), sqrt(abs(a2))
            divisor = s1 * second.dslope - s2 * first.dslope
            if abs(divisor) > 1e-15:
                station = lo + (s2 * d1 - s1 * d2) / divisor
                if lo < station < hi:
                    trials.append(station)
        for z in trials:
            u, v = sorted((first.ratio(z), second.ratio(z)))
            if v - u > best[0]:
                best = (v - u, z, u, v)
    return best


def archived_rectangle(data, alpha):
    a, b = data["log_ratios"]
    sa, sb = np.sqrt(np.diag(data["log_covariance"]))
    da, db = data["df_by_path"]
    return exp(a - student.ppf(1 - alpha / 2, da) * sa), exp(b + student.ppf(1 - alpha / 2, db) * sb)


def physical_fit(data):
    """Working least-squares projection onto the realizable near-vacuum boundary."""
    a, b = data["log_ratios"]
    sa, sb = np.sqrt(np.diag(data["log_covariance"]))
    amin = -log(2 - exp(b))

    def objective(log_x):
        log_next = log(2 - exp(-log_x))
        return ((log_x - a) / sa) ** 2 + ((log_next - b) / sb) ** 2

    result = minimize_scalar(objective, bounds=(amin, 0), method="bounded",
                             options={"xatol": 2e-15})
    assert result.success
    return result.x, log(2 - exp(-result.x)), result.fun


def sign_and_coefficient_test():
    for signed, row in ((False, DEN), (True, NUM)):
        sign = -1 if signed else 1
        combination = (3 * ONE + sign * 7 * X + AXIS2 + 4 * Y + sign * FACE21) / 16
        np.testing.assert_allclose(row, combination, atol=2e-16)
        # Independent endpoint enumeration: two labelled eight-corner words.
        weights = {}
        for d, e in product(product(range(2), repeat=3), repeat=2):
            off = (d[0] + d[2] - e[0] - e[2], d[1] - e[1], 0)
            shift = tuple(sorted(abs(a) for a in off))
            weights[shift] = weights.get(shift, 0) + sign ** (sum(d) + sum(e))
        assert weights == {(0, 0, 0): 12, (0, 0, 1): sign * 28,
                           (0, 0, 2): 4, (0, 1, 1): 16, (0, 1, 2): sign * 4}


def unresolved_numerator(restrictions, additional):
    """Largest difference of N_s/Z for two laws with the same available moments."""
    known = [X, Y, *additional]
    zero = np.zeros(len(ONE))
    equality = [np.r_[ONE, zero], np.r_[zero, ONE], *(np.r_[r, -r] for r in known)]
    blocks = np.block([[restrictions, np.zeros_like(restrictions)],
                       [np.zeros_like(restrictions), restrictions]])
    result = linprog(np.r_[-NUM, NUM], A_ub=blocks, b_ub=np.zeros(len(blocks)),
                     A_eq=equality, b_eq=[1., 1., *np.zeros(len(known))], method="highs")
    assert result.success, result.message
    first, second = np.split(result.x, 2)
    widths = [(NUM @ p) / (DEN @ p) for p in (first, second)]
    return -result.fun, widths[0] - widths[1], first, second


def check_dual_planes():
    """Explicit Chebyshev duals for the deficit-normalized numerator rows."""
    root = sqrt(5)
    for add_axis in (False, True):
        deficit = (1 - X)[1:]
        z = (1 - Y[1:]) / deficit
        if add_axis:
            fit = (60 - 3 * root) / 128 + (root - 15) * z / 64
            fit += (root - 5) / 128 * (1 - AXIS2[1:]) / deficit
            epsilon = 5 / 128
        else:
            fit = (45 + 3 * root) / 128 - (5 + root) * z / 32
            epsilon = 5 * (root - 1) / 128
        np.testing.assert_allclose(np.max(np.abs(NUM[1:] / deficit - fit)), epsilon, atol=2e-16)


def include_axis_data(data, file):
    """Four directional 1.25% tails form the specified joint 95% working region."""
    new = json.loads(file.read_text())
    assert (new["L"], new["N"], new["beta"], new["displacement"]) == (5, 5, data["beta"], [2, 0, 0])
    assert new["new_seeds_disjoint"]
    assert new["primary_reporting"] in ("pooled", "separate_batches")
    base = feasible_rows(*archived_rectangle(data, .025))
    intervals = {}
    for name, group in [*new["batches"].items(), ("pooled", new["pooled"])]:
        error = student.ppf(.9875, group["df"]) * group["se"]
        lo, hi = exp(group["log_ratio"] - error), exp(group["log_ratio"] + error)
        region = np.vstack([base, lo * ONE - AXIS2, AXIS2 - hi * ONE])
        result = ratio_range(region)
        intervals[name] = result
        label = "empty" if result is None else f"[{result[0]:.9f},{result[1]:.9f}]"
        print(f"new R20 {name}: raw [{lo:.9f},{hi:.9f}], joint u_s {label}")
    names = ("pooled",) if new["primary_reporting"] == "pooled" else tuple(new["batches"])
    primary = [intervals[name] for name in names if intervals[name] is not None]
    envelope = (min(r[0] for r in primary), max(r[1] for r in primary)) if primary else None
    print("registered new-archive reporting rule:", new["primary_reporting"], "joint envelope", envelope)
    if new["primary_reporting"] == "pooled":
        pooled = new["pooled"]
        axis_low, _ = archived_rectangle(data, .025)
        err = student.ppf(.9875, pooled["df"]) * pooled["se"]
        double_low = exp(pooled["log_ratio"] - err)
        region = np.vstack([base, double_low * ONE - AXIS2,
                            AXIS2 - exp(pooled["log_ratio"] + err) * ONE])
        active = .4 * (2 * ONE - X - AXIS2)
        any_active = ONE.copy()
        any_active[0] = 0
        for row, target in ((active, .4 * (2 - axis_low - double_low)),
                            (any_active, 1.2 * (2 - axis_low - double_low))):
            fit = linprog(-row, A_ub=region, b_ub=np.zeros(len(region)), A_eq=ONE[None, :],
                          b_eq=[1.], method="highs")
            assert fit.success
            np.testing.assert_allclose(-fit.fun, target, atol=1e-14)
        print(f"registered region: P(j_x != 0) <= {.4*(2-axis_low-double_low):.9f}, "
              f"P(j=0) >= {1-1.2*(2-axis_low-double_low):.9f}")
        # This symmetry-selected contrast was derived after the new archive was opened.
        var_a, var_c = data["log_covariance"][0][0], pooled["se"] ** 2
        variance = var_a + var_c
        dof = variance ** 2 / (var_a ** 2 / data["df_by_path"][0] + var_c ** 2 / pooled["df"])
        contrast = data["log_ratios"][0] + pooled["log_ratio"]
        low_log = contrast - student.ppf(.95, dof) * sqrt(variance)
        k_min = 2 * (1 + np.cos(4 * pi / 5))
        deficit_product = -np.expm1(low_log)
        if deficit_product >= 0:
            delta = 2 * deficit_product / (
                1 + k_min + sqrt((1 + k_min) ** 2 - 4 * k_min * deficit_product))
            upper, orbit, mass = orbit_vertex_max(1 - delta)
            np.testing.assert_allclose((1 - delta) * (1 - delta * k_min), exp(low_log), atol=2e-16)
            assert ORBITS[orbit] == (2, 2, 2) and 0 < mass < 1
            print(f"exploratory symmetric log product {contrast:.9f} +/- {sqrt(variance):.9f}, "
                  f"df {dof:.6f}, lower {low_log:.9f}, u_s <= {upper:.9f}, "
                  f"P(j_x != 0) <= {-.8*np.expm1(low_log/2):.9f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axis-two-summary", type=Path, help="completed independent R20 results.json")
    args = parser.parse_args()
    sign_and_coefficient_test()
    check_dual_planes()
    data = json.loads(FILE.read_text())
    a, b = data["log_ratios"]
    raw_rows = [X - exp(a) * ONE, Y - exp(a + b) * ONE]
    assert ratio_range(np.vstack([*raw_rows, *(-r for r in raw_rows)])) is None
    print("raw logs", data["log_ratios"], "physical fit", physical_fit(data))
    for alpha in (.05, .025, .01):
        low, high = archived_rectangle(data, alpha)
        restrictions = feasible_rows(low, high)
        lo, _ = fraction_extreme(restrictions, 1)
        hi, maximizer = fraction_extreme(restrictions, -1)
        by_vertices, idx, alpha_max = orbit_vertex_max(low)
        np.testing.assert_allclose(hi, by_vertices, atol=3e-13)
        assert idx == len(ORBITS) - 1 and sum(maximizer > 1e-9) == 2
        assert np.min([row @ maximizer for row in ROWS.values()]) > 0
        simplex_vertices(low, high)
        print(f"{100*(1-alpha):4.1f}%  x>={low:.9f}, t<={high:.9f}: "
              f"[{lo:.9f},{hi:.9f}], mass(222)={alpha_max:.8f}")
    low, high = archived_rectangle(data, .05)
    restrictions = feasible_rows(low, high)
    u_max, _ = fraction_extreme(restrictions, -1)
    w_min = 1 - 1.5 * (1 - low)
    lone_low = exp(data["log_ratios"][0] - student.ppf(.95, data["df_by_path"][0]) *
                   sqrt(data["log_covariance"][0][0]))
    print(f"Axis-only 95% upper {orbit_vertex_max(lone_low)[0]:.9f}")
    for name in ("batch-a", "batch-b"):
        batch = json.loads(FILE.with_name(name + ".json").read_text())
        rect = feasible_rows(*archived_rectangle(batch, .05))
        print(f"{name} 95% [0,{fraction_extreme(rect, -1)[0]:.9f}]")
    extra_shifts = [s for s in SHIFTS if s not in ((0, 0, 0), (0, 0, 1), (0, 1, 1))]
    print("same true old moments: exact N_s/Z widths and attained u_s differences")
    for shift in extra_shifts:
        nwidth, achieved, _, _ = unresolved_numerator(restrictions, [ROWS[shift]])
        print(f"{shift}: {nwidth:.9f}, {achieved:.9f}")
        if shift == (0, 0, 2):
            upper = nwidth * (1 + u_max) / w_min
            print(f"  rigorous worst ratio upper {upper:.9f}")
    nwidth, *_ = unresolved_numerator(restrictions, [])
    np.testing.assert_allclose(nwidth, (1-low)*5*(sqrt(5)-1)/64, atol=2e-15)
    axis_width = unresolved_numerator(restrictions, [AXIS2])[0]
    np.testing.assert_allclose(axis_width, (1-low)*5/64, atol=2e-15)
    vertices = simplex_vertices(low, high)
    print("old uncertainty retained: worst u_s width after exact new z/Z, z/R10, z/R11")
    for shift in extra_shifts:
        entries = []
        for ref in (ONE, X, Y):
            width, at, amin, amax = one_ratio_design(vertices, ROWS[shift], ref)
            fixed = np.vstack([restrictions, ROWS[shift] - at * ref, at * ref - ROWS[shift]])
            np.testing.assert_allclose([amin, amax], [fraction_extreme(fixed, d)[0] for d in (1, -1)],
                                       atol=5e-11)
            entries.append((width, at))
        np.testing.assert_allclose(entries[0][0], u_max, atol=2e-13)
        print(f"{shift}: " + ", ".join(f"{width:.9f} at {at:.8f}" for width, at in entries))
    max_slope = 2 * (1 + np.cos(2 * pi / 5))
    contrast = (1 - low) / (1 - max_slope * (1 - low))
    relative_upper = sqrt(5) * (1 - low) * (contrast + (2 + contrast) * u_max) / (16 * w_min)
    print(f"Known old true moments and R21/R20: uniform u_s width <= {relative_upper:.9f}")
    ordinary_width = one_ratio_design(vertices, FACE21, AXIS2)[0]
    np.testing.assert_allclose(ordinary_width, u_max, atol=2e-13)
    if args.axis_two_summary:
        include_axis_data(data, args.axis_two_summary)


if __name__ == "__main__":
    main()
