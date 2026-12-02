"""Exact finite checks for changing the time circumference while observing its center."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student


def hidden_transfer(eigenvalues):
    """Two spatial parity bits and a positive finite hidden transfer sector."""
    energies = [F(1), F(1, 2)][:len(eigenvalues)]
    dimension = 4*len(energies)
    transfer = np.full((dimension, dimension), F(1, 64) if dimension > 4 else F(0))
    for i, (strength, eigenvalue) in enumerate(zip(energies, eigenvalues)):
        for x in range(4):
            for y in range(4):
                flips = (x ^ y).bit_count()
                transfer[4*i+x, 4*i+y] += (
                    strength*(1-eigenvalue)**flips*(1+eigenvalue)**(2-flips)/4)
    return transfer


def corner_kernels(transfer, steps):
    kernel = np.linalg.matrix_power(transfer, steps)
    positive = np.zeros(kernel.shape, dtype=object)
    signed = np.zeros(kernel.shape, dtype=object)
    columns = np.arange(len(transfer))
    for corner in range(4):
        translated = kernel[:, columns ^ corner]
        positive += translated/4
        signed += (-1)**corner.bit_count()*translated/4
    return positive, signed


def interval(transfer, b, k):
    s0, c0 = corner_kernels(transfer, b)
    s1, c1 = corner_kernels(transfer, b+k)
    s2, _ = corner_kernels(transfer, b+2*k)
    w0, w1, w2 = ((s*s).sum() for s in (s0, s1, s2))
    u0, u1 = (c0*c0).sum()/w0, (c1*c1).sum()/w1
    mu = s0*s0/w0
    score = c0/s0
    density = (w0/w1)*s2/s0
    v_early = (mu*density*score**2).sum()
    factor = v_early/u0
    loss = 1-u1/v_early
    curvature_ratio = w0*w2/w1**2
    kurtosis = (mu*score**4).sum()/u0**2
    assert (mu*density).sum() == 1
    assert (mu*density**2).sum() == curvature_ratio >= 1
    assert u1/u0 == (1-loss)*factor
    assert (factor-1)**2 <= (kurtosis-1)*(curvature_ratio-1)
    assert 0 <= loss <= 1
    return w0, w1, w2, factor, loss, kurtosis


def sectors(increments):
    """Two Z3 momentum components: both zero, one nonzero, both nonzero."""
    x = np.exp(increments[0])
    xy = np.exp(sum(increments))
    both = 4*(1-2*x+xy)/9
    one = 4*(1-x)/3-2*both
    return np.array([1-one-both, one, both])


def zero_weight(increments, four_corner):
    x, y = np.exp(increments)
    p_zero = (1+4*x+4*x*y)/9
    return 4*p_zero/(1+2*x+x*y) if four_corner else p_zero


def read_circle(file, tail=.05/4):
    paths = json.loads(file.read_text())["paths"]
    means = np.array([p["log_ratio"] for p in paths])
    # Two short upper tails and two long lower tails give joint working coverage (one grid).
    radii = [student.ppf(1-tail, len(p["per_chain"])-1)*max(
        p["se_working"], *p["se_by_block_sweeps"].values()) for p in paths]
    return means, np.array(radii)


def wilson_curvature():
    folder = Path(__file__).with_name("mixed_wilson_measure_data")
    corner_weights = np.array([1., 1/4, 1/16])
    for short_name, long_name in (("calibrated-t2", "calibrated-t3"), ("refine-t4", "refine-t6")):
        short, short_radius = read_circle(folder/f"{short_name}.json")
        long, long_radius = read_circle(folder/f"{long_name}.json")
        p, q = sectors(short), sectors(long)
        assert np.min(p) > 0 and np.min(q) > 0
        print(f"{short_name} to {long_name}")
        for four_corner, weights in ((False, np.ones(3)), (True, corner_weights)):
            normalized_p = p*weights/(p @ weights)
            normalized_q = q*weights/(q @ weights)
            projected = np.sum(normalized_q**2/normalized_p)
            p_upper = min(1., zero_weight(short+short_radius, four_corner))
            q_lower = max(0., zero_weight(long-long_radius, four_corner))
            assert 0 < p_upper <= 1 and 0 <= q_lower <= 1
            lower = np.log1p((q_lower-p_upper)**2/(p_upper*(1-p_upper))) if q_lower > p_upper else 0.
            print(f"  {'four-corner' if four_corner else 'periodic'}: "
                  f"projected log curvature {np.log(projected):.9f}; "
                  f"p00 <= {p_upper:.8f}, q00 >= {q_lower:.8f}; working lower {lower:.9f}")

    # Keep the ordinary reference runs separate when checking chain-length sensitivity.
    curvature_folder = folder.parent/"mixed_center_curvature_data"
    short, short_radius = read_circle(folder/"refine-t4.json", .01)
    long, long_radius = read_circle(folder/"refine-t6.json", .01)

    def reference(increments):
        axis, diagonal_over_axis = np.exp(increments)
        return (1+2*axis+axis*diagonal_over_axis)/4

    p, q = sectors(short), sectors(long)
    f, later_f = reference(short), reference(long)
    identified = np.sum(q**2/p)
    reference_part = (f/later_f**2)*np.sum(corner_weights*q**2/p)
    p_upper = min(1., zero_weight(short+short_radius, True))
    q_lower = max(0., zero_weight(long-long_radius, True))
    lower = np.log1p((q_lower-p_upper)**2/(p_upper*(1-p_upper))) if q_lower > p_upper else 0.
    files = [curvature_folder/"combined.json", *sorted(curvature_folder.glob("extended*.json"))]
    for file in files:
        observed = json.loads(file.read_text())
        if "c0" not in observed:
            continue
        extra = np.exp(observed["c0"])-identified
        plug_bounds = np.log(reference_part + f/later_f**2*extra*np.array([1/16, 1.]))
        ordinary_upper = observed["c0"]+student.ppf(.99, observed["degrees_of_freedom"])*observed["se_working"]
        upper = ordinary_upper + np.log(min(1., reference(short+short_radius))/reference(long-long_radius)**2)
        print(f"Fine four-corner log curvature using {file.stem}: endpoint plug-in {plug_bounds}, "
              f"within-run working interval [{lower:.9f}, {upper:.9f}]")


def main():
    for ordering in [(F(3, 4), F(1, 4)), (F(1, 4), F(3, 4))]:
        transfer = hidden_transfer(ordering)
        steps = [interval(transfer, b, 1) for b in range(1, 5)]
        ratios = F(1)
        for w0, w1, w2, *_ in steps:
            ratios *= w0*w2/w1**2
        assert ratios == steps[0][0]*steps[-1][2]/(steps[0][1]*steps[-1][1])
        factor = steps[0][3]
        assert (factor > 1) == (ordering[0] > ordering[1])
        print(f"Hidden ordering {ordering}: factor {factor} = {float(factor):.9f}, "
              f"center loss {float(steps[0][4]):.9f}, kurtosis {float(steps[0][5]):.9f}")
        far_step = interval(transfer, 60, 1)
        top = (13+np.sqrt(17))/16
        signed_top = max(ordering[0]**2, ordering[1]**2/2)
        np.testing.assert_allclose(float(1-far_step[4]), (float(signed_top)/top)**2, atol=1e-12)

    eigenvalue = F(3, 4)
    transfer = hidden_transfer([eigenvalue])
    for b in (1, 2, 4):
        for k in (1, 2):
            w0, w1, w2, factor, loss, kurtosis = interval(transfer, b, k)
            assert w0 == w1 == w2 == factor == kurtosis == 1
            assert 1-loss == eigenvalue**(4*k)
    print("Independent parity bits saturate every step, including its factor of two in time.")
    wilson_curvature()


if __name__ == "__main__":
    main()
