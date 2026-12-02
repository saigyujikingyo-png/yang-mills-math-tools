"""Fisher information of the exact physical-time SU(2) electric rotor bridge."""

import json
import math
from pathlib import Path

import numpy as np
from scipy.special import eval_gegenbauer, ive, roots_chebyu
from scipy.stats import t


def directional_information(multipliers, nodes=160):
    """Per tangent direction, with radial coordinates under normalized S^3 Haar."""
    x, quadrature = roots_chebyu(nodes)
    density = np.ones_like(x)
    derivative = np.zeros_like(x)
    for degree, multiplier in enumerate(multipliers[1:], start=1):
        coefficient = (degree + 1) * multiplier
        density += coefficient * eval_gegenbauer(degree, 1, x)
        derivative += 2 * coefficient * eval_gegenbauer(degree - 1, 2, x)
    assert np.min(density) > 0
    weights = 2 * quadrature / np.pi
    assert abs(weights @ density - 1) < 2e-13
    return float(weights @ ((1 - x * x) * derivative**2 / density) / 3)


def finite_beta(beta, steps, nodes=160):
    degrees = np.arange(80)
    jumps = ive(degrees + 1, beta) / ive(1, beta)
    if steps == 1:
        # The exact identity avoids cancellation near the antipode at large beta.
        information = beta * jumps[1]
    else:
        information = directional_information(jumps**steps, nodes)
    projected = 3 / (3 + 2 * information)
    actual = -math.expm1(2 * steps * math.log(jumps[1]))
    assert 0 < projected <= actual + 1e-12
    return information, projected, actual


def continuum(time, nodes=160):
    degrees = np.arange(80)
    information = directional_information(np.exp(-time * degrees * (degrees + 2) / 2), nodes)
    projected = 3 / (3 + 2 * information)
    actual = -math.expm1(-3 * time)
    assert 0 < projected <= actual + 1e-12
    return information, projected, actual


def wilson_variance_floor():
    folder = Path(__file__).resolve().parent
    smooth = json.loads((folder / "mixed_band_smooth_data/summary.json").read_text())
    norm = json.loads((folder / "mixed_band_checkerboard_data/norm/summary.json").read_text())["norm2"]
    raw = smooth["full"]["raw"]["1"]
    center_square, raw_force = raw["hh"], raw["D"]
    critical = t.ppf(1 - 0.05 / 3, smooth["df"])
    floor = norm["value"]**2 / center_square["value"]
    norm_lower = max(0., norm["value"] - critical * norm["se"])
    square_upper = center_square["value"] + critical * center_square["se"]
    raw_upper = raw_force["value"] + critical * raw_force["se"]
    fraction = floor / raw_force["value"]
    fraction_lower = norm_lower**2 / (square_upper * raw_upper)
    assert 0 < fraction_lower < fraction < 1
    print(f"6^4 Wilson q: limiting cost at least {floor:.10f} (plug-in); "
          f"fraction {fraction:.8f}, joint 95% working lower {fraction_lower:.8f}, "
          f"maximal numerator-fixed improvement {1 / fraction_lower:.6f}.")
    holdout = json.loads((folder / "mixed_band_current_data/holdout.json").read_text())
    response, endpoint = holdout["rem"], holdout["B"]
    tail = 0.05 / 4
    one_sided = t.ppf(1 - tail, smooth["df"])
    two_sided = t.ppf(1 - tail / 2, smooth["df"])
    abs_response_upper = abs(response["value"]) + two_sided * response["se"]
    norm_lower = norm["value"] - one_sided * norm["se"]
    endpoint_lower = endpoint["value"] - one_sided * endpoint["se"]
    assert norm_lower > 0 and endpoint_lower > 0
    absolute_cap = abs_response_upper**2 * (center_square["value"] + one_sided * center_square["se"]) / norm_lower**2
    print(f"Same center at k=2: optimized additional absolute term at most {absolute_cap:.9g}, "
          f"which is at most {absolute_cap / endpoint_lower:.9g} of the endpoint term (joint working bounds).")


def main():
    for beta in (0.7, 2., 5.):
        degrees = np.arange(80)
        one_step = ive(degrees + 1, beta) / ive(1, beta)
        assert abs(directional_information(one_step) - beta * one_step[1]) < 4e-13
        sequence = [finite_beta(beta, k)[0] for k in range(1, 9)]
        assert all(a > b for a, b in zip(sequence, sequence[1:]))
    print("Fixed physical bandwidth t=0.5, diffusion coefficient D=1")
    print(" beta   k     raw single-slice    mean-force bound      actual loss")
    for beta in (4, 8, 16, 32, 64):
        k = beta // 2
        information, bound, actual = finite_beta(beta, k)
        raw = finite_beta(beta, 1)[1]
        assert abs(information - finite_beta(beta, k, 220)[0]) < 1e-13
        print(f"{beta:5d} {k:3d} {raw:18.10f} {bound:19.10f} {actual:18.10f}")
    print(" continuum", continuum(.5))
    print(" t       per-direction Fisher       projected loss       inferred mass")
    for time in (.5, 1., 2., 3., 4., 5.):
        information, bound, actual = continuum(time)
        rate = math.log1p(3 / (2 * information)) / (2 * time)
        print(f"{time:4.1f} {information:24.12g} {bound:20.12g} {rate:18.10f}")
    assert abs(continuum(5.)[0] / (4 * math.exp(-15)) - 1) < 3e-6
    wilson_variance_floor()


if __name__ == "__main__":
    main()
