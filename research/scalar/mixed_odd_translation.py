"""Odd translation filters, conditional sign prediction and SU(2) seam reweighting.

The dense transfer is the finite ferromagnetic Ising model on 3-by-3 slices.
The Wilson numbers are read separately from positive SU(2) partition paths.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import math

import numpy as np
from scipy.stats import t as student


def integer_checks():
    """Character-free checks on cyclic group rings with integer coefficients."""
    for order in range(2, 15):
        eye = np.eye(order, dtype=np.int64)
        shift = np.roll(eye, 1, axis=0)
        total_minus = np.zeros_like(eye)
        total_plus = np.zeros_like(eye)
        for r in range(order):
            power = np.roll(eye, r, axis=0)
            minus, plus = eye-power, eye+power
            total_minus += minus.T @ minus
            total_plus += plus.T @ plus
            # Identify the two horizontal shifts in this group-ring check.
            other = np.roll(eye, 2, axis=0)
            left = (eye+shift) @ (eye+other) @ plus
            right = (eye-shift) @ (eye-other) @ minus
            mixed = left.T @ right
            np.testing.assert_array_equal(mixed.T, -mixed)
        group_sum = np.ones_like(eye)
        np.testing.assert_array_equal(total_minus, 2*(order*eye-group_sum))
        np.testing.assert_array_equal(total_plus, 2*(order*eye+group_sum))
        np.testing.assert_array_equal(group_sum @ (eye-shift), 0)


def ising_slice(side=3, spatial_coupling=.16, temporal_coupling=.72):
    sites = side*side
    ids = np.arange(2**sites)
    bits = ((ids[:, None] >> np.arange(sites)) & 1).reshape(-1, side, side)
    spins = 2*bits-1
    magnetic = sum((spins*np.roll(spins, 1, axis=axis)).sum(axis=(1, 2))
                   for axis in (1, 2))
    flat = spins.reshape(len(ids), sites)
    electric = flat @ flat.T
    transfer = np.exp(temporal_coupling*electric
                      + spatial_coupling*(magnetic[:, None]+magnetic[None, :])/2)
    transfer /= np.max(transfer.sum(axis=1))
    translations = {}
    for x, y in product(range(side), repeat=2):
        moved = np.roll(bits, (x, y), axis=(1, 2))
        translations[x, y] = moved.reshape(len(ids), sites) @ (2**np.arange(sites))
    return transfer, translations


def arm(kernel, translations, r=None):
    positive = np.zeros_like(kernel)
    signed = np.zeros_like(kernel)
    nbits = 2 if r is None else 3
    for d in product((0, 1), repeat=nbits):
        x = d[0] if r is None else (d[0]+r*d[2]) % 3
        translated = kernel[:, translations[x, d[1]]]
        positive += translated / 2**nbits
        signed += (-1)**sum(d) * translated / 2**nbits
    return positive, signed


def dense_transfer():
    transfer, translations = ising_slice()
    half = 4
    powers = [np.eye(len(transfer)), transfer]
    for _ in range(2, 2*half+1):
        powers.append(transfer @ powers[-1])
    old, contrast = arm(powers[half], translations)
    w_old, n_old = np.sum(old**2), np.sum(contrast**2)
    old_bias = np.max(np.abs((old*contrast).sum(axis=0)/(old**2).sum(axis=0)))
    projected = sum(old[:, translations[x, 0]] for x in range(3))/3
    w_pi = np.sum(projected**2)
    orbits = {tuple(sorted({int(permutation[i]) for permutation in translations.values()}))
              for i in range(len(transfer))}
    w_new = n_new = max_bias = 0.
    rows = np.zeros((half-1, 5))  # earlier second moment, later second moment, Bayes, +, -
    for r in range(3):
        center, signed = arm(powers[half], translations, r)
        w_new += np.sum(center**2)/3
        n_new += np.sum(signed**2)/3
        for orbit in orbits:
            idx = list(orbit)
            conditional = (center[idx]*signed[idx]).sum(axis=0)/(center[idx]**2).sum(axis=0)
            max_bias = max(max_bias, np.max(np.abs(conditional)))
        for k in range(1, half):
            early, early_signed = arm(powers[half-k], translations, r)
            late, late_signed = arm(powers[half+k], translations, r)
            # The one-endpoint marginal is early*late, common constants omitted.
            earlier_moment = np.sum(late * early_signed**2 / early)
            later_moment = np.sum(early * late_signed**2 / late)
            positive = early * (powers[k] @ (np.maximum(signed, 0.)**2/center))
            negative = early * (powers[k] @ (np.minimum(signed, 0.)**2/center))
            np.testing.assert_allclose(positive.sum()+negative.sum(), np.sum(signed**2),
                                       rtol=2e-12, atol=1e-28)
            rows[k-1] += np.array([earlier_moment, later_moment,
                                    np.minimum(positive, negative).sum(),
                                    positive.sum(), negative.sum()])/3
    np.testing.assert_allclose([w_new, n_new], [(w_old+w_pi)/2, n_old/2], rtol=3e-12)
    assert old_bias > 1.e-7 and max_bias < 1.e-13
    print(f"Ising 3x3: old conditional mean max {old_bias:.9g}, "
          f"odd conditional orbit mean max {max_bias:.3g}, "
          f"old u {n_old/w_old:.9g}, odd u {n_new/w_new:.9g}")
    last_risk = 0.
    for k, (pre, post, error, pos, neg) in enumerate(rows, 1):
        risk, loss_plus, loss_minus = error/n_new, 1-post/n_new, 1-n_new/pre
        np.testing.assert_allclose([pos, neg], n_new/2, rtol=3e-12)
        assert last_risk-1e-12 <= risk <= loss_plus+1e-12 <= loss_minus+2e-12 <= 1+2e-12
        print(f"  k={k}: sign error {risk:.9f}, later loss {loss_plus:.9f}, "
              f"earlier loss {loss_minus:.9f}")
        last_risk = risk


def wilson_file(name):
    file = Path(__file__).with_name("mixed_wilson_measure_data") / (name+".json")
    if not file.exists():
        raise FileNotFoundError(file)
    paths = json.loads(file.read_text())["paths"]
    means = np.array([path["log_ratio"] for path in paths])
    radii = np.array([student.ppf(1-.05/4, len(path["per_chain"])-1)*max(
        path["se_working"], *path["se_by_block_sweeps"].values()) for path in paths])

    def weights(logs):
        axis, diag_over_axis = np.exp(logs)
        diag = axis*diag_over_axis
        w = (1+2*axis+diag)/4
        n = (1-2*axis+diag)/4
        w_pi = (1+3*axis+2*diag)/6
        return n/w, n/(w+w_pi), 3*n/(w+3*w_pi), w/(w+w_pi)

    point = weights(means)
    # Each ratio is separately linear-fractional in the positive path ratios.
    corners = np.array([weights(means + radii*np.array(sign))
                        for sign in product((-1, 1), repeat=2)])
    lo, hi = np.maximum(corners.min(axis=0), 0.), corners.max(axis=0)
    print(f"{name}: old u {point[0]:.7f}, odd u {point[1]:.7f} "
          f"[{lo[1]:.7f}, {hi[1]:.7f}], fixed extra shift {point[2]:.7f}, "
          f"odd/old {point[3]:.7f} [{lo[3]:.7f}, {hi[3]:.7f}]")


def gaussian_control():
    """A first-Hermite score and separately observed independent spectators."""
    # Integrate over polar angle, avoiding small differences of normal CDFs.
    from scipy.integrate import quad
    for momentum_mass in (0., 1.):
        for side in (8, 32, 128):
            energy = math.hypot(momentum_mass, math.sqrt(2)*2*math.pi/side)
            correlation = math.exp(-energy/2)
            angle = math.acos(correlation)
            risk = (angle-correlation*math.sin(angle))/math.pi
            integral = 2/math.pi*quad(lambda x: math.sin(x)**2, 0, angle)[0]
            assert abs(integral-risk) < 1e-14 and 0 < risk < 1-correlation**2
            print(f"Gaussian m={momentum_mass:.0f}, P={side}, sign error {risk:.7f}, "
                  f"later loss {1-correlation**2:.7f}")


def spectator_check():
    """Bayes risk of a bounded odd score survives unobserved or observed spectators."""
    # One binary signal sent through a binary symmetric channel.
    flip = Fraction(1, 5)
    for copies in (0, 1, 4, 8):
        total = Fraction(0)
        for bits in product((0, 1), repeat=copies):
            weight = Fraction(1, 3)**sum(bits) * Fraction(2, 3)**(copies-sum(bits))
            for y in (0, 1):
                pos = weight * (flip if y else 1-flip)/2
                neg = weight * (1-flip if y else flip)/2
                total += min(pos, neg)
        assert total == flip


if __name__ == "__main__":
    integer_checks()
    dense_transfer()
    for name in ("calibrated-t2", "calibrated-t3", "refine-t4", "refine-t6"):
        wilson_file(name)
    gaussian_control()
    spectator_check()
