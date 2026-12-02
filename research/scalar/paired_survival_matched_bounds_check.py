"""Independent finite-matrix checks of the middle-kernel weights and spectral bounds."""
import argparse
import json
from fractions import Fraction as F
from itertools import product
from math import exp, isclose

import numpy as np
from scipy.stats import t as student

from scalar.paired_survival_matched_bounds import DATA, finite_cap, orbit_factor, slope_at_cut


def verify(seed):
    rng = np.random.default_rng(seed)
    directions = [p for p in product((-1, 0, 1), repeat=3)
                  if p != (0, 0, 0) and next(x for x in p if x) == 1]
    dim = 3 * len(directions) + 2
    eye = np.eye(dim)
    shifts = [eye.copy() for _ in range(3)]
    transfer = np.zeros((dim, dim))
    top = rng.uniform(.62, .95, size=3)
    charged = rng.uniform(.1, .24, size=3)
    for i, character in enumerate(directions):
        section = slice(3*i, 3*i+3)
        level = np.count_nonzero(character) - 1
        transfer[section, section] = charged[level]*np.eye(3) + (top[level]-charged[level])/3
        for axis, shift in enumerate(shifts):
            shift[section, section] = np.roll(np.eye(3), character[axis], axis=1)
    transfer[-2:, -2:] = np.diag([.84, .55])
    transfer += rng.uniform(.0001, .003)
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    assert np.min(transfer) > 0
    ux, uy = shifts[:2]
    plus = (eye+ux) @ (eye+ux) @ (eye+uy) / 8
    minus = (eye-ux) @ (eye-ux) @ (eye-uy) / 8
    tp = [np.linalg.matrix_power(transfer, t) for t in range(37)]
    z = np.trace(tp[3])
    p = np.trace(tp[6])/z**2
    a = (1-np.trace(ux @ tp[3])/z)/12
    # Round the independently calculated inputs safely outwards.
    purity, cap = F(int(np.floor(p*10**12)), 10**12), F(int(np.ceil(a*10**12)), 10**12)
    for n in (10, 12, 14, 18, 36):
        W = np.linalg.norm(tp[n//2] @ plus)**2
        period = F(n, 3)
        q = finite_cap(cap, purity, period)
        first_parent = tp[3] @ plus
        old = first_parent
        h = 1.
        for j, cut in enumerate((3, 5)):
            C = first_parent if j == 0 else tp[2] @ old
            d = tp[cut] @ minus
            m = d*d/C
            K = tp[n-2*cut]
            before = np.sum(C*(K @ C))/W
            cross = np.sum(m*(K @ C))/W
            end_pair = np.sum(m*(K @ m))/W
            raw_e = float(slope_at_cut(q, F(cut, 3)))
            e = raw_e*float(orbit_factor(4*cap/purity, period, F(cut, 3)))
            assert abs(before-h) < 2e-13 and abs(np.sum(m*C) - np.sum(d*d)) < 2e-13
            assert np.linalg.norm(d)**2/W <= raw_e**2 + 1e-13
            assert end_pair <= e**2 + 1e-13 and cross <= e*np.sqrt(before) + 1e-13
            if j == 1 and n in (10, 12, 14):
                if n == 10:
                    assert abs(cross - np.sum(d*d)/W) < 2e-13
                else:
                    c, g = (5/6, 25/144) if n == 12 else (3/4, 1/4)
                    assert np.linalg.norm(tp[2] @ (K-c*eye), 2) <= g + 2e-13
                    first_e = float(slope_at_cut(q, 1))
                    rhs = c*raw_e**2 + g*raw_e*(float(purity)**(1/float(period)-.5)+first_e)/2
                    assert cross <= rhs + 1e-13
            old = (C+m)/2
            h = np.linalg.norm(tp[n//2-cut] @ old)**2/W
            assert abs(h - (before + 2*cross + end_pair)/4) < 2e-13


def refit():
    from scalar.mixed_paired_matched import read
    from scalar.mixed_paired_sewn import inspect

    for side in (3, 6):
        measured = inspect([read(side, chain) for chain in range(16)], ten_step_character=False)
        lower = exp(measured["log_ratio"] - student.isf(.02, 15) * measured["se_working"])
        archived = json.loads((DATA / f"l{side}.json").read_text())
        for field in ("log_ratio", "se_working"):
            assert isclose(measured[field], archived[field], rel_tol=2e-12)
        assert isclose(lower, archived["lower_purity_98"], rel_tol=2e-12)
        print(f"{side}^3: all 16 raw ladders reproduce the purity lower endpoint {lower:.15g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true", help="also refit the 32 original BAR ladders")
    args = parser.parse_args()
    for value in (17, 47, 83, 117):
        verify(value)
    print("40 complete positive-matrix updates agree with the spectral and survival bounds.")
    if args.refit:
        refit()
