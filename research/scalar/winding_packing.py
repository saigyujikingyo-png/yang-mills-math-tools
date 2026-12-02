"""Count jointly conditionable Wilson links and check the SU(2) product bounds."""

from itertools import combinations, product
from math import asinh, exp, log, log1p

import numpy as np
from scipy.special import ive


def cycle_packing(length, time=0):
    """All integer lengths, three spatial directions and adjacent times."""
    points = np.indices((length,)*3)
    score = (points.sum(axis=0)+time) % length
    owner = np.full(length, -1, dtype=int)
    labels = np.arange(length//2)
    owner[2*labels] = labels % 3
    return np.array([owner[score] == axis for axis in range(3)])


def parity_packing(length, time=0):
    """Even tori, with one unused diagonal residue separating consecutive blocks."""
    if length % 2:
        raise ValueError("Parity classes require even spatial length.")
    points = np.indices((length,)*3)
    score = points.sum(axis=0) % length
    mask = np.zeros((3, length, length, length), dtype=bool)
    for k, shift in enumerate(((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))):
        layer = (k*length//4 <= score) & (score < (k+1)*length//4-1)
        x, y, z = [(points[i]-shift[i]-time) % 2 for i in range(3)]
        mask[0] |= layer & (y == 0) & (z == 0)
        mask[1] |= layer & (x == 0) & (z == 1)
        mask[2] |= layer & (x == 1) & (y == 1)
    return mask


def coarse_interiors(length, spacing, dimension):
    """Interior links on the straight coarse skeleton, oriented in every axis."""
    if length % spacing or spacing < 3:
        raise ValueError("Spacing must divide length and be at least 3.")
    point = np.indices((length,)*dimension) % spacing
    mask = []
    for i in range(dimension):
        selected = (1 <= point[i]) & (point[i] <= spacing-2)
        for j in range(dimension):
            if i != j:
                selected &= point[j] == 0
        mask.append(selected)
    return np.asarray(mask)


def check_plaquettes(mask):
    for i, j in combinations(range(len(mask)), 2):
        count = (mask[i].astype(int)+np.roll(mask[i], -1, axis=j)
                 + mask[j]+np.roll(mask[j], -1, axis=i))
        assert np.max(count) <= 1


def check_windings():
    for length in range(6, 49):
        methods = [(cycle_packing, length//6)]
        if length % 2 == 0:
            methods.append((parity_packing, length//4-1))
        for packing, minimum in methods:
            mask = packing(length)
            check_plaquettes(mask)
            counts = np.concatenate([m.sum(axis=i).ravel() for i, m in enumerate(mask)])
            assert counts.size == 3*length**2 and counts.min() == minimum
            assert counts.max() <= minimum+1
            assert not np.any(mask & packing(length, 1))
            # On the Euclidean torus use the cycle design with temporal period L,
            # or the parity design with even temporal period.
            assert not np.any(mask & packing(length, length-1))
    for dimension in (3, 4):
        for length, spacing in ((6, 3), (8, 4), (10, 5), (12, 3), (12, 4), (12, 6)):
            mask = coarse_interiors(length, spacing, dimension)
            check_plaquettes(mask)
            for start in product(range(0, length, spacing), repeat=dimension):
                for i in range(dimension):
                    index = list(start)
                    index[i] = slice(start[i], start[i]+spacing)
                    assert mask[(i, *index)].sum() == spacing-2
            assert mask.sum() == dimension*(length//spacing)**dimension*(spacing-2)
    print("All plaquettes and lines passed for L=6..48, including temporal seams.")
    print("All 12 three- and four-dimensional coarse skeletons passed.")


def joint_log_upper(length, beta):
    """An upper bound for log(sup conditional density), valid without small-error expansion."""
    samples = max(length//6, length//4-1 if length % 2 == 0 else 0)
    q = exp(-samples*asinh(1/(4*beta)))
    return 3*length**2*(log1p(q)-3*log1p(-q))


def check_multipliers():
    for beta, samples in product((.2, 1., 5., 20.), (1, 12, 50)):
        kappa = 6*beta
        q = exp(-samples*asinh(1/(4*beta)))
        partial = 0.
        for ell in range(1, 101):
            r = ive(ell+1, kappa)/ive(1, kappa)
            assert r**samples <= q**ell*(1+1e-13)
            partial += (ell+1)**2*r**samples
        assert partial <= q*(4-3*q+q*q)/(1-q)**3
    print("Checked the first 100 SU(2) multipliers for 12 parameter pairs.")
    for length in (128, 512, 2048, 8192):
        beta = 1+log(length)
        print(f"L={length:4d}, beta=1+log L, log sup-density bound "
              f"{joint_log_upper(length,beta):.6g}")


if __name__ == "__main__":
    check_windings()
    check_multipliers()
