"""Exact axial-transfer checks. Reading the companion Wilson archive is optional."""

import argparse
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
from pathlib import Path


def geometric_transform(side, s, squared_momentum):
    """Fourier transform of s**r + s**(L-r), including its extrapolated r=0."""
    return (1-s**side)*(1-s*s)/((1-s)**2+s*squared_momentum)


def check_kernel_bounds():
    # exp(22/7) < 24 implies sinh(pi)/pi < 4 since 3 < pi < 22/7.
    x = Q(22, 7)
    remainder = x**17/factorial(17)/(1-x/18)
    assert sum(x**i/factorial(i) for i in range(17))+remainder < 24
    assert Q(3, 2) < Q(5, 4)**2
    count = 0
    for side in range(4, 98, 2):
        # u=4 sin^2(pi/L) <= upper. The tested difference grows with u.
        upper = min(Q(2), (2*x/side)**2)
        rates = {Q(i, 32) for i in range(1, 32)}
        rates.update(1-Q(1, side)**j for j in (1, 2, 3))
        for s in rates:
            at_zero = geometric_transform(side, s, 0)
            at_upper = geometric_transform(side, s, upper)
            at_pi = geometric_transform(side, s, 4)
            antipode = 2*side*s**(side//2)
            assert at_zero-at_upper <= 3*(at_upper-at_pi)+5*antipode
            assert antipode <= at_zero
            count += 1
    return count


def verify_bond(side, s):
    # The observable is located on a bond. Its true value at r=0 is measured.
    correlation = [Q(0) for _ in range(side)]
    partition = Q(0)
    for sites in product((-1, 1), repeat=side):
        endpoints = list(zip(sites, sites[1:]+sites[:1]))
        weight = prod((1+s*i*j)/2 for i, j in endpoints)
        bonds = [Q(i+j, 2) for i, j in endpoints]
        partition += weight
        for r in range(side):
            correlation[r] += weight*bonds[0]*bonds[r]
    correlation = [g/partition for g in correlation]
    assert partition == 1+s**side
    def extension(r):
        return (1+s)**2*(s**(r-1)+s**(side-r-1))/(4*partition)
    assert correlation[0] < extension(0)
    assert all(correlation[r] == extension(r) for r in range(1, side))
    cosines = {4: (1, 0, -1, 0), 6: (1, Q(1, 2), -Q(1, 2), -1, -Q(1, 2), Q(1, 2))}
    def fourier(m):
        return sum(a*cosines[side][m*r % side] for r, a in enumerate(correlation))
    half = side//2
    antipode = side*correlation[half]
    assert fourier(half) == 0
    assert max(fourier(1), antipode) <= fourier(0) <= 4*fourier(1)-3*fourier(half)+5*antipode
    recovered = fourier(0)+2*sum((-1)**m*fourier(m) for m in range(1, half))+(-1)**half*fourier(half)
    assert antipode == recovered


def verify_counterexamples():
    for k in (2, 3, 4, 6, 8, 12, 16, 24):
        side = 2*k*k
        time_rate = 1-Q(1, side)
        # Slow uniform spin of local amplitude 1/L, plus site-private fast spins.
        zero = side*time_rate**2+Q(1, 4)
        nonzero = Q(1, 4)
        antipode = side*time_rate**2
        assert zero-antipode == nonzero and antipode > Q(side, 2)
        inverse_cost = side*(1/time_rate-time_rate)+Q(3, 2)
        assert 4*inverse_cost < Q(379, 2)

        s = 1-Q(1, k)
        spatial_zero = geometric_transform(side, s, 0)/(1+s**side)
        spatial_first_lower = geometric_transform(side, s, (Q(44, 7)/side)**2)/(1+s**side)
        zero = s**2*spatial_zero+Q(1, 4)
        first_lower = s**2*spatial_first_lower+Q(1, 4)
        antipode = 2*side*s**(2+side//2)/(1+s**side)
        assert zero >= first_lower and first_lower > Q(k, 10) and antipode < 2
        inverse_cost = spatial_zero*(1/s-s)+Q(3, 2)
        assert 4*inverse_cost < Q(379, 2)


def read_frames(path):
    """Average the signed antipodal row within whole chains, retaining covariance."""
    import numpy as np

    beta2 = Q(2299188, 1000000)**2
    with np.load(path, allow_pickle=False) as archive:
        for key in archive.files:
            side, nt = map(int, key[1:].split("_N"))
            frames = archive[key]
            half = side//2
            modes = half+1
            assert frames.shape[2] == 5*modes+4
            weights = [1]+[2*(-1)**m for m in range(1, half)]+[(-1)**half]
            def row(start):
                means = []
                for chain in frames[:, :, start:start+modes]:
                    total = sum(w*sum(map(Q.from_float, chain[:, j].tolist())) for j, w in enumerate(weights))
                    means.append(total*beta2/len(chain))
                return means
            delayed, equal = row(0), row(3*modes)
            # These are descriptive estimates. No per-frame positivity is assumed.
            def summary(chains):
                mean = sum(chains)/len(chains)
                se2 = sum((a-mean)**2 for a in chains)/(len(chains)*(len(chains)-1))
                return float(mean), float(se2)**0.5
            y2, se2 = summary(delayed)
            y0, se0 = summary(equal)
            dy, sed = summary([a-b for a, b in zip(equal, delayed)])
            print(f"L={side}, N={nt}: beta² Y2={y2:.7g} ({se2:.2g}), "
                  f"beta² Y0={y0:.7g} ({se0:.2g}), beta² difference={dy:.7g} ({sed:.2g})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frames", type=Path, help="optional path to measure43/frames.npz")
    args = parser.parse_args()
    n = check_kernel_bounds()
    for length in (4, 6):
        for rate in (Q(1, 9), Q(1, 2), Q(8, 9)):
            verify_bond(length, rate)
    verify_counterexamples()
    print(f"{n} rational kernel bounds, 6 enumerated bond rings, 2 sequences checked.")
    if args.frames:
        read_frames(args.frames)

