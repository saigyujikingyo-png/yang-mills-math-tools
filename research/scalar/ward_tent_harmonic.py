"""Exact harmonic slack and a gapless atomic control for adjacent Ward tents."""

from fractions import Fraction as F


def check(p=5, levels=36):
    # F_j = 2^(-pj)/(4 (j+1) H_(j+1)^2). Store two extra values to invert the tents.
    harmonic = F(0)
    target = []
    for j in range(levels + 2):
        harmonic += F(1, j+1)
        target.append(F(1, 4 * 2**(p*j) * (j+1)) / harmonic**2)
    weights = [2*target[j]-3*target[j+1]+target[j+2] for j in range(levels)]
    assert all(w > 0 for w in weights)
    harmonic = F(0)
    for j in range(levels):
        harmonic += F(1, j+1)
        ratio = F(j+1, 2**p*(j+2))
        harmonic_ratio = harmonic/(harmonic+F(1, j+2))
        assert target[j+1] == target[j]*ratio*harmonic_ratio**2
        assert target[j+1] < target[j]*ratio*harmonic_ratio
        partial = sum(weights[i]*(1-F(1, 2**(i+1-j))) for i in range(j, levels))
        # Telescoping remainder from all atoms beyond level 'levels', with their first moment.
        tail_mass = 2*target[levels]-target[levels+1]
        folded_tail = target[levels]-target[levels+1]
        assert partial + tail_mass - F(1, 2**(levels-j))*folded_tail == target[j]
    assert sum(weights) + 2*target[levels]-target[levels+1] == 2*target[0]-target[1] < 1
    return weights[0], target[0], target[1]


if __name__ == "__main__":
    for exponent in (3, 5, 7, 9):
        first, f0, f1 = check(exponent)
        print("p", exponent, "first positive atom", first, "F(0), F(1)", f0, f1)
