"""Exact finite-group swap test and SU(2) seam constants, using only Python."""

from collections import Counter
from itertools import product
from math import exp, isclose, log, pi, prod, sin, sqrt


def plaquettes(bits):
    """All four positive x-t plaquettes on the 2x2 periodic Z2 lattice."""
    def link(t, x, mu):
        index = 2 * (2 * (t % 2) + x % 2) + mu
        return (bits >> index) & 1

    return tuple(1 - 2 * (link(t, x, 0) ^ link(t, x + 1, 1)
                          ^ link(t + 1, x, 0) ^ link(t, x, 1))
                 for t in range(2) for x in range(2))


def finite_group_check(beta):
    """Compare the density sum, swap action, forest law and weighted Schwarz."""
    fields = [plaquettes(state) for state in range(256)]
    raw = [exp(-beta * sum(1 - face for face in field)) for field in fields]
    partition = sum(raw)
    prob = [weight / partition for weight in raw]
    coupling = 0.25
    # Swap the links originating at t=1, both the spatial and outgoing temporal ones.
    swap_mask = 0b11110000
    affinity = acceptance = divergence = pos_moment = neg_moment = 0.0
    forest = Counter()
    for first, first_weight in enumerate(prob):
        for second, second_weight in enumerate(prob):
            toggle = (first ^ second) & swap_mask
            p = first_weight * second_weight
            q = prob[first ^ toggle] * prob[second ^ toggle]
            affinity += sqrt(p * q)
            acceptance += min(p, q)
            divergence += p * log(p / q)
            # At the first cut use output 1, at the second cut use output 2.
            # The x=0 edge is a forest of size one on each of the two slices.
            signs = fields[first][0], fields[second][2]
            forest[signs] += q
            energy = beta * sum(1 - value for value in signs)
            pos_moment += p * exp(coupling * energy)
            neg_moment += q * exp(-coupling * energy)
    mean_face = sum(weight * field[0] for weight, field in zip(prob, fields))
    expected_kl = 2 * beta * 4 * mean_face
    exact_haar = ((1 + exp(-2 * coupling * beta)) / 2) ** 2
    assert isclose(divergence, expected_kl, rel_tol=1e-11)
    assert all(isclose(mass, 0.25, abs_tol=2e-12) for mass in forest.values())
    assert isclose(neg_moment, exact_haar, rel_tol=1e-11)
    assert acceptance <= affinity + 2e-12
    assert affinity <= sqrt(pos_moment * neg_moment) + 2e-12
    return divergence, affinity, acceptance


def su2_haar(t, panels=4096):
    """Integrate exp[-t(1-cos θ)] against class Haar after scaling by sqrt(t)."""
    upper = min(pi * sqrt(t), 16)
    step = upper / panels

    def density(z):
        angle = z / sqrt(t)
        return (2 / (pi * sqrt(t)) * sin(angle)**2
                * exp(-2 * t * sin(angle / 2)**2))

    odd = sum(density(j * step) for j in range(1, panels, 2))
    even = sum(density(j * step) for j in range(2, panels, 2))
    return step * (density(0) + density(upper) + 4 * odd + 2 * even) / 3


def cycle_check():
    """Independent enumeration of replica labels for an interacting transfer kernel."""
    kernel = ((3, 1, 2), (1, 5, 1), (2, 1, 4))
    pairs = ((0, 2), (0, 1), (1, 2), (0, 2), (1, 2))
    count = len(pairs)
    bonds = []
    for j, (a, b) in enumerate(pairs):
        c, d = pairs[(j + 1) % count]
        same = kernel[a][c] * kernel[b][d]
        cross = kernel[a][d] * kernel[b][c]
        bonds.append((same - cross) / (same + cross))
    norm = corr = 0
    target = 2
    for swaps in product((0, 1), repeat=count):
        ordered = [pair[::-1] if swap else pair for pair, swap in zip(pairs, swaps)]
        weight = prod(kernel[a][c] * kernel[b][d]
                      for (a, b), (c, d) in zip(ordered, ordered[1:] + ordered[:1]))
        norm += weight
        corr += weight * (-1) ** (swaps[0] + swaps[target])
    arc = prod(bonds[:target])
    reverse_arc = prod(bonds[target:])
    assert isclose(corr / norm, (arc + reverse_arc) / (1 + arc * reverse_arc))


def main():
    print("2x2 Z2 torus, complete enumeration")
    print("beta  KL              affinity        Metropolis acceptance")
    for beta in (0.5, 1.25, 2.5):
        kl, affinity, acceptance = finite_group_check(beta)
        print(f"{beta:4.2f}  {kl:14.10f}  {affinity:14.10f}  {acceptance:14.10f}")
    cycle_check()
    print("t     SU(2) Haar integral times t^(3/2)")
    for t in (16, 64, 256, 1024):
        scaled = t**1.5 * su2_haar(t)
        print(f"{t:4d}  {scaled:.10f}")
    assert abs(scaled / sqrt(2 / pi) - 1) < 5e-4
    c1 = (7 - 4 * sqrt(3)) / (36 * sqrt(3))
    c0 = 3 * c1**2 / (4 * 1.5**5)
    print(f"SU(2), u=1: one-step scalar covariance eventual floor {c0:.10g}")


if __name__ == "__main__":
    main()
