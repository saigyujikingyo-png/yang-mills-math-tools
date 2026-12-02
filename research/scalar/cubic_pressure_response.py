"""Deterministic checks for cubic_pressure_response.md.

The first calculation uses the SU(2) character transfer on a spatial square.
The second exactly sums a Z2 Wilson lattice with three spatial axes of length
two and one or two time slices. Run with OPENBLAS_NUM_THREADS=1.
"""

from itertools import combinations, product
from math import exp, log

import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def su2_peak(beta):
    return beta / (2 * ive(1, beta)) if beta else 1.0


def projected_square(beta, magnetic, terms):
    labels = np.arange(terms)
    ratio = ive(labels + 1, beta) / ive(1, beta)
    # Haar integral of chi_j times exp(magnetic * (cos(theta) - 1)).
    higher = np.arange(2 * terms)
    coeff = 2 * (higher + 1) * ive(higher + 1, magnetic) / magnetic
    gram = np.empty((terms, terms))
    for j in labels:
        for k in labels:
            gram[j, k] = coeff[abs(j - k):j + k + 1:2].sum()
    transfer = ratio[:, None] ** 2 * gram * ratio[None, :] ** 2
    spectrum = np.maximum(0.0, np.linalg.eigvalsh(transfer))
    spectrum /= spectrum[-1]
    log_rank = log(spectrum.sum())
    entropies = {}
    for length in (1, 2, 4, 8):
        entropy = 2 * log((spectrum ** length).sum()) - log((spectrum ** (2 * length)).sum())
        assert -1e-12 <= entropy <= (2 * length / (2 * length - 1)) * log_rank + 1e-12
        entropies[length] = entropy
    diagonal = np.dot((labels + 1) ** 2, ratio ** 4)
    assert log_rank <= log(diagonal) + 1e-12
    assert diagonal <= su2_peak(beta) + 1e-12
    return np.array([diagonal, exp(log_rank), entropies[2], entropies[4]])


def walsh(values):
    out = np.asarray(values, dtype=float).copy()
    half = 1
    while half < len(out):
        rows = out.reshape(-1, 2 * half)
        left = rows[:, :half].copy()
        right = rows[:, half:].copy()
        rows[:, :half] = left + right
        rows[:, half:] = left - right
        half *= 2
    return out


def z2_cube_data():
    sites = list(product(range(2), repeat=3))
    site_number = {x: k for k, x in enumerate(sites)}

    def shift(vertex, axis):
        moved = list(sites[vertex])
        moved[axis] ^= 1
        return site_number[tuple(moved)]

    vertices = len(sites)
    edge = {(x, a): 3 * x + a for x in range(vertices) for a in range(3)}
    endpoints = [(x, shift(x, a)) for x, a in edge]
    parents = {0: 0}
    paths = {0: 0}
    tree = set()
    queue = [0]
    for x in queue:
        for axis in range(3):
            y = shift(x, axis)
            if y not in parents:
                parents[y] = x
                e = edge[x, axis]
                tree.add(e)
                paths[y] = paths[x] ^ (1 << e)
                queue.append(y)
    chords = sorted(set(edge.values()) - tree)
    rank = len(chords)
    assert (vertices, len(edge), rank) == (8, 24, 17)
    cycle_masks = [paths[endpoints[e][0]] ^ paths[endpoints[e][1]] ^ (1 << e) for e in chords]
    currents = np.zeros(1 << rank, dtype=np.uint32)
    for j, cycle in enumerate(cycle_masks):
        size = 1 << j
        currents[size:2 * size] = currents[:size] ^ cycle
    wall_length = np.fromiter((int(v).bit_count() for v in currents), dtype=np.int16)
    parity = np.fromiter((v.bit_count() % 2 for v in range(1 << rank)), dtype=np.uint8)
    coordinates = np.arange(1 << rank)
    chord_index = {e: 1 << j for j, e in enumerate(chords)}
    spatial_action = np.zeros(1 << rank)
    for x in range(vertices):
        for a, b in combinations(range(3), 2):
            boundary = (edge[x, a], edge[shift(x, a), b], edge[shift(x, b), a], edge[x, b])
            mask = 0
            for e in boundary:
                mask ^= chord_index.get(e, 0)
            spatial_action += 2 * parity[coordinates & mask]
    return wall_length, spatial_action, endpoints


def z2_traces(beta, data):
    lengths, action, _ = data
    states = len(lengths)
    t = np.tanh(beta)
    diagonal_spectrum = t ** lengths
    kernel = walsh(diagonal_spectrum)
    d_kernel = walsh(lengths * t ** np.maximum(lengths - 1, 0) * (1 - t * t))
    weight = np.exp(-beta * action)
    trace_one = kernel[0] * weight.mean()
    d_trace_one = d_kernel[0] * weight.mean() - kernel[0] * (action * weight).mean()
    coeff = walsh(weight)
    d_coeff = walsh(-action * weight)
    pair = walsh(kernel * kernel)
    d_pair = walsh(2 * kernel * d_kernel)
    normalization = float(states) ** 3
    trace_two = np.dot(coeff ** 2, pair) / normalization
    d_trace_two = (2 * np.dot(coeff * d_coeff, pair) + np.dot(coeff ** 2, d_pair)) / normalization
    entropy = 2 * log(trace_one) - log(trace_two)
    derivative = 2 * d_trace_one / trace_one - d_trace_two / trace_two
    return kernel[0], entropy, derivative


def z2_transfer(beta, data):
    _, _, endpoints = data
    t = np.tanh(beta)
    diagonal, entropy, _ = z2_traces(beta, data)
    # Independent diagonal check from the rooted sum over all temporal Gauss transformations.
    rooted_sum = 0.0
    for spins in product((1, -1), repeat=7):
        gauge = (1,) + spins
        rooted_sum += np.prod([1 + t * gauge[x] * gauge[y] for x, y in endpoints])
    rooted_sum /= 2 ** 7
    assert abs(rooted_sum - diagonal) < 3e-11 * max(1.0, rooted_sum)
    tree_bound = (1 + t) ** 17
    assert diagonal <= tree_bound * (1 + 1e-12)
    assert -1e-10 <= entropy <= 2 * log(diagonal) + 1e-10
    return rooted_sum, tree_bound, entropy


def z2_response(beta_end, data):
    # One time-doubling only. Both geometries have six plaquettes per four-volume site.
    normalization = 2 * 6 * 8
    results = []
    panels = 4
    for order in (16, 24):
        x, weights = np.polynomial.legendre.leggauss(order)
        integrals = np.zeros(2)
        for panel in range(panels):
            for point, weight in zip(x, weights):
                beta = (panel + (point + 1) / 2) * beta_end / panels
                _, _, entropy_derivative = z2_traces(beta, data)
                response = entropy_derivative / normalization
                integrals += weight * np.array([response, response ** 2])
        results.append(integrals * beta_end / (2 * panels))
    _, entropy_end, _ = z2_traces(beta_end, data)
    assert np.allclose(results[0], results[1], rtol=2e-6, atol=1e-8)
    assert abs(results[1][0] - entropy_end / normalization) < 1e-9
    upper = 2 * 17 * log(1 + np.tanh(beta_end)) / normalization
    assert 0 <= results[1][1] <= upper
    return results[1][0], results[1][1], upper


def center_obstruction(side):
    sites = list(product(range(side), repeat=4))
    flags = {}
    for x in sites:
        for i in range(4):
            flags[x, i] = sum(x[:i]) % 2
    unit = {key: 0 for key in flags}
    one_link = unit.copy()
    one_link[(0, 0, 0, 0), 0] = 1

    def energy(links):
        total = 0
        for x in sites:
            for i, j in combinations(range(4), 2):
                xi, xj = list(x), list(x)
                xi[i] = (xi[i] + 1) % side
                xj[j] = (xj[j] + 1) % side
                sign = links[x, i] ^ links[tuple(xi), j] ^ links[tuple(xj), i] ^ links[x, j]
                total += 2 * sign
        return total

    assert energy(unit) == 0 and energy(one_link) == 12
    if side % 2 == 0:
        assert energy(flags) == 12 * side ** 4


def minimum_single_slot_risk(beta):
    r = 6 * beta
    # Scale by exp(r) for easy comparison at weak bare coupling.
    def integrand(x):
        secant = 2 * exp(-r * x) / (1 + exp(-2 * r * x))
        return x * x * np.sqrt(1 - x * x) * secant

    moment = (4 / np.pi) * quad(integrand, 0, 1, epsabs=2e-14)[0]
    return moment * su2_peak(r)


def main():
    center_obstruction(4)
    center_obstruction(5)
    print("SU2 square: beta, projected diagonal, Tr(T)/lambda0, S2(2), S2(4)")
    for beta in (0.5, 2.299188, 8.0, 40.0):
        low = projected_square(beta, beta, 48)
        high = projected_square(beta, beta, 72)
        assert np.allclose(low, high, rtol=1e-12, atol=1e-12)
        print(f"{beta:g}", *(f"{v:.9g}" for v in high))
    print("Z2 on a 2x2x2 slice: beta, projected diagonal, tree bound, S2(1)")
    data = z2_cube_data()
    for beta in (0.5, 1.2, 2.299188):
        print(f"{beta:g}", *(f"{v:.9g}" for v in z2_transfer(beta, data)))
    print("Z2 on [0, 1.2]: integral of response, integral of square, rigorous upper for square")
    print(*(f"{v:.9g}" for v in z2_response(1.2, data)))
    print("SU2 one-slot conditional risk, times exp(6 beta)")
    for beta in (0.0, 1.0, 2.299188, 8.0):
        print(f"{beta:g} {minimum_single_slot_risk(beta):.9g}")
    assert abs(minimum_single_slot_risk(0) - 0.25) < 1e-12


if __name__ == "__main__":
    main()
