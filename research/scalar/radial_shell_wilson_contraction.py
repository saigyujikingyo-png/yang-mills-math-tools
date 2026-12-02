"""Certified first-hit comparisons on two complete digital three-spheres in 4D.

Run from the repository root with python3 -B scalar/radial_shell_wilson_contraction.py.
Floating solves only select positive test vectors. Integer inequalities certify
the bounds on the original uncompressed cofacial graph.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial, isqrt, prod
import json

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, eye
from scipy.sparse.linalg import splu


def shell_graph(length):
    half = length // 2
    assert length >= 4 and length % 2 == 0
    orbits = [(k, *xyz) for k in range(half)
              for xyz in combinations_with_replacement(range(half + 1), 3)]
    index = {key: i for i, key in enumerate(orbits)}

    def orbit_of(start, axis):
        doubled = [(2 * x + (j == axis)) % (2 * length) for j, x in enumerate(start)]
        radial = [min(x, 2 * length - x) // 2 for x in doubled]
        return index[(radial[axis], *sorted(radial[:axis] + radial[axis + 1:]))]

    rows, cols, counts, sizes = [], [], [], []
    for row, orbit in enumerate(orbits):
        k, *xyz = orbit
        size = 8 * factorial(3) // prod(factorial(n) for n in Counter(xyz).values())
        size *= prod(2 if 0 < x < half else 1 for x in xyz)
        sizes.append(size)
        adjacent = Counter()
        for nu in (1, 2, 3):
            for side in (-1, 1):
                adjacent[orbit_of([x + (side if j == nu else 0)
                                   for j, x in enumerate(orbit)], 0)] += 1
                for endpoint in (0, 1):
                    start = list(orbit)
                    start[0] = k + endpoint
                    start[nu] += min(side, 0)
                    adjacent[orbit_of(start, nu)] += 1
        for col, multiplicity in adjacent.items():
            rows.append(row)
            cols.append(col)
            counts.append(multiplicity)

    graph = csr_matrix((counts, (rows, cols)), shape=(len(orbits), len(orbits)),
                       dtype=np.int64)
    weights = np.array(sizes, dtype=np.int64)
    radius4 = np.array([(2 * k + 1)**2 + 4 * sum(x*x for x in xyz)
                        for k, *xyz in orbits])
    assert weights.sum() == 4 * length**4
    assert np.all(graph.sum(axis=1) == 18)
    weighted = graph.multiply(weights[:, None]).tocsr()
    assert (weighted != weighted.T).nnz == 0
    return graph, weights, radius4, orbit_of


def collar(radius4, radius):
    return np.flatnonzero(((2*radius)**2 <= radius4) & (radius4 < (2*radius+2)**2))


def floating_hit(graph, edge_weight, target, observation):
    free = np.flatnonzero(~np.isin(np.arange(graph.shape[0]), target))
    coupling = graph[free] * float(edge_weight)
    factor = splu((eye(len(free), format="csc") - coupling[:, free]).tocsc())
    source = coupling[:, target]
    locations = np.searchsorted(free, observation)

    def evaluate(boundary):
        return factor.solve(source @ boundary)[locations]

    return evaluate


def outward_hit(graph, edge_weight, target, boundary, observed, rounds=350):
    numerator = edge_weight.numerator
    divisor = edge_weight.denominator
    assert 18*numerator*int(max(boundary)) + divisor < 2**63
    values = np.full(graph.shape[0], max(boundary), dtype=np.int64)
    values[target] = boundary
    for _ in range(rounds):
        upper = (numerator*(graph @ values) + divisor - 1) // divisor
        upper[target] = boundary
        assert np.all(upper <= values)
        if np.array_equal(upper, values):
            break
        values = upper
    return values[observed]


def fractions_max(upper, lower):
    return max(Fraction(int(u), int(l)) for u, l in zip(upper, lower, strict=True))


def decimal_sqrt_upper(square, digits=9):
    scale = 10**digits
    floor = isqrt((square.numerator * scale**2) // square.denominator)
    ceiling = floor + (floor**2 * square.denominator < square.numerator * scale**2)
    return f"{ceiling // scale}.{ceiling % scale:0{digits}d}"


def raw_check(length, graph, orbit_of, target, observed, edge_weight):
    # Independent full four-dimensional plaquette incidence matrix.
    sites = list(product(range(length), repeat=4))
    site_index = {s: i for i, s in enumerate(sites)}
    def step(site, axis):
        shifted = list(site)
        shifted[axis] = (shifted[axis]+1) % length
        return tuple(shifted)
    rows, cols = [], []
    for site_id, site in enumerate(sites):
        for face, (u, v) in enumerate(combinations(range(4), 2)):
            rows.extend([6*site_id+face]*4)
            cols.extend([4*site_id+u, 4*site_index[step(site, u)]+v,
                         4*site_index[step(site, v)]+u, 4*site_id+v])
    incidence = coo_matrix((np.ones(len(rows), dtype=np.int64), (rows, cols))).tocsr()
    full = incidence.T @ incidence - 6*eye(4*len(sites), dtype=np.int64, format="csr")
    orbits = np.array([orbit_of(s, j) for s in sites for j in range(4)])
    lift = csr_matrix((np.ones(len(orbits), dtype=np.int64), (np.arange(len(orbits)), orbits)),
                      shape=(len(orbits), graph.shape[0]))
    assert ((full @ lift) != (lift @ graph)).nnz == 0
    free = np.flatnonzero(~np.isin(orbits, target))
    pinned = np.flatnonzero(np.isin(orbits, target))
    values = np.linspace(.3, 1, len(target))
    pinned_values = values[np.searchsorted(target, orbits[pinned])]
    coefficient = float(edge_weight)
    # Iterating on the full graph uses only sparse products.
    system = (full[free][:, free]*coefficient).tocsr()
    source = coefficient * (full[free][:, pinned] @ pinned_values)
    response = source.copy()
    for _ in range(400):
        updated = system @ response + source
        if np.max(np.abs(updated-response)) < 1e-15:
            response = updated
            break
        response = updated
    observed_free = np.isin(orbits[free], observed)
    reduced = floating_hit(graph, edge_weight, target, observed)(values)
    discrepancy = np.max(np.abs(
        response[observed_free] - reduced[np.searchsorted(observed, orbits[free][observed_free])]))
    assert discrepancy < 1e-13
    return float(discrepancy)


def compare(length, inner, outer, beta):
    graph, weights, radius4, orbit_of = shell_graph(length)
    a, b = collar(radius4, inner), collar(radius4, outer)
    assert inner < outer and outer+1 <= length//2 and len(a) and len(b)
    edge_weight = beta/4
    assert 18*edge_weight < 1
    ab = floating_hit(graph, edge_weight, b, a)
    ba = floating_hit(graph, edge_weight, a, b)
    wa = np.ones(len(a))
    for _ in range(100):
        value = ab(ba(wa))
        candidate = value/value.max()
        if np.max(np.abs(candidate-wa)) < 1e-13:
            wa = candidate
            break
        wa = candidate
    wb = ba(wa)
    wb /= wb.max()
    scale = 10**12
    wa, wb = [np.maximum(1, np.rint(scale*w).astype(np.int64)) for w in (wa, wb)]
    hit_a = outward_hit(graph, edge_weight, b, wb, a)
    hit_b = outward_hit(graph, edge_weight, a, wa, b)
    certified_square = fractions_max(hit_a, wa) * fractions_max(hit_b, wb)
    uniform = np.full(len(a), scale, dtype=np.int64)
    toward_a = outward_hit(graph, edge_weight, a, uniform, b)
    uniform_b = np.full(len(b), scale, dtype=np.int64)
    toward_b = outward_hit(graph, edge_weight, b, uniform_b, a)
    result = {"length":length, "beta":str(beta), "r":inner, "R":outer,
              "shell_links":[int(weights[a].sum()), int(weights[b].sum())],
              "shell_orbits":[len(a), len(b)],
              "comparison_HGR_upper": decimal_sqrt_upper(certified_square),
              "row_sum_only_upper": decimal_sqrt_upper(
                  Fraction(int(max(toward_a))*int(max(toward_b)), scale**2)),
              "HGR_upper_squared_rational":str(certified_square)}
    if 9*beta < 1:
        # Total-variation comparison uses beta/2 per coface, separately.
        def cost_upper(hits, orbit_weights):
            return Fraction(sum(int(n)*int(v)**2 for n, v in zip(orbit_weights, hits, strict=True)),
                            scale**2)
        tv_b = outward_hit(graph, beta/2, a, uniform, b)
        tv_a = outward_hit(graph, beta/2, b, uniform_b, a)
        budget = min(cost_upper(tv_b, weights[b]), cost_upper(tv_a, weights[a]))
        result.update(sum_squared_hit_budget_upper_rational=str(budget),
                      sum_squared_hit_budget_upper_approx=float(budget))
    if length == 8:
        result["full_incidence_response_error"] = raw_check(length, graph, orbit_of, a, b, edge_weight)
    return result


if __name__ == "__main__":
    cases = [(8, 1, 3), (16, 2, 5), (24, 4, 7), (24, 4, 9), (32, 6, 11)]
    print(json.dumps([compare(*case, beta) for beta in (Fraction(1, 10), Fraction(1, 5))
                      for case in cases], indent=2))
