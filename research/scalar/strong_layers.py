"""Verify the four Wilson plaquette coverings and their vacuum-overlap bound."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import sqrt


SHIFTS = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
ANCHOR_PARITIES = {(0, 1): (0, 0), (1, 2): (1, 0), (0, 2): (1, 1)}


def edges_of_face(point, axes, length):
    i, j = axes
    along_i, along_j = list(point), list(point)
    along_i[i] = (along_i[i] + 1) % length
    along_j[j] = (along_j[j] + 1) % length
    return ((point, i), (point, j), (tuple(along_i), j), (tuple(along_j), i))


def partition(length):
    if length < 4 or length % 2:
        raise ValueError("an even periodic box of side at least four is required")
    layers = [{} for _ in SHIFTS]
    for point in product(range(length), repeat=3):
        for axes, target in ANCHOR_PARITIES.items():
            owners = [n for n, shift in enumerate(SHIFTS)
                      if tuple((point[d] - shift[d]) % 2 for d in axes) == target]
            if len(owners) != 1:
                raise AssertionError("the plaquette must belong to exactly one layer")
            layers[owners[0]][point, axes] = edges_of_face(point, axes, length)
    return layers


def check_coverings(length):
    layers = partition(length)
    for layer in layers:
        occurrences = Counter(edge for face in layer.values() for edge in face)
        if len(occurrences) != 3 * length**3 or set(occurrences.values()) != {1}:
            raise AssertionError("each spatial link must occur exactly once")
    for first, second in combinations(layers, 2):
        selected = {edge for (_, axes), face in first.items()
                    if axes == (0, 1) for edge in face}
        if any(all(edge in selected for edge in face) for face in second.values()):
            raise AssertionError("a second-layer loop has lost its free Haar link")
    return layers


def fused_component_sizes(layers, first, second):
    """Number of plaquettes in each connected component after joining two layers."""
    left, right = layers[first], layers[second]
    right_owner = {edge: face for face, links in right.items() for edge in links}
    graph = {face: set() for face in (*left, *right)}
    for face, links in left.items():
        for edge in links:
            neighbor = right_owner[edge]
            graph[face].add(neighbor)
            graph[neighbor].add(face)
    remaining = set(graph)
    sizes = []
    while remaining:
        stack = [remaining.pop()]
        size = 0
        while stack:
            face = stack.pop()
            size += 1
            new = graph[face] & remaining
            remaining.difference_update(new)
            stack.extend(new)
        sizes.append(size)
    return sorted(sizes)


def vacuum_overlap_bound(r, length):
    if length < 4 or length % 2:
        raise ValueError("invalid box for the plaquette covering")
    coefficient_squared = (1 + 6 / sqrt(36 + r**2)) / 2
    return coefficient_squared**(length**3 // 8)


if __name__ == "__main__":
    for length in (4, 6, 8):
        coverings = check_coverings(length)
        print(f"L={length}  faces/layer={len(coverings[0])}"
              f"  overlap at gamma*tau=8 <= {vacuum_overlap_bound(8, length):.9g}")
        for first, second in combinations(range(4), 2):
            sizes = Counter(fused_component_sizes(coverings, first, second))
            print(f"  layers {first},{second}: face count -> components {dict(sizes)}")
    assert Fraction(4, 5)**64 < Fraction(628, 10**9)
