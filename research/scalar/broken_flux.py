"""Verify local symmetry-breaking supports and an exact three-state example."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product

from scalar.flux_semigroup import cube_belt
from scalar.strong_layers import partition


def verify_supports(length):
    layers = partition(length)
    all_faces = {f: set(edges) for layer in layers for f, edges in layer.items()}
    incident = defaultdict(set)
    for face, edges in all_faces.items():
        for edge in edges:
            incident[edge].add(face)
    count = 0
    for a, b in combinations(range(4), 2):
        old = set(layers[a]) | set(layers[b])
        for parity in product(range(2), repeat=3):
            for axis in range(3):
                _, belt = cube_belt(parity, axis, length)
                if not belt <= old:
                    continue
                removed = set()
                for i in product(range(length // 4), repeat=3):
                    point = tuple(p + 4*n for p, n in zip(parity, i))
                    edges, belt = cube_belt(point, axis, length)
                    touched = set.union(*(incident[e] for e in edges))
                    odd = {f for f in touched if len(all_faces[f] & edges) % 2}
                    assert len(touched) == 12 and len(odd) == 8
                    assert touched - odd == belt and not (odd & old)
                    assert not (removed & touched)
                    removed.update(touched)
                assert len(removed) == 12*(length // 4)**3
                count += 1
    assert count == 24
    print(f"L={length}, all {count} templates have four even and eight odd magnetic faces")


def verify_leakage():
    odd_energy = Q(1)
    coupling = Q(1, 10)
    for low in (Q(1, 10), Q(1, 10000)):
        even_energy = low + coupling**2 / (odd_energy-low)
        # (x, y) below is an unnormalized low eigenvector in the even/odd plane.
        x, y = odd_energy-low, -coupling
        assert (even_energy-low)*x + coupling*y == 0
        assert coupling*x + (odd_energy-low)*y == 0
        odd_weight = y*y/(x*x+y*y)
        assert 0 < odd_weight <= coupling**2/(odd_energy-low)**2
        print(f"low energy {low}: exact odd spectral weight {odd_weight}")
    local_coupling = Q(1, 100)
    gap = Q(3, 2)-4*local_coupling
    at_half_gap = (3*8*local_coupling/gap)**2
    assert at_half_gap == Q(144, 5329)
    print(f"uniform full lattice at τγ=1/100, half-gap leakage bound {at_half_gap}")


if __name__ == "__main__":
    for box in (4, 6, 8, 10):
        verify_supports(box)
    verify_leakage()
