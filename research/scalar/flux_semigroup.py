"""Certify local four-link center symmetries of the double-layer Hamiltonian."""

from collections import Counter, defaultdict
from itertools import combinations, product

from scalar.strong_layers import partition


def shift(point, axis, length):
    out = list(point)
    out[axis] = (out[axis] + 1) % length
    return tuple(out)


def cube_belt(point, axis, length):
    first, second = [i for i in range(3) if i != axis]
    p_first = shift(point, first, length)
    p_second = shift(point, second, length)
    edges = {(origin, axis) for origin in
             (point, p_first, p_second, shift(p_first, second, length))}
    faces = {(origin, tuple(sorted((axis, other))))
             for other, opposite in ((first, p_second), (second, p_first))
             for origin in (point, opposite)}
    return edges, faces


def check_belts(length):
    layers = partition(length)
    for pair in combinations(range(4), 2):
        active = layers[pair[0]] | layers[pair[1]]
        face_set = set(active)
        edge_owners = defaultdict(set)
        for face, links in active.items():
            for edge in links:
                edge_owners[edge].add(face)
        probes = {face: set(links) for j in range(4) if j not in pair
                  for face, links in layers[j].items()}
        probe_owners = defaultdict(set)
        for face, links in probes.items():
            for edge in links:
                probe_owners[edge].add(face)
        odd_probes = Counter()
        supports = defaultdict(set)
        for origin in product(range(length), repeat=3):
            for axis in range(3):
                links, sides = cube_belt(origin, axis, length)
                if not sides <= face_set:
                    continue
                touched = set.union(*(edge_owners[e] for e in links))
                assert touched == sides
                assert all(len(set(active[f]) & links) == 2 for f in touched)
                kind = tuple(x % 2 for x in origin), axis
                assert not (supports[kind] & touched)
                supports[kind].update(touched)
                candidates = set.union(*(probe_owners[e] for e in links))
                for face in candidates:
                    if len(probes[face] & links) % 2:
                        odd_probes[face] += 1
        assert set(odd_probes) == set(probes)
        n = length**3 // 8
        assert len(supports) == 4
        assert all(len(sides) == 4 * n for sides in supports.values())
        assert Counter(odd_probes.values()) == {2: 8 * n, 4: 4 * n}
        templates = [(p, axis) for p, axis in sorted(supports)]
        if length == 4:
            print(pair, templates)
    print(f"L={length}: all six pairs, missing plaquettes and disjoint families verified")


if __name__ == "__main__":
    for box in (4, 6, 8):
        check_belts(box)
