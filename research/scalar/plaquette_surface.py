"""Verify links, orientation and exact character bounds on two Wilson coverings."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations

from scalar.strong_layers import check_coverings


def surface_topology(layers, first, second, length):
    faces = layers[first] | layers[second]
    incidence = defaultdict(list)
    corners = defaultdict(lambda: defaultdict(set))
    for face, links in faces.items():
        point, (i, j) = face
        p_i, p_j = links[2][0], links[3][0]
        far = list(p_i)
        far[j] = (far[j] + 1) % length
        for edge, sign in zip(links, (1, -1, 1, -1)):
            incidence[edge].append((face, sign))
        for vertex, one, two in ((point, i + 1, j + 1), (p_i, -(i + 1), j + 1),
                                 (p_j, i + 1, -(j + 1)), (tuple(far), -(i + 1), -(j + 1))):
            corners[vertex][one].add(two)
            corners[vertex][two].add(one)

    for link_graph in corners.values():
        if len(link_graph) != 6 or any(len(v) != 2 for v in link_graph.values()):
            raise AssertionError("a vertex is missing a face or has a repeated corner")
        seen = set()
        stack = [next(iter(link_graph))]
        while stack:
            vertex = stack.pop()
            if vertex not in seen:
                seen.add(vertex)
                stack.extend(link_graph[vertex] - seen)
        if len(seen) != 6:
            raise AssertionError("the vertex link must be a single cycle")

    neighbors = defaultdict(list)
    for uses in incidence.values():
        if len(uses) != 2:
            raise AssertionError("the surface must be closed")
        (left, a), (right, b) = uses
        neighbors[left].append((right, -a * b))
        neighbors[right].append((left, -a * b))
    root = next(iter(faces))
    orientations, stack = {root: 1}, [root]
    while stack:
        face = stack.pop()
        for adjacent, relative in neighbors[face]:
            expected = orientations[face] * relative
            if adjacent not in orientations:
                orientations[adjacent] = expected
                stack.append(adjacent)
            elif orientations[adjacent] != expected:
                raise AssertionError("incompatible edge orientations")
    if len(orientations) != len(faces):
        raise AssertionError("the face adjacency graph is disconnected")
    chi = len(corners) - len(incidence) + len(faces)
    if chi % 2:
        raise AssertionError("orientable closed surface must have even Euler characteristic")
    return len(corners), len(incidence), len(faces), 1 - chi // 2


def character_tail(length):
    if length < 4 or length % 2:
        raise ValueError("even torus with length at least four required")
    power = length**3 // 2
    return Fraction(1, 2**power) * (1 + Fraction(2, power - 1))


def flux_quotient(layers, first, second, extra_faces=()):
    """Rank of the kept boundaries and class counts of all remaining plaquettes."""
    edge_number = {edge: n for n, edge in enumerate(
        sorted(edge for face in layers[first].values() for edge in face))}

    def boundary(edges):
        return sum(1 << edge_number[edge] for edge in edges)

    kept = layers[first] | layers[second]
    outside = {key: face for index, layer in enumerate(layers) if index not in (first, second)
               for key, face in layer.items()}
    for key in extra_faces:
        kept[key] = outside.pop(key)
    pivots = {}
    for face in kept.values():
        row = boundary(face)
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    multiplicities = Counter()
    order = sorted(pivots, reverse=True)
    for face in outside.values():
        row = boundary(face)
        for pivot in order:
            if row & (1 << pivot):
                row ^= pivots[pivot]
        multiplicities[row] += 1
    return len(pivots), multiplicities


def missing_flux_multiplicities(layers, first, second):
    """Reduce missing plaquette cycles modulo the two selected layers over F_2."""
    _, multiplicities = flux_quotient(layers, first, second)
    return multiplicities[0], Counter(multiplicities.values())


def simultaneous_flux_faces(length):
    if length < 4 or length % 4:
        raise ValueError("the flux checkerboard requires a multiple of four")
    return {(((x + 1) % length, y, z), (1, 2))
            for x in range(length) for y in range(x % 2, length, 2)
            for z in range(x % 2, length, 2) if (y // 2 + z // 2) % 2 == 0}


def overlap_at_eight(length):
    return Fraction(4, 5)**(3 * length**3 // 4) * (1 + character_tail(length))


if __name__ == "__main__":
    for length in (4, 6, 8):
        layers = check_coverings(length)
        counts = {surface_topology(layers, i, j, length) for i, j in combinations(range(4), 2)}
        assert counts == {(length**3, 3 * length**3, 3 * length**3 // 2, 1 + length**3 // 4)}
        print(f"L={length} (vertices, edges, faces, genus) = {counts.pop()}"
              f"   overlap <= {float(overlap_at_eight(length)):.10g}"
              f"   relative tail <= {float(character_tail(length)):.10g}")
        null_count, multiplicities = missing_flux_multiplicities(layers, 0, 1)
        assert null_count == 0 and multiplicities == {1: length**3 // 2, 2: length**3 // 2}
        print(f"  missing plaquette classes by multiplicity: {dict(sorted(multiplicities.items()))}")
    for length in (4, 8, 12):
        layers = check_coverings(length)
        selected = simultaneous_flux_faces(length)
        rank, remainder = flux_quotient(layers, 0, 1, selected)
        added_rank = rank - (3 * length**3 // 2 - 1)
        assert len(selected) == added_rank == length**3 // 8 and remainder[0] == 0
        print(f"L={length} independent added fluxes={added_rank},"
              f" other absorbed plaquettes={remainder[0]}")
