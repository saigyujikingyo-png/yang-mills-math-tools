#!/usr/bin/env python3
"""Exact F2 checks for ETD28's completely integrated X-band geometry.

No external dependencies. Cells are those of a periodic 4D cubical torus.
We remove direction-2 wrap edges at x2=N2-1 and x3 in selected slices,
for all y=(x0,x1), then retain only plaquettes whose four edges survive.

The certificate checks the annihilating closed 2-cochain and independently
computes which of the six ambient H_2(T^4; F2) classes have retained cycles.
It does not test all possible statistical or nonlinear sector detectors.
"""

from itertools import combinations, product
import json


PAIRS = tuple(combinations(range(4), 2))
TRIPLES = tuple(combinations(range(4), 3))


def gf2_basis(vectors):
    """Column-span echelon basis, using integers as exact bitsets."""
    pivots = {}
    for value in vectors:
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    return pivots


def belongs(value, basis):
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            return False
        value ^= basis[pivot]
    return True


class Torus:
    def __init__(self, shape, distinguished_slice):
        assert len(shape) == 4 and min(shape) >= 3
        self.shape = tuple(shape)
        self.vertices = tuple(product(*(range(n) for n in shape)))
        self.edges = tuple((x, mu) for x in self.vertices for mu in range(4))
        self.edge_index = {e: i for i, e in enumerate(self.edges)}
        self.faces = tuple((x, pair) for x in self.vertices for pair in PAIRS)
        self.edge_count = len(self.edges)
        self.t0 = distinguished_slice

    def shift(self, x, mu):
        result = list(x)
        result[mu] = (result[mu] + 1) % self.shape[mu]
        return tuple(result)

    def face_edges(self, face):
        x, (mu, nu) = face
        return ((x, mu), (self.shift(x, mu), nu),
                (self.shift(x, nu), mu), (x, nu))

    def boundary(self, face):
        value = 0
        for edge in self.face_edges(face):
            value ^= 1 << self.edge_index[edge]
        return value

    def cocycle_bit(self, face, pair):
        """Coordinate cut cocycles; for 23 the second cut is at t0."""
        x, orientation = face
        mu, nu = pair
        second_cut = self.t0 if pair == (2, 3) else self.shape[nu] - 1
        return int(orientation == pair and
                   x[mu] == self.shape[mu] - 1 and x[nu] == second_cut)

    def homology_bits(self, face):
        return sum(self.cocycle_bit(face, pair) << i
                   for i, pair in enumerate(PAIRS))

    def check_cocycles(self):
        checked = 0
        for x in self.vertices:
            for triple in TRIPLES:
                value = 0
                for mu in triple:
                    pair = tuple(d for d in triple if d != mu)
                    value ^= self.homology_bits((x, pair))
                    value ^= self.homology_bits((self.shift(x, mu), pair))
                assert value == 0, (x, triple, value)
                checked += 1
        return checked

    def check_standard_cycles(self):
        """Six standard coordinate tori are closed with identity pairing."""
        for j, pair in enumerate(PAIRS):
            boundary = 0
            pairing = 0
            for face in self.faces:
                x, orientation = face
                if orientation == pair and all(x[d] == 0 for d in range(4)
                                                if d not in pair):
                    boundary ^= self.boundary(face)
                    pairing ^= self.homology_bits(face)
            assert boundary == 0
            assert pairing == (1 << j)

    def retained_homology(self, removed):
        boundaries = []
        augmented = []
        forbidden = 0
        omega_survivors = 0
        for face in self.faces:
            if any(edge in removed for edge in self.face_edges(face)):
                forbidden += 1
                continue
            value = self.boundary(face)
            boundaries.append(value)
            augmented.append(value | (self.homology_bits(face) << self.edge_count))
            omega_survivors += self.cocycle_bit(face, (2, 3))
        boundary_basis = gf2_basis(boundaries)
        augmented_basis = gf2_basis(augmented)
        classes = {
            "".join(map(str, pair)): belongs(1 << (self.edge_count + j),
                                             augmented_basis)
            for j, pair in enumerate(PAIRS)
        }
        return {
            "removed_edges": len(removed),
            "retained_faces": len(boundaries),
            "forbidden_faces": forbidden,
            "boundary_rank": len(boundary_basis),
            "augmented_rank": len(augmented_basis),
            "ambient_homology_image_dimension": len(augmented_basis) - len(boundary_basis),
            "represented_coordinate_classes": classes,
            "omega_23_support_remaining": omega_survivors,
        }


def run_case(shape, slices):
    lattice = Torus(shape, slices[0])
    cube_checks = lattice.check_cocycles()
    lattice.check_standard_cycles()
    removed = {(x, 2) for x in lattice.vertices
               if x[2] == shape[2] - 1 and x[3] in slices}
    erased = lattice.retained_homology(removed)
    assert erased["omega_23_support_remaining"] == 0
    assert erased["ambient_homology_image_dimension"] == 5
    assert erased["represented_coordinate_classes"] == {
        "01": True, "02": True, "03": True,
        "12": True, "13": True, "23": False,
    }
    # Negative control: deleting only one y-column leaves an alternate
    # fundamental 23 torus. This tests the full-cross-section hypothesis.
    partial_removed = {(x, 2) for x in lattice.vertices
                       if x[0] == x[1] == 0 and
                       x[2] == shape[2] - 1 and x[3] in slices}
    partial = lattice.retained_homology(partial_removed)
    assert partial["ambient_homology_image_dimension"] == 6
    assert all(partial["represented_coordinate_classes"].values())
    assert partial["omega_23_support_remaining"] > 0
    return {"shape": shape, "removed_longitudinal_slices": slices,
            "cube_cocycle_checks": cube_checks,
            "full_cross_section_erasure": erased,
            "one_y_column_erasure_control": partial}


def main():
    cases = [((4, 4, 4, 4), (1,)),
             ((4, 4, 5, 4), (1, 2)),
             ((4, 6, 4, 5), (1, 2, 3)),
             ((6, 4, 4, 6), (2, 3))]
    results = [run_case(shape, slices) for shape, slices in cases]
    print(json.dumps({
        "status": "PASS",
        "arithmetic": "exact F2 integer-bitset elimination",
        "theorem": "ETD28-ERASURE-23-COCYCLE",
        "limitation": "Only retained-original-plaquette 2-cycle detectors; no claim about all statistical detectors.",
        "cases": results,
    }, indent=2))


if __name__ == "__main__":
    main()
