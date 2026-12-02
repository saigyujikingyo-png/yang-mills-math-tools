"""Finite disclosure bounds on the ordinary periodic 12^4 Wilson link graph.

Run with python3 -B scalar/weighted_local_residual.py. All displayed upper
bounds use integer Dirichlet supersolutions and outward decimal rounding.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.sparse import csr_matrix, eye

from mixed_paired_spatial_block_entropy import chebyshev, parameters


L = 12
BETA = Fraction(31, 400)
EDGE = BETA / 2
Q = 18 * EDGE
SCALE = 10**13


def upper_decimal(value, digits=9):
    value = Fraction(value)
    scale = 10**digits
    n = -(-value.numerator * scale // value.denominator)
    return f"{n // scale}.{n % scale:0{digits}d}"


def residual_budget(bounds):
    # Downward-rounded residual avoids huge denominators on a whole slice.
    scale = 10**50
    residual = scale
    for bound in bounds:
        keep = 1 - min(Fraction(1), bound)
        residual = residual * keep.numerator // keep.denominator
    return Fraction(scale - residual, scale)


def tanh_square_upper(x):
    """Use range reduction and an upper Taylor tail for exp(2x)."""
    x = 2*Fraction(x)
    squarings = 0
    while x > Fraction(1, 2):
        x /= 2
        squarings += 1
    term = value = Fraction(1)
    for j in range(1, 19):
        term *= x/j
        value += term
    value += term*x/19/(1-x/20)
    scale = 10**21

    def upward(z):
        return Fraction(-(-z.numerator*scale // z.denominator), scale)

    value = upward(value)
    for _ in range(squarings):
        value = upward(value*value)
    return ((value-1)/(value+1))**2


def haar_partition_upper(t):
    term = value = Fraction(1)
    for n in range(1, 33):
        term *= t*t/(4*n*(n+1))
        value += term
    ratio = t*t/(4*33*34)
    assert ratio < 1
    return value + term*ratio/(1-ratio)


class Grid:
    def __init__(self, length):
        self.length = length
        shape = (length,) * 4
        sites = np.arange(length**4).reshape(shape)
        self.coords = np.array(np.unravel_index(sites.ravel(), shape)).T
        self.plus = np.array([np.roll(sites, -1, axis=d).ravel() for d in range(4)])
        self.size = 4 * sites.size
        all_sites = sites.ravel()
        faces = [np.stack([4 * all_sites + i, 4 * self.plus[i] + j,
                           4 * self.plus[j] + i, 4 * all_sites + j], axis=1)
                 for i, j in combinations(range(4), 2)]
        self.faces = np.concatenate(faces)
        flat = self.faces.ravel()
        inc = csr_matrix((np.ones(len(flat), dtype=np.int64),
                          (np.repeat(np.arange(len(flat) // 4), 4), flat)),
                         shape=(len(flat) // 4, self.size))
        self.graph = (inc.T @ inc - 6 * eye(self.size, dtype=np.int64)).tocsr()
        assert np.all(self.graph.sum(axis=1) == 18)
        assert np.all(self.graph.data == 1)
        assert (self.graph != self.graph.T).nnz == 0
        displacement = (2*self.coords[:, None, :] + np.eye(4, dtype=int)[None] - 1
                        + length) % (2*length) - length
        self.radius4 = (displacement**2).sum(axis=-1).ravel()

    def link(self, x, axis):
        return int(4*np.ravel_multi_index(x, (self.length,)*4) + axis)

    def face(self, i, j):
        zero = (0,)*4
        return [self.link(zero, i), self.link(tuple(int(k == i) for k in range(4)), j),
                self.link(tuple(int(k == j) for k in range(4)), i), self.link(zero, j)]

    def vertices(self, edges):
        e = np.array(edges, dtype=int)
        return set(e//4) | set(self.plus[e % 4, e//4])

    def forest(self, edges):
        parent = {}

        def root(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        tree, chords = [], []
        for e in edges:
            v, w = e//4, self.plus[e % 4, e//4]
            parent.setdefault(v, v)
            parent.setdefault(w, w)
            v, w = root(v), root(w)
            if v == w:
                chords.append(e)
            else:
                parent[w] = v
                tree.append(e)
        return tree, chords

    def shell(self, r):
        return (4*r*r <= self.radius4) & (self.radius4 < 4*(r+1)**2)


class Hit:
    def __init__(self, grid, domain, target):
        assert not np.any(domain & target)
        rows = grid.graph[np.flatnonzero(domain)]
        self.graph = rows[:, np.flatnonzero(domain)].tocsr()
        self.boundary = np.asarray(rows @ target.astype(np.int64))
        self.index = np.full(grid.size, -1)
        self.index[domain] = np.arange(domain.sum())
        # Each cofacial neighbor of the retained region is retained or absorbing.
        assert np.all(self.graph.sum(axis=1).A1 + self.boundary == 18)
        assert EDGE.numerator*18*SCALE + EDGE.denominator < 2**63

    def upper(self, pins):
        where = self.index[np.asarray(pins, dtype=int)]
        assert np.all(where >= 0)
        field = np.full(len(self.boundary), SCALE, dtype=np.int64)
        field[where] = 0
        for _ in range(120):
            rhs = EDGE.numerator*(self.graph @ field + SCALE*self.boundary)
            updated = (rhs + EDGE.denominator - 1)//EDGE.denominator
            updated[where] = 0
            assert np.all(updated <= field)
            if np.array_equal(updated, field):
                return field
            field = updated
        return field

    def first_step(self, field, edges):
        where = self.index[np.asarray(edges, dtype=int)]
        assert np.all(where >= 0)
        values = self.graph[where] @ field + SCALE*self.boundary[where]
        return [EDGE*Fraction(int(v), SCALE) for v in values]

    def distances(self, edges):
        where = self.index[np.asarray(edges, dtype=int)]
        reached = self.boundary > 0
        distance = np.where(reached, 1, 0)
        for d in range(2, len(reached)+2):
            if np.all(reached[where]):
                return distance[where]
            reached |= (self.graph @ reached.astype(np.int64)) > 0
            distance[(distance == 0) & reached] = d
        raise ValueError("Target unreachable")


def report(grid, hit, edges, name, sequential):
    tree, chords = grid.forest(edges)
    pinned = hit.upper(tree)
    h = [Fraction(int(pinned[hit.index[e]]), SCALE) for e in chords]
    full = hit.upper(edges)
    total_score = sum(hit.first_step(full, chords))
    projective = tanh_square_upper(2*total_score)
    if sequential:
        prefix = list(tree)
        tv, corr = [], []
        for e in chords:
            row_tv = Fraction(int(pinned[hit.index[e]]), SCALE)
            prefix.append(e)
            pinned = hit.upper(prefix)
            taboo, = hit.first_step(pinned, [e])
            tv.append(row_tv)
            corr.append(min(row_tv, tanh_square_upper(2*taboo)))
    else:
        # Dropping subsequent pins and the return taboo is an upper bound.
        tv = h
        costs = {u: min(u, tanh_square_upper(2*u)) for u in set(h)}
        corr = [costs[u] for u in h]
    print(name, "edges/tree/chords", len(edges), len(tree), len(chords),
          "graph_distance", int(min(hit.distances(edges))),
          "TV", upper_decimal(residual_budget(tv)),
          "rho2", upper_decimal(residual_budget(corr)),
          "score_sum", upper_decimal(total_score),
          "filtered_rho2", upper_decimal(projective))
    if name == "r3_two_faces":
        print("  per chord TV", *(upper_decimal(u) for u in tv),
              "rho2", *(upper_decimal(u) for u in corr))
    return residual_budget(tv), residual_budget(corr)


def one_hole(grid, hit, radius):
    shell = grid.shell(radius)
    inside = grid.radius4 < 4*radius**2
    outside = ~(inside | shell)
    assert not np.any((grid.graph @ inside.astype(np.int64))[outside])
    through = (shell & ((grid.graph @ inside.astype(np.int64)) > 0)
               & ((grid.graph @ outside.astype(np.int64)) > 0))
    candidates = np.flatnonzero(through)
    pinned = hit.upper(np.flatnonzero(shell))
    taboo = hit.first_step(pinned, candidates)
    expense = max(taboo)
    worst = int(candidates[taboo.index(expense)])
    almost = np.flatnonzero(shell & (np.arange(grid.size) != worst))
    tv = Fraction(int(hit.upper(almost)[hit.index[worst]]), SCALE)
    print("one missing r2 shell link, outer r4", "through/total", len(candidates),
          int(shell.sum()), "max_taboo", upper_decimal(expense),
          "uniform_conditional_rho2", upper_decimal(tanh_square_upper(2*expense)),
          "max_taboo_link", (*grid.coords[worst//4], worst % 4),
          "that_link_TV", upper_decimal(tv))
    def incident_to(region):
        touched = grid.faces[region[grid.faces].any(axis=1)]
        return np.bincount(touched.ravel(), minlength=grid.size)

    inward, outward = incident_to(inside), incident_to(outside)
    counts = Counter((int(inward[e]), int(outward[e])) for e in candidates)
    assert all(i+j <= 6 for i, j in counts)
    physical = Fraction("2.299188")
    costs = {n: tanh_square_upper(n*physical) for pair in counts for n in pair}
    hole_cost = {}
    for i, j in counts:
        z = haar_partition_upper((i+j)*physical)
        hole_cost[i, j] = min(costs[i]*costs[j], ((z-1)/(z+1))**2)
    print("one hole, beta 2.299188", "inside/outside face multiplicities", sorted(counts.items()),
          "hole-to-outer rho2", upper_decimal(max(costs[j] for _, j in counts)),
          "inner-to-outer rho2", upper_decimal(max(costs[i]*costs[j] for i, j in counts)))
    print("one hidden link integrated", [(pair, upper_decimal(hole_cost[pair]))
                                         for pair in sorted(counts)])
    light = [int(e) for e in candidates if inward[e] == outward[e] == 1]
    e = light[0]
    axis = e % 4
    reflected = tuple((1-int(x)-(j == axis)) % grid.length
                      for j, x in enumerate(grid.coords[e//4]))
    f = grid.link(reflected, axis)
    assert f in light and e != f and grid.graph[e, f] == 0
    z = haar_partition_upper(2*physical)
    print("two noncofacial (1,1) holes", (*grid.coords[e//4], axis), (*reflected, axis),
          "rho2", upper_decimal(((z*z-1)/(z*z+1))**2))


def two_boundaries(grid):
    holes = []
    for r, other_radius in ((2, 4), (4, 2)):
        e = grid.link((0, 0, 0, r+1), 0)
        shell = grid.shell(r)
        inside = grid.radius4 < 4*r*r
        outside = ~(inside | shell)
        assert shell[e] and not np.any((grid.graph @ inside.astype(np.int64))[outside])
        incident = grid.faces[(grid.faces == e).any(axis=1)]
        assert len(incident) == 6
        assert inside[incident].any(axis=1).sum() == outside[incident].any(axis=1).sum() == 1
        assert not np.any(grid.shell(other_radius)[incident])
        holes.append(e)
    assert grid.graph[holes[0], holes[1]] == 0
    z = haar_partition_upper(2*Fraction("2.299188"))
    print("two nested shells, one (1,1) aperture each, beta 2.299188",
          "rho2", upper_decimal(((z-1)/(z+1))**4))


def main():
    assert Q == Fraction(279, 400)
    print("single chord q^6", upper_decimal(Q**6), "positive trace 4q^4",
          upper_decimal(4*Q**4))
    grid = Grid(L)
    face = grid.face(0, 1)
    two = list(dict.fromkeys(face + grid.face(0, 2)))
    assert len(two) == 7 and len(grid.vertices(two)) == 6
    cube = [grid.link(x, d) for x in product(range(2), repeat=4)
            for d in range(4) if x[d] == 0]
    assert len(cube) == 32 and len(grid.vertices(cube)) == 16
    for r in (2, 3, 4):
        target = grid.shell(r)
        domain = grid.radius4 < 4*r*r
        assert grid.vertices(cube).isdisjoint(grid.vertices(np.flatnonzero(target)))
        hit = Hit(grid, domain, target)
        print("radial geometry", r, "inside/shell", int(domain.sum()), int(target.sum()))
        report(grid, hit, cube, f"r{r}_cube", sequential=True)
        if r == 3:
            report(grid, hit, face, "r3_one_face", sequential=True)
            report(grid, hit, two, "r3_two_faces", sequential=True)
        if r == 4:
            inner = np.flatnonzero(grid.shell(2))
            assert grid.vertices(inner).isdisjoint(grid.vertices(np.flatnonzero(target)))
            report(grid, hit, inner, "r4_to_complete_r2", sequential=True)
            one_hole(grid, hit, 2)
    two_boundaries(grid)

    edge_ids = np.arange(grid.size)
    time = grid.coords[edge_ids//4, 0]
    spatial = edge_ids % 4 != 0
    past = spatial & (time == 0)
    future = np.flatnonzero(spatial & (time == L//2))
    hit = Hit(grid, ~past, past)
    assert grid.vertices(future).isdisjoint(grid.vertices(np.flatnonzero(past)))
    result, _ = report(grid, hit, future, "opposite_full_slices", sequential=False)
    _, eta, d = parameters(BETA)
    directed_hit = 1/chebyshev(L//2, d/(2*eta))
    no_pins = residual_budget([directed_hit]*(2*L**3 + 1))
    assert result < no_pins
    print("opposite slice no-pins directional hit", upper_decimal(directed_hit),
          "3457-chord budget", upper_decimal(no_pins))


if __name__ == "__main__":
    main()
