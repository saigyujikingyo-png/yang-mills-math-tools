"""Exact checks for the axis-interchange thermal trace. No file writes."""

from fractions import Fraction as F
from itertools import combinations, product


def check_momenta_and_tubes():
    for side in range(5, 19):
        fixed_momenta = set()
        largest_noncorner_count = 0
        for p in product(range(side), repeat=3):
            count = sum(
                p[i] == (sign * p[j]) % side
                for i, j in combinations(range(3), 2)
                for sign in (-1, 1)
            )
            if count == 6:
                fixed_momenta.add(p)
            else:
                largest_noncorner_count = max(largest_noncorner_count, count)
        corners = {(0, 0, 0)}
        if side % 2 == 0:
            corners.add((side // 2,) * 3)
        assert fixed_momenta == corners
        assert largest_noncorner_count == 3

        # Each plaquette is stored as an unordered set of its four vertices.
        fixed_faces = 0
        all_faces = set()
        for base in product(range(side), repeat=3):
            for i, j in combinations(range(3), 2):
                face = set()
                for u, v in product((0, 1), repeat=2):
                    x = list(base)
                    x[i] = (x[i] + u) % side
                    x[j] = (x[j] + v) % side
                    face.add(tuple(x))
                changed = {(y, x, z) for x, y, z in face}
                fixed_faces += changed == face
                all_faces.add(frozenset(face))
        assert len(all_faces) == 3 * side**3
        assert fixed_faces == side**2
    print("signed transpositions, momentum corners, and fixed tubes: sides 5..18")


def check_seed():
    # e < 11/4 by summing to degree 3 and bounding the tail by a
    # geometric series of ratio 1/5. exp(1/1024)-1 <= 1/1023.
    e_upper = F(8, 3) + F(1, 24) / (1 - F(1, 5))
    assert e_upper < F(11, 4)
    assert 128 * e_upper / 1023 < F(7, 20)
    # 4 log(20/7) - (4 log(128) - log(8))/128 > 4.
    assert F(20, 7) ** 512 * 8 > e_upper**512 * 128**4
    w_lower = F(253, 1024)
    j = 4 * (4097**4 - 1)
    exp_lower = term = F(1)
    for k in range(1, 81):
        term *= F(295, 8 * k)
        exp_lower += term
    assert exp_lower > 2 * (8 + j) / w_lower
    assert (F(8, 3))**5 > 16 / w_lower
    assert F(295, 8) + F(5, 128) < 37
    print("v0=1/1024: Q<7/20 and 4 < (-log odds)/N < 37 for N>=128")


def check_action_response():
    """4D Z2 Wilson with extents 2,2,1,2, keeping all plaquette terms."""
    sites = [(x, y) for x, y in product(range(2), repeat=2)]
    spatial_edges = [(x, direction) for x in sites for direction in range(3)]
    edge_index = {edge: i for i, edge in enumerate(spatial_edges)}

    def step(site, direction):
        x, y = site
        return ((x + (direction == 0)) % 2, (y + (direction == 1)) % 2)

    def edge_bit(site, direction):
        return 1 << edge_index[site, direction]

    gauge_masks = set()
    for vertex_signs in product((0, 1), repeat=len(sites)):
        gauge = dict(zip(sites, vertex_signs))
        mask = sum(
            (gauge[x] ^ gauge[step(x, direction)]) * edge_bit(x, direction)
            for x, direction in spatial_edges
        )
        gauge_masks.add(mask)
    assert len(gauge_masks) == 8
    canonical = [min(x ^ mask for mask in gauge_masks) for x in range(1 << 12)]
    states = sorted(set(canonical))
    assert len(states) == 512
    plaquettes = []
    for x in sites:
        for i, j in combinations(range(3), 2):
            plaquettes.append(
                edge_bit(x, i) ^ edge_bit(step(x, i), j)
                ^ edge_bit(step(x, j), i) ^ edge_bit(x, j)
            )
    assert len(plaquettes) == 12
    axis_swap = (1, 0, 2)
    rotation = {}
    spatial_score = {}
    electric = {}
    electric_derivative = {}
    for x in states:
        swapped = sum(
            edge_bit((site[1], site[0]), axis_swap[d])
            for site, d in spatial_edges if x & edge_bit(site, d)
        )
        rotation[x] = canonical[swapped]
        spatial_score[x] = sum((x & p).bit_count() % 2 == 0 for p in plaquettes)
        aligned = [12 - (x ^ mask).bit_count() for mask in gauge_masks]
        # e^(2v)=4. Relative to the original Wilson weight the omitted
        # factor is constant on both geometries and cancels in each ratio.
        electric[x] = sum(4**k for k in aligned)
        electric_derivative[x] = sum(2 * k * 4**k for k in aligned)
    assert all(rotation[rotation[x]] == x for x in states)
    assert all(spatial_score[rotation[x]] == spatial_score[x] for x in states)

    def kernel(x, y):
        n = spatial_score[x] + spatial_score[y]
        z = canonical[x ^ y]
        return (electric[z] << n, (n * electric[z] + electric_derivative[z]) << n)

    z0 = zr = dz0 = dzr = 0
    plus_squared = minus_squared = dplus_squared = dminus_squared = 0
    for x, y in product(states, repeat=2):
        k, dk = kernel(x, y)
        kr, dkr = kernel(y, rotation[x])
        z0 += k * k
        zr += k * kr
        dz0 += 2 * k * dk
        dzr += dk * kr + k * dkr
        plus_squared += (k + kr) ** 2
        minus_squared += (k - kr) ** 2
        dplus_squared += 2 * (k + kr) * (dk + dkr)
        dminus_squared += 2 * (k - kr) * (dk - dkr)
    assert 0 < zr < z0
    assert (plus_squared, minus_squared) == (2 * (z0 + zr), 2 * (z0 - zr))
    assert (dplus_squared, dminus_squared) == (2 * (dz0 + dzr), 2 * (dz0 - dzr))
    ratio = F(zr, z0)
    contrast = F(dz0, z0) - F(dzr, zr)
    sector_slope = F(dminus_squared, minus_squared) - F(dplus_squared, plus_squared)
    assert sector_slope == 2 * ratio * contrast / (1 - ratio**2)
    assert F(1045, 1000) < contrast < F(1046, 1000)
    assert F(1745, 1000) < sector_slope < F(1746, 1000)
    # At a contact G=L, the two candidate curve slopes 1 and 2 give
    # opposite outcomes.  G=2 atanh(ratio) has positive rational terms.
    g_lower = 2 * sum(ratio**k / k for k in range(1, 24, 2))
    g_upper = g_lower + 2 * ratio**25 / (25 * (1 - ratio**2))
    assert g_upper < sector_slope < 2 * g_lower
    print(f"Z2(2,2,1,2) at exp(2v)=4: Z_R/Z = {ratio}")
    print(f"sum of plaquette contrasts = {contrast}")
    print(f"d(log odds)/dv = {sector_slope}")
    print("the same exact Wilson contact fails k=1 and passes k=2")


def check_critical_excess():
    # a=2^-n, ell=1. exp(B)/2^n=(n+1)^power. Each possible running
    # response has the same first-order average. Exponentials stay rational.
    for n in (1, 2, 16, 64):
        for power in (-1, 0, 1):
            factors = [2 * F(j + 1, j) ** power for j in range(1, n + 1)]
            exp_budget = 1
            for factor in factors:
                exp_budget *= factor
            physical_rate = F(4 * 2**n, exp_budget)
            assert physical_rate == 4 * F(n + 1) ** (-power)
    print("critical signed budget: positive, zero and negative logarithmic excess checked")


if __name__ == "__main__":
    check_momenta_and_tubes()
    check_seed()
    check_action_response()
    check_critical_excess()
