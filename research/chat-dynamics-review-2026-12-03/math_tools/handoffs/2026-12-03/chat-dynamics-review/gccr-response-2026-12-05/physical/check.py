#!/usr/bin/env python3
"""Exact arithmetic and geometry checks for the same-cutoff cap obstruction."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
import json


def shift(point, axis, size, amount=1):
    return tuple((value + (amount if k == axis else 0)) % size
                 for k, value in enumerate(point))


def plaquette_edges(point, first, second, size):
    return (
        (point, first),
        (shift(point, first, size), second),
        (shift(point, second, size), first),
        (point, second),
    )


def flux_and_exact_distance(size):
    points = tuple(product(range(size), repeat=3))
    spin_phase = {(0, 0): 0, (1, 0): 1, (0, 1): -1, (1, 1): 2}

    def sign(point, axis):
        return point[1] % 2 if axis == 0 else 0

    def phase(point):
        return spin_phase[point[0] % 2, point[1] % 2]

    negatives = 0
    for point in points:
        for first, second in ((0, 1), (0, 2), (1, 2)):
            parity = sum(sign(x, direction) for x, direction in
                         plaquette_edges(point, first, second, size)) % 2
            assert parity == int((first, second) == (0, 1))
            negatives += parity
        for axis in range(3):
            transformed = (phase(point) + 4 * sign(point, axis)
                           - phase(shift(point, axis, size))) % 8
            assert transformed in ((1, 7) if axis < 2 else (0,))
    assert negatives == size**3
    return dict(side=size, negative_plaquettes=negatives,
                chord_coefficient_exact="4 - 2 sqrt(2)")


def every_block_spacing(size, block):
    selected = 2 * (block // 2)

    def sign(point, axis):
        if axis:
            return 0
        return (point[1] % 2) * int(point[0] % block < selected)

    negatives = 0
    for point in product(range(size), repeat=3):
        for axis in range(3):
            assert sum(sign(shift(point, axis, size, offset), axis)
                       for offset in range(block)) % 2 == 0
        for directions in ((0, 1), (0, 2), (1, 2)):
            negatives += sum(sign(x, axis) for x, axis in
                             plaquette_edges(point, *directions, size)) % 2
    assert negatives == F(selected * size**3, block)
    return dict(side=size, block=block, negative_plaquettes=negatives)


def rank_binary(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot in basis:
                row ^= basis[pivot]
            else:
                basis[pivot] = row
                break
    return len(basis)


def parity_rank(size, block):
    points = tuple(product(range(size), repeat=3))
    index = {edge: bit for bit, edge in enumerate(product(points, range(3)))}

    def mask(edges):
        result = 0
        for edge in edges:
            result ^= 1 << index[edge]
        return result

    plaquettes = [
        mask(plaquette_edges(point, first, second, size))
        for point in points for first, second in ((0, 1), (0, 2), (1, 2))
    ]
    paths = [
        mask((shift(root, axis, size, offset), axis) for offset in range(block))
        for root in product(range(0, size, block), repeat=3)
        for axis in range(3)
    ]
    rank_flux = rank_binary(plaquettes)
    rank_paths = rank_binary(paths)
    rank_hidden_flux = rank_binary(plaquettes + paths) - rank_paths
    assert rank_flux == 2 * size**3 - 2
    assert rank_hidden_flux >= rank_flux - rank_paths
    return dict(side=size, block=block, plaquette_rank=rank_flux, path_rank=rank_paths,
                hidden_flux_rank=rank_hidden_flux)


def triangular_profile(period, strip):
    side = 3 * strip
    r = isqrt(period)
    assert strip >= 4 * period and period % 2 == 0

    def f(y):
        layer = y % strip
        if layer >= (strip // period) * period:
            return 0
        residue = layer % period
        return min(residue, period - residue)

    assert max(abs(f(y + 1) - f(y)) for y in range(side)) <= 1
    assert all(f(y) == 0 for y in range(0, side, strip))
    selected = []
    for y in range(side):
        slopes = {f(y + j + 1) - f(y + j) for j in range(r)}
        if slopes in ({-1}, {1}):
            selected.append(y)
            phase = abs(F(r * (f(y + r) - f(y)), period))
            assert F(1, 2) <= phase <= 1
    assert len(selected) >= side // 2
    # For each axis, at most two positions of the other coordinate are allowed
    # and exactly r possible origins occur along the edge's coordinate.
    for left in (0, 1, side - 1):
        possible_along = {(left - k) % side for k in range(r)}
        assert len(possible_along) == r
    assert F(1, 2) * F(1, 16 * 4 * r) * F(1, 2 * r) == F(1, 256 * r**2)
    return dict(period=period, strip=strip, side=side, square_side=r,
                good_second_axis_origins=len(selected), total_second_axis_origins=side)


def stationary_remainder():
    u = (F(12, 13), F(5, 13), F(0), F(0))
    v = (F(15, 17), F(0), F(8, 17), F(0))
    w = (F(0), F(0), F(0), F(1))
    one = (F(1), F(0), F(0), F(0))

    def mul(a, b):
        x, y, z, k = a
        l, m, n, o = b
        return (x*l-y*m-z*n-k*o, x*m+y*l+z*o-k*n,
                x*n-y*o+z*l+k*m, x*o+y*n-z*m+k*l)

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def square(q):
        return sum(x*x for x in q)

    inverse_v = (v[0], -v[1], -v[2], -v[3])
    delta_u = sub(u, one)
    delta_v = sub(inverse_v, one)
    linear = add(mul((F(0),) + u[1:], w),
                 mul(w, (F(0),) + inverse_v[1:]))
    residual = sub(sub(mul(mul(u, w), inverse_v), w), linear)
    expanded = add(add(mul((u[0]-1, F(0), F(0), F(0)), w),
                       mul(w, (v[0]-1, F(0), F(0), F(0)))),
                   mul(mul(delta_u, w), delta_v))
    assert residual == expanded
    eta_sq = max(square(delta_u), square(delta_v))
    assert u[0] - 1 == -square(delta_u) / 2
    assert v[0] - 1 == -square(delta_v) / 2
    assert square(residual) <= 4 * eta_sq**2
    return dict(unit_quaternion_expansion=True, residual_square=str(square(residual)))


def pivot_separation():
    assert 2**2 < 8 < 3**2  # 4 - 2 sqrt(2) > 1
    beta = 64
    volume = 4**3
    # log(64)<6, log(48)<4 and 2 log(1999)<22.
    cap_lower = volume * (beta - 12 - 18 - 8)
    assert cap_lower > 22
    # Low-plaquette comparison, q=beta^(3/4). log(beta)<96.
    weak_beta = 2**96
    weak_q = 2**72
    assert F(weak_beta, 256 * weak_q) > 12 + 3 * 96 + 8
    assert F(weak_beta, 6 * weak_q**2) < 1
    r = F(1, 4)
    cap_ratios = []
    for exponent in (8, 16, 24):
        p = F(1, 2**exponent)
        p01 = (1-r)*p
        p10 = (1-r)*(1-p)
        p00, p11 = 1 - p01, 1 - p10
        assert F(1) - p01 - p10 == r
        ratio = p00 * p11 / (p01 * p10)
        if cap_ratios:
            assert ratio > F(cap_ratios[-1])
        cap_ratios.append(str(ratio))
    return dict(beta=beta, volume=volume, exact_cap_lower=cap_lower,
                target_zeta="999/1000", target_cap_upper=22,
                small_plaquette_budget_certificate=True,
                binary_omitted_norm=str(r), binary_cross_ratios=cap_ratios)


def main():
    result = dict(
        production_wilson_chains_used=False,
        uniform_quaternion_laplace_remainder=stationary_remainder(),
        exact_center_geometry=[flux_and_exact_distance(size) for size in (4, 6)],
        all_straight_spacings=[every_block_spacing(size, block)
                               for size, block in ((4, 2), (6, 3), (6, 6), (10, 5))],
        nonabelian_path_parity_geometry=[parity_rank(size, block)
                                        for size, block in ((4, 2), (6, 3))],
        low_magnetic_curvature_geometry=[triangular_profile(period, strip)
                                          for period, strip in ((64, 260), (66, 300), (100, 425))],
        pivot_scope_controls=pivot_separation(),
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
