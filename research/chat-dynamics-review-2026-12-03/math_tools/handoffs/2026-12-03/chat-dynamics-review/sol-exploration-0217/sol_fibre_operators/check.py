#!/usr/bin/env python3
"""Exact replay for the polynomial Wilson quote and branch heat bath toy."""

import json
import math
from collections import Counter
from fractions import Fraction

from sympy import Matrix

SIDE = 8
PRIMES = (1000003, 1000033)
CASES = [
    (2, 3, [(-2, 0)], (598181, 611314)),
    (3, 3, [(-2, 0), (-2, 1), (-1, 0)], (4511, 502538)),
    (3, 4, [(-2, 0), (-2, 1), (-2, 2), (-1, 0), (-1, 1)], (727271, 107418)),
    (4, 4, [(-2, 0), (-2, 1), (-2, 2), (-1, 0), (-1, 1), (-1, 2), (0, 0), (0, 1)], (212257, 952637)),
]


def step(coordinate, axis, sign):
    return tuple((value + (sign if index == axis else 0)) % SIDE
                 for index, value in enumerate(coordinate))


def path(start, directions):
    position = tuple(value % SIDE for value in start)
    beginning = position
    factors = []
    for direction in directions:
        axis = abs(direction) - 1
        sign = 1 if direction > 0 else -1
        link = (position if sign > 0 else step(position, axis, -1), axis)
        factors.append((link, sign))
        position = step(position, axis, sign)
    assert position == beginning
    return factors


def plaquette(start, first, second):
    return path(start, [first + 1, second + 1, -(first + 1), -(second + 1)])


def incident_plaquettes(links):
    faces = set()
    for position, axis in links:
        for transverse in range(4):
            if transverse == axis:
                continue
            first, second = sorted((axis, transverse))
            for start in (position, step(position, transverse, -1)):
                faces.add((start, first, second))
    return faces


def mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0*b0-a1*b1-a2*b2-a3*b3,
        a0*b1+a1*b0+a2*b3-a3*b2,
        a0*b2-a1*b3+a2*b0+a3*b1,
        a0*b3+a1*b2-a2*b1+a3*b0,
    )


def conjugate(value):
    return (value[0], *(-component for component in value[1:]))


def numerator_and_denominator(link):
    (x, y, z, time), axis = link
    assert time == 0 and axis < 3
    state = 1 + x + SIDE*y + SIDE**2*z + SIDE**3*axis
    parameters = []
    for _ in range(3):
        state = (1664525*state + 1013904223) & 0xffffffff
        parameters.append(state % 41 - 20)
    radius_squared = sum(value**2 for value in parameters)
    numerator = (1-radius_squared, *(2*value for value in parameters))
    denominator = 1+radius_squared
    assert sum(value**2 for value in numerator) == denominator**2
    return numerator, denominator


def real_product(factors):
    result = (1, 0, 0, 0)
    for factor in factors:
        result = mul(result, factor)
    return result[0]


def jacobian_row(factors, active):
    by_link = {link: (position, sign)
               for position, (link, sign) in enumerate(factors)}
    assert len(by_link) == len(factors)
    raw = [numerator_and_denominator(link) for link, _ in factors]
    denominator = math.prod(value[1] for value in raw)
    values = [value[0] if sign > 0 else conjugate(value[0])
              for value, (_, sign) in zip(raw, factors)]
    row = []
    for link in active:
        if link not in by_link:
            row.extend((0, 0, 0))
            continue
        position, sign = by_link[link]
        for axis in range(1, 4):
            unit = tuple(int(coordinate == axis) for coordinate in range(4))
            either = values.copy()
            if sign > 0:
                either[position] = mul(values[position], unit)
            else:
                either[position] = tuple(-component for component in mul(unit, values[position]))
            row.append(real_product(either))
    return row, denominator


def beta_bounds(case, determinant, support_size, degree, faces, faces_active, active_degrees):
    dimension, rank = case
    coordinates = 3*support_size
    coefficient_count = math.comb(coordinates + degree, degree)
    derivative_norms = [
        sum((2*n+1)*n**2*(n+1)**2 for n in range(1, h+1))
        for h in active_degrees
    ]
    log_abs_jacobian = math.log10(abs(determinant.numerator)) - math.log10(determinant.denominator)
    rows = {}
    for beta in (0, 4, 16):
        delta_inverse_squared = 1 + 3*degree + 30*faces*beta
        log_j_square_lower = (
            2*log_abs_jacobian - 2/math.log(10) - coordinates*math.log10(2)
            - math.log10(coefficient_count) - degree*math.log10(192)
            - degree*math.log10(delta_inverse_squared)
        )
        weighted_bernstein = 6*math.e**2*sum(
            norm*(1 + h + 6*beta) for h, norm in zip(active_degrees, derivative_norms)
        )
        score_coefficient = rank*2**(dimension-1)*(
            weighted_bernstein + 2*dimension*faces_active*beta
        )
        rows[str(beta)] = {
            "log10_lower_E_J2": round(log_j_square_lower, 6),
            "log10_upper_score_cost_per_E_J2": round(math.log10(score_coefficient), 6),
            "log10_lower_matrix_bound": round(log_j_square_lower-math.log10(score_coefficient), 6),
        }
    return rows


def replay(m, n, starts, expected):
    active = [((x, y, 0, 0), 2) for x in range(m) for y in range(n)]
    active_set = set(active)
    loops = []
    for axis in range(2):
        for x in range(-1, m):
            for y in range(-1, n):
                start = tuple(value % SIDE for value in (x, y, 0, 0))
                if (start, 2) in active_set or (step(start, axis, 1), 2) in active_set:
                    loops.append(plaquette(start, axis, 2))
    old_count = len(loops)
    assert old_count == 2*m*n+m+n
    loops.extend(path((x, y, 0, 0), [1, 1, 3, -1, -1, -3]) for x, y in starts)
    dimension = 3*m*n
    rank = len(starts)
    assert len(loops) == dimension == old_count + rank

    degrees = Counter(link for loop in loops for link, sign in loop)
    support = set(degrees)
    face_count = len(incident_plaquettes(support))
    active_face_count = len(incident_plaquettes(active))
    degree = sum(degrees.values())
    assert degree == 4*old_count+6*rank
    assert all(sum(link in active_set for link, _ in loop) <= 2 for loop in loops)
    assert all(sum(link in active_set for link, _ in plaquette(*face)) <= 2
               for face in incident_plaquettes(active))
    assert face_count <= 6*len(support)
    assert active_face_count <= 6*len(active)

    fractions = [jacobian_row(loop, active) for loop in loops]
    numerator = int(Matrix([row for row, _ in fractions]).det(method="domain-ge"))
    determinant = Fraction(numerator, math.prod(denominator for _, denominator in fractions))
    replayed = tuple(determinant.numerator * pow(determinant.denominator, -1, prime) % prime
                     for prime in PRIMES)
    assert replayed == expected

    active_degrees = [degrees[link] for link in active]
    forest = maximum_weight_forest(degrees)
    chords = support - forest
    chord_degree = sum(degrees[link] for link in chords)
    chord_faces = len(incident_plaquettes(chords))
    return {
        "patch": [m, n],
        "dimension": dimension,
        "fibre_dimension": rank,
        "old_faces": old_count,
        "support_links": len(support),
        "support_wilson_plaquettes": face_count,
        "active_wilson_plaquettes": active_face_count,
        "total_homogeneous_degree": degree,
        "gauge_forest_links": len(forest),
        "chord_links": len(chords),
        "chord_wilson_plaquettes": chord_faces,
        "chord_homogeneous_degree": chord_degree,
        "active_link_degrees": active_degrees,
        "primes": PRIMES,
        "determinant_residues": replayed,
        "determinant_at_witness": str(determinant),
        "log10_abs_determinant_at_witness": round(
            math.log10(abs(determinant.numerator)) - math.log10(determinant.denominator), 6),
        "matrix_bound_and_ingredients": beta_bounds(
            (dimension, rank), determinant, len(chords), chord_degree, chord_faces,
            active_face_count, active_degrees),
    }


def coefficient_checks(max_degree):
    for n in range(max_degree + 1):
        coefficients = [(-1)**(n-k)*math.comb(n, k)*math.comb(n+k, k)
                        for k in range(n+1)]
        assert sum(abs(value) for value in coefficients) <= 8**n
        endpoint_derivative = coefficients[1] if n else 0
        assert endpoint_derivative == (0 if not n else (-1)**(n-1)*n*(n+1))


def maximum_weight_forest(degrees):
    vertices = {vertex for position, axis in degrees
                for vertex in (position, step(position, axis, 1))}
    parent = {vertex: vertex for vertex in vertices}

    def root(vertex):
        while parent[vertex] != vertex:
            vertex = parent[vertex]
        return vertex

    forest = set()
    for position, axis in sorted(degrees, key=lambda link: (-degrees[link], link)):
        first = root(position)
        second = root(step(position, axis, 1))
        if first != second:
            parent[first] = second
            forest.add((position, axis))
    return forest


def branch_toy():
    a = Fraction(1, 2)
    b = Fraction(3, 5)
    s = Fraction(4, 5)
    assert b*b+s*s == 1
    plus, minus = ((1+a*s)/2, (1-a*s)/2)
    assert plus+minus == 1
    assert plus*minus == minus*plus
    variance = plus*s*s + minus*s*s - ((plus-minus)*s)**2
    assert variance == s*s*(1-a*a*s*s)
    return {
        "B": "cos(theta)",
        "coordinate": "sin(theta)",
        "density_relative_to_haar": "1 + (1/2)sin(theta)",
        "b": str(b),
        "branch_weights": [str(plus), str(minus)],
        "within_component_score": 0,
        "whole_fibre_dirichlet": str(variance),
    }


if __name__ == "__main__":
    rows = [replay(*case) for case in CASES]
    coefficient_checks(max(case["total_homogeneous_degree"] for case in rows))
    print(json.dumps({"wilson_geometry": rows, "whole_fibre_toy": branch_toy()}, indent=2))
