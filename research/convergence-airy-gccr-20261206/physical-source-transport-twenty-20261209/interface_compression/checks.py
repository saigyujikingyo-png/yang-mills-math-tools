#!/usr/bin/env python3
"""Scoped reproducible checks for IC1--IC6; no Wilson Monte Carlo or interval spectrum.

Run from any directory.  Exact algebra uses SymPy rationals; Bessel and entropy
evaluations are separately labelled 70-digit numerical diagnostics.  The report
is written beside this file and printed as a single JSON object.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
Q = sp.Rational
mp.mp.dps = 70
COUNTS: dict[str, int] = {}


def require(cond, name: str):
    if not bool(cond):
        raise AssertionError(name)
    COUNTS[name] = COUNTS.get(name, 0) + 1


def psd(matrix):
    """Exact rational Schur-complement PSD test, including singular pivots."""
    m = sp.Matrix(matrix)
    if m != m.T:
        return False
    for k in range(m.rows):
        p = m[k, k]
        if p < 0:
            return False
        if p == 0:
            if any(m[k, j] != 0 for j in range(k + 1, m.rows)):
                return False
            continue
        for i in range(k + 1, m.rows):
            for j in range(i, m.rows):
                value = m[i, j] - m[i, k] * m[k, j] / p
                m[i, j] = value
                m[j, i] = value
    return True


def outer(x):
    x = sp.Matrix(x)
    return x * x.T


def unit(n, i, j):
    m = sp.zeros(n)
    m[i, j] = 1
    return m


def tensor_sum(left, right):
    size = left[0].rows * right[0].rows
    return sum((sp.kronecker_product(l, r) for l, r in zip(left, right)), sp.zeros(size))


def partial_transpose(matrix, d):
    return sp.Matrix(d * d, d * d,
                     lambda row, col: matrix[(row // d) * d + col % d,
                                              (col // d) * d + row % d])


def check_ic1_ic2():
    bell_rows = []
    for d in (2, 3, 4, 5):
        z = sp.Matrix([int(i == j) for i in range(d) for j in range(d)])
        p = outer(z) / d
        swap = sp.Matrix(d * d, d * d,
                         lambda a, b: int(a // d == b % d and a % d == b // d))
        require(p * p == p and sp.trace(p) == 1, "IC1_Bell_projector")
        require(partial_transpose(p, d) == swap / d, "IC1_partial_transpose")
        asym = sp.eye(d * d) - swap
        require(swap * asym == -asym and asym != sp.zeros(d * d), "IC1_negative_PPT_subspace")
        witness = (sp.eye(d * d) - d * p) / 2
        require(sp.trace(witness * p) == -Q(d - 1, 2), "IC1_witness_trace")
        trace_norm = Q((d - 1) * (d + 2), 2)
        require(-sp.trace(witness * p) / trace_norm == Q(1, d + 2), "IC1_distance_lower")
        optimum = (sp.eye(d * d) + d * p) / (d + 2)
        require((p - optimum) ** 2 == sp.eye(d * d) / (d + 2) ** 2, "IC1_distance_upper")
        require(psd(partial_transpose(optimum, d)), "IC1_optimum_PPT")
        left = [unit(d, i, j) for i in range(d) for j in range(d)]
        right = [u / d for u in left]
        row_square = sum((l * l.T for l in left), sp.zeros(d))
        col_square = sum((r.T * r for r in right), sp.zeros(d))
        require(tensor_sum(left, right) == p, "IC2_Bell_signed_tensor")
        require(row_square == d * sp.eye(d) and col_square == sp.eye(d) / d,
                "IC2_Bell_sharp_row_column")
        bell_rows.append({"Schmidt_dimension": d, "PPT_negative_eigenvalue": str(-Q(1, d)),
                          "distance_positive_separable_cone": str(Q(1, d + 2)),
                          "scalar_triangle_bound": d, "row_column_bound": 1})

    # Coefficient changes and rational LMIs, with noncommuting factors.
    for t in range(1, 9):
        left = [sp.Matrix([[1, Q(t, 3)], [0, -1]]),
                sp.Matrix([[0, 1], [Q(1, t + 1), 0]]),
                sp.Matrix([[Q(1, 2), -1], [t, Q(2, 3)]])]
        right = [sp.Matrix([[0, Q(1, 2)], [1, t]]),
                 sp.Matrix([[1, -t], [Q(1, 3), 0]]),
                 sp.Matrix([[Q(2, 5), 0], [-1, 1]])]
        s = sp.Matrix([[1, Q(t, 7), 0], [0, 2, Q(1, 3)], [0, 0, 1]])
        q = s * s.T
        invs = s.inv()
        lp = [sum((left[i] * s[i, j] for i in range(3)), sp.zeros(2)) for j in range(3)]
        rp = [sum((invs[j, k] * right[k] for k in range(3)), sp.zeros(2)) for j in range(3)]
        require(tensor_sum(left, right) == tensor_sum(lp, rp), "IC2_tensor_basis_invariance")
        gl = sum((q[i, k] * left[i] * left[k].T for i in range(3) for k in range(3)), sp.zeros(2))
        gr = sum((q.inv()[k, l] * right[k].T * right[l] for k in range(3) for l in range(3)), sp.zeros(2))
        require(gl == sum((l * l.T for l in lp), sp.zeros(2)), "IC2_row_Gram_identity")
        require(gr == sum((r.T * r for r in rp), sp.zeros(2)), "IC2_column_Gram_identity")
        w = q.inv() + Q(t, 11) * sp.eye(3)
        block = q.row_join(sp.eye(3)).col_join(sp.eye(3).row_join(w))
        require(psd(block), "IC2_rational_block_LMI")
        gw = sum((w[k, l] * right[k].T * right[l] for k in range(3) for l in range(3)), sp.zeros(2))
        a, b = sp.trace(gl), sp.trace(gw)
        require(psd(a * sp.eye(2) - gl) and psd(b * sp.eye(2) - gw), "IC2_half_operator_LMI")
        e = tensor_sum(left, right)
        require(psd(a * b * sp.eye(4) - e.T * e), "IC2_actual_tensor_norm_consequence")
    return bell_rows


def check_ic3():
    triples = [(3, 4, 5), (5, 12, 13), (7, 24, 25), (8, 15, 17), (20, 99, 101)]
    projections = [outer([Q(a, c), Q(sign * b, c)])
                   for a, b, c in triples for sign in (-1, 1)]
    for p in projections:
        require(p * p == p, "IC3_rational_projection")
    v = sp.Matrix([[Q(3, 2), Q(1, 3)], [0, Q(2, 5)]])
    a = v.T * v
    for start in range(len(projections)):
        for length in range(1, 8):
            selected = [projections[(start + i) % len(projections)] for i in range(length)]
            c = sp.eye(2)
            loss = sp.zeros(2)
            for p in selected:
                c = p * c
                loss += sp.eye(2) - p
            actual_loss = sp.eye(2) - c.T * c
            require(psd(actual_loss) and psd(4 * loss - actual_loss), "IC3_operator_union_bound")
            b = v.T * c.T * c * v
            require(psd(a - b) and psd(4 * v.T * loss * v - (a - b)), "IC3_feature_sandwich")
            for r in (1, 2):
                bn = a ** r * b * a ** r
                diff = a ** (2 * r + 1) - bn
                require(psd(diff) and psd(4 * a ** r * v.T * loss * v * a ** r - diff),
                        "IC3_odd_time_central_cut")
    x = sp.Matrix([1, 0])
    p, q = outer([Q(99, 101), Q(20, 101)]), outer([Q(99, 101), -Q(20, 101)])
    c = q * p
    initial_loss = (x.T * (2 * sp.eye(2) - p - q) * x)[0]
    sequential_loss = (x.T * (sp.eye(2) - c.T * c) * x)[0]
    require(sequential_loss > initial_loss, "IC3_commuting_constant_one_refuted")
    require((sp.eye(2) - p) * c != sp.zeros(2), "IC3_previous_range_not_preserved")
    return {"individual_loss_sum": str(initial_loss), "sequential_loss": str(sequential_loss),
            "ratio": str(sequential_loss / initial_loss)}


def theta_moves(state):
    n, m, p = state
    den = 2 * (n + m + 1) * (n + p + 1)
    values = [((n + 1, m, p), Q((n + 1) * (n + m + p + 2), den)),
              ((n - 1, m, p), Q(n * (n + m + p + 1), den)),
              ((n, m + 1, p - 1), Q(p * (m + 1), den)),
              ((n, m - 1, p + 1), Q(m * (p + 1), den))]
    return {state2: value for state2, value in values if value}


def theta_weight(state):
    n, m, p = state
    return (n + m + 1) * (n + p + 1) * (m + p + 1)


def check_ic4():
    for charge in range(1, 13):
        for n in range(9):
            for m in range(charge + 1):
                state = (n, m, charge - m)
                moves = theta_moves(state)
                require(sum(moves.values()) == 1, "IC4_exact_recoupling_row")
                for target, weight in moves.items():
                    require(min(target) >= 0 and target[1] + target[2] == charge and weight > 0,
                            "IC4_admissible_charge_preserving_move")
                    reverse = theta_moves(target)[state]
                    require(theta_weight(state) * weight == theta_weight(target) * reverse,
                            "IC4_exact_detailed_balance")
    fac = math.factorial
    for n in range(1, 13):
        for k in range(11):
            actual = sum((Q(1, fac(j) * fac(n + j) * fac(k - j) * fac(n + k - j))
                          for j in range(k + 1)), sp.S.Zero)
            neighbor = sum((Q(1, fac(j) * fac(n - 1 + j) * fac(k - j) * fac(n + 1 + k - j))
                            for j in range(k + 1)), sp.S.Zero)
            closed = Q(fac(2 * n + 2 * k), fac(k) * fac(2 * n + k) * fac(n + k) ** 2)
            require(actual == closed, "IC4_Vandermonde_square_coefficient")
            require(actual - neighbor == closed / (n + k + 1) > 0, "IC4_positive_Turan_coefficient")
    for width in range(1, 41):
        tent = [min(j, 2 * width - j) for j in range(1, 2 * width)]
        norm = sum(t * t for t in tent)
        overlap = sum(a * b for a, b in zip(tent, tent[1:]))
        require(norm == Q(width * (2 * width * width + 1), 3) and overlap == norm - width,
                "IC4_exact_tent_energy")
        ell = 10 * width + 3
        eta = Q(1, ell - 2 * width + 2)
        for m in range(ell - 2 * width + 1, ell + 2 * width - 1):
            p = 2 * ell - m
            r2 = Q(p * (m + 1), 4 * (p + 1) * (m + 2))
            require(r2 >= (1 - eta) ** 2 / 4, "IC4_exact_offdiagonal_lower")
    certificates = []
    for ell in (10_000, 1_000_000, 100_000_000):
        width = math.isqrt(math.isqrt(ell))
        d = 2 * width - 1
        delta = Q(1, ell - 2 * width + 2) + Q(3, 2 * width * width + 1)
        for beta in (1, 4, 8, 16):
            cost = Q(2 * d * d, ell + 2 - d) + Q(beta * beta, ell + 2)
            lower = (1 - cost) * (1 - beta * delta)
            require(0 <= cost < 1 and 0 <= beta * delta < 1 and 0 < lower < 1,
                    "IC4_positive_rational_slow_ratio_certificate")
            certificates.append({"beta": beta, "L": ell, "external_highest_weight": 2 * ell,
                                 "tent_half_width": width, "C": str(cost), "delta": str(delta),
                                 "lambda1_over_lambda0_lower_exact": str(lower),
                                 "lower_decimal_diagnostic": float(lower)})
    bessel_cases = 0
    max_ratio_check = mp.mpf(0)
    for beta in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(4), mp.mpf(8)):
        for ell in (20, 100, 500):
            width = max(2, math.isqrt(math.isqrt(ell)))
            dmax = 2 * width - 1
            logbase = 4 * (mp.log(mp.besseli(ell + 1, beta)) - mp.log(mp.besseli(1, beta)))
            for d in (0, 1, dmax):
                logk = 2 * mp.log(mp.besseli(ell + d + 1, beta)) + 2 * mp.log(mp.besseli(ell - d + 1, beta)) - 4 * mp.log(mp.besseli(1, beta))
                lower_log = -mp.mpf(2 * d * d) / (ell + 2 - d) - beta * beta / (ell + 2)
                require(lower_log <= logk - logbase + mp.mpf("1e-60"), "DIAGNOSTIC_IC4_Bessel_window_bound")
                require(logk <= logbase + mp.mpf("1e-60"), "DIAGNOSTIC_IC4_kinetic_maximum")
                bessel_cases += 1
                max_ratio_check = max(max_ratio_check, mp.exp(logk - logbase))
    return certificates, {"precision_decimal_digits": mp.mp.dps, "Bessel_window_cases": bessel_cases,
                           "max_sampled_window_ratio": mp.nstr(max_ratio_check, 20)}


def phi(beta, x):
    return x * (x + 2) / (4 * beta + x + 2)


def fusion_labels(labels):
    result = {0}
    for label in labels:
        result = {q for old in result for q in range(abs(old - label), old + label + 1, 2)}
    return sorted(result)


def shift(x, mu, sizes):
    y = list(x)
    y[mu] = (y[mu] + 1) % sizes[mu]
    return tuple(y)


def check_geometry(sizes):
    vertices = list(itertools.product(*(range(n) for n in sizes)))
    incidences = {x: [] for x in vertices}
    membership = {}
    for x in vertices:
        for mu in range(3):
            edge = (x, mu)
            membership[edge] = x[0] < sizes[0] // 2
            incidences[x].append(edge)
            incidences[shift(x, mu, sizes)].append(edge)
    mixed = {x: [e for e in edges if membership[e]]
             for x, edges in incidences.items() if 0 < sum(membership[e] for e in edges) < 6}
    selected = set().union(*(set(edges) for edges in mixed.values()))
    crossing = 0
    faces = 0
    for x in vertices:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                edges = [(x, mu), (shift(x, mu, sizes), nu),
                         (shift(x, nu, sizes), mu), (x, nu)]
                require(len(set(edges)) == 4, "IC5_original_simple_plaquette")
                crossing += int(0 < sum(membership[e] for e in edges) < 4)
                faces += 1
    area = sizes[1] * sizes[2]
    require(len(mixed) == 2 * area and len(selected) == 4 * area and crossing == 4 * area,
            "IC5_planar_original_geometry_counts")
    require(all(len(edges) == (5 if x[0] == 0 else 1) and x[0] in (0, sizes[0] // 2)
                for x, edges in mixed.items()), "IC5_planar_partial_valences")
    # A crossing simple plaquette also provides the IC1 spin incidence certificate.
    one_face = [(tuple([0, 0, 0]), 0), (tuple([1, 0, 0]), 1),
                (tuple([0, 1, 0]), 0), (tuple([0, 0, 0]), 1)]
    degrees = {}
    for x, mu in one_face:
        for v in (x, shift(x, mu, sizes)):
            degrees[v] = degrees.get(v, 0) + 1
    require(len(degrees) == 4 and set(degrees.values()) == {2}, "IC1_plaquette_physical_range_one_incidence")
    return faces


def swap_tensor_factors(i, j, count=4):
    dim = 2 ** count
    matrix = sp.zeros(dim)
    for k in range(dim):
        bits = [(k >> (count - 1 - t)) & 1 for t in range(count)]
        bits[i], bits[j] = bits[j], bits[i]
        dest = sum(bit << (count - 1 - t) for t, bit in enumerate(bits))
        matrix[dest, k] = 1
    return matrix


def singlet_pair_vector(pairing):
    vector = sp.zeros(16, 1)
    for labels in itertools.product((0, 1), repeat=2):
        bits = [0] * 4
        sign = 1
        for (a, b), bit in zip(pairing, labels):
            bits[a], bits[b] = bit, 1 - bit
            sign *= (-1) ** bit
        index = sum(bit << (3 - i) for i, bit in enumerate(bits))
        vector[index] = Q(sign, 2)
    return vector


def check_ic5():
    face_count = 0
    for sizes in itertools.product((4, 6, 8, 10), (4, 5, 6), (4, 5, 6)):
        face_count += check_geometry(sizes)
    for d in range(1, 6):
        for labels in itertools.product(range(4), repeat=d):
            qs = fusion_labels(labels)
            require(max(qs) == sum(labels) and all(q <= sum(labels) for q in qs), "IC5_exact_SU2_fusion_support")
            for beta in (Q(1, 2), Q(1), Q(4)):
                budget = sum((phi(beta, Q(n)) for n in labels), sp.S.Zero)
                # Maximum q is the strongest one-vertex Jensen check.
                require(budget >= d * phi(beta, Q(max(qs), d)), "IC5_exact_vertex_Jensen_cost")
    graphs = [[(0, 1), (1, 2)], [(0, 1), (1, 2), (2, 3), (3, 0)],
              [(0, 1), (0, 2), (0, 3)]]
    for edges in graphs:
        vertices = sorted(set(sum(([u, v] for u, v in edges), [])))
        incident = {v: [i for i, e in enumerate(edges) if v in e] for v in vertices}
        for labels in itertools.product(range(3), repeat=len(edges)):
            choices = [fusion_labels([labels[i] for i in incident[v]]) for v in vertices]
            for charges in itertools.product(*choices):
                for beta in (Q(1), Q(4)):
                    budget = sum((phi(beta, Q(n)) for n in labels), sp.S.Zero)
                    lower = sum((Q(len(incident[v]), 2) * phi(beta, Q(q, len(incident[v])))
                                 for v, q in zip(vertices, charges)), sp.S.Zero)
                    require(budget >= lower, "IC5_exact_shared_edge_charge_budget")
    # Incompatible intermediate charge projections on the physical four-fundamental intertwiner.
    va = singlet_pair_vector([(0, 1), (2, 3)])
    vb = singlet_pair_vector([(0, 2), (1, 3)])
    j2 = sum((swap_tensor_factors(i, j) for i in range(4) for j in range(i + 1, 4)), sp.zeros(16))
    require(j2 * va == sp.zeros(16, 1) and j2 * vb == sp.zeros(16, 1), "IC5_actual_Gauss_singlet_vectors")
    pa, pb = outer(va), outer(vb)
    require((va.T * vb)[0] ** 2 == Q(1, 4) and pa * pb != pb * pa,
            "IC5_different_fusion_cuts_noncommute")
    x, b = sp.symbols("x b", positive=True)
    f = x * (x + 2) / (4 * b + x + 2)
    require(sp.simplify(sp.diff(f, x, 2) - 8 * b * (4 * b + 2) / (x + 4 * b + 2) ** 3) == 0,
            "IC5_exact_convex_cost_derivative")
    # At beta=1, y=1/2: Phi*=7-2 sqrt(12). Lower sqrt -> upper conjugate.
    require(Q(17, 5) ** 2 < 12 < Q(7, 2) ** 2, "IC5_exact_radical_interval")
    fenchel_at_one = Q(1, 2) - phi(Q(1), Q(1))
    require(fenchel_at_one <= 7 - 2 * Q(17, 5), "IC5_lower_radical_certifies_dual_cost")
    require(fenchel_at_one > 7 - 2 * Q(7, 2), "IC5_upper_radical_wrong_direction_refuted")
    alpha = mp.log(2) / 14
    r = mp.power(2, -mp.mpf(1) / 14)
    constant = 1 + mp.sqrt(mp.pi) / (4 * alpha ** mp.mpf("1.5")) + 2 / alpha + 2 * mp.sqrt(mp.pi) / mp.sqrt(alpha) + (1 + r) / (1 - r) ** 3
    entropy_rows = []
    for beta in (1, 2, 4, 8):
        for degree in (1, 2, 5):
            stop = 1500
            value = mp.fsum((q + 1) ** 2 * mp.power(2, -mp.mpf(degree) / 2 * phi(mp.mpf(beta), mp.mpf(q) / degree))
                            for q in range(stop + 1))
            # Exact geometric tail majorant evaluated at high precision.
            q0 = stop + 1
            tail = r ** q0 * ((q0 + 1) ** 2 / (1 - r) + 2 * (q0 + 1) * r / (1 - r) ** 2 + r * (1 + r) / (1 - r) ** 3)
            bound = constant * (degree * beta) ** mp.mpf("1.5")
            require(value + tail <= bound, "DIAGNOSTIC_IC5_entropy_majorant")
            entropy_rows.append({"beta": beta, "partial_valence": degree,
                                 "Z_partial_sum": mp.nstr(value, 24), "tail_upper": mp.nstr(tail, 8),
                                 "analytic_bound": mp.nstr(bound, 24)})
    dual_checks = 0
    for beta in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(4)):
        bigb, bigc = 4 * beta, 4 * beta + 2
        for y in (mp.mpf(0), 2 / bigc, mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf(1)):
            conjugate = mp.mpf(0) if y <= 2 / bigc else bigb + bigc * (1 - y) - 2 * mp.sqrt(bigb * bigc * (1 - y))
            for xx in (mp.mpf(0), mp.mpf("0.2"), mp.mpf(1), mp.mpf(10), mp.mpf(100)):
                require(y * xx - phi(beta, xx) <= conjugate + mp.mpf("1e-60"), "DIAGNOSTIC_IC5_Fenchel_bound")
                dual_checks += 1
    return {"original_spatial_plaquettes_enumerated": face_count, "planar_tori": 36,
            "entropy_constant_decimal": mp.nstr(constant, 24), "entropy_rows": entropy_rows,
            "Fenchel_diagnostic_cases": dual_checks}


def realignment_rank(matrix, selected, count):
    selected = sorted(selected)
    complement = [i for i in range(count) if i not in selected]
    dl, dr = 2 ** len(selected), 2 ** len(complement)
    def split(index):
        bits = [(index >> (count - 1 - t)) & 1 for t in range(count)]
        a = sum(bits[t] << (len(selected) - 1 - j) for j, t in enumerate(selected))
        b = sum(bits[t] << (len(complement) - 1 - j) for j, t in enumerate(complement))
        return a, b
    lookup = [split(i) for i in range(2 ** count)]
    rearranged = sp.zeros(dl * dl, dr * dr)
    for i in range(matrix.rows):
        a, b = lookup[i]
        for j in range(matrix.cols):
            c, d = lookup[j]
            rearranged[a * dl + c, b * dr + d] = matrix[i, j]
    return rearranged.rank()


def check_ic6():
    count, dim = 6, 64
    identity = sp.eye(dim)
    universe = frozenset(range(count))
    swaps = {(i, j): swap_tensor_factors(i, j, count) for i in range(count) for j in range(i + 1, count)}
    cache_c, cache_p = {}, {}
    def casimir(subset):
        subset = frozenset(subset)
        if subset not in cache_c:
            size = len(subset)
            cache_c[subset] = Q(size * (4 - size), 4) * identity + sum(
                (swaps[(i, j)] for i in subset for j in subset if i < j), sp.zeros(dim))
        return cache_c[subset]
    def charge_cap(subset, cap):
        subset = frozenset(subset)
        key = (subset, cap)
        if key in cache_p:
            return cache_p[key]
        size = len(subset)
        labels = list(range(size % 2, size + 1, 2))
        if cap >= size:
            cache_p[key] = identity
            return identity
        c = casimir(subset)
        projector = sp.zeros(dim)
        for q in labels:
            if q > cap:
                continue
            target = Q(q * (q + 2), 4)
            component = identity
            for other in labels:
                if other != q:
                    value = Q(other * (other + 2), 4)
                    component = component * (c - value * identity) / (target - value)
            projector += component
        cache_p[key] = projector
        return projector
    total = casimir(universe)
    pg = charge_cap(universe, 0)
    require(pg * pg == pg and pg == pg.T and sp.trace(pg) == 5, "IC6_exact_six_fundamental_Gauss_projector")
    pair_sum = sum((casimir({i, j}) for i in range(count) for j in range(i + 1, count)), sp.zeros(dim))
    require(pair_sum == (count - 2) * Q(3 * count, 4) * identity + total,
            "IC6_exact_all_pair_Casimir_identity")
    require(pair_sum * pg == 18 * pg, "IC6_nonlaminar_pair_cap_Gauss_obstruction")
    family = [frozenset({0}), frozenset({0, 1}), frozenset({0, 1, 2}),
              frozenset({0, 1, 2, 3}), frozenset({4, 5})]
    for a in family:
        for b in family:
            require(a <= b or b <= a or a.isdisjoint(b), "IC6_exact_laminar_set_relation")
            require(casimir(a) * casimir(b) == casimir(b) * casimir(a), "IC6_nested_disjoint_Casimir_commutation")
        require((casimir(a) - casimir(universe - a)) * pg == sp.zeros(dim), "IC6_Gauss_complement_Casimir")
    rank_rows = []
    for caps in ((1, 2, 1, 2, 2), (1, 0, 1, 0, 0), (1, 2, 3, 2, 2)):
        projectors = [charge_cap(subset, cap) for subset, cap in zip(family, caps)]
        common = identity
        telescoping = sp.zeros(dim)
        for projector in projectors:
            require(projector == projector.T and projector * projector == projector, "IC6_exact_charge_projection")
            loss_term = (identity - projector) * common
            require(loss_term == loss_term.T and loss_term * loss_term == loss_term, "IC6_positive_commuting_union_term")
            telescoping += loss_term
            common = projector * common
        require(telescoping == identity - common and common * common == common, "IC6_common_projection_union_identity")
        middle = pg * common
        require(middle == middle.T and middle * middle == middle, "IC6_common_positive_physical_middle")
        for index, selected in enumerate(family):
            local_product = identity
            for j, other in enumerate(family):
                if j == index:
                    continue
                localized = other if (other <= selected or other.isdisjoint(selected)) else universe - other
                require(localized <= selected or localized <= universe - selected, "IC6_other_cut_becomes_side_local")
                replacement = charge_cap(localized, caps[j])
                require(pg * (projectors[j] - replacement) == sp.zeros(dim), "IC6_exact_complement_projector_replacement")
                local_product = local_product * replacement
            require(middle == local_product * pg * projectors[index], "IC6_simultaneous_middle_localization")
            if index <= 2:
                actual_rank = realignment_rank(middle, selected, count)
                bound = sum((q + 1) ** 2 for q in range(len(selected) % 2, len(selected) + 1, 2) if q <= caps[index])
                require(actual_rank <= bound, "IC6_exact_simultaneous_operator_Schmidt_rank")
                rank_rows.append({"caps": list(caps), "cut": sorted(selected),
                                  "physical_middle_rank": int(sp.trace(middle)),
                                  "actual_operator_Schmidt_rank": actual_rank,
                                  "single_cut_charge_rank_bound": bound})
    # Original-link laminar family: one half and its two children, plus one
    # child of the complementary half.  One union of magnetic crossing faces.
    geometry_rows = []
    for sizes in ((4, 4, 4), (6, 4, 4), (6, 6, 4)):
        vertices = list(itertools.product(*(range(n) for n in sizes)))
        edges = {(x, mu) for x in vertices for mu in range(3)}
        half = {e for e in edges if e[0][0] < sizes[0] // 2}
        child = {e for e in half if e[0][1] < sizes[1] // 2}
        other_child = half - child
        outside_child = {e for e in edges - half if e[0][1] < sizes[1] // 2}
        sets = [half, child, other_child, outside_child]
        face_lists = [set() for _ in sets]
        for x in vertices:
            for mu in range(3):
                for nu in range(mu + 1, 3):
                    face = {(x, mu), (shift(x, mu, sizes), nu),
                            (shift(x, nu, sizes), mu), (x, nu)}
                    name = (x, mu, nu)
                    for i, selected in enumerate(sets):
                        if 0 < len(face & selected) < 4:
                            face_lists[i].add(name)
        union = set().union(*face_lists)
        require(len(union) < sum(map(len, face_lists)), "IC6_joint_magnetic_union_avoids_double_count")
        for selected in sets:
            for other in sets:
                localized = other if other <= selected or other.isdisjoint(selected) else edges - other
                require(localized <= selected or localized <= edges - selected, "IC6_original_lattice_laminar_localization")
        geometry_rows.append({"spatial_torus": sizes, "crossing_face_counts": list(map(len, face_lists)),
                              "joint_crossing_union_count": len(union)})
    return {"six_fundamental_rank_checks": rank_rows, "original_lattice_laminar_geometry": geometry_rows}


def main():
    bell = check_ic1_ic2()
    union = check_ic3()
    slow, bessel = check_ic4()
    fusion = check_ic5()
    laminar = check_ic6()
    report = {"status": "PASS", "date": "2026-12-09", "base": "fec2cdf76673dd65e90b7c738928c70026acb23c",
              "scope": "Exact finite algebra/geometry and analytic-bound evaluations; separate 70-digit diagnostics. No full4D interval spectrum, Gibbs sample, independent model, or Lean run.",
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "exact_check_count": sum(v for k, v in COUNTS.items() if not k.startswith("DIAGNOSTIC_")),
              "numerical_diagnostic_count": sum(v for k, v in COUNTS.items() if k.startswith("DIAGNOSTIC_")),
              "counts": COUNTS, "Bell_compressions": bell, "noncommuting_guard": union,
              "charged_face_ratio_certificates": slow, "Bessel_diagnostics": bessel,
              "fusion_interface": fusion, "laminar_common_compression": laminar,
              "late_integration": "1bdbe96df246fdcef722991d5b8fe195329328b1; IC5 core deduplicated against ETD37 R1-R2; IC6 is the new simultaneous-rank return"}
    payload = json.dumps(report, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    (HERE / "CHECKS.json").write_text(payload)
    print(payload, end="")


if __name__ == "__main__":
    main()
