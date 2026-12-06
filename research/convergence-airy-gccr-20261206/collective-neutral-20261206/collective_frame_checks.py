#!/usr/bin/env python3
"""Exact Wilson incidence / center witness and floating O(4) algebra checks.

No production Wilson sampling. Random unit vectors below only check algebraic
identities and bounds; they do not model the actual retained-boundary law.
"""
from fractions import Fraction
from itertools import combinations, product
import json
import numpy as np


def qmul(a, b):
    return np.r_[a[0]*b[0]-np.dot(a[1:], b[1:]),
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def conj(a):
    return a * np.array([1., -1., -1., -1.])


def shift(x, mu, n=4):
    y = list(x)
    y[mu] = (y[mu]+1) % n
    return tuple(y)


def face_edges(face):
    x, mu, nu = face
    return [(x, mu), (shift(x, mu), nu), (shift(x, nu), mu), (x, nu)]


def trace_face(face, links):
    aa, bb, cc, dd = [links[e] for e in face_edges(face)]
    return qmul(qmul(qmul(aa, bb), conj(cc)), conj(dd))[0]


def unit(rng):
    x = rng.normal(size=4)
    return x / np.linalg.norm(x)


def solve_gf2(rows, rhs):
    pivots = {}
    for row, target in zip(rows, rhs):
        while row:
            i = row.bit_length()-1
            if i not in pivots:
                pivots[i] = (row, target)
                break
            r, t = pivots[i]
            row ^= r
            target ^= t
        if not row:
            assert target == 0
    solution = 0
    for i in sorted(pivots):
        row, target = pivots[i]
        bit = target ^ ((row & solution).bit_count() & 1)
        if bit:
            solution |= 1 << i
    assert all(((r & solution).bit_count() & 1) == t for r, t in zip(rows, rhs))
    return solution, len(pivots)


def geometry_and_wilson(rng):
    zero = (0, 0, 0, 0)
    private = [(zero, 1), (zero, 0), ((1, 0, 0, 0), 2)]
    allfaces = [(x, mu, nu) for x in product(range(4), repeat=4)
                for mu, nu in combinations(range(4), 2)]
    affected = [p for p in allfaces if set(face_edges(p)) & set(private)]
    incidence = {p: [i for i, e in enumerate(private) if e in face_edges(p)]
                 for p in affected}
    assert len(affected) == 16
    assert sorted(map(len, incidence.values())) == [1]*14+[2]*2
    assert sorted(tuple(v) for v in incidence.values() if len(v) == 2) == [(0, 1), (1, 2)]
    retained = sorted(set().union(*(set(face_edges(p)) for p in affected))-set(private))
    retained_index = {e: i for i, e in enumerate(retained)}
    rows = []
    desired = []
    for p in affected:
        mask = 0
        for e in face_edges(p):
            if e in retained_index:
                mask ^= 1 << retained_index[e]
        rows.append(mask)
        desired.append(int(incidence[p] == [2]))
    solution, rank = solve_gf2(rows, desired)
    assert rank == 16
    e0 = np.array([1., 0., 0., 0.])
    links = {e: (-1 if (solution >> i) & 1 else 1)*e0
             for i, e in enumerate(retained)}
    links.update({e: e0 for e in private})
    assert all(trace_face(p, links) == (-1)**s for p, s in zip(affected, desired))

    def extract(boundary):
        h = np.zeros((3, 4))
        rr = {}
        state = dict(boundary)
        state.update({e: e0 for e in private})
        basis = np.eye(4)
        for p in affected:
            which = incidence[p]
            if len(which) == 1:
                i = which[0]
                for a in range(4):
                    state[private[i]] = basis[a]
                    h[i, a] += trace_face(p, state)
                state[private[i]] = e0
            else:
                i, j = which
                matrix = np.zeros((4, 4))
                for a in range(4):
                    for b in range(4):
                        state[private[i]] = basis[a]
                        state[private[j]] = basis[b]
                        matrix[a, b] = trace_face(p, state)
                rr[(i, j)] = matrix
                state[private[i]] = state[private[j]] = e0
        return h, rr[(0, 1)], rr[(1, 2)]

    h, rl, rr = extract(links)
    left = rl.T @ h[0]
    right = rr @ h[2]
    assert np.array_equal(left, 5*e0)
    assert np.array_equal(right, -5*e0)
    assert np.array_equal(h[1], 4*e0)
    affected_by_retained = [p for p in allfaces if set(face_edges(p)) & set(retained)]
    max_action_error = max_orth_error = 0.
    for _ in range(24):
        boundary = {e: unit(rng) for e in retained}
        hh, lmat, rmat = extract(boundary)
        max_orth_error = max(max_orth_error,
                            np.linalg.norm(lmat.T@lmat-np.eye(4)),
                            np.linalg.norm(rmat.T@rmat-np.eye(4)))
        for _ in range(4):
            spins = [unit(rng) for __ in range(3)]
            state = dict(boundary)
            state.update(dict(zip(private, spins)))
            actual = sum(trace_face(p, state) for p in affected)
            reduced = sum(np.dot(hh[i], spins[i]) for i in range(3))
            reduced += spins[0]@lmat@spins[1]+spins[1]@rmat@spins[2]
            max_action_error = max(max_action_error, abs(actual-reduced))
    assert max_action_error < 2e-13 and max_orth_error < 2e-13
    return {
        "periods": [4, 4, 4, 4],
        "private_edges_leaf_center_leaf": private,
        "affected_faces": len(affected),
        "single_private_faces": [sum(v == [i] for v in incidence.values()) for i in range(3)],
        "two_private_faces": 2,
        "three_or_four_private_faces": 0,
        "retained_read_links_M": len(retained),
        "faces_touching_retained_read_links_P": len(affected_by_retained),
        "retained_incidence_rank": rank,
        "center_witness_negative_retained_links": [e for i, e in enumerate(retained) if (solution >> i) & 1],
        "transported_leaf_fields_over_beta": [left.tolist(), right.tolist()],
        "center_field_over_beta": h[1].tolist(),
        "random_boundary_algebra_cases": 24,
        "random_private_spin_action_checks": 96,
        "max_action_reduction_error": max_action_error,
        "max_pair_matrix_orthogonality_error": max_orth_error,
    }


def min_rotation(x, y):
    cosine = float(np.clip(np.dot(x, y), -1., 1.))
    if cosine > 1-1e-13:
        return np.eye(4)
    if cosine < -1+1e-13:
        k = int(np.argmin(np.abs(x)))
        v = np.eye(4)[k] - x[k]*x
        v /= np.linalg.norm(v)
        return np.eye(4)-2*np.outer(x, x)-2*np.outer(v, v)
    sine = np.sqrt(1-cosine*cosine)
    v = (y-cosine*x)/sine
    return (np.eye(4)+(cosine-1)*(np.outer(x, x)+np.outer(v, v))
            +sine*(np.outer(v, x)-np.outer(x, v)))


def frame(a, b, c):
    ta, tc = a@b, c@b
    alpha, gamma = a-ta*b, c-tc*b
    na, nc = np.linalg.norm(alpha), np.linalg.norm(gamma)
    q = np.eye(4)-2*np.outer(b, b)
    if na > 1e-12 and nc > 1e-12:
        diff = alpha/na-gamma/nc
        if np.linalg.norm(diff) > 1e-12:
            n = diff/np.linalg.norm(diff)
            q -= 2*np.outer(n, n)
    rotation = min_rotation(q@c, a)
    lmat = rotation@q
    delta = np.sqrt((ta+tc)**2+(na-nc)**2)
    return q, lmat, rotation, delta


def reflection_checks(rng):
    max_map = max_delta = max_cycle = 0.
    maximum_excess = -1e99
    cases = []
    for _ in range(256):
        cases.append((unit(rng), unit(rng), unit(rng)))
    e = np.eye(4)
    cases += [(e[0], e[0], e[1]), (e[1], e[0], e[0]),
              (e[0], e[0], -e[0]), (e[0], e[0], e[0]),
              (e[1], e[0], e[1]), (e[1], e[0], -e[1])]
    for a, b, c in cases:
        q, lmat, rotation, delta = frame(a, b, c)
        max_map = max(max_map, np.linalg.norm(q@q-np.eye(4)),
                      np.linalg.norm(q@b+b), np.linalg.norm(lmat@c-a),
                      np.linalg.norm(lmat.T@lmat-np.eye(4)))
        max_delta = max(max_delta, abs(np.linalg.norm(lmat-q, 2)-delta))
        rl, rc, rr = rng.uniform(0, 30, size=3)
        jl, jr = rng.uniform(0, 5, size=2)
        bound = 2*abs(rl-rr)+2*np.sqrt((jl-jr)**2+jl*jr*delta**2)
        h, _ = np.linalg.qr(rng.normal(size=(4, 4)))
        for _ in range(8):
            u, v, w = [unit(rng) for __ in range(3)]
            up, vp, wp = lmat@w, -q@v, lmat.T@u
            plus_after = rl*a@up+rc*b@vp+rr*c@wp+jl*up@vp+jr*vp@wp
            minus = rl*a@u+rc*b@v+rr*c@w-jl*u@v-jr*v@w
            maximum_excess = max(maximum_excess, abs(plus_after-minus)-bound)
            closing = up@h@wp
            transformed = u@lmat@h.T@lmat@w
            max_cycle = max(max_cycle, abs(closing-transformed))
    assert max_map < 1e-11 and max_delta < 1e-11
    assert maximum_excess <= 1e-10 and max_cycle < 1e-12
    return {
        "frame_cases": len(cases),
        "pointwise_action_comparisons": len(cases)*8,
        "maximum_map_identity_error": max_map,
        "maximum_optimal_delta_error": max_delta,
        "maximum_pointwise_bound_excess": maximum_excess,
        "maximum_closing_transpose_identity_error": max_cycle,
        "arithmetic": "floating diagnostics, not interval certificates",
    }


def exact_holonomy_control():
    # a=(3/5,4/5), c=-a, b=e0; H is rotation cos=3/5,sin=4/5.
    t, perpendicular, sine = Fraction(3, 5), Fraction(4, 5), Fraction(4, 5)
    g = 2*perpendicular*sine
    eta = 2*sine
    assert g == Fraction(32, 25) and eta == Fraction(8, 5)
    return {
        "leaf_axes": [["3/5", "4/5", "0", "0"], ["-3/5", "-4/5", "0", "0"]],
        "center_axis": [1, 0, 0, 0],
        "holonomy_rotation_cosine": "3/5",
        "holonomy_rotation_sine": "4/5",
        "exact_frame_closing_residual_norm": str(eta),
        "g_b_dot_Hc_plus_Ht_a": str(g),
        "mixed_J_K_log_ratio_derivative": "(64/25) m(s) m(r)^2/r > 0 for r,s>0",
        "scope": "pair-cycle analytic control; any actual Wilson higher-private faces must be retained separately",
    }


def main():
    rng = np.random.default_rng(281407)
    result = {
        "status": "all exact and floating diagnostic assertions passed",
        "actual_Wilson_path_geometry": geometry_and_wilson(rng),
        "field_preserving_exchange": reflection_checks(rng),
        "one_cycle_exact_holonomy_control": exact_holonomy_control(),
        "warnings": [
            "No boundary directions sampled from the actual Wilson skeleton law.",
            "The paired sign flip is not automatically the magnetic tube sector exchange.",
            "The positive good-ball probability has an explicit beta-dependent finite-energy cost.",
        ],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
