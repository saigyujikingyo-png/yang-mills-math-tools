#!/usr/bin/env python3
"""ETD30 finite geometry/algebra checks; not an interacting Gibbs sampler.

Exact integer incidence and F2 operations are distinguished from floating
quaternion action checks and one-dimensional continuous-group quadrature.
All random numbers have a fixed, printed seed.
"""
from collections import Counter
from itertools import combinations, product
import json
import math
import platform
import sys

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import ive

SEED = 2026120830
rng = np.random.default_rng(SEED)
I = np.array([1.0, 0.0, 0.0, 0.0])
QI = np.array([0.0, 1.0, 0.0, 0.0])
QJ = np.array([0.0, 0.0, 1.0, 0.0])


def mul(a, b):
    return np.r_[a[0] * b[0] - np.dot(a[1:], b[1:]),
                 a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def inv(a):
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def comm(a, b):
    return mul(mul(mul(a, b), inv(a)), inv(b))


def randq():
    q = rng.normal(size=4)
    return q / np.linalg.norm(q)


def shift(x, direction, dims):
    y = list(x)
    y[direction] = (y[direction] + 1) % dims[direction]
    return tuple(y)


def sites(dims):
    return list(product(*(range(n) for n in dims)))


def faces(dims):
    return [(x, a, b) for x in sites(dims) for a, b in combinations(range(4), 2)]


def face_edges(face, dims):
    x, a, b = face
    return [((x, a), 1), ((shift(x, a, dims), b), 1),
            ((shift(x, b, dims), a), -1), ((x, b), -1)]


def plaquette(face, U, dims):
    out = I.copy()
    for edge, sign in face_edges(face, dims):
        q = U.get(edge, I)
        out = mul(out, q if sign == 1 else inv(q))
    return out


def mark(face, pair, dims):
    x, a, b = face
    return int((a, b) == tuple(sorted(pair)) and
               x[a] == dims[a] - 1 and x[b] == dims[b] - 1)


def torus_faces(dims, pair, base=(0, 0, 0, 0)):
    a, b = sorted(pair)
    out = []
    for u in range(dims[a]):
        for v in range(dims[b]):
            x = list(base)
            x[a], x[b] = u, v
            out.append((tuple(x), a, b))
    return out


def plane_region(dims, y):
    return {(x, d) for x in sites(dims) if x[:2] == y for d in (2, 3)}


def directional_loop(U, dims, d, base=(0, 0, 0, 0)):
    x, out = base, I.copy()
    for _ in range(dims[d]):
        out = mul(out, U.get((x, d), I))
        x = shift(x, d, dims)
    assert x == base
    return out


result = {
    "scope": "Finite original-plaquette identities, F2 admission tests, and continuous reference quadrature only",
    "seed": SEED,
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
}

# 1. Closed target cochain and actual two-plane target charge.
dims = (4, 4, 4, 4)
ff = faces(dims)
cube_tests = 0
for pair in ((2, 3), (0, 2)):
    for x in sites(dims):
        for axes in combinations(range(4), 3):
            parity = 0
            for normal in axes:
                a, b = [d for d in axes if d != normal]
                parity ^= mark((x, a, b), pair, dims)
                parity ^= mark((shift(x, normal, dims), a, b), pair, dims)
            assert parity == 0
            cube_tests += 1
plane_charges = []
for y in product(range(dims[0]), range(dims[1])):
    ts = torus_faces(dims, (2, 3), (*y, 0, 0))
    assert sum(mark(f, (2, 3), dims) for f in ts) % 2 == 1
    plane_charges.append(1)
assert (plane_charges[0] + plane_charges[-1]) % 2 == 0
mixed_surface = torus_faces(dims, (0, 2)) + torus_faces(dims, (2, 3))
assert sum(mark(f, (2, 3), dims) for f in mixed_surface) % 2 == 1
assert sum(mark(f, (0, 2), dims) for f in mixed_surface) % 2 == 1

mixed_region = {(x, d) for x in sites(dims) for d in (0, 2)
                if x[1] == x[3] == 0}
mixed_region |= {(x, d) for x in sites(dims) for d in (2, 3)
                 if x[0] == x[1] == 0}
mixed_inc = Counter()
mixed03 = 0
for f in ff:
    n = sum(e in mixed_region for e, _ in face_edges(f, dims))
    if n:
        mixed_inc[n] += 1
    if f[1:] == (0, 3) and n == 2:
        mixed03 += 1
assert mixed03 > 0
distant = torus_faces(dims, (2, 3), (0, 2, 0, 0))
assert all(not any(e in mixed_region for e, _ in face_edges(f, dims)) for f in distant)
result["cochain_geometry"] = {
    "exact_cube_closure_tests": cube_tests,
    "target_torus_tests": len(plane_charges),
    "parallel_pair_target_charge": 0,
    "mixed_20_plus_23_target_charge": 1,
    "mixed_20_plus_23_other_02_charge": 1,
    "mixed_region_private_links": len(mixed_region),
    "mixed_region_incident_faces_by_private_edge_count": dict(sorted(mixed_inc.items())),
    "mixed_03_faces_with_two_private_edges": mixed03,
    "untouched_target_torus_faces": len(distant),
}

# 2. Every original face in four corrected-flat mixed-plane word controls.
flat_faces = 0
flat_error = 0.0
for k, m in product(range(2), repeat=2):
    wrap = {0: QJ if k else I, 1: I, 2: QI, 3: QJ if m else I}
    U = {(x, d): wrap[d] for x in sites(dims) for d in range(4)
         if x[d] == dims[d] - 1}
    for f in ff:
        sign = (-1) ** (k * mark(f, (0, 2), dims) + m * mark(f, (2, 3), dims))
        err = np.linalg.norm(sign * plaquette(f, U, dims) - I)
        assert err < 1e-14
        flat_error = max(flat_error, float(err))
        flat_faces += 1
    P, Q, R = [directional_loop(U, dims, d) for d in (2, 0, 3)]
    assert np.linalg.norm(comm(P, Q) - (-1) ** k * I) < 1e-14
    assert np.linalg.norm(comm(P, R) - (-1) ** m * I) < 1e-14
    assert np.linalg.norm((-1) ** k * mul(comm(P, Q), comm(P, R)) - (-1) ** m * I) < 1e-14
result["mixed_plane_flat_controls"] = {
    "label_pairs": 4, "original_faces_checked": flat_faces, "max_quaternion_error": flat_error,
}

# 3. Full original action versus one-/two-plane conditional formulas.
action_error = 0.0
action_trials = 0
action_faces = 0
plane_reports = []
for private_planes in ([(0, 0)], [(0, 0), (2, 0)]):
    rr = [plane_region(dims, y) for y in private_planes]
    region = set().union(*rr)
    private_plane_faces = {f for f in ff if f[1:] == (2, 3) and f[0][:2] in private_planes}
    count = Counter()
    per_edge = Counter()
    side_faces = []
    for f in ff:
        fe = [e for e, _ in face_edges(f, dims)]
        n = sum(e in region for e in fe)
        if n:
            count[n] += 1
        for e in fe:
            if e in region:
                per_edge[e] += 1
        # This directly checks conditional separation of distinct planes.
        touched_planes = [j for j, r in enumerate(rr) if any(e in r for e in fe)]
        assert len(touched_planes) <= 1
        if n == 1:
            side_faces.append(f)
    A = dims[2] * dims[3]
    M = dims[0] * dims[1]
    r = len(rr)
    assert count == Counter({4: r * A, 1: 8 * r * A})
    assert set(per_edge.values()) == {6}
    outside_marked = [f for f in ff if mark(f, (2, 3), dims) and f not in private_plane_faces]
    assert len(outside_marked) == M - r
    outside_common = len(ff) - 9 * r * A - (M - r)
    for _ in range(8):
        U = {e: randq() for e in sorted(region)}
        for m in range(2):
            exact = sum((-1) ** (m * mark(f, (2, 3), dims)) * plaquette(f, U, dims)[0] for f in ff)
            prediction = outside_common + (-1) ** m * (M - r)
            prediction += sum((-1) ** (m * mark(f, (2, 3), dims)) * plaquette(f, U, dims)[0]
                              for f in private_plane_faces)
            prediction += 4 * sum(q[0] for q in U.values())
            err = abs(exact - prediction)
            assert err < 1e-10
            action_error = max(action_error, float(err))
            action_trials += 1
            action_faces += len(ff)
    plane_reports.append({"planes": r, "private_links": len(region),
                          "one_private_edge_faces": count[1], "four_private_edge_faces": count[4],
                          "outside_target_faces": M - r})
result["actual_plane_conditional_action"] = {
    "geometry": plane_reports, "random_action_identities": action_trials,
    "original_faces_evaluated": action_faces, "max_absolute_error": action_error,
}

# 4. Actual isolated-link law, and deterministic shared-word concentration bound.
dims3 = (6, 4, 4, 4)
ff3 = faces(dims3)
region3 = {((j, 0, 0, 0), 0) for j in (0, 2, 4)}
inc3 = Counter()
for f in ff3:
    touched = [e for e, _ in face_edges(f, dims3) if e in region3]
    assert len(touched) <= 1
    inc3.update(touched)
assert inc3 == Counter({e: 6 for e in region3})
isolated_error = 0.0
for _ in range(4):
    U = {e: randq() for e in sorted(region3)}
    exact = sum(plaquette(f, U, dims3)[0] for f in ff3)
    prediction = len(ff3) - 18 + 6 * sum(q[0] for q in U.values())
    isolated_error = max(isolated_error, abs(exact - prediction))
assert isolated_error < 1e-10
inequality_min_slack = float("inf")
for _ in range(2000):
    p, q, r = randq(), randq(), randq()
    W = mul(comm(p, q), comm(p, r))
    rhs = 4 * np.dot(p[1:], p[1:]) * (np.dot(q[1:], q[1:]) + np.dot(r[1:], r[1:]))
    slack = rhs - (1 - W[0])
    assert slack >= -5e-14
    inequality_min_slack = min(inequality_min_slack, float(slack))
moment_reports = []
for beta in (0.5, 1.0, 4.0, 16.0, 64.0):
    h = 6 * beta
    num = quad(lambda th: math.sin(th) ** 4 * math.exp(h * (math.cos(th) - 1)),
               0, math.pi, epsabs=1e-13, epsrel=1e-12)[0]
    den = quad(lambda th: math.sin(th) ** 2 * math.exp(h * (math.cos(th) - 1)),
               0, math.pi, epsabs=1e-13, epsrel=1e-12)[0]
    A_h = ive(2, h) / ive(1, h)
    prediction = 3 * A_h / h
    assert abs(num / den - prediction) < 2e-11
    moment_reports.append({"beta": beta, "imaginary_norm_squared": num / den,
                           "moment_identity_error": abs(num / den - prediction),
                           "one_minus_re_word_upper_bound": 8 * prediction ** 2,
                           "coarser_upper_bound": 2 / beta ** 2})
result["actual_isolated_link_fiber"] = {
    "private_links": 3, "distinct_incident_faces": 18, "conditional_concentration_h": "6 beta",
    "action_identities": 4, "original_faces_evaluated": 4 * len(ff3),
    "max_action_error": isolated_error, "deterministic_word_inequalities": 2000,
    "minimum_random_inequality_slack": inequality_min_slack, "continuous_moments": moment_reports,
}

# 5. Continuous SU(2) auxiliary compensation, at corrected terminal I.
p2I = quad(lambda th: (math.pi - th) ** 2 / (2 * math.pi), 0, math.pi)[0]
p2minusI = quad(lambda th: th * (math.pi - th) / (2 * math.pi), 0, math.pi)[0]
assert abs(p2I - math.pi ** 2 / 6) < 1e-13
assert abs(p2minusI - math.pi ** 2 / 12) < 1e-13
compensation = []
for t in (0.0, 1.0, 4.0, 16.0, 64.0, 256.0, 1024.0):
    weight = lambda th: math.exp(t * (math.cos(th) - 1))
    num = quad(lambda th: (math.pi - th) ** 2 * weight(th), 0, math.pi,
               epsabs=1e-12, epsrel=1e-12)[0]
    den = quad(lambda th: th * (math.pi - th) * weight(th), 0, math.pi,
               epsabs=1e-12, epsrel=1e-12)[0]
    ratio = num / (2 * den)
    if t:
        odds = (1 - ive(0, t)) / (ive(0, t) - math.exp(-2 * t))
        necessary_delta = max(0.0, math.log(odds) - math.log(2))
        asymptotic_ratio = math.pi ** 1.5 / (2 * math.sqrt(2)) * math.sqrt(t)
    else:
        assert abs(ratio - 1) < 1e-13
        odds, necessary_delta, asymptotic_ratio = 1.0, 0.0, None
    compensation.append({"t": t, "compensator_ratio_at_corrected_identity": ratio,
                         "original_class_odds": odds, "necessary_uniform_delta_lower_bound": necessary_delta,
                         "asymptotic_ratio": asymptotic_ratio})
assert compensation[-1]["compensator_ratio_at_corrected_identity"] > 50
assert abs(compensation[-1]["compensator_ratio_at_corrected_identity"] /
           compensation[-1]["asymptotic_ratio"] - 1) < 0.03
result["continuous_auxiliary_compensation"] = {
    "p2_identity": p2I, "p2_minus_identity": p2minusI, "parameters": compensation,
    "scope": "Continuous reference integration, not full Wilson class probabilities",
}

print(json.dumps(result, indent=2, sort_keys=True))
print("PASS: all stated exact-geometry identities and numerical control tolerances passed.")
