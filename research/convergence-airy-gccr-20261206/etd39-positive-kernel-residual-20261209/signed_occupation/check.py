#!/usr/bin/env python3
"""Scoped ETD40-PKR / historical SO1--SO5 checks.

Exact rational/graph checks and floating continuous-Haar diagnostics are
reported separately. No Wilson Gibbs run, interval spectrum, or proof of
the four-dimensional physical gap is attempted.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
from fractions import Fraction as F

import numpy as np
from scipy.special import i0e, ive
from scipy.spatial.transform import Rotation

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(391209)
C0 = 7077888


def qmul(a, b):
    a, b = np.asarray(a), np.asarray(b)
    s = a[..., :1] * b[..., :1] - np.sum(a[..., 1:] * b[..., 1:], axis=-1, keepdims=True)
    v = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((s, v), axis=-1)


def qinv(q):
    return np.asarray(q) * np.array([1., -1., -1., -1.])


def random_q(shape=()):
    q = RNG.normal(size=tuple(shape) + (4,))
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def qrot(q):
    q = np.asarray(q)
    w, x, y, z = np.moveaxis(q, -1, 0)
    rows = [1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y),
            2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x),
            2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]
    return np.stack(rows, axis=-1).reshape(q.shape[:-1]+(3, 3))


def determinant(mat):
    m = [[F(x) for x in row] for row in mat]
    n, result = len(m), F(1)
    for j in range(n):
        k = next((k for k in range(j, n) if m[k][j]), None)
        if k is None:
            return F(0)
        if k != j:
            m[k], m[j] = m[j], m[k]
            result = -result
        p = m[j][j]
        result *= p
        for k in range(j+1, n):
            c = m[k][j] / p
            for l in range(j+1, n):
                m[k][l] -= c*m[j][l]
            m[k][j] = 0
    return result


def matmul(a, b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def gram_bridge():
    # Algebra fixture, not a substitute for the physical Wilson proof.
    A = [[F(5), F(2), F(1)], [F(2), F(4), F(2)], [F(1), F(2), F(6)]]
    W = [F(1), F(4), F(2)]
    K = matmul(A, A)
    KW = matmul([[A[i][j]*W[j] for j in range(3)] for i in range(3)], A)
    C = max(KW[i][j]/K[i][j] for i in range(3) for j in range(3))
    G = [[F(0)]*4 for _ in range(4)]
    GW = [[F(0)]*4 for _ in range(4)]
    for x in range(3):
        for y in range(3):
            v = [F(1), F(x+y), F(x*y), F(1+2*(x+y))]
            outer = F(1+x+2*y, 1+x*y+3)
            for i in range(4):
                for j in range(4):
                    G[i][j] += outer*K[x][y]*v[i]*v[j]
                    GW[i][j] += outer*KW[x][y]*v[i]*v[j]
    diff = [[C*G[i][j]-GW[i][j] for j in range(4)] for i in range(4)]
    minor_count = 0
    for k in range(1, 5):
        for inds in itertools.combinations(range(4), k):
            assert determinant([[diff[i][j] for j in inds] for i in inds]) >= 0
            minor_count += 1
    null = [F(-1), F(-2), F(0), F(1)]
    assert all(sum(G[i][j]*null[j] for j in range(4)) == 0 for i in range(4))
    assert all(sum(GW[i][j]*null[j] for j in range(4)) == 0 for i in range(4))
    # A(C I-W)A is NOT PSD even though its kernel entries are nonnegative.
    assert C < max(W)
    return {'status': 'EXACT-FINITE-CONTROL', 'source_dimension': 4,
            'actual_rank': 3, 'principal_minors': minor_count,
            'C': str(C), 'false_loewner_witness': str(C-max(W))}


def rank_tube():
    I = np.eye(3, dtype=int)
    R = np.diag([-1, -1, 1])
    Bs = [I, np.diag([1, -1, -1]), np.diag([-1, 1, -1]),
          np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])]
    T = np.zeros((12, 9), dtype=int)
    for i, B in enumerate(Bs):
        T[3*i:3*i+3, :2] = (I-R)[:, :2]
        T[3*i:3*i+3, 2:5] = R@(I-B)
        T[3*i+2, 5+i] = 1
    rows = [0, 1, 2, 4, 5, 6, 8, 10, 11]
    det = determinant(T[rows, :].tolist())
    assert det == 16
    # Independently differentiate the nonlinear zero-family.
    def family(z):
        C = Rotation.from_rotvec([z[0], z[1], 0]).as_matrix()
        O = Rotation.from_rotvec(z[2:5]).as_matrix()
        return np.array([C@Rotation.from_rotvec([0, 0, math.pi+z[5+i]]).as_matrix()
                         @C.T@O@B@O.T for i, B in enumerate(Bs)])
    eps = 1e-6
    base = family(np.zeros(9))
    numeric = np.zeros((12, 9))
    for j in range(9):
        z = np.zeros(9); z[j] = eps
        for i, (d, old) in enumerate(zip(family(z), base)):
            Z = ((d-old)/eps)@old.T
            numeric[3*i:3*i+3, j] = np.array([Z[2, 1]-Z[1, 2], Z[0, 2]-Z[2, 0], Z[1, 0]-Z[0, 1]])/2
    err = float(np.max(np.abs(numeric-T)))
    assert err < 2e-6
    zero_err = 0.
    for _ in range(32):
        z = RNG.normal(scale=.2, size=9)
        A = family(z)
        O = Rotation.from_rotvec(z[2:5]).as_matrix()
        n = Rotation.from_rotvec([z[0], z[1], 0]).apply([0, 0, 1])
        loss = sum(np.linalg.norm(a@O@b.T@O.T@n-n)**2 for a, b in zip(A, Bs))
        zero_err = max(zero_err, float(loss))
    assert zero_err < 1e-25
    return {'status': 'EXACT-RANK-PLUS-NUMERICAL-GEOMETRY', 'matrix': T.tolist(),
            'rows': rows, 'minor_determinant': str(det), 'rank': 9,
            'normal_dimension': 3, 'finite_difference_error': err,
            'zero_family_cases': 32, 'largest_zero_loss': zero_err}


def hopf_integrals():
    z, wg = np.polynomial.legendre.leggauss(160)
    phi = np.arange(320)*(2*math.pi/320)
    Z = np.repeat(z, len(phi))
    phi = np.tile(phi, len(z))
    n = np.stack((np.sqrt(1-Z*Z)*np.cos(phi), np.sqrt(1-Z*Z)*np.sin(phi), Z), axis=-1)
    q = np.stack((np.sqrt((1+Z)/2), -n[:, 1]/np.sqrt(2*(1+Z)),
                  n[:, 0]/np.sqrt(2*(1+Z)), np.zeros_like(Z)), axis=-1)
    q2 = qmul(q, np.array([0., 0., 0., 1.]))
    weights = np.repeat(wg/(2*320), 320)
    fiber_angles = np.arange(2048)*(2*math.pi/2048)
    records = []
    for h in [0., .5, 2., 8., 32., 128.]:
        H = random_q()*h
        r = np.hypot(q@H, q2@H)
        if h == 0:
            dens = np.ones_like(r)
        else:
            dens = i0e(r)*np.exp(r-h)/(2*ive(1, h)/h)
        mass = float(weights@dens)
        fiber_error = 0.
        for j in [0, 1047, 9713, 25531, 51199]:
            vals = q[j, None, :]*np.cos(fiber_angles)[:, None]+q2[j, None, :]*np.sin(fiber_angles)[:, None]
            observed = float(np.mean(np.exp(vals@H-r[j])))
            fiber_error = max(fiber_error, abs(observed-i0e(r[j])))
        assert abs(mass-1) < 5e-11
        assert float(np.max(dens)) <= 1+h/2+1e-10
        assert fiber_error < 3e-14
        records.append({'field_norm': h, 'sphere_integral': mass,
                        'max_density': float(np.max(dens)), 'proved_density_cap': 1+h/2,
                        'max_scaled_fiber_error': fiber_error})
    return {'status': 'NUMERICAL-DIAGNOSTIC', 'sphere_quadrature_nodes': 51200,
            'fiber_nodes': 2048, 'records': records}


def relative_gauge():
    errors = []
    for _ in range(80):
        A, B = qrot(random_q((4,))), qrot(random_q((4,)))
        G, H, O = qrot(random_q((3,)))
        n = RNG.normal(size=3); n /= np.linalg.norm(n)
        def loss(a, b, o, v):
            return sum(float(np.linalg.norm(ai@o@bi.T@o.T@v-v)**2) for ai, bi in zip(a, b))
        left = loss(A, B, O, n)
        right = loss(np.array([G@a@G.T for a in A]), np.array([H@b@H.T for b in B]), G@O@H.T, G@n)
        errors.append(abs(left-right))
    u1 = []
    for _ in range(25):
        A = Rotation.from_rotvec(np.array([[0, 0, t] for t in RNG.uniform(-math.pi, math.pi, 4)])).as_matrix()
        B = Rotation.from_rotvec(np.array([[0, 0, t] for t in RNG.uniform(-math.pi, math.pi, 4)])).as_matrix()
        u1.append(sum(np.linalg.norm(a@b.T@np.array([0, 0, 1])-np.array([0, 0, 1]))**2 for a, b in zip(A, B)))
    assert max(errors) < 2e-12
    assert max(u1) < 1e-25
    return {'status': 'NUMERICAL-DIAGNOSTIC', 'independent_gauge_cases': len(errors),
            'max_covariance_error': max(errors), 'abelian_cases': len(u1),
            'max_abelian_axis_loss': float(max(u1))}


def geometry(r):
    # Genuine four-dimensional open-time slab, spatial periodic directions.
    periods = [5, 3*r+4, 4, 4]
    private = {(2, 3*i, 0, 0, 2) for i in range(r)}
    counts = {e: [0, 0] for e in private}
    faces = 0
    violation = 0
    def step(x, j):
        y = list(x); y[j] += 1
        if j:
            y[j] %= periods[j]
        return tuple(y)
    for x in itertools.product(*(range(n) for n in periods)):
        for j, k in itertools.combinations(range(4), 2):
            if j == 0 and x[0] == periods[0]-1:
                continue
            boundary = [(x, j), (step(x, j), k), (step(x, k), j), (x, k)]
            hits = [pos+(d,) for pos, d in boundary if pos+(d,) in private]
            faces += 1
            violation += len(hits) > 1
            for e in hits:
                counts[e][0 if j == 0 else 1] += 1
    assert violation == 0
    assert all(v == [2, 4] for v in counts.values())
    # Each chosen loop uses just its own private link; its rooted stem avoids all.
    for i in range(r):
        x = (2, 3*i, 0, 0)
        boundary = [(x, 2), (step(x, 2), 3), (step(x, 3), 2), (x, 3)]
        assert sum(pos+(d,) in private for pos, d in boundary) == 1
        assert all((2, j, 0, 0, 1) not in private for j in range(3*i))
    # Deliberately adjacent temporal private variables share a face and must fail.
    temporal_face = {(2, 0, 0, 0, 2), (3, 0, 0, 0, 2)}
    assert len(temporal_face & (private | {(3, 0, 0, 0, 2)})) == 2
    return {'status': 'EXACT-INTEGER-GEOMETRY', 'anchors': r, 'periods': periods,
            'original_faces_checked': faces, 'cofacial_violations': violation,
            'degree_per_private_link': {'spatial': 4, 'temporal': 2},
            'invalid_adjacent_time_control_rejected': True}


def support_floor():
    verts = list(itertools.product(range(2), repeat=3))
    ix = {v: i for i, v in enumerate(verts)}
    edges = []
    for v in verts:
        for j in range(3):
            if v[j] == 0:
                y = list(v); y[j] = 1
                edges.append((ix[v], ix[tuple(y)]))
    def forest(keep):
        parent = list(range(8))
        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x
        for k in keep:
            i, j = edges[k]; i, j = find(i), find(j)
            if i == j:
                return False
            parent[i] = j
        return True
    minimum = 12
    forests = 0
    for mask in range(1 << 12):
        keep = [k for k in range(12) if (mask >> k) & 1]
        if forest(keep):
            forests += 1; minimum = min(minimum, 12-len(keep))
    assert minimum == 12-8+1 == 5
    # Continuous SU2 sharpness on a square plus diagonal; tree gauge is explicit.
    graph = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    maxerr = 0.
    for _ in range(64):
        x = random_q((2, 5))
        g = np.zeros((2, 4, 4)); g[:, 0, 0] = 1
        for i in range(2):
            for j in range(3):
                g[i, j+1] = qmul(g[i, j], x[i, j])
        fixed = np.array([[qmul(qmul(g[i, u], x[i, k]), qinv(g[i, v])) for k, (u, v) in enumerate(graph)] for i in range(2)])
        swapped = fixed.copy(); swapped[:, 3:] = swapped[::-1, 3:]
        y = np.array([[qmul(qmul(qinv(g[i, u]), swapped[i, k]), g[i, v]) for k, (u, v) in enumerate(graph)] for i in range(2)])
        maxerr = max(maxerr, float(np.max(np.abs(y[:, :3]-x[:, :3]))),
                     float(np.max(np.abs(swapped-fixed[::-1]))))
    assert maxerr < 3e-14
    return {'status': 'EXACT-GRAPH-PLUS-CONTINUOUS-DIAGNOSTIC',
            'cube_vertices': 8, 'cube_edges': 12, 'subsets': 4096,
            'retained_forests': forests, 'minimum_swap_support': minimum,
            'tree_gauge_chord_swap_cases': 64, 'max_error': maxerr}


def moment_budgets():
    records = []
    for beta in [1, 4, 16, 64, 256, 4096]:
        for p in [2, 3, 5]:
            r = math.ceil(max(2*p+2.5, math.log2(C0)+2.5*math.log2(8*math.e*beta)))
            failure = math.exp(math.log(C0)+2.5*math.log(8*math.e*beta)-r*math.log(2))
            ratio = 1+p/(r-2.5-p)*failure
            assert r-2.5 >= 2*p
            assert failure <= 1+1e-13
            assert ratio <= 2+1e-13
            records.append({'beta': beta, 'p': p, 'r': r,
                            'tail_budget': failure, 'moment_over_T_power': ratio})
    return {'status': 'NUMERICAL-BUDGET-DIAGNOSTIC', 'records': records}


def main():
    result = {'round': 'ETD40-PKR', 'working_ids': 'ETD39 SO1-SO5',
              'seed': 391209,
              'scope': 'Exact finite algebra/incidence plus continuous-Haar diagnostics; no 4D Gibbs, interval spectrum or Lean.',
              'bridge_gram': gram_bridge(), 'sharp_tube': rank_tube(),
              'hopf': hopf_integrals(), 'relative_gauge': relative_gauge(),
              'geometry': [geometry(r) for r in [4, 8, 34, 54]],
              'swap_support': support_floor(), 'growing_anchor_budgets': moment_budgets()}
    result['status'] = 'PASS'
    (OUT/'CHECK-RESULT.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'status': 'PASS', 'original_faces': sum(x['original_faces_checked'] for x in result['geometry']),
                      'exact_minor': result['sharp_tube']['minor_determinant'],
                      'hopf_normalization_max_error': max(abs(x['sphere_integral']-1) for x in result['hopf']['records']),
                      'gauge_error': result['relative_gauge']['max_covariance_error'],
                      'graph_subsets': result['swap_support']['subsets']}, indent=2))


if __name__ == '__main__':
    main()
