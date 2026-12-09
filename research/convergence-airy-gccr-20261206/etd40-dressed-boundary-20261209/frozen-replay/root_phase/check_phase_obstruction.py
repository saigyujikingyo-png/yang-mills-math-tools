#!/usr/bin/env python3
"""ETD40 R1: exact center incidence and continuous SU(2) diagnostics.

No Wilson Gibbs sampling, interval spectrum or four-dimensional gap claim.
The square matrices integrate the continuous Haar characters analytically;
truncation and all numerical spectral operations are floating diagnostics.
"""
import json
import math
from itertools import combinations, product
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import ive, roots_chebyu


def add(x, axis, amount, size):
    y = list(x)
    y[axis] = (y[axis] + amount) % size
    return tuple(y)


def face(x, a, b, size):
    return [(x, a), (add(x, a, 1, size), b),
            (add(x, b, 1, size), a), (x, b)]


def left(edge, size):
    return edge[0][0] < size // 2


def center_sign(edge, vertex, size):
    start, axis = edge
    incident = vertex == start or vertex == add(start, axis, 1, size)
    return -1 if left(edge, size) and incident else 1


def qmul(a, b):
    return np.r_[a[0]*b[0] - a[1:]@b[1:],
                 a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]


def qinv(a):
    return a * np.array([1., -1., -1., -1.])


def holonomy(links, edges):
    a, b, c, d = (links[e] for e in edges)
    return qmul(qmul(qmul(a, b), qinv(c)), qinv(d))


def geometry_checks():
    face_count = 0
    unchanged_regional = 0
    private_witnesses = 0
    quaternion_count = 0
    largest_quaternion_error = 0.
    rng = np.random.default_rng(2026120940)
    records = []
    for size in (8, 10, 12):
        vertex = (size // 2, 0, 0)
        verts = list(product(range(size), repeat=3))
        selected = [(size // 2, y, z)
                    for y in range(0, size, 2) for z in range(0, size, 2)]
        witnesses = [face(add(v, 0, -1, size), 0, 1, size)
                     for v in selected]
        for i, p in enumerate(witnesses):
            signs = [math.prod(center_sign(e, v, size) for e in p)
                     for v in selected]
            assert signs == [-1 if i == j else 1 for j in range(len(selected))]
            private_witnesses += 1
        for x in verts:
            for a, b in combinations(range(3), 2):
                p = face(x, a, b, size)
                sign = math.prod(center_sign(e, vertex, size) for e in p)
                incident = [e for e in p if vertex in
                            (e[0], add(e[0], e[1], 1, size))]
                expected = -1 if sum(left(e, size) for e in incident) % 2 else 1
                assert sign == expected
                if all(left(e, size) for e in p) or all(not left(e, size) for e in p):
                    assert sign == 1
                    unchanged_regional += 1
                face_count += 1
        # Independent continuous quaternion checks on faces adjacent to the switch.
        for j in range(80):
            x = add(vertex, 0, -1, size) if j % 2 else vertex
            p = face(x, 0, 1 + j % 2, size)
            links = {}
            for e in p:
                u = rng.normal(size=4)
                links[e] = u / np.linalg.norm(u)
            transformed = {e: center_sign(e, vertex, size) * u for e, u in links.items()}
            sign = math.prod(center_sign(e, vertex, size) for e in p)
            err = np.max(np.abs(holonomy(transformed, p) - sign * holonomy(links, p)))
            assert err < 2e-14
            largest_quaternion_error = max(largest_quaternion_error, float(err))
            quaternion_count += 1
        records.append({'period': size, 'private_switches': len(selected)})
    return dict(exact_original_spatial_faces=face_count,
                exact_all_one_region_faces_unchanged=unchanged_regional,
                exact_private_witnesses=private_witnesses,
                continuous_quaternion_cases=quaternion_count,
                largest_quaternion_error=largest_quaternion_error,
                tori=records)


def square_gram(beta, cutoff):
    labels = np.arange(cutoff + 1)
    c = ive(labels + 1, beta) / ive(1, beta)
    k = np.arange(2*cutoff + 1)
    magnetic = 2*(k + 1)*ive(k + 1, beta)/beta
    B = np.empty((cutoff + 1, cutoff + 1))
    for n in labels:
        for m in labels:
            B[n, m] = magnetic[abs(n-m):n+m+1:2].sum()
    root_kinetic = c*c
    return (root_kinetic[:, None]*B)*root_kinetic[None, :], root_kinetic


def square_checks():
    rows = []
    window_checks = 0
    for beta in (2., 4., 8., 16., 32., 64., 128.):
        cutoff = math.ceil(12*math.sqrt(beta)+16)
        G, root_kinetic = square_gram(beta, cutoff)
        eigenvalues, vectors = eigh(G, check_finite=True)
        lam = float(eigenvalues[-1])
        assert eigenvalues[0] > -2e-14
        omega = vectors[:, -1]
        if omega[0] < 0:
            omega = -omega
        signs = (-1.)**np.arange(cutoff + 1)
        v = signs*omega
        assert np.array_equal(v*v, omega*omega)
        # Exact character multiplication by Re(g), projected to this cutoff.
        W = (np.diag(np.ones(cutoff)/2, 1) +
             np.diag(np.ones(cutoff)/2, -1))
        assert np.max(np.abs(signs[:, None]*W+W*signs[None, :])) == 0
        d_vac = float(1-omega@W@omega)
        d_shift = float(1-v@W@v)
        assert abs(d_vac+d_shift-2) < 2e-13
        for theta in (0.001, 0.01, 0.1, 0.5, 0.9):
            V = vectors[:, eigenvalues >= theta*lam]
            deficit = np.eye(V.shape[1])-V.T@W@V
            eps = float(eigh(deficit, eigvals_only=True)[-1])
            compressed_center = V.T@(signs[:, None]*V)
            center_norm = float(np.max(np.abs(eigh(compressed_center, eigvals_only=True))))
            assert center_norm**2 <= 2*eps+2e-12
            window_checks += 1
        # Nonnegative continuous-Haar quadrature avoids an alternating quadratic sum.
        x, weights = roots_chebyu(4*cutoff+96)
        theta = np.arccos(x)
        characters = np.sin(theta[:, None]*(np.arange(cutoff+1)[None, :]+1))/np.sin(theta[:, None])
        amplitude = characters@(root_kinetic*v)
        mu_quadrature = float((2/np.pi)*np.sum(weights*np.exp(beta*(x-1))*amplitude**2))
        r1 = mu_quadrature/lam
        r1_matrix = float(v@G@v/lam)
        assert abs(r1-r1_matrix) < 1e-12
        assert r1 >= 0
        spectral_weights = (vectors.T@v)**2
        normalized_values = np.maximum(eigenvalues/lam, 0)
        r8 = float(spectral_weights@(normalized_values**8))
        # A floating value of the analytic norm remainder bound, not interval certification.
        next_c = float(ive(cutoff+2, beta)/ive(1, beta))
        omitted_norm_bound_float = 2*next_c**2
        rows.append(dict(beta=beta, cutoff=cutoff, perron=lam,
                         physical_second_ratio=float(eigenvalues[-2]/lam),
                         vacuum_deficit=d_vac, shifted_deficit=d_shift,
                         same_joint_charge_probability_error=0.,
                         same_two_regional_reductions='exact analytic identity, not sampled',
                         center_overlap_squared=float((omega@v)**2),
                         shifted_rayleigh_one_step=r1,
                         shifted_rayleigh_eight_steps=r8,
                         floating_omitted_operator_norm_bound=omitted_norm_bound_float,
                         warning='Very small phase values hit floating precision; no relative-error claim.'))
    return dict(continuous_su2_square_cases=len(rows), floating_window_checks=window_checks,
                rows=rows)


def polygon_phases(probabilities):
    p = np.asarray(probabilities, dtype=float)
    p = p/p.sum()
    assert p.max() <= 1/(4*np.pi)
    def central_angle_sum(radius):
        return 2*np.arcsin(p/(2*radius)).sum()-2*np.pi
    radius = brentq(central_angle_sum, 1/(2*np.pi), 1/np.pi,
                    xtol=5e-16, rtol=1e-15)
    angles = 2*np.arcsin(p/(2*radius))
    cumulative = np.r_[0., np.cumsum(angles[:-1])]
    phases = cumulative+angles/2+np.pi/2
    closure = np.abs(p@np.exp(1j*phases))
    step = np.max(np.abs(np.diff(np.exp(1j*phases))))
    assert closure < 8e-14
    assert step <= 7*p.max()+1e-13
    return phases, dict(radius=float(radius), closure_error=float(closure),
                       max_phase_step=float(step), largest_probability=float(p.max()))


def polygon_checks():
    rng = np.random.default_rng(2026120941)
    max_closure = 0.
    for i in range(60):
        p = rng.gamma(2., 1., size=128+2*i)
        if i % 3 == 0:
            p[::7] = 0
        p = p/p.sum()
        phase, record = polygon_phases(p)
        max_closure = max(max_closure, record['closure_error'])
    rows = []
    for beta in (512., 1024., 2048.):
        cutoff = math.ceil(12*math.sqrt(beta)+16)
        G, _ = square_gram(beta, cutoff)
        eigenvalues, vectors = eigh(G)
        lam = float(eigenvalues[-1])
        omega = vectors[:, -1]
        p = omega*omega
        phase, record = polygon_phases(p)
        v = omega*np.exp(1j*phase)
        W = np.diag(np.ones(cutoff)/2, 1)+np.diag(np.ones(cutoff)/2, -1)
        original_deficit = float(1-omega@W@omega)
        new_deficit = float((1-np.vdot(v, W@v)).real)
        overlap_error = abs(np.vdot(omega, v))
        assert overlap_error < 1e-13
        assert np.max(np.abs(np.abs(v)**2-p)) < 1e-15
        assert new_deficit <= 64*original_deficit+1e-12
        assert math.sqrt(new_deficit) <= math.sqrt(original_deficit)+record['max_phase_step']/math.sqrt(2)+1e-12
        assert p.max() <= math.sqrt(2*original_deficit)+1e-12
        rayleigh = float(np.vdot(v, G@v).real/lam)
        second = float(eigenvalues[-2]/lam)
        assert rayleigh <= second+1e-12
        assert rayleigh > 0
        record.update(beta=beta, cutoff=cutoff,
                      true_square_second_ratio=second,
                      original_deficit=original_deficit,
                      rotated_deficit=new_deficit,
                      rotated_beta_deficit=beta*new_deficit,
                      overlap_error=float(overlap_error),
                      rotated_rayleigh=rayleigh,
                      exact_deflation_ratio_lower_bound_float=1/rayleigh,
                      scope='continuous SU2 character matrix, floating finite cutoff')
        rows.append(record)
    return dict(generic_probability_polygons=60, generic_max_closure_error=max_closure,
                actual_square_phase_winding_cases=len(rows), rows=rows)


def main():
    out = dict(status='PASS', scope='exact finite incidence + continuous-group floating diagnostics',
               versions={'numpy': np.__version__, 'scipy': scipy.__version__},
               geometry=geometry_checks(), square=square_checks(), polygon=polygon_checks())
    target = Path(__file__).with_name('phase-check-results.json')
    target.write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out, indent=2))
    print('ALL PHASE CHECKS PASS')


if __name__ == '__main__':
    main()
