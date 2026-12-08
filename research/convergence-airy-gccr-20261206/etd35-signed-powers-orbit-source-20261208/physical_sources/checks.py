#!/usr/bin/env python3
"""ETD34 physical-source certificates; no Gibbs sampling or interval claims.

Exact binary-chain / rational-transfer checks and deterministic continuous
character quadrature. Theorems are in REPORT.md; finite checks are diagnostics.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json
import math
import random
import time

import numpy as np
from scipy.special import ive
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parent
RNG = random.Random(34051208)


def shift(x, axis, shape):
    y = list(x)
    y[axis] = (y[axis] + 1) % shape[axis]
    return tuple(y)


def boundary(cell, shape):
    x, axes = cell
    out = set()
    for axis in axes:
        rest = tuple(a for a in axes if a != axis)
        out.symmetric_difference_update({(x, rest), (shift(x, axis, shape), rest)})
    return out


def chain_boundary(chain, shape):
    out = set()
    for cell in chain:
        out.symmetric_difference_update(boundary(cell, shape))
    return out


def project(chain, t=2):
    out = set()
    for x, axes in chain:
        if t not in axes:
            y = list(x)
            y[t] = 0
            out.symmetric_difference_update({(tuple(y), axes)})
    return out


def coordinate_torus(shape, axes, anchor=None):
    anchor = list(anchor or (0,) * len(shape))
    out = set()
    for z in product(*(range(shape[a]) for a in axes)):
        x = list(anchor)
        for a, value in zip(axes, z):
            x[a] = value
        out.add((tuple(x), tuple(axes)))
    return out


def q_values(chain, shape):
    q = [[0 for _ in range(shape[3])] for _ in range(shape[2])]
    count = 0
    for x, axes in chain:
        if axes == (2, 3):
            q[x[2]][x[3]] ^= 1
            count += 1
    return q, count


def topology_4d():
    checked_faces = examples_one = examples_two = 0
    sharpness = []
    for shape in [(4, 4, 4, 4), (4, 5, 4, 5), (5, 4, 6, 4)]:
        vertices = list(product(*(range(n) for n in shape)))
        for x in vertices:
            for axes in combinations(range(4), 2):
                face = (x, axes)
                assert project(boundary(face, shape)) == chain_boundary(project({face}), shape)
                checked_faces += 1
        for case in range(120):
            closed = set()
            for _ in range(20):
                cube = (RNG.choice(vertices), RNG.choice(list(combinations(range(4), 3))))
                closed.symmetric_difference_update(boundary(cube, shape))
            for axes in combinations(range(4), 2):
                if RNG.getrandbits(1):
                    closed.symmetric_difference_update(coordinate_torus(shape, axes))
            assert not chain_boundary(closed, shape)
            one = set(closed)
            for _ in range(12):
                x = list(RNG.choice(vertices)); x[2] = 0
                one.symmetric_difference_update({(tuple(x), RNG.choice([(0, 1), (0, 3), (1, 3)]))})
            bdy = chain_boundary(one, shape)
            assert all(x[2] == 0 and 2 not in axes for x, axes in bdy)
            assert chain_boundary(project(one), shape) == bdy
            q, count = q_values(one, shape)
            assert len({v for row in q for v in row}) == 1
            if q[-1][-1]:
                assert count >= shape[2] * shape[3]
            examples_one += 1

            d = 1 + case % (shape[2] - 1)
            e = case % 2
            two = set(closed)
            if e:
                two.symmetric_difference_update({((0, 0, t, z), (2, 3))
                                                  for t in range(d) for z in range(shape[3])})
            # Other electric windings remain present; they do not enter the 23 count.
            for axis in (0, 1):
                if RNG.getrandbits(1):
                    for t in range(d):
                        for z in range(shape[axis]):
                            x = [0, 0, t, 0]; x[axis] = z
                            two.symmetric_difference_update({(tuple(x), tuple(sorted((axis, 2))))})
            for _ in range(16):
                x = list(RNG.choice(vertices)); x[2] = RNG.choice([0, d])
                two.symmetric_difference_update({(tuple(x), RNG.choice([(0, 1), (0, 3), (1, 3)]))})
            bdy = chain_boundary(two, shape)
            assert all(x[2] in (0, d) and 2 not in axes for x, axes in bdy)
            q, count = q_values(two, shape)
            assert all(len(set(row)) == 1 for row in q)
            j = q[-1][-1]
            expected = [j ^ e if t < d else j for t in range(shape[2])]
            assert [row[0] for row in q] == expected
            assert count >= shape[3] * (d * (j ^ e) + (shape[2] - d) * j)
            examples_two += 1
        for d in range(1, shape[2]):
            for e, j in product(range(2), repeat=2):
                rows = [j ^ e if t < d else j for t in range(shape[2])]
                surf = {((0, 0, t, z), (2, 3)) for t in range(shape[2])
                        for z in range(shape[3]) if rows[t]}
                assert len(surf) == shape[3] * (d * (j ^ e) + (shape[2] - d) * j)
                assert all(x[2] in (0, d) and axes == (3,)
                           for x, axes in chain_boundary(surf, shape))
                sharpness.append([list(shape), d, e, j, len(surf)])
    return dict(exact=True, projection_faces=checked_faces,
                one_slice_chains=examples_one, two_slice_chains=examples_two,
                sharp_examples=len(sharpness))


def topology_exhaustive_2d():
    total = admitted = one_admitted = 0
    minima = []
    for nt, nz in [(3, 3), (3, 4), (4, 4)]:
        best = {}
        for mask in range(1 << (nt * nz)):
            total += 1
            rows = [(mask >> (t * nz)) & ((1 << nz) - 1) for t in range(nt)]
            # No time-edge boundary iff each time row is constant in z.
            if any(row not in (0, (1 << nz) - 1) for row in rows):
                continue
            q = [int(row != 0) for row in rows]
            source_times = {t for t in range(nt) if q[t] != q[(t - 1) % nt]}
            count = mask.bit_count()
            if source_times <= {0}:
                one_admitted += 1
                assert count >= nt * nz * q[-1]
            for d in range(1, nt):
                if source_times <= {0, d}:
                    admitted += 1
                    e, j = q[0] ^ q[-1], q[-1]
                    bound = nz * (d * (j ^ e) + (nt - d) * j)
                    assert count >= bound
                    key = (d, e, j)
                    best[key] = min(best.get(key, count), count)
        for (d, e, j), count in sorted(best.items()):
            assert count == nz * (d * (j ^ e) + (nt - d) * j)
            minima.append([nt, nz, d, e, j, count])
    return dict(exact=True, all_face_sets=total, one_slice_admitted=one_admitted,
                two_slice_admitted=admitted, sharp_minima=minima)


def center_seam_covariance():
    nt = nz = 3
    shape = (nt, nz)
    edges = [(x, (axis,)) for x in product(range(nt), range(nz)) for axis in range(2)]
    edge_id = {edge: i for i, edge in enumerate(edges)}
    faces = [(x, (0, 1)) for x in product(range(nt), range(nz))]
    face_masks = [sum(1 << edge_id[e] for e in boundary(p, shape)) for p in faces]
    ell = 1 << edge_id[((0, nz - 1), (1,))]
    tau = [int(p[0] == (nt - 1, nz - 1)) for p in faces]
    tau_prime = [t ^ ((mask & ell).bit_count() & 1) for t, mask in zip(tau, face_masks)]
    currents = [0,
                sum(1 << edge_id[((0, z), (1,))] for z in range(nz)),
                sum(1 << edge_id[((1, z), (1,))] for z in range(nz)),
                face_masks[-1]]
    eps = [((a & ell).bit_count() & 1) for a in currents]
    ids = np.arange(1 << len(edges), dtype=np.uint32)

    def parity(mask):
        values = np.zeros(len(ids), dtype=np.uint8)
        for i in range(len(edges)):
            if mask >> i & 1:
                values ^= ((ids >> i) & 1).astype(np.uint8)
        return values.astype(np.int64)

    chars = np.array([1 - 2 * parity(a) for a in currents], dtype=np.int64)
    pchars = [1 - 2 * parity(a) for a in face_masks]
    matrices = []
    normalizers = []
    weights_seen = 0
    for target in [tau, tau_prime]:
        mats = [np.zeros((4, 4), dtype=np.int64), np.zeros((4, 4), dtype=np.int64)]
        norm = 0
        for m in (0, 1):
            weights = np.ones(len(ids), dtype=np.int64)
            for sign, tp in zip(pchars, target):
                weights *= 5 + sign * (-1 if m * tp else 1)
            assert np.min(weights) > 0
            norm += int(weights.sum())
            for j in (0, 1):
                mats[j] += (chars * weights) @ chars.T * (-1 if m * j else 1)
            weights_seen += len(ids)
        matrices.append(mats); normalizers.append(norm)
    assert normalizers[0] == normalizers[1]
    for j, a, b in product(range(2), range(4), range(4)):
        assert matrices[1][j][a, b] == matrices[0][j ^ eps[a] ^ eps[b]][a, b]
    # Pointwise original action covariance for both target bits.
    idx_trans = ids ^ ell
    for m in (0, 1):
        w = np.ones(len(ids), dtype=np.int64)
        wp = np.ones(len(ids), dtype=np.int64)
        for pc, t, tp in zip(pchars, tau, tau_prime):
            w *= 5 + pc * (-1 if m * t else 1)
            wp *= 5 + pc[idx_trans if m else ids] * (-1 if m * tp else 1)
        assert np.array_equal(w, wp)
    return dict(exact=True, center_link_states=int(len(ids)), two_representative_label_states=weights_seen,
                full_source_matrix_entries=32, actual_common_unnormalized_mass=normalizers[0],
                finite_positive_center_control=True, continuous_Wilson_claim=False)


def su2_values(beta, L, w, v, cut=100):
    ns = np.arange(cut + 2)
    c = ive(ns + 1, beta) / ive(1, beta)
    c[0] = 1.
    lam = c ** L
    even = np.arange(0, cut + 1, 2)
    Z = float(np.sum(lam[even] ** (w + v)))
    B = 2. - 1. / Z
    pos = even[even > 0]
    num = float(lam[1] ** v + np.sum(lam[pos] ** w * (lam[pos - 1] ** v + lam[pos + 1] ** v)))
    A = num / Z
    ratio = float(lam[1] ** w)
    tail = 2. * ratio ** (cut + 1) / (1. - ratio)
    assert tail < 1e-12
    assert B >= 1. - 1e-12 and B <= 2. + 1e-12
    assert A / B <= 1. + 1e-10
    return dict(beta=beta, L=L, w=w, v=v, Z=Z, B=B, A=A,
                signed_Rayleigh=A / B, physical_centered_norm=float(lam[1] ** (w + v)),
                analytic_series_tail_bound=tail), lam


def continuous_wilson():
    rows = []
    for tau in (1, 4):
        for n in (4, 8, 16, 32, 64, 128, 256):
            value, _ = su2_values(float(n * n), n, tau * n, 1)
            value.update(a=1/n, continuum_time=tau, expected_physical_limit=math.exp(-1.5*tau))
            rows.append(value)
    nodes, weights = leggauss(180)
    theta = (nodes + 1.) * math.pi / 2.
    hweights = weights * np.sin(theta) ** 2
    chi = np.sin(np.outer(np.arange(101) + 1., theta)) / np.sin(theta)
    max_error = 0.
    quadrature_cases = []
    for beta, L, w, v in [(2., 1, 2, 1), (5., 2, 3, 2), (20., 3, 4, 1), (32., 4, 4, 3)]:
        result, lam = su2_values(beta, L, w, v)
        kw = (chi.T * (lam[:101] ** w)) @ chi
        kv_even = (chi[::2].T * (lam[:101:2] ** v)) @ chi[::2]
        kv_odd = (chi[1::2].T * (lam[1:101:2] ** v)) @ chi[1::2]
        joint = kw * kv_even * np.outer(hweights, hweights)
        signed = kw * kv_odd * np.outer(hweights, hweights)
        z_num = float(joint.sum())
        A_num = float((signed * np.outer(chi[1], chi[1])).sum() / z_num)
        B_num = float((joint * chi[1][:, None] ** 2).sum() / z_num)
        errors = [abs(z_num - result['Z']), abs(A_num - result['A']), abs(B_num - result['B'])]
        max_error = max(max_error, *errors)
        assert min(kw.flat) > -1e-10 and min(kv_even.flat) > -1e-10
        assert max(errors) < 1e-10
        quadrature_cases.append(dict(beta=beta, L=L, w=w, v=v, absolute_errors=errors))
    u1 = []
    for n in (4, 16, 64, 256):
        beta, L, w, v = float(n*n), n, n, 1
        ns = np.arange(-100, 102)
        lam = (ive(np.abs(ns), beta) / ive(0, beta)) ** L
        idx = np.flatnonzero(ns % 2 == 0)
        idx = idx[(idx + 1) < len(ns)]
        z = float(np.sum(lam[idx] ** (w+v)))
        a = float(np.sum(lam[idx] ** w * lam[idx+1] ** v) / z)
        q = float((ive(1, beta)/ive(0, beta)) ** (L*(w+v)))
        assert 0 <= a <= 1 + 1e-10
        u1.append(dict(n=n, actual_B=1., signed_Rayleigh=a,
                       physical_centered_norm=q, expected_physical_limit=math.exp(-.5)))
    return dict(exact_model="full 1+1 dimensional Wilson, character calculations",
                floating_diagnostics_not_interval_certified=True,
                su2_continuum_rows=rows, independent_Haar_class_quadrature=quadrature_cases,
                max_quadrature_absolute_error=max_error, u1_control=u1)


def ident(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def add(a, b):
    return [[x+y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def mul(a, b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def had(a, b):
    return [[x*y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def power(a, n):
    out = ident(len(a))
    for _ in range(n):
        out = mul(out, a)
    return out


def determinant(a):
    a = [row[:] for row in a]
    det = F(1)
    for i in range(len(a)):
        k = next((k for k in range(i, len(a)) if a[k][i]), None)
        if k is None:
            return F(0)
        if i != k:
            a[i], a[k] = a[k], a[i]
            det = -det
        pivot = a[i][i]; det *= pivot
        for k in range(i+1, len(a)):
            ratio = a[k][i]/pivot
            for j in range(i+1, len(a)):
                a[k][j] -= ratio*a[i][j]
            a[k][i] = F(0)
    return det


def assert_psd(a):
    assert a == list(map(list, zip(*a)))
    count = 0
    for n in range(1, len(a)+1):
        for ix in combinations(range(len(a)), n):
            assert determinant([[a[i][j] for j in ix] for i in ix]) >= 0
            count += 1
    return count


def exact_transfers():
    I = ident(4)
    C = [[F(int(j == (i ^ 1))) for j in range(4)] for i in range(4)]
    ep = scale(F(1, 2), add(I, C))
    em = scale(F(1, 2), add(I, scale(-1, C)))
    f = [F(0), F(0), F(1), F(-1)]
    cases = minors = 0
    sequence = []
    for q in [F(1, 3), F(1, 2), F(2, 3)]:
        for w, v in [(1, 1), (2, 3), (3, 2), (4, 4), (8, 8), (16, 16)]:
            N = w+v
            t = F(1, 2**N)
            a, b = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            epsilon = b*b
            u = [a, a, b, b]
            proj = [[x*y/2 for y in u] for x in u]
            P = add(scale(q, I), scale(1-q, proj))
            assert all(x > 0 for row in P for x in row)
            assert mul(proj, proj) == proj
            assert mul(P, C) == mul(C, P)
            pw, pv, pn = power(P, w), power(P, v), power(P, N)
            assert pn == add(scale(q**N, I), scale(1-q**N, proj))
            ev = mul(ep, pv)
            ov = mul(em, pv)
            h = [mul(ep, pn)[i][i] for i in range(4)]
            joint = had(pw, ev)
            J = had(pw, ov)
            z = sum(h)
            assert sum(sum(row) for row in joint) == z == 1+q**N
            assert [sum(row) for row in joint] == h
            assert all(x > 0 for row in joint for x in row)
            lam = (q**N+epsilon*q**v*(1-q**w))/(q**N+epsilon*(1-q**N))
            for i in range(4):
                assert sum(J[i][j]*f[j] for j in range(4)) == lam*h[i]*f[i]
            source_B = sum(h[i]*f[i]*f[i] for i in range(4))/z
            scalar_b = sum(sum(row) for row in J)/z
            assert source_B == (q**N+epsilon*(1-q**N))/(1+q**N)
            assert scalar_b == 2*q**N/(1+q**N)
            minors += assert_psd(J)
            for r in sorted({1, v, max(1, v//2)}):
                pwr = power(P, w+r)
                comparison = add([[q**(v-r)*pwr[i][i] if i == j else F(0)
                                   for j in range(4)] for i in range(4)], scale(-1, J))
                minors += assert_psd(comparison)
                Hb = pwr[2][2]/h[2]
                assert Hb == (2*q**(w+r)+epsilon*(1-q**(w+r)))/(q**N+epsilon*(1-q**N))
            cases += 1
            if q == F(1, 2) and w == v:
                sequence.append(dict(w=w, v=v, N=N, epsilon=float(epsilon),
                                     physical_centered_norm=float(q**N),
                                     scalar_signed_mean=float(scalar_b),
                                     actual_source_second_moment=float(source_B),
                                     signed_source_eigenvalue=float(lam),
                                     exact_eigenvalue=str(lam)))
    return dict(exact_rational=True, transfer_cases=cases,
                nonnegative_principal_minors=minors, fast_spectrum_sequence=sequence)


def finite_kernel_diagnostics():
    rng = np.random.default_rng(34051208)
    C = np.eye(4)[[1, 0, 3, 2]]
    em = (np.eye(4)-C)/2.
    ep = (np.eye(4)+C)/2.
    odds = np.array([[1., -1., 0., 0.], [0., 0., 1., -1.]]).T/math.sqrt(2.)
    min_psd = min_comparison = 1.
    max_norm = max_mass_error = 0.
    for case in range(200):
        G = np.exp(rng.normal(0., 1.5, (4, 6)))
        T = G@G.T + .01*np.ones((4, 4))
        T = (T+C@T@C)/2.
        P = T/np.linalg.eigvalsh(T)[-1]
        q = float(np.linalg.eigvalsh(odds.T@P@odds)[-1])
        w, v = int(rng.integers(1, 9)), int(rng.integers(1, 9))
        r = int(rng.integers(1, v+1))
        kw = np.linalg.matrix_power(P, w)
        kv = np.linalg.matrix_power(P, v)
        kn = np.linalg.matrix_power(P, w+v)
        ksmall = np.linalg.matrix_power(P, w+r)
        h = np.diag(ep@kn)
        joint = kw*(ep@kv)
        J = kw*(em@kv)
        S = J/np.sqrt(np.outer(h, h))
        val = np.linalg.eigvalsh(S)
        comparison = q**(v-r)*np.diag(np.diag(ksmall)/h)-S
        eigcomp = np.linalg.eigvalsh(comparison)
        min_psd = min(min_psd, float(val[0]))
        min_comparison = min(min_comparison, float(eigcomp[0]))
        max_norm = max(max_norm, float(val[-1]))
        max_mass_error = max(max_mass_error, float(np.max(np.abs(joint.sum(axis=1)-h))))
        assert min(val) > -1e-10 and max(val) < 1+1e-10
        assert min(eigcomp) > -1e-10
        assert np.all(joint > 0)
        assert np.max(np.abs(joint.sum(axis=1)-h)) < 1e-10
    return dict(floating_cases=200, min_signed_eigenvalue=min_psd,
                min_paid_comparison_eigenvalue=min_comparison,
                max_signed_operator_norm=max_norm, max_actual_marginal_error=max_mass_error,
                not_Wilson_samples=True)


def main():
    start = time.monotonic()
    results = dict(base_commit='afbccabc773be13c5164844eda5b67dc888bc015',
                   theorem_status='PROVED-DRAFT; finite checks are not universal proofs',
                   topology_4d=topology_4d(),
                   topology_2d_exhaustive=topology_exhaustive_2d(),
                   center_seam_covariance=center_seam_covariance(),
                   continuous_Wilson_control=continuous_wilson(),
                   rational_transfer_controls=exact_transfers(),
                   positive_kernel_diagnostics=finite_kernel_diagnostics())
    results['elapsed_seconds'] = time.monotonic()-start
    results['all_checks_passed'] = True
    results['evidence_exclusions'] = ['no 4D Wilson Gibbs sampling', 'no interval arithmetic',
                                    'no Lean verification', 'no independent external model review',
                                    'no high-beta 4D occupation or physical-gap proof']
    payload = json.dumps(results, indent=2, allow_nan=False)
    (ROOT/'CHECKS.json').write_text(payload+'\n')
    print(payload)


if __name__ == '__main__':
    main()
