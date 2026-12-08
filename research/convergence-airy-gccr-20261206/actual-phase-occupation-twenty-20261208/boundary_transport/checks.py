#!/usr/bin/env python3
"""Reproducible diagnostics for BT1--BT5; not Gibbs samples or proof certificates."""
from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ive


RNG = np.random.default_rng(270812)
RESULT = {}


def unit(x):
    return np.asarray(x) / np.linalg.norm(x)


def random_q():
    return unit(RNG.normal(size=4))


def qmul(a, b):
    return np.r_[a[0] * b[0] - np.dot(a[1:], b[1:]),
                 a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def qconj(a):
    return np.r_[a[0], -a[1:]]


def shifted(x, k, periods, step=1):
    y = list(x)
    y[k] = (y[k] + step) % periods[k]
    return tuple(y)


def faces(periods):
    return [(x, m, n) for x in itertools.product(*(range(k) for k in periods))
            for m in range(4) for n in range(m + 1, 4)]


def face_edges(p, periods):
    x, m, n = p
    return ((x, m), (shifted(x, m, periods), n),
            (shifted(x, n, periods), m), (x, n))


def face_value(p, periods, links, override=None):
    override = override or {}
    keys = face_edges(p, periods)
    vals = [override.get(k, links[k]) for k in keys]
    return qmul(qmul(qmul(vals[0], vals[1]), qconj(vals[2])), qconj(vals[3]))[0]


def check_geometry():
    total_faces = total_blocks = 0
    for periods in [(4, 4, 4, 4), (4, 6, 3, 8), (6, 4, 5, 8)]:
        selected = {}
        blocks = []
        for x in itertools.product(*(range(k) for k in periods)):
            if x[0] % 2 == 0 and x[1] % 2 == 0 and x[3] % 4 == 0:
                i = len(blocks)
                pair = ((x, 2), (shifted(x, 3, periods), 2))
                blocks.append(pair)
                selected.update({e: i for e in pair})
        assert len(blocks) * 16 == math.prod(periods)
        incident, internal = Counter(), Counter()
        for p in faces(periods):
            hits = [selected[e] for e in face_edges(p, periods) if e in selected]
            assert len(hits) <= 2
            assert len(set(hits)) <= 1
            if hits:
                incident[hits[0]] += 1
            if len(hits) == 2:
                internal[hits[0]] += 1
            total_faces += 1
        assert all(incident[i] == 11 and internal[i] == 1 for i in range(len(blocks)))
        total_blocks += len(blocks)
    RESULT['incidence'] = {'tori': 3, 'original_faces': total_faces,
                           'domino_blocks': total_blocks, 'status': 'PASS'}


def check_original_wilson_reduction():
    periods = (4, 4, 4, 4)
    all_faces = faces(periods)
    max_error = 0.0
    configurations = 0
    for trial in range(8):
        links = {(x, k): random_q()
                 for x in itertools.product(*(range(n) for n in periods)) for k in range(4)}
        # A genuine center coboundary, so the corrected signs are closed.
        centers = {e: int(RNG.choice([-1, 1])) for e in links}
        signs = {p: math.prod(centers[e] for e in face_edges(p, periods)) for p in all_faces}
        x = (0, 0, trial % 4, 0)
        eu, ev = (x, 2), (shifted(x, 3, periods), 2)
        shared = (x, 2, 3)
        incident = [p for p in all_faces if eu in face_edges(p, periods) or ev in face_edges(p, periods)]
        assert len(incident) == 11
        outer_u = [p for p in incident if p != shared and eu in face_edges(p, periods)]
        outer_v = [p for p in incident if p != shared and ev in face_edges(p, periods)]
        A, B = links[(shifted(x, 2, periods), 3)], links[(x, 3)]
        center = signs[shared]
        beta = float(0.25 + RNG.random() * 4)

        def original_v(w):
            return center * qmul(qmul(qconj(B), w), A)

        a = np.array([beta * sum(signs[p] * face_value(p, periods, links, {eu: e})
                                 for p in outer_u) for e in np.eye(4)])
        b = np.array([beta * sum(signs[p] * face_value(p, periods, links, {ev: original_v(e)})
                                 for p in outer_v) for e in np.eye(4)])
        assert np.linalg.norm(a) <= 5 * beta + 1e-12
        assert np.linalg.norm(b) <= 5 * beta + 1e-12
        for _ in range(12):
            u, w = random_q(), random_q()
            old = beta * sum(signs[p] * face_value(p, periods, links,
                                                   {eu: u, ev: original_v(w)}) for p in incident)
            new = beta * np.dot(u, w) + np.dot(a, u) + np.dot(b, w)
            max_error = max(max_error, abs(old - new))
            assert abs(old - new) < 2e-12
            configurations += 1
    RESULT['eleven_face_reduction'] = {'frozen_exteriors': 8, 'continuous_pair_tests': configurations,
                                       'max_action_error': max_error, 'status': 'PASS'}


def phi(h):
    h = float(abs(h))
    if h < 1e-5:
        return h * h / 8 - h ** 4 / 384
    return h + math.log(2 * ive(1, h) / h)


def aratio(h):
    h = float(abs(h))
    if h < 1e-5:
        return h / 4 - h ** 3 / 96
    return float(ive(2, h) / ive(1, h))


def mean(H):
    h = np.linalg.norm(H)
    return np.zeros(4) if h == 0 else aratio(h) * H / h


def logsinhc(t):
    t = abs(float(t))
    if t < 1e-4:
        return t * t / 6 - t ** 4 / 180
    return t + math.log1p(-math.exp(-2 * t)) - math.log(2 * t)


def frame(a, b, E):
    if np.linalg.norm(b) > 1e-12:
        n = unit(b)
    elif np.linalg.norm(a) > 1e-12:
        n = unit(a)
    else:
        n = E[:, 0]
    basis = [n]
    candidates = [a] + [E[:, k] for k in range(4)]
    for v in candidates:
        w = np.array(v, copy=True)
        for f in basis:
            w -= np.dot(f, w) * f
        if np.linalg.norm(w) > 1e-10:
            basis.append(unit(w))
        if len(basis) == 4:
            break
    out = np.column_stack(basis)
    if np.linalg.det(out) < 0:
        out[:, -1] *= -1
    return out


def random_frame():
    E, _ = np.linalg.qr(RNG.normal(size=(4, 4)))
    if np.linalg.det(E) < 0:
        E[:, -1] *= -1
    return E


class Marginal:
    def __init__(self, a, b, c, E):
        self.a, self.b, self.c, self.E = np.asarray(a), np.asarray(b), float(c), E
        self.B = frame(self.a, self.b, E)
        self.ap = float(np.dot(self.a, self.B[:, 0]))
        self.k = max(0.0, float(np.dot(self.a, self.B[:, 1])))
        self.bn = float(np.linalg.norm(self.b))
        self.shift = np.linalg.norm(self.a) + phi(self.bn + self.c)
        self.norm = quad(self.weight, -1, 1, epsabs=2e-13, epsrel=3e-12, limit=180)[0]
        assert self.norm > 0
        self.logZ = self.shift + math.log(self.norm) + math.log(2 / math.pi)

    def weight(self, x):
        s = math.sqrt(max(0.0, 1 - x * x))
        h = math.sqrt(max(0.0, self.bn ** 2 + self.c ** 2 + 2 * self.c * self.bn * x))
        return s * math.exp(self.ap * x + phi(h) + logsinhc(self.k * s) - self.shift)

    def cdf(self, x):
        return quad(self.weight, -1, x, epsabs=2e-13, epsrel=3e-12, limit=180)[0] / self.norm

    def uniformize(self, u):
        q = self.B.T @ u
        x = float(np.clip(q[0], -1, 1))
        s = math.sqrt(max(0.0, 1 - x * x))
        y = float(np.clip(q[1] / s, -1, 1))
        t = self.k * s
        if t < 1e-8:
            ry = (1 + y) / 2
        else:
            ry = (math.exp(t * (y - 1)) - math.exp(-2 * t)) / (-math.expm1(-2 * t))
        angle = math.atan2(q[3], q[2]) % (2 * math.pi)
        return np.array([self.cdf(x), ry, angle / (2 * math.pi)])

    def inverse(self, r):
        x = brentq(lambda z: self.cdf(z) - r[0], -1, 1, xtol=4e-13, rtol=1e-14)
        s = math.sqrt(max(0.0, 1 - x * x))
        t = self.k * s
        if t < 1e-8:
            y = 2 * r[1] - 1
        else:
            y = 1 + math.log(math.exp(-2 * t) + (-math.expm1(-2 * t)) * r[1]) / t
        angle = 2 * math.pi * r[2]
        z = math.sqrt(max(0.0, 1 - y * y))
        return self.B @ np.array([x, s * y, s * z * math.cos(angle), s * z * math.sin(angle)])


def joint_map(u, v, theta, target, E):
    a, b, c = theta
    aa, bb, cc = target
    source_u = Marginal(a, b, c, E)
    target_u = Marginal(aa, bb, cc, E)
    U = target_u.inverse(source_u.uniformize(u))
    source_v = Marginal(b + c * u, np.zeros(4), 0, E)
    target_v = Marginal(bb + cc * U, np.zeros(4), 0, E)
    V = target_v.inverse(source_v.uniformize(v))
    return U, V


def tangent(u):
    return frame(np.zeros(4), u, np.eye(4))[:, 1:]


def logZ(a, b, c):
    # An independent angular-quadrature implementation, also stable at large beta.
    bn = np.linalg.norm(b)
    n = unit(b) if bn > 0 else unit(a) if np.linalg.norm(a) > 0 else np.eye(4)[0]
    ap = np.dot(a, n)
    k = np.linalg.norm(a - ap * n)

    def logweight(t):
        x, s = math.cos(t), math.sin(t)
        h = math.sqrt(max(0.0, bn ** 2 + c ** 2 + 2 * c * bn * x))
        return 2 * math.log(max(s, 1e-300)) + ap * x + phi(h) + logsinhc(k * s)

    optimum = minimize_scalar(lambda t: -logweight(t), bounds=(1e-12, math.pi - 1e-12),
                              method='bounded', options={'xatol': 1e-12})
    shift = logweight(optimum.x)
    value = quad(lambda t: math.exp(logweight(t) - shift), 0, math.pi,
                 epsabs=1e-12, epsrel=2e-12, points=[optimum.x], limit=180)[0]
    return math.log(2 / math.pi) + shift + math.log(value)


def check_joint_transport():
    max_inverse = max_covariance = max_jacobian = max_z = 0.0
    for j in range(6):
        E, Q = random_frame(), random_frame()
        theta = (1.7 * random_q(), 2.3 * random_q(), 0.7)
        target = (2.1 * random_q(), 1.8 * random_q(), 0.9)
        mu = Marginal(*theta, E)
        u = mu.inverse(RNG.uniform(0.12, 0.88, size=3))
        v = Marginal(theta[1] + theta[2] * u, np.zeros(4), 0, E).inverse(
            RNG.uniform(0.12, 0.88, size=3))
        U, V = joint_map(u, v, theta, target, E)
        uu, vv = joint_map(U, V, target, theta, E)
        max_inverse = max(max_inverse, np.linalg.norm(uu - u), np.linalg.norm(vv - v))
        qt = (Q @ theta[0], Q @ theta[1], theta[2])
        qtarget = (Q @ target[0], Q @ target[1], target[2])
        qu, qv = joint_map(Q @ u, Q @ v, qt, qtarget, Q @ E)
        max_covariance = max(max_covariance, np.linalg.norm(qu - Q @ U), np.linalg.norm(qv - Q @ V))
        max_z = max(max_z, abs(mu.logZ - logZ(*theta)))
        src_bases, dst_bases = (tangent(u), tangent(v)), (tangent(U), tangent(V))
        h = 2e-5
        derivative = np.empty((6, 6))
        for k in range(6):
            which, coord = divmod(k, 3)
            up, vp, um, vm = u.copy(), v.copy(), u.copy(), v.copy()
            if which == 0:
                up = math.cos(h) * u + math.sin(h) * src_bases[0][:, coord]
                um = math.cos(h) * u - math.sin(h) * src_bases[0][:, coord]
            else:
                vp = math.cos(h) * v + math.sin(h) * src_bases[1][:, coord]
                vm = math.cos(h) * v - math.sin(h) * src_bases[1][:, coord]
            Up, Vp = joint_map(up, vp, theta, target, E)
            Um, Vm = joint_map(um, vm, theta, target, E)
            derivative[:, k] = np.r_[dst_bases[0].T @ (Up - Um),
                                      dst_bases[1].T @ (Vp - Vm)] / (2 * h)
        logdet = math.log(abs(np.linalg.det(derivative)))
        a, b, c = theta
        aa, bb, cc = target
        expected = (c * np.dot(u, v) + np.dot(a, u) + np.dot(b, v)
                    - cc * np.dot(U, V) - np.dot(aa, U) - np.dot(bb, V)
                    - logZ(*theta) + logZ(*target))
        max_jacobian = max(max_jacobian, abs(logdet - expected))
    assert max_inverse < 3e-10
    assert max_covariance < 3e-10
    assert max_jacobian < 3e-6
    assert max_z < 3e-11
    RESULT['joint_cdf_map'] = {'parameter_pairs': 6, 'full_6d_jacobians': 6,
        'max_inverse_error': max_inverse, 'max_SO4_covariance_error': max_covariance,
        'max_log_jacobian_error': max_jacobian, 'max_independent_normalizer_error': max_z,
        'status': 'PASS'}


def check_haar_and_message():
    max_haar_error = 0.0
    for h in [0.0, 0.01, 0.1, 1, 5, 20, 80, 240]:
        value = quad(lambda t: (2 / math.pi) * math.sin(t) ** 2
                     * math.exp(h * (math.cos(t) - 1)), 0, math.pi,
                     epsabs=2e-14, epsrel=2e-12)[0]
        max_haar_error = max(max_haar_error, abs(math.log(value) + h - phi(h)))
    assert max_haar_error < 2e-10
    r_tests = 0
    min_remainder = min_slack = float('inf')
    max_logR = max_bound = 0.0
    max_fixedpoint_residual = 0.0
    for beta in [0.25, 1, 4, 16, 64]:
        for _ in range(10):
            a = beta * (4 + RNG.random()) * random_q()
            b = beta * (4 + RNG.random()) * random_q()
            c = beta
            u0 = unit(a)
            for it in range(60):
                u1 = unit(a + c * mean(b + c * u0))
                if np.linalg.norm(u1 - u0) < 3e-15:
                    break
                u0 = u1
            u0 = u1
            m0 = mean(b + c * u0)
            h = np.linalg.norm(a + c * m0)
            kappa = c * c / (np.linalg.norm(b) - c)
            fixed_error = np.linalg.norm(unit(a + c * m0) - u0)
            max_fixedpoint_residual = max(max_fixedpoint_residual, fixed_error)
            bound = 1.5 * math.log(h / (h - kappa))
            logR = logZ(a, b, c) - phi(np.linalg.norm(b + c * u0)) + c * np.dot(m0, u0) - phi(h)
            assert -4e-10 < logR < bound + 4e-10
            max_logR, max_bound = max(max_logR, logR), max(max_bound, bound)
            for _ in range(128):
                u = random_q()
                r = phi(np.linalg.norm(b + c * u)) - phi(np.linalg.norm(b + c * u0)) - c * np.dot(m0, u - u0)
                slack = kappa * (1 - np.dot(u, u0)) - r
                min_remainder, min_slack = min(min_remainder, r), min(min_slack, slack)
                assert r >= -2e-11 and slack >= -2e-11
                r_tests += 1
    RESULT['haar_message'] = {'haar_integrals': 8, 'max_log_integral_error': max_haar_error,
        'nonlinear_field_pairs': 50, 'continuous_remainder_tests': r_tests,
        'minimum_remainder': min_remainder, 'minimum_upper_bound_slack': min_slack,
        'max_logR_observed': max_logR, 'max_analytic_logR_bound': max_bound,
        'max_fixedpoint_residual': max_fixedpoint_residual, 'status': 'PASS'}


def flat_domino(beta, order=180):
    nodes, weights = leggauss(order)
    theta = math.pi * (nodes + 1) / 2
    x, s = np.cos(theta), np.sin(theta)
    haar_weights = weights * np.sin(theta) ** 2  # (2/pi)*(pi/2) cancel.
    h = beta * np.sqrt(26 + 10 * x)
    ph = np.array([phi(v) for v in h])
    marginal_logweight = 5 * beta * x + ph
    shift = max(marginal_logweight)
    marginal_weight = haar_weights * np.exp(marginal_logweight - shift)
    normal = marginal_weight.sum()
    lz = shift + math.log(normal)
    marginal_prob = marginal_weight / normal
    conditional_dot = np.array([aratio(v) for v in h]) * (5 * x + 1) / np.sqrt(26 + 10 * x)
    mutual_info = float(np.dot(marginal_prob, beta * conditional_dot - 2 * ph) + lz)
    sph = np.array([[logsinhc(0.5 * beta * si * sj) for sj in s] for si in s])
    xx = x[:, None] * x[None, :]
    xy = x[:, None] + x[None, :]
    l_affinity = 5 * beta * xy + 0.5 * beta * xx + 0.5 * (ph[:, None] + ph[None, :]) + sph - 1.5 * lz
    affinity = float(np.sum(haar_weights[:, None] * haar_weights[None, :] * np.exp(l_affinity)))
    l_kernel = 2.5 * beta * xy + 0.5 * beta * xx + sph - 0.5 * lz
    kernel = np.sqrt(haar_weights[:, None] * haar_weights[None, :]) * np.exp(l_kernel)
    best_affinity = float(np.linalg.eigvalsh(kernel)[-1])
    return {'beta': beta, 'mutual_information': mutual_info,
            'marginal_product_affinity': affinity, 'best_product_affinity': best_affinity,
            'scaled_log_normalizer': lz - 11 * beta + 3 * math.log(beta)}


def check_information():
    rho = 1 / 6
    t = math.sqrt(1 - rho * rho)
    limit_I = 1.5 * math.log(36 / 35)
    limit_h = (1 - rho * rho) ** 0.75 / (1 - rho * rho / 4) ** 1.5
    limit_a = (2 * t / (1 + t)) ** 1.5
    limit_z = math.log(2 / (math.pi * 35 ** 1.5))
    rows = [flat_domino(beta) for beta in [1, 2, 4, 8, 16, 32, 64, 128, 256]]
    refined = flat_domino(256, order=260)
    max_refinement = max(abs(rows[-1][k] - refined[k]) for k in refined if k != 'beta')
    assert max_refinement < 2e-8
    assert all(0 < r['mutual_information'] and r['marginal_product_affinity'] < 1
               and r['marginal_product_affinity'] <= r['best_product_affinity'] + 1e-10 < 1
               for r in rows)
    assert abs(rows[-1]['mutual_information'] - limit_I) < 5e-4
    assert abs(rows[-1]['marginal_product_affinity'] - limit_h) < 2e-4
    assert abs(rows[-1]['best_product_affinity'] - limit_a) < 2e-4
    assert abs(rows[-1]['scaled_log_normalizer'] - limit_z) < 0.01
    eigen_errors = []
    a = 1 / (4 * t * t)
    b = rho / (2 * t * t)
    d = 1 / (4 * t)
    const = (2 * math.pi) ** -0.5 * t ** -0.5
    eigenvalue = math.sqrt(2 * t / (1 + t))
    for x in [0, 0.3, 0.8, 1.5, 2.5]:
        integral = quad(lambda y: const * math.exp(-a * (x * x + y * y) + b * x * y - d * y * y),
                        -np.inf, np.inf, epsabs=2e-13, epsrel=2e-13)[0]
        eigen_errors.append(abs(integral - eigenvalue * math.exp(-d * x * x)))
    assert max(eigen_errors) < 2e-12
    RESULT['irreducible_information'] = {'quadrature_rows': rows,
        'limits': {'mutual_information': limit_I, 'marginal_product_affinity': limit_h,
                   'best_product_affinity': limit_a, 'scaled_log_normalizer': limit_z},
        'max_180_to_260_node_change': max_refinement,
        'gaussian_kernel_eigenfunction_tests': 5, 'max_eigenfunction_error': max(eigen_errors),
        'status': 'PASS'}


def check_outer_composition():
    # Direct enumeration keeps the same nonuniform outer marginal on both sides.
    max_error = 0.0
    for _ in range(32):
        outer = RNG.integers(1, 20, size=3).astype(float)
        outer /= outer.sum()
        p = RNG.integers(1, 20, size=(3, 3, 2, 2)).astype(float)
        p /= p.sum(axis=(2, 3), keepdims=True)
        q = RNG.integers(1, 20, size=(3, 3, 2)).astype(float)
        r = RNG.integers(1, 20, size=(3, 3, 2)).astype(float)
        q /= q.sum(axis=2, keepdims=True)
        r /= r.sum(axis=2, keepdims=True)
        factors = np.sqrt(p * q[:, :, :, None] * r[:, :, None, :]).sum(axis=(2, 3))
        rhs = float(np.dot(outer, factors.prod(axis=1)))
        lhs = 0.0
        for z in range(3):
            for assignment in itertools.product(range(4), repeat=3):
                pv = qv = outer[z]
                for i, code in enumerate(assignment):
                    x, y = divmod(code, 2)
                    pv *= p[z, i, x, y]
                    qv *= q[z, i, x] * r[z, i, y]
                lhs += math.sqrt(pv * qv)
        max_error = max(max_error, abs(lhs - rhs))
        assert abs(lhs - rhs) < 3e-14
    RESULT['actual_outer_affinity_identity'] = {'positive_finite_laws': 32,
        'outer_states_per_law': 3, 'dominoes_per_law': 3,
        'direct_joint_states_per_law': 192, 'max_error': max_error, 'status': 'PASS'}


def main():
    check_geometry()
    check_original_wilson_reduction()
    check_joint_transport()
    check_haar_and_message()
    check_information()
    check_outer_composition()
    RESULT['scope'] = ('Deterministic finite incidence and floating-point continuous quadrature diagnostics. '
                       'No Markov-chain/Gibbs data, no independent model validation, no continuum proof. '
                       'Analytic arguments, not samples, establish the asymptotic statements.')
    RESULT['overall'] = 'PASS'
    text = json.dumps(RESULT, indent=2)
    Path(__file__).with_name('checks.json').write_text(text + '\n')
    print(text)


if __name__ == '__main__':
    main()
