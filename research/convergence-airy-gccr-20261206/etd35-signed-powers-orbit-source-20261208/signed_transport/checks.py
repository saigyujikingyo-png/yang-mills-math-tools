#!/usr/bin/env python3
"""ETD34-ST reproducible finite checks; no Wilson Gibbs samples.

Continuous random inputs below exercise algebraic identities and deliberately
constructed exteriors. They are not samples from the interacting Wilson law.
Only the Fraction section is an exact finite rational certificate. All other
checks are floating numerical diagnostics, not interval or Lean proofs.
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import dawsn, i0e, i1e, ive

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120834)
I = np.array([1., 0., 0., 0.])
QI = np.array([0., 1., 0., 0.])
QJ = np.array([0., 0., 1., 0.])
PAIRS = list(itertools.combinations(range(4), 2))
OFFDIAG = list(itertools.combinations(range(4), 2))
RESULTS = {
    "seed": 2026120834,
    "base": "afbccabc773be13c5164844eda5b67dc888bc015",
    "scope": "finite identities, complete-plaquette engineered exteriors, continuous quadrature",
    "gibbs_sampling": False,
    "external_model_review": False,
    "lean_or_interval_proof": False,
    "new_linked_events": 5,
    "numpy": np.__version__,
    "scipy": scipy.__version__,
}


def qm(a, b):
    a, b = np.broadcast_arrays(np.asarray(a), np.asarray(b))
    scalar = a[..., :1] * b[..., :1] - np.sum(a[..., 1:] * b[..., 1:], axis=-1, keepdims=True)
    vector = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((scalar, vector), axis=-1)


def qc(a):
    return np.asarray(a) * np.array([1., -1., -1., -1.])


def unit_inputs(shape=()):
    z = RNG.normal(size=tuple(shape) + (4,))
    return z / np.linalg.norm(z, axis=-1, keepdims=True)


def qexp(theta, axis):
    return np.r_[math.cos(theta), math.sin(theta) * np.asarray(axis)]


def conj_matrix(h):
    return np.stack([qm(qm(h, e), qc(h)) for e in np.eye(4)], axis=1)


def qcomm(p, q):
    return qm(qm(qm(p, q), qc(p)), qc(q))


def identity_field(shape):
    return np.broadcast_to(I, tuple(shape) + (4, 4)).copy()


def plaquettes(U):
    out = []
    for d, e in PAIRS:
        ud, ue = U[..., d, :], U[..., e, :]
        out.append(qm(qm(qm(ud, np.roll(ue, -1, axis=d)),
                         qc(np.roll(ud, -1, axis=e))), qc(ue)))
    return np.stack(out)


def action(U, s, beta=1., other=(0, 0, 0, 0, 0)):
    shape = U.shape[:4]
    grid = np.indices(shape)
    pp = plaquettes(U)
    score = 0.
    for k, ((d, e), bit) in enumerate(zip(PAIRS, tuple(other) + (int(s == -1),))):
        signs = np.ones(shape)
        if bit:
            signs[(grid[d] == shape[d] - 1) & (grid[e] == shape[e] - 1)] = -1.
        score += beta * np.sum(signs * pp[k, ..., 0])
    return float(score)


def gauge_transform(U, g):
    out = U.copy()
    for d in range(4):
        out[..., d, :] = qm(qm(g, U[..., d, :]), qc(np.roll(g, -1, axis=d)))
    return out


def tree_frame(U):
    shape = U.shape[:4]
    tr = np.zeros(shape + (4,))
    tr[(0,) * 4] = I
    for x in sorted(np.ndindex(shape), key=sum):
        if not any(x):
            continue
        d = next(d for d in range(4) if x[d] > 0)
        y = list(x)
        y[d] -= 1
        y = tuple(y)
        tr[x] = qm(tr[y], U[y + (d,)])
    return gauge_transform(U, tr)


def mono(p):
    return np.r_[p * p, [2 * p[i] * p[j] for i, j in OFFDIAG]]


QPOINTS = np.vstack([np.eye(4)] + [(np.eye(4)[i] + np.eye(4)[j])[None, :] / math.sqrt(2)
                               for i, j in OFFDIAG])
VMAT = np.stack([mono(p) for p in QPOINTS])
VINV = np.linalg.inv(VMAT)


def matrix_from_mono(v):
    M = np.diag(v[:4]).copy()
    for c, (i, j) in zip(v[4:], OFFDIAG):
        M[i, j] = M[j, i] = c
    return M


def make_orbit(U, beta, other):
    V = tree_frame(U)
    shape = V.shape[:4]
    grid = np.indices(shape)
    xm, ym = grid[2] == shape[2] - 1, grid[3] == shape[3] - 1
    x0, y0 = (0, 0, shape[2] - 1, 0), (0, 0, 0, shape[3] - 1)
    P, Q = V[x0 + (2,)].copy(), V[y0 + (3,)].copy()
    rx = qm(qc(P), V[..., 2, :][xm])
    ty = qm(qc(Q), V[..., 3, :][ym])

    def field(p, q):
        W = V.copy()
        W[..., 2, :][xm] = qm(p, rx)
        W[..., 3, :][ym] = qm(q, ty)
        return W

    rebuild = float(np.max(np.abs(field(P, Q) - V)))
    tensors = {}
    for s in (1, -1):
        vals = np.array([[action(field(p, q), s, beta, other) for q in QPOINTS]
                         for p in QPOINTS])
        tensors[s] = VINV @ vals @ VINV.T
    return {"field": field, "tensors": tensors, "beta": beta,
            "other": other, "shape": shape, "rebuild": rebuild}


def check_st1():
    err_poly = err_bound = 0.
    for _ in range(5000):
        alpha, gamma = RNG.uniform(-math.pi, math.pi, size=2)
        n = RNG.normal(size=3)
        n /= np.linalg.norm(n)
        h = unit_inputs()
        a, b = qm(qm(h, QI), qc(h)), qm(qm(h, QJ), qc(h))
        c = np.cross(a[1:], b[1:])
        x, y, z = np.dot(n, a[1:]), np.dot(n, b[1:]), np.dot(n, c)
        aa, bb, dd = math.sin(alpha), math.sin(gamma), math.sin(gamma - alpha)
        p, q = qm(a, qexp(alpha, n)), qm(b, qexp(gamma, n))
        f = 1. - np.dot(np.cross(p[1:], q[1:]), np.cross(p[1:], q[1:]))
        poly = aa * aa * x * x + bb * bb * y * y + dd * dd * z * z - 2 * aa * bb * dd * x * y * z
        err_poly = max(err_poly, abs(poly - f), abs(qcomm(p, q)[0] - (2 * f - 1)))
        err_bound = max(err_bound, min(aa * aa, bb * bb, dd * dd) / 6 - f)
    assert err_poly < 2e-13 and err_bound < 2e-13
    action_error = 0.
    for k in range(16):
        shape = (4, 4, 4, 4) if k < 8 else (4, 6, 4, 4)
        grid = np.indices(shape)
        alpha, gamma = RNG.uniform(-math.pi, math.pi, size=2)
        if k % 4 == 0:
            alpha, gamma = math.pi / 2, math.pi / 4
        if k % 4 == 1:
            gamma = 0.
        n = RNG.normal(size=3)
        n /= np.linalg.norm(n)
        h = unit_inputs()
        a, b = qm(qm(h, QI), qc(h)), qm(qm(h, QJ), qc(h))
        X, Y = qexp(alpha, n), qexp(gamma, n)
        U = identity_field(shape)
        U[..., 2, :][grid[2] == shape[2] - 1] = X
        U[..., 3, :][grid[3] == shape[3] - 1] = Y
        assert np.max(np.abs(plaquettes(U) - I)) < 2e-14
        W = U.copy()
        W[..., 2, :][grid[2] == shape[2] - 1] = qm(a, X)
        W[..., 3, :][grid[3] == shape[3] - 1] = qm(b, Y)
        f = (1 + qcomm(qm(a, X), qm(b, Y))[0]) / 2
        beta = .71 + k / 17
        predicted = -2 * beta * shape[0] * shape[1] * f
        action_error = max(action_error, abs(action(W, -1, beta) - action(U, 1, beta) - predicted))
    assert action_error < 2e-10
    dawson_error = 0.
    for c in [0., .001, .01, .1, .5, 1., 2., 5., 20., 50., 100., 500.]:
        integral = quad(lambda u: math.exp(-c * (1 - u * u)), 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
        expected = 1. if c == 0 else dawsn(math.sqrt(c)) / math.sqrt(c)
        dawson_error = max(dawson_error, abs(integral - expected))
    assert dawson_error < 2e-13
    RESULTS["ST1"] = {
        "continuous_quartic_and_every_axis_bound_instances": 5000,
        "max_quartic_commutator_error": err_poly,
        "max_bound_violation": max(0., err_bound),
        "complete_4d_flat_toron_instances": 16,
        "max_complete_action_error": action_error,
        "continuous_dawson_quadratures": 12,
        "max_dawson_error": dawson_error,
        "scope": "engineered flat fields and algebra inputs; no typical-law frequency",
    }


def check_st2():
    incidence = 0
    for shape in [(4, 4, 4, 4), (4, 4, 4, 6)]:
        for x in np.ndindex(shape):
            for d, e in PAIRS:
                xd, xe = list(x), list(x)
                xd[d], xe[e] = (xd[d] + 1) % shape[d], (xe[e] + 1) % shape[e]
                links = [(x, d), (tuple(xd), e), (tuple(xe), d), (x, e)]
                nx = sum(v == 2 and y[2] == shape[2] - 1 for y, v in links)
                ny = sum(v == 3 and y[3] == shape[3] - 1 for y, v in links)
                assert nx in (0, 2) and ny in (0, 2)
                assert (nx == ny == 2) == (d == 2 and e == 3 and x[2] == shape[2] - 1 and x[3] == shape[3] - 1)
                incidence += 1
    orbits, fit_error, quadratic_error, gauge_error = [], 0., 0., 0.
    for shape, other in [((4, 4, 4, 4), (0, 0, 0, 0, 0)),
                         ((4, 4, 4, 6), (1, 0, 1, 1, 0))]:
        U = unit_inputs(shape + (4,))
        orbit = make_orbit(U, .71, other)
        assert orbit["rebuild"] < 2e-14
        g = unit_inputs(shape)
        gauge_error = max(gauge_error, abs(action(U, -1, .71, other) - action(gauge_transform(U, g), -1, .71, other)))
        for _ in range(120):
            p, q = unit_inputs(), unit_inputs()
            W = orbit["field"](p, q)
            for s in (1, -1):
                C = orbit["tensors"][s]
                predicted = mono(p) @ C @ mono(q)
                real = action(W, s, .71, other)
                M = matrix_from_mono(C @ mono(q))
                fit_error = max(fit_error, abs(real - predicted))
                quadratic_error = max(quadratic_error, abs(p @ M @ p - real))
        orbits.append(orbit)
    assert max(fit_error, quadratic_error, gauge_error) < 2e-10
    RESULTS["ST2"] = {
        "complete_4d_plaquette_incidence_checks": incidence,
        "original_action_tensor_constructions": 4,
        "coefficients_per_class_tensor": 100,
        "fresh_continuous_full_action_comparisons": 480,
        "max_biquadratic_full_action_error": fit_error,
        "max_conditional_quadratic_full_action_error": quadratic_error,
        "max_complete_action_gauge_error": gauge_error,
        "all_original_plaquettes_retained": True,
        "non_target_twist_bit_vectors_tested": [[0, 0, 0, 0, 0], [1, 0, 1, 1, 0]],
    }
    return orbits


def log_bingham(eigenvalues, moments=False):
    lam = np.sort(np.asarray(eigenvalues, dtype=float))[::-1]
    a, b = (lam[0] + lam[1]) / 2, (lam[0] - lam[1]) / 2
    c, d = (lam[2] + lam[3]) / 2, (lam[2] - lam[3]) / 2
    shift = lam[0]

    def pieces(r):
        x, y = b * r, d * (1 - r)
        fac = math.exp(a * r + c * (1 - r) - shift + x + y)
        return fac, i0e(x), i1e(x), i0e(y), i1e(y)

    z = quad(lambda r: pieces(r)[0] * pieces(r)[1] * pieces(r)[3], 0, 1,
             epsabs=2e-13, epsrel=2e-13)[0]
    logz = shift + math.log(z)
    if not moments:
        return logz
    rs = []
    for j in range(4):
        def fun(r):
            fac, x0, x1, y0, y1 = pieces(r)
            if j == 0:
                return fac * r / 2 * (x0 + x1) * y0
            if j == 1:
                return fac * r / 2 * (x0 - x1) * y0
            if j == 2:
                return fac * (1-r) / 2 * x0 * (y0 + y1)
            return fac * (1-r) / 2 * x0 * (y0 - y1)
        rs.append(quad(fun, 0, 1, epsabs=2e-13, epsrel=2e-13)[0] / z)
    return logz, np.array(rs)


def hopf_rule(nr=40, na=40):
    r, wr = np.polynomial.legendre.leggauss(nr)
    r, wr = (r + 1) / 2, wr / 2
    theta = 2 * math.pi * np.arange(na) / na
    rr, tt, pp = np.meshgrid(r, theta, theta, indexing="ij")
    pts = np.stack([np.sqrt(rr) * np.cos(tt), np.sqrt(rr) * np.sin(tt),
                    np.sqrt(1 - rr) * np.cos(pp), np.sqrt(1 - rr) * np.sin(pp)], axis=-1).reshape(-1, 4)
    weights = np.repeat(wr / na ** 2, na ** 2)
    return pts, weights


def eig_desc(M):
    lam, V = np.linalg.eigh(M)
    lam, V = lam[::-1], V[:, ::-1]
    for j in range(4):
        i = np.argmax(np.abs(V[:, j]))
        if V[i, j] < 0:
            V[:, j] *= -1
    return lam, V


def align(A, B):
    aa, VA = eig_desc(A)
    bb, VB = eig_desc(B)
    if np.linalg.det(VB @ VA.T) < 0:
        VB[:, -1] *= -1
    return VB @ VA.T, aa, bb, VA


def framed_align(A, B, h):
    Rh = conj_matrix(h)
    O = align(Rh.T @ A @ Rh, Rh.T @ B @ Rh)[0]
    return Rh @ O @ Rh.T


def check_st3(orbits):
    kl_violation = aff_violation = moment_sort_error = 0.
    optimal_kl_abs_error = optimal_aff_abs_error = 0.
    for _ in range(36):
        A, B = RNG.normal(size=(4, 4)), RNG.normal(size=(4, 4))
        A, B = (A + A.T) / 2, (B + B.T) / 2
        Ostar, aa, bb, VA = align(A, B)
        za, ri = log_bingham(aa, moments=True)
        zb = log_bingham(bb)
        RA = VA @ np.diag(ri) @ VA.T
        bestkl = np.dot(ri, aa - bb) + zb - za
        bestloga = log_bingham((aa + bb) / 2) - (za + zb) / 2
        moment_sort_error = max(moment_sort_error, float(max(np.diff(ri))))
        optimal_kl_abs_error = max(optimal_kl_abs_error,
            abs(np.trace(RA @ (A - Ostar.T @ B @ Ostar)) + zb - za - bestkl))
        optimal_aff_abs_error = max(optimal_aff_abs_error,
            abs(log_bingham(np.linalg.eigvalsh((A + Ostar.T @ B @ Ostar) / 2)) - (za + zb) / 2 - bestloga))
        for _ in range(20):
            O = np.linalg.qr(RNG.normal(size=(4, 4)))[0]
            kl = np.trace(RA @ (A - O.T @ B @ O)) + zb - za
            loga = log_bingham(np.linalg.eigvalsh((A + O.T @ B @ O) / 2)) - (za + zb) / 2
            kl_violation = max(kl_violation, bestkl - kl)
            aff_violation = max(aff_violation, loga - bestloga)
    assert max(kl_violation, aff_violation, moment_sort_error, optimal_kl_abs_error, optimal_aff_abs_error) < 2e-11
    points, weights = hopf_rule(48, 48)
    quad_error, acceptance_violation = 0., 0.
    for _ in range(10):
        A = RNG.normal(size=(4, 4))
        A = (A + A.T) / 2
        scores = np.einsum("ni,ij,nj->n", points, A, points)
        actual = math.log(float(np.dot(weights, np.exp(scores))))
        exact = log_bingham(np.linalg.eigvalsh(A))
        quad_error = max(quad_error, abs(actual - exact))
        aa = np.sort(RNG.normal(size=4))[::-1]
        bb = np.sort(RNG.normal(size=4))[::-1]
        za, zb = log_bingham(aa), log_bingham(bb)
        xx, yy = (points * points) @ aa, (points * points) @ bb
        denom = math.exp(za) + math.exp(zb)
        alpha_numeric = 2 * float(np.dot(weights, np.exp(np.minimum(xx, yy)))) / denom
        logh = log_bingham((aa + bb) / 2) - (za + zb) / 2
        lower = 1 - math.sqrt(max(0., 1 - (1 / math.cosh((za - zb) / 2)) ** 2 * math.exp(2 * logh)))
        acceptance_violation = max(acceptance_violation, lower - alpha_numeric)
    assert quad_error < 2e-10 and acceptance_violation < 2e-5
    shift_error = 0.
    for c in [-30., -3., -.1, 0., .1, 3., 30.]:
        exact = 2 * min(1., math.exp(c)) / (1 + math.exp(c))
        bound = 1 - abs(math.tanh(c / 2))
        shift_error = max(shift_error, abs(exact - bound))
    inverse_error = gauge_cov_error = original_action_error = 0.
    for orbit in orbits:
        for _ in range(16):
            p, q, h, g = unit_inputs(), unit_inputs(), unit_inputs(), unit_inputs()
            A = matrix_from_mono(orbit["tensors"][1] @ mono(q))
            B = matrix_from_mono(orbit["tensors"][-1] @ mono(q))
            O = framed_align(A, B, h)
            out = O @ p
            inverse_error = max(inverse_error, float(np.max(np.abs(O.T @ out - p))))
            Rg = conj_matrix(g)
            Og = framed_align(Rg @ A @ Rg.T, Rg @ B @ Rg.T, qm(g, h))
            gauge_cov_error = max(gauge_cov_error, float(np.max(np.abs(Og - Rg @ O @ Rg.T))))
            delta = action(orbit["field"](out, q), -1, orbit["beta"], orbit["other"]) - action(orbit["field"](p, q), 1, orbit["beta"], orbit["other"])
            original_action_error = max(original_action_error, abs(delta - (out @ B @ out - p @ A @ p)))
    assert max(inverse_error, gauge_cov_error, original_action_error) < 2e-9
    RESULTS["ST3"] = {
        "matrix_pairs": 36,
        "orthogonal_competitors": 720,
        "max_kl_optimality_violation": max(0., kl_violation),
        "max_log_affinity_optimality_violation": max(0., aff_violation),
        "max_aligned_kl_formula_error": optimal_kl_abs_error,
        "max_aligned_log_affinity_formula_error": optimal_aff_abs_error,
        "independent_hopf_normalizer_quadratures": 10,
        "max_hopf_log_normalizer_error": quad_error,
        "acceptance_quadratures": 10,
        "max_acceptance_lower_bound_violation": max(0., acceptance_violation),
        "scalar_shift_equality_cases": 7,
        "max_scalar_shift_error": shift_error,
        "actual_full_action_aligned_moves": 32,
        "max_actual_inverse_error": inverse_error,
        "max_auxiliary_frame_gauge_covariance_error": gauge_cov_error,
        "max_actual_full_action_displacement_error": original_action_error,
    }


def fzero(n):
    return np.array([[Fraction(0) for _ in range(n)] for _ in range(n)], dtype=object)


def fouter(x, y):
    return np.array([[a * b for b in y] for a in x], dtype=object)


def check_st4():
    instances, rayleigh = 48, 0
    for _ in range(instances):
        n, d = 5, 3
        raw = RNG.integers(1, 31, size=(n, 2))
        total = int(raw.sum())
        ph = np.empty((n, 2, d), dtype=object)
        for ix in np.ndindex(ph.shape):
            ph[ix] = Fraction(int(RNG.integers(-8, 9)), int(RNG.integers(1, 5)))
        B, A, R, Rs, Gp, Gm, H, defect = [fzero(d) for _ in range(8)]
        for k in range(n):
            for j in range(2):
                s, wt = 1 if j == 0 else -1, Fraction(int(raw[k, j]), total)
                nu = Fraction(int(min(raw[k])), total)
                p, pf = ph[k, j], ph[k, 1-j]
                pp, pm = (p + pf) / 2, (p - pf) / 2
                B += wt * fouter(p, p)
                A += s * wt * fouter(p, p)
                R += (wt - nu) * fouter(p, p)
                Rs += s * (wt - nu) * fouter(p, p)
                Gp += nu * fouter(pp, pp)
                Gm += nu * fouter(pm, pm)
                H += s * nu * fouter(pp, pm)
                defect += Fraction(s, 2) * nu * (fouter(p, p) - fouter(pf, pf))
        assert all(x == 0 for x in (B-R-Gp-Gm).flat)
        assert all(x == 0 for x in (A-Rs-H-H.T).flat)
        assert all(x == 0 for x in (A-Rs-defect).flat)
        for _ in range(16):
            c = np.array([Fraction(int(x)) for x in RNG.integers(-5, 6, size=d)], dtype=object)
            lhs = abs(c @ A @ c) - c @ R @ c
            rhs2 = 4 * (c @ Gp @ c) * (c @ Gm @ c)
            assert lhs <= 0 or lhs * lhs <= rhs2
            rayleigh += 1
    criterion_cases, max_violation, max_q = 24, 0., 0.
    for _ in range(criterion_cases):
        n, d = 12, 3
        raw = RNG.integers(14, 21, size=(n, 2)).astype(float)
        wt = raw / raw.sum()
        nu = np.repeat(np.min(wt, axis=1)[:, None], 2, axis=1)
        even = RNG.normal(size=(n, d))
        odd = .08 * RNG.normal(size=(n, d))
        ph = np.stack((even + odd, even - odd), axis=1)
        B = np.einsum("ns,nsi,nsj->ij", wt, ph, ph)
        A = np.einsum("ns,s,nsi,nsj->ij", wt, [1., -1.], ph, ph)
        R = np.einsum("ns,nsi,nsj->ij", wt-nu, ph, ph)
        Gm = np.einsum("n,ni,nj->ij", 2*nu[:, 0], odd, odd)
        ev, vv = np.linalg.eigh(B)
        inv = vv @ np.diag(1 / np.sqrt(ev)) @ vv.T
        delta = np.linalg.eigvalsh(inv @ R @ inv)[-1]
        eps = np.linalg.eigvalsh(inv @ Gm @ inv)[-1]
        assert delta + 2*eps < 1
        q = delta + 2*math.sqrt(eps*(1-delta-eps))
        norm = np.max(np.abs(np.linalg.eigvalsh(inv @ A @ inv)))
        max_q, max_violation = max(max_q, q), max(max_violation, norm-q)
    assert max_violation < 2e-12
    RESULTS["ST4"] = {
        "exact_positive_paired_models": instances,
        "exact_state_count": instances * 5 * 2,
        "source_dimension": 3,
        "exact_matrix_entries_checked": instances * 3 * 3 * 3,
        "exact_rational_rayleigh_inequalities": rayleigh,
        "exact_engine": "fractions.Fraction",
        "paid_loewner_numeric_instances": criterion_cases,
        "max_paid_contraction_q": max_q,
        "max_paid_loewner_violation": max(0., max_violation),
        "scope": "universal finite accepted-flux identities; not interacting-law sampling",
    }


def cancellation_field(shape, group="SU2"):
    U = identity_field(shape)
    n0, n1, n2, n3 = shape
    grid = np.indices(shape)
    U[..., 2, :][(grid[2] == n2-1) & (grid[3] == n3-1)] = QI
    idx = (0, 0, n2-1, n3-1, 2)
    U[idx] = I
    if group == "SU2":
        values = {(1, 0): I, (n0-1, 0): -I,
                  (0, 1): -.5*QI + math.sqrt(3)/2*QJ,
                  (0, n1-1): -.5*QI - math.sqrt(3)/2*QJ}
        U[(0, 0, n2-1, n3-2, 2)] = QI
    else:
        values = {(1, 0): QI, (n0-1, 0): -QI,
                  (0, 1): qexp(2*math.pi/3, [1, 0, 0]),
                  (0, n1-1): qexp(-2*math.pi/3, [1, 0, 0]),
                  (2, 2): I}
    for (x, y), val in values.items():
        U[(x, y, n2-1, n3-1, 2)] = val
    return U, idx


def check_st5():
    full_error, inv_error, gauge_error = 0., 0., 0.
    complete_count, gauge_count = 0, 0
    for shape in [(4, 4, 4, 4), (4, 4, 4, 6), (6, 4, 4, 4)]:
        U, idx = cancellation_field(shape)
        beta = .83
        C = action(U, 1, beta) - beta
        corners = plaquettes(U)[-1, ..., 0][:, :, shape[2]-1, shape[3]-1]
        assert abs(corners.sum() - corners[0, 0]) < 2e-14
        for k in range(40):
            u = unit_inputs()
            U[idx] = u
            for s in (1, -1):
                score = action(U, s, beta)
                full_error = max(full_error, abs(score - C - beta*s*u[0]))
                V = U.copy()
                V[idx] = -u
                inv_error = max(inv_error, abs(action(V, -s, beta) - score))
                complete_count += 1
            if k < 4:
                g = unit_inputs(shape)
                V = gauge_transform(U, g)
                gauge_error = max(gauge_error, abs(action(V, 1, beta) - action(U, 1, beta)),
                                  abs(plaquettes(V)[-1][idx[:4]][0] - u[0]))
                gauge_count += 1
    assert max(full_error, inv_error, gauge_error) < 2e-10
    moment_error, rows = 0., []
    for beta in [0., .1, 1., 2., 8., 32., 128., 512.]:
        def density(theta):
            return 2/math.pi * math.sin(theta)**2 * math.exp(beta*(math.cos(theta)-1))
        z = quad(density, 0, math.pi, epsabs=1e-13, epsrel=1e-13)[0]
        m = quad(lambda t: math.cos(t)*density(t), 0, math.pi, epsabs=1e-13, epsrel=1e-13)[0]/z
        q = quad(lambda t: math.cos(t)**2*density(t), 0, math.pi, epsabs=1e-13, epsrel=1e-13)[0]/z
        exact_m = 0. if beta == 0 else ive(2, beta)/ive(1, beta)
        exact_q = .25 if beta == 0 else 1-3*exact_m/beta
        moment_error = max(moment_error, abs(m-exact_m), abs(q-exact_q))
        ratio = exact_m/math.sqrt(exact_q)
        assert -.0000001 <= ratio < 1
        rows.append({"beta": beta, "mean": exact_m, "second_moment": exact_q,
                     "relative_source_matrix_norm": ratio,
                     "beta_squared_norm_deficit": beta*beta*(1-ratio)})
    assert moment_error < 2e-11
    assert abs(rows[-1]["beta_squared_norm_deficit"]-.75) < .015
    u1_error = 0.
    U, idx = cancellation_field((4, 4, 4, 4), "U1")
    beta = .89
    C = action(U, 1, beta)-beta
    for theta in np.linspace(0, 2*math.pi, 31, endpoint=False):
        U[idx] = qexp(theta, [1, 0, 0])
        for s in (1, -1):
            u1_error = max(u1_error, abs(action(U, s, beta)-C-beta*s*math.cos(theta)))
    assert u1_error < 2e-10
    RESULTS["ST5"] = {
        "complete_4d_conditional_action_comparisons": complete_count,
        "geometries": [[4,4,4,4], [4,4,4,6], [6,4,4,4]],
        "max_complete_conditional_action_error": full_error,
        "max_perfect_acceptance_involution_error": inv_error,
        "gauge_transformed_complete_field_checks": gauge_count,
        "max_gauge_action_or_source_error": gauge_error,
        "continuous_s3_moment_quadratures": 8,
        "max_vmf_moment_error": moment_error,
        "source_matrix_values": rows,
        "u1_full_conditional_action_comparisons": 62,
        "max_u1_complete_conditional_error": u1_error,
        "typical_exterior_probability_claimed": False,
        "physical_source_admission_or_continuum_contraction_claimed": False,
    }


def main():
    check_st1()
    orbits = check_st2()
    check_st3(orbits)
    check_st4()
    check_st5()
    RESULTS["status"] = "PASS"
    text = json.dumps(RESULTS, indent=2, sort_keys=True, allow_nan=False) + "\n"
    (ROOT / "CHECKS.json").write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
