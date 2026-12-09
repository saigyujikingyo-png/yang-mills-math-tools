#!/usr/bin/env python3
"""Reproducible checks for ETD41 BC1--BC4. No 4D Gibbs or interval claim.

The exact part checks algebra, original-link incidence and rational SU(2)
quaternions. Continuous one-face and U(1) spectra are diagnostics. They do
not test the inherited whole-Wilson low-window occupation hypothesis.
"""
from __future__ import annotations

import itertools
import json
import math
import platform
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import ive
import sympy as sp

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(41031209)


def exact_schmidt():
    cases = []
    for case in range(12):
        labels = [(case % 3, 0), ((case + 1) % 4, 1), ((case + 2) % 5, 2)]
        blocks = []
        signs = []
        predicted = []
        charges = []
        for k, m in enumerate(labels):
            d = math.prod(x + 1 for x in m)
            z = sp.I if (case + k) % 2 else 1
            B = sp.Matrix([[1 + k, z], [case % 3 - 1, 2 - k * sp.I]])
            blocks.append(sp.kronecker_product(sp.eye(d), B))
            signs.extend([(-1) ** m[0]] * (2 * d))
            predicted.append(sp.kronecker_product(sp.eye(d), B * B.H))
            charges.append((m, d, B))
        T = sp.diag(*blocks)
        norm = sp.simplify(sp.trace(T * T.H))
        # Both marginals are in their original ket bases. The right one
        # is the transpose of the Gram matrix T.H*T for complex T.
        rhoL, rhoR = T * T.H / norm, T.T * T.conjugate() / norm
        U = sp.diag(*signs)
        Tp = U * T
        assert sp.simplify(rhoL - sp.diag(*predicted) / norm) == sp.zeros(T.rows)
        assert sp.simplify(Tp * Tp.H / norm - rhoL) == sp.zeros(T.rows)
        assert sp.simplify(Tp.T * Tp.conjugate() / norm - rhoR) == sp.zeros(T.rows)
        assert sp.simplify(sum(d * sp.trace(B * B.H) / norm for _, d, B in charges)) == 1
        assert U * U == sp.eye(T.rows)
        cases.append({"dimension_each_side": T.rows, "charge_blocks": len(labels)})
    return {"status": "EXACT_FINITE_ALGEBRA", "cases": len(cases), "details": cases}


def exact_correlated_rank():
    count = 0
    cases = []
    for s in (1, 2, 3):
        candidates = list(itertools.product((0, 1, 3, 5), repeat=s))
        for trial in range(8):
            # Include perfectly correlated extremes and other joint labels.
            chosen = [candidates[0], candidates[-1]]
            chosen += [candidates[int(j)] for j in RNG.choice(len(candidates), min(6, len(candidates)), replace=False)]
            chosen = list(dict.fromkeys(chosen))
            weights = [int(x) for x in RNG.integers(1, 40, size=len(chosen))]
            total = sum(weights)
            probs = [F(w, total) for w in weights]
            t = 3
            marg = [sum(p for m, p in zip(chosen, probs) if m[i] + 1 < t) for i in range(s)]
            eps = max(marg)
            eigenvalues = []
            for m, p in zip(chosen, probs):
                d = math.prod(j + 1 for j in m)
                for eta in (F(1, 3), F(2, 3)):
                    eigenvalues.extend([p * eta / d] * d)
            assert sum(eigenvalues) == 1
            eigenvalues.sort(reverse=True)
            for k in range(s):
                pbad = sum(p for m, p in zip(chosen, probs) if sum(j + 1 < t for j in m) > k)
                assert pbad <= min(F(1), F(s, k + 1) * eps)
                for R in (1, 2, 5, 11, max(1, len(eigenvalues) // 3)):
                    assert sum(eigenvalues[:R]) <= pbad + F(R, t ** (s - k))
                    count += 1
            cases.append({"switches": s, "joint_labels": len(chosen), "schmidt_dimension": len(eigenvalues)})
    return {"status": "EXACT_CORRELATED_FINITE_LAWS", "joint_laws": len(cases), "rank_inequalities": count,
            "independence_assumed": False, "details": cases}


def exact_pinching_phase():
    pinching_cases = 0
    for s in (1, 2, 3):
        r = 2 ** s
        for trial in range(3):
            dim = 2 * r
            B = sp.Matrix(RNG.integers(-2, 3, size=(dim, dim)).tolist())
            G = B * B.T
            us = []
            for a in range(r):
                diagonal = [(-1) ** ((a & (j // 2)).bit_count()) for j in range(dim)]
                us.append(sp.diag(*diagonal))
            averaged = sum((u * G * u for u in us), sp.zeros(dim)) / r
            blocked = sp.Matrix(dim, dim, lambda i, j: G[i, j] if i // 2 == j // 2 else 0)
            assert averaged == blocked
            assert r * averaged - G == sum((u * G * u for u in us[1:]), sp.zeros(dim))
            for sigma in range(r):
                Q = sum(((-1) ** ((a & sigma).bit_count()) * us[a] for a in range(r)), sp.zeros(dim)) / r
                assert Q == sp.diag(*[int(j // 2 == sigma) for j in range(dim)])
            pinching_cases += 1
    phase_cases = 0
    ritz_cases = 0
    for zeta in (sp.Rational(1, 5), sp.Rational(1, 3), sp.Rational(2, 5), sp.Rational(3, 4)):
        a = (1 - zeta ** 2) / (1 + zeta ** 2)
        b = 2 * zeta / (1 + zeta ** 2)
        v, vp = sp.Matrix([a, b]), sp.Matrix([-b, a])
        for q in (sp.Rational(1, 7), sp.Rational(1, 3), sp.Rational(4, 5)):
            G = v * v.T + q * vp * vp.T
            U = sp.diag(1, -1)
            rr = (v.T * U * G * U * v)[0]
            bb = (v.T * U * v)[0]
            assert sp.simplify((rr - bb ** 2) / (1 - bb ** 2) - q) == 0
            ritz_cases += 1
            for y in (sp.Rational(1, 4), sp.Rational(2, 3)):
                z = (1 - y * y + 2 * y * sp.I) / (1 + y * y)
                vt = sp.Matrix([a, z * b])
                mu = (vt.H * G * vt)[0]
                sin2 = y * y / (1 + y * y)
                assert sp.simplify(mu - (1 - (1 - rr) * sin2)) == 0
                phase_cases += 1
    return {"status": "EXACT_FINITE_ALGEBRA", "pinching_matrices": pinching_cases,
            "phase_curve_cases": phase_cases, "ritz_matrices": ritz_cases}


def spatial_geometry():
    data = []
    for n in (4, 6, 8, 10, 12, 16):
        def add(x, d, amount=1):
            y = list(x)
            y[d] = (y[d] + amount) % n
            return tuple(y)

        def star(x):
            out = set()
            for d in range(3):
                for base in (x, add(x, d, -1)):
                    if base[0] < n // 2:
                        out.add((base, d))
            return out

        selected = [(n // 2, j, k) for j in range(0, n, 2) for k in range(0, n, 2)]
        stars = [star(x) for x in selected]
        assert all(len(z) == 1 for z in stars)
        faces = []
        for x in selected:
            base = add(x, 0, -1)
            faces.append({(base, 0), (add(base, 0), 1), (add(base, 1), 0), (base, 1)})
        entries = 0
        for i, face in enumerate(faces):
            assert len(face) == 4
            for j, ss in enumerate(stars):
                assert len(face & ss) % 2 == int(i == j)
                entries += 1
        data.append({"period": n, "selected_switches": len(selected), "witness_sign_entries": entries,
                     "original_spatial_faces_retained": 3 * n ** 3})
    return {"status": "EXACT_ORIGINAL_LINK_GEOMETRY", "geometries": len(data), "details": data,
            "full_window_scope": "dyadic periods >=8 only; other periods check geometry, not SD5"}


def qmul(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    return (w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y,
            w*Y-x*Z+y*W+z*X, w*Z+x*Y-y*X+z*W)


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def qneg(a):
    return tuple(-z for z in a)


def rational_quaternion():
    xyz = [int(x) for x in RNG.integers(-4, 5, size=3)]
    norm = sum(x*x for x in xyz)
    return (F(1-norm, 1+norm), *(F(2*x, 1+norm) for x in xyz))


def exact_quaternions():
    identity = (F(1), F(0), F(0), F(0))
    for _ in range(120):
        edge = [rational_quaternion() for _ in range(4)]
        gauges = [rational_quaternion() for _ in range(4)]
        for q in edge + gauges:
            assert qmul(q, qconj(q)) == identity
        ends = ((0, 1), (1, 2), (3, 2), (0, 3))
        def gauge(es):
            return [qmul(qmul(gauges[a], u), qconj(gauges[b])) for u, (a, b) in zip(es, ends)]
        def flip(es):
            return [qneg(es[0]), *es[1:]]
        def face(es):
            return qmul(qmul(qmul(es[0], es[1]), qconj(es[2])), qconj(es[3]))[0]
        assert gauge(flip(edge)) == flip(gauge(edge))
        assert face(gauge(edge)) == face(edge)
        assert face(flip(edge)) == -face(edge)
        assert flip(flip(edge)) == edge
    return {"status": "EXACT_CONTINUOUS_GROUP_RATIONAL_POINTS", "four_link_configurations": 120,
            "identities": ["unit quaternion", "full gauge invariance", "partial center commutes full gauge", "crossing face changes sign"]}


def character_gram(beta, R):
    n = np.arange(R + 2)
    c = ive(n + 1, beta) / ive(1, beta)
    ell = np.arange(2 * R + 1)
    coeff = 2 * (ell + 1) * ive(ell + 1, beta) / beta
    ii, jj = np.meshgrid(np.arange(R + 1), np.arange(R + 1), indexing="ij")
    lower, upper = np.abs(ii - jj), ii + jj
    B = np.empty((R + 1, R + 1))
    for parity in (0, 1):
        pref = np.concatenate(([0.0], np.cumsum(coeff[parity::2])))
        mask = upper % 2 == parity
        B[mask] = pref[(upper[mask]-parity)//2+1] - pref[(lower[mask]-parity)//2]
    D = c[:-1] ** 2
    return D[:, None] * B * D[None, :], D, c[-1]


def rank_needed(p, target):
    items = sorted(((float(prob) / ((n+1)**2), (n+1)**2) for n, prob in enumerate(p)), reverse=True)
    rank, mass = 0, 0.0
    for eigen, multiple in items:
        if mass + eigen * multiple >= target:
            return rank + int(math.ceil((target - mass) / eigen))
        rank += multiple
        mass += eigen * multiple
    raise AssertionError("probability did not sum to target")


def continuous_su2():
    rows = []
    for beta in (1., 2., 4., 8., 16., 32., 64., 128., 256.):
        R = max(20, int(math.ceil(12 * math.sqrt(beta) + 10)))
        G, D, tail_c = character_gram(beta, R)
        ev, vectors = eigh(G, subset_by_index=(R-1, R), check_finite=False)
        lam, v = float(ev[-1]), vectors[:, -1]
        p = v * v
        phase = np.where(np.arange(R+1) % 2 == 0, 1., -1.)
        vp = phase * v
        assert np.max(np.abs(vp * vp - p)) == 0.0
        # Positive continuous Haar quadrature, avoiding a negative roundoff
        # Rayleigh from cancellation in vp.T @ G @ vp.
        nq = max(512, 6 * (R+1))
        theta = np.pi * np.arange(1, nq+1) / (nq+1)
        chars = np.sin(theta[:, None] * np.arange(1, R+2)[None, :]) / np.sin(theta)[:, None]
        weights = 2 * np.sin(theta)**2 / (nq+1)
        factors = weights * np.exp(beta * (np.cos(theta)-1))
        raw_flip = float(np.dot(factors, (chars @ (D * vp))**2) / lam)
        positive_original = float(np.dot(factors, (chars @ (D * v))**2) / lam)
        assert abs(positive_original - 1) < 2e-11
        even = np.arange(0, R+1, 2)
        odd = np.arange(1, R+1, 2)
        top_blocks = [float(eigh(G[np.ix_(idx, idx)], subset_by_index=(len(idx)-1, len(idx)-1), eigvals_only=True)[0]) for idx in (even, odd)]
        pinched = max(top_blocks) / lam
        assert 0.5 - 1e-12 <= pinched <= 1 + 1e-12
        assert np.min(p) >= 0 and abs(np.sum(p)-1) < 3e-12
        overlap = float(np.dot(phase, p))
        entropy = float(-np.dot(p[p>0], np.log(p[p>0])) + 2 * np.dot(p, np.log(np.arange(1, R+2))))
        rows.append({"beta": beta, "R": R, "lambda0_shifted": lam,
                     "full_second_ratio": float(ev[-2]/lam), "parity_pinched_norm_ratio": pinched,
                     "phase_flip_rayleigh_positive_quadrature_raw": raw_flip,
                     "phase_flip_resolved_above_1e_minus_12": raw_flip > 1e-12,
                     "same_charge_probability_max_difference": 0.0, "parity_overlap": overlap,
                     "schmidt_entropy_original_two_path_split": entropy,
                     "schmidt_rank_for_90_percent": rank_needed(p, .9),
                     "schmidt_rank_for_99_percent": rank_needed(p, .99),
                     "continuous_haar_original_rayleigh_abs_error": abs(positive_original - 1),
                     "safe_omitted_norm_cap_over_lambda_float": float(2*tail_c**2/lam)})
    return {"status": "NUMERICAL_DIAGNOSTIC", "geometry": "one original four-link continuous SU(2) Wilson face; split into two length-two paths",
            "groups_discretized": False, "interval_verified": False,
            "tail_note": "2 c_(R+1)^2 bounds ||G-P_R G P_R|| after magnetic shift <=1; evaluated floating only",
            "roundoff_note": "phase ratios below 1e-12 are unresolved diagnostics; no exponent or positive lower bound inferred",
            "cases": len(rows), "rows": rows}


def continuous_u1():
    rows = []
    for beta in (4., 16., 64.):
        R = int(math.ceil(12 * math.sqrt(beta) + 10))
        n = np.arange(-R, R+1)
        D = (ive(np.abs(n), beta)/ive(0, beta))**2
        G = D[:, None] * ive(np.abs(n[:, None]-n[None, :]), beta) * D[None, :]
        vals, vecs = eigh(G, subset_by_index=(2*R-1, 2*R))
        lam, v = float(vals[-1]), vecs[:, -1]
        parity = np.where(n % 2 == 0, 1., -1.)
        vp = parity * v
        nq = max(1024, 8 * len(n))
        angle = np.arange(nq) * 2 * np.pi / nq
        wave = np.exp(1j * angle[:, None] * n[None, :]) @ (D * vp)
        phase_ratio = float(np.mean(np.exp(beta*(np.cos(angle)-1))*np.abs(wave)**2) / lam)
        blocks = [np.flatnonzero(n % 2 == p) for p in (0, 1)]
        tops = [float(eigh(G[np.ix_(idx, idx)], subset_by_index=(len(idx)-1, len(idx)-1), eigvals_only=True)[0]) for idx in blocks]
        assert np.max(np.abs(vp**2-v**2)) == 0
        rows.append({"beta": beta, "R": R, "full_second_ratio": float(vals[-2]/lam),
                     "parity_pinched_norm_ratio": max(tops)/lam,
                     "phase_flip_rayleigh_positive_quadrature_raw": phase_ratio,
                     "phase_flip_resolved_above_1e_minus_12": phase_ratio > 1e-12,
                     "same_charge_probability_max_difference": 0.0})
    return {"status": "NUMERICAL_DIAGNOSTIC", "geometry": "continuous U(1) original four-link one face",
            "inference": "same phase obstruction occurs; this fixed graph is not a Maxwell thermodynamic spectrum", "rows": rows}


def massive_gaussian():
    rows = []
    for t in (F(1, 4), F(1, 2), F(3, 4), F(9, 10), F(99, 100)):
        T = 4*t / (1+t)**2
        q2 = F(1, 4)  # tau=log(2); complete nonvacuum norm=1/2.
        value = (1-T)/(1-T*q2)
        partial = sum((1-T)*(T*q2)**n for n in range(32))
        exact_tail = (1-T)*(T*q2)**32/(1-T*q2)
        assert partial + exact_tail == value
        rows.append({"t": str(t), "relative_squeeze_parameter_T": str(T),
                     "true_wrong_phase_rayleigh_exact": str(value), "true_wrong_phase_rayleigh_float": float(value),
                     "complete_nonvacuum_norm_exact": "1/2", "same_both_marginals": True})
    assert all(rows[i+1]["true_wrong_phase_rayleigh_float"] < rows[i]["true_wrong_phase_rayleigh_float"] for i in range(len(rows)-1))
    return {"status": "EXACT_MASSIVE_GAUSSIAN_SPECTRAL_SUM", "hamiltonian": "S(r)(N_L+N_R)S(r)^*, gap=1",
            "time": "log(2)", "rows": rows}


def main():
    result = {"round": "ETD41-THERMAL-BOUNDARY-COHERENCE", "actual_full_4d_window_verified": False,
              "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "sympy": sp.__version__}}
    jobs = [("schmidt_exact", exact_schmidt), ("correlated_rank_exact", exact_correlated_rank),
            ("pinching_phase_exact", exact_pinching_phase), ("spatial_geometry_exact", spatial_geometry),
            ("quaternion_exact", exact_quaternions), ("continuous_su2", continuous_su2),
            ("continuous_u1", continuous_u1), ("massive_gaussian_exact", massive_gaussian)]
    for label, function in jobs:
        result[label] = function()
        print(f"PASS {label}", flush=True)
    result["status"] = "ALL_CHECKS_PASS"
    out = HERE / "boundary_coherence_results.json"
    out.write_text(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    print("ALL CHECKS PASS; no interval spectrum, no full 4D sampling, no inherited hypothesis audit")


if __name__ == "__main__":
    main()
