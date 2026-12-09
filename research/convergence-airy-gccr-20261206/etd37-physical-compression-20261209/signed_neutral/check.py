#!/usr/bin/env python3
"""Focused SN1--SN5 diagnostics; not a full four-dimensional Wilson sampler.

Continuous SU(2) one-spatial-plaquette physical transfer uses its exact
character formula, evaluated by a finite converged quadrature. All floating
checks are NUMERICAL-DIAGNOSTIC. Geometry incidence and scalar algebra are
separate. This script does not certify a refining physical spectral gap.
"""
from pathlib import Path
import json
import math
import hashlib
from datetime import datetime, timezone

import numpy as np
import scipy
from scipy.special import ive
from scipy.integrate import solve_ivp, quad
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
RESULT = {"status": "RUNNING", "scope": "NUMERICAL-DIAGNOSTIC with exact integer geometry",
          "numpy": np.__version__, "scipy": scipy.__version__,
          "full_4d_gibbs": False, "interval_certificate": False,
          "independent_model_review": False, "checks": {}}


def require(ok, message):
    if not bool(ok):
        raise AssertionError(message)


def haar_nodes(n):
    a = np.arange(1, n + 1) * np.pi / (n + 1)
    return np.cos(a), 2.0 / (n + 1) * np.sin(a) ** 2


def characters(t, nmax):
    u = np.empty((nmax + 1, len(t)))
    d = np.empty_like(u)
    u[0], d[0] = 1.0, 0.0
    u[1], d[1] = 2 * t, 2.0
    for n in range(1, nmax):
        u[n + 1] = 2 * t * u[n] - u[n - 1]
        d[n + 1] = 2 * u[n] + 2 * t * d[n] - d[n - 1]
    return u, d


def one_cycle(beta, nq):
    t, wt = haar_nodes(nq)
    u, du = characters(t, 64)
    c = ive(np.arange(1, 66), beta) / ive(1, beta)
    ev = c ** 4
    k = (u.T * ev) @ u
    dk = (du.T * ev) @ u
    require(k.min() > 0, "character kernel lost numerical positivity")
    m = np.exp(beta * (t - 1) / 2)
    sw = np.sqrt(wt)
    am = (m * sw)[:, None] * k * (m * sw)[None, :]
    vals, vecs = np.linalg.eigh(am)
    vals, vecs = vals[::-1], vecs[:, ::-1]
    if vecs[:, 0].sum() < 0:
        vecs *= -1
    omega = vecs[:, 0] / sw
    require(omega.min() > 0, "Perron vector lost positivity")
    q = vals / vals[0]
    nsrc = min(6, int(np.count_nonzero(q > 1e-5)))
    q = q[:nsrc]
    psi = vecs[:, :nsrc] / sw[:, None]
    coef = u @ (wt[:, None] * m[:, None] * psi)
    dpsi = beta * psi / 2 + m[:, None] * ((du.T * ev) @ coef) / vals[:nsrc]
    score = dpsi[:, 0] / omega
    # Omega * derivative(psi/Omega): avoids large inverse-vacuum cancellation.
    covder = dpsi - psi * score[:, None]
    dform = covder.T @ ((wt * (1 - t * t))[:, None] * covder)
    qmat = np.diag(q)
    loss = np.diag(1 - q * q)
    rp_margin = np.linalg.eigvalsh(beta * beta * loss - qmat @ dform @ qmat).min()
    require(rp_margin > -2e-9 * max(1, beta * beta), "SN1 complete-source form failed")

    vv = m * omega
    denom = k @ (wt * vv)
    row = k * (wt * vv)[None, :] / denom[:, None]
    ddenom = dk @ (wt * vv)
    scores = dk / k - (ddenom / denom)[:, None]
    fisher = np.sum(row * scores * scores, axis=1)
    require(fisher.min() > 0, "quotient Fisher unexpectedly singular in interior")
    fgform = covder.T @ ((wt / fisher)[:, None] * covder)
    fisher_margin = np.linalg.eigvalsh(loss - qmat @ fgform @ qmat).min()
    require(fisher_margin > -2e-8, "SN2 collective Fisher form failed")

    # An actual rare, gauge-invariant one-slice event, with complete source Gram.
    event = (t < -0.5).astype(float)
    pw = row @ event
    gram_event = psi.T @ ((wt * event)[:, None] * psi)
    theta = q[-1]
    event_margin = np.linalg.eigvalsh(pw.max() / theta ** 2 * np.eye(nsrc) - gram_event).min()
    require(event_margin > -1e-9, "SN3 actual window event-Gram failed")

    # Singular weighted-derivative control, using the actual row Kp.
    # This test weight is not claimed to be the TG4 Gram inverse.
    wsing = (1 - t * t) ** -0.4
    p = 1.5
    kp = np.max(row @ wsing ** p)
    delta = theta ** -2 - 1
    rstar = ((p - 1) * theta ** -2 * kp / delta) ** (1 / p)
    coeff = beta ** 2 * (rstar * delta + theta ** -2 * kp * rstar ** (1 - p))
    wd = covder.T @ ((wt * (1 - t * t) * wsing)[:, None] * covder)
    weighted_margin = np.linalg.eigvalsh(coeff * np.eye(nsrc) - wd).min()
    require(weighted_margin >= -1e-8, "SN4 weighted complete-source form failed")

    # Raw-link conditional of this genuine one-plaquette physical ground state.
    # Three other spatial links are held at identity; the remaining link is S3.
    mus, wm = leggauss(72)
    peaks = []
    c6 = (6 * beta) / (2 * ive(1, 6 * beta))
    for angle in (0.0, 0.7, 1.7, np.pi):
        ex = beta * (math.cos(angle) * t[:, None] + math.sin(angle) *
                     np.sqrt(1 - t * t)[:, None] * mus[None, :])
        rho = np.exp(ex) * vv[:, None]
        norm = np.sum(wt[:, None] * wm[None, :] * rho) / 2
        peak = rho.max() / norm
        require(peak <= c6 * (1 + 1e-8), "SN3 6beta conditional density envelope failed")
        peaks.append(float(peak))
    return {"beta": beta, "quadrature_nodes": nq, "character_degree": 64,
            "sources": nsrc, "q": q.tolist(),
            "SN1_min_form_margin": float(rp_margin),
            "SN2_min_form_margin": float(fisher_margin),
            "SN3_event_gram_margin": float(event_margin),
            "SN4_weighted_form_margin": float(weighted_margin),
            "row_error": float(np.max(abs(row.sum(axis=1) - 1))),
            "SN3_conditional_peak": peaks, "c6beta": float(c6)}


def open_link_control():
    t, wt = haar_nodes(320)
    cases = []
    for beta in (0.1, 1, 3, 10, 30):
        density = np.exp(beta * (t - 1))
        density /= np.sum(wt * density)
        moment = np.sum(wt * density * (1 - t * t)) / 3
        target = ive(2, beta) / (beta * ive(1, beta))
        err = abs(moment - target)
        require(err < 2e-13, "unit-S3 tangent second moment mismatch")
        cases.append({"beta": beta, "tangent_variance_error": float(err),
                      "raw_fisher_eigenvalue": float(beta * beta * moment),
                      "physical_fisher_eigenvalue_exact": 0})
    return cases


def geometry():
    n = 8
    def shift(x, d):
        y = list(x)
        y[d] = (y[d] + 1) % n
        return tuple(y)
    roots = [(0, 0, 2, 0), (0, 4, 2, 0)]
    private = {(shift(x, d), 0) for x in roots for d in (1, 3)}
    counts = {e: 0 for e in private}
    spatial_counts = {e: 0 for e in private}
    plaquettes = 0
    for x0 in range(n):
        for x1 in range(n):
            for x2 in range(n):
                for x3 in range(n):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            face = {(x, mu), (shift(x, mu), nu),
                                    (shift(x, nu), mu), (x, nu)}
                            hit = private & face
                            require(len(hit) <= 1, "TG4 original face shares private links")
                            for edge in hit:
                                counts[edge] += 1
                                if mu != 2 and nu != 2:
                                    spatial_counts[edge] += 1
                            plaquettes += 1
    require(set(counts.values()) == {6}, "wrong four-dimensional incidence")
    require(set(spatial_counts.values()) == {4}, "wrong spatial staple count")
    stem = {((0, j, 2, 0), 1) for j in range(4)}
    require(not stem & private, "stem is not private-link avoiding")
    return {"periods": [8] * 4, "faces_checked": plaquettes,
            "private_links": len(private), "original_faces_per_private": 6,
            "spatial_faces_per_private": 4, "row_field_bound": "4 beta + beta + beta"}


def qm(a, b):
    a0, av, b0, bv = a[0], a[1:], b[0], b[1:]
    return np.r_[a0 * b0 - av @ bv, a0 * bv + b0 * av + np.cross(av, bv)]


def qc(a):
    return a * np.array([1., -1., -1., -1.])


def cross(v):
    x, y, z = v
    return np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


def adj(q):
    q = q / np.linalg.norm(q)
    w, v = q[0], q[1:]
    return (w * w - v @ v) * np.eye(3) + 2 * np.outer(v, v) + 2 * w * cross(v)


def ridge(qs, eps, derivatives=False):
    qs = qs / np.linalg.norm(qs, axis=1)[:, None]
    rots = [adj(q) for q in qs]
    b = qs[0, 1:]
    bmat = np.concatenate([np.eye(3) - r for r in rots], axis=1)
    h = bmat @ bmat.T
    r = np.linalg.inv(h + eps * np.eye(3))
    v = bmat.T @ r @ b
    if not derivatives:
        return v, bmat, h, b
    dvall = np.zeros((12, 12))
    for i in range(4):
        for a in range(3):
            z = np.eye(3)[a]
            dbmat = np.zeros_like(bmat)
            dbmat[:, 3 * i:3 * i + 3] = -2 * cross(z) @ rots[i]
            db = qs[0, 0] * z + np.cross(z, qs[0, 1:]) if i == 0 else np.zeros(3)
            dvall[:, 3 * i + a] = ((np.eye(12) - bmat.T @ r @ bmat) @ dbmat.T @ r @ b
                                    - bmat.T @ r @ dbmat @ v + bmat.T @ r @ db)
    return v, bmat, h, b, dvall


def perturb(qs, i, a, t):
    out = qs.copy()
    z = np.zeros(4)
    z[0], z[a + 1] = math.cos(t), math.sin(t)
    out[i] = qm(z, out[i])
    return out


def ridge_checks():
    rng = np.random.default_rng(370105)
    max_diff = 0.
    max_bound_fraction = 0.
    for _ in range(32):
        qs = rng.normal(size=(4, 4))
        qs /= np.linalg.norm(qs, axis=1)[:, None]
        for eps in (1e-3, 0.1, 1.0):
            v, bm, h, b, dvs = ridge(qs, eps, True)
            w = 1 / np.linalg.eigvalsh(h)[0]
            require(v @ v <= min(w, 1 / (4 * eps)) * (1 + 1e-12), "ridge norm bound")
            require(np.linalg.norm(bm @ v - b) <= min(1, eps * w) * (1 + 1e-10),
                    "ridge response-defect bound")
            i, a = int(rng.integers(4)), int(rng.integers(3))
            step = 2e-6
            fd = (ridge(perturb(qs, i, a, step), eps)[0] -
                  ridge(perturb(qs, i, a, -step), eps)[0]) / (2 * step)
            max_diff = max(max_diff, float(np.linalg.norm(fd - dvs[:, 3 * i + a])))
            require(np.linalg.norm(fd - dvs[:, 3 * i + a]) < 2e-8, "ridge differential identity")
            frac = np.linalg.norm(dvs, axis=0).max() / (2.5 / eps + 0.5 / np.sqrt(eps))
            max_bound_fraction = max(max_bound_fraction, float(frac))
            require(frac <= 1 + 1e-12, "ridge derivative bound")
    # A genuinely commuting U(1) family retains its common adjoint null axis.
    angles = np.array([0.4, 0.8, 1.2, 1.6])
    commuting = np.zeros((4, 4))
    commuting[:, 0] = np.cos(angles)
    commuting[:, 3] = np.sin(angles)
    v, bm, _, b = ridge(commuting, 0.1)
    require(np.linalg.norm(v) < 1e-13, "U1 fixed-axis response should vanish")
    require(np.linalg.norm(bm @ v - b) > 0.3, "U1 response defect disappeared")
    return {"cases": 96, "max_derivative_error": max_diff,
            "max_derivative_bound_fraction": max_bound_fraction,
            "U1_fixed_axis_response_norm": float(np.linalg.norm(v)),
            "U1_fixed_axis_defect": float(np.linalg.norm(bm @ v - b))}


def flow_check():
    rng = np.random.default_rng(370205)
    qs = rng.normal(size=(4, 4))
    qs /= np.linalg.norm(qs, axis=1)[:, None]
    eps, beta, end = 0.15, 2., 0.003
    fields = rng.normal(size=(4, 4))
    fields *= (6 * beta) / np.linalg.norm(fields, axis=1)[:, None]
    def rhs(_, state):
        q = state[:16].reshape(4, 4)
        v, _, _, _, dv = ridge(q, eps, True)
        qdot = np.array([qm(np.r_[0., v[3*i:3*i+3]], q[i]) for i in range(4)])
        div = np.trace(dv)
        divrho = div + np.sum(fields * qdot)
        return np.r_[qdot.ravel(), div, divrho]
    def run(q, time):
        sol = solve_ivp(rhs, [0, time], np.r_[q.ravel(), 0., 0.],
                        rtol=2e-11, atol=2e-12)
        require(sol.success, "flow integration failed")
        return sol.y[:, -1]
    base = run(qs, end)
    qend = base[:16].reshape(4, 4)
    jac = np.empty((12, 12))
    dh = 2e-6
    for i in range(4):
        for a in range(3):
            plus = run(perturb(qs, i, a, dh), end)[:16].reshape(4, 4)
            minus = run(perturb(qs, i, a, -dh), end)[:16].reshape(4, 4)
            cols = []
            for j in range(4):
                relp = qm(plus[j], qc(qend[j]))
                relm = qm(minus[j], qc(qend[j]))
                cols.extend((relp[1:] - relm[1:]) / (2 * dh))
            jac[:, 3 * i + a] = cols
    sign, logjac = np.linalg.slogdet(jac)
    require(sign == 1, "flow orientation changed")
    jacerror = abs(logjac - base[16])
    rho_change = np.sum(fields * (qend - qs))
    lawerror = abs((base[16] + rho_change) - base[17])
    require(jacerror < 2e-7, "flow Jacobian/Liouville mismatch")
    require(lawerror < 2e-10, "flow true-density divergence mismatch")
    dmax = 30 / eps + (6 + 6 * beta) / np.sqrt(eps)
    require(abs(base[17]) <= dmax * end, "flow RN bound")
    back = run(qend, -end)[:16].reshape(4, 4)
    reverse_error = np.max(abs(back - qs))
    require(reverse_error < 2e-9, "flow inverse failed")
    return {"scope": "continuous four-SU2 conditional vMF fixture; not full Wilson Gibbs",
            "eps": eps, "beta": beta, "time": end,
            "jacobian_log_error": float(jacerror),
            "density_log_error": float(lawerror),
            "inverse_flow_error": float(reverse_error),
            "observed_log_RN": float(-base[17]), "proved_log_RN_bound": dmax * end}


def scalar_checks():
    cases = []
    for p in (0.5, 1., 1.25, 1.5, 1.75):
        # Slice u+v=s has length s on [0,1] and 2-s on [1,2].
        numerical = quad(lambda s: s ** (1 - p), 0, 1, epsabs=1e-10)[0]
        numerical += quad(lambda s: (2 - s) * s ** -p, 1, 2, epsabs=1e-10)[0]
        exact = 2 * math.log(2) if p == 1 else (2 ** (2 - p) - 2) / ((1 - p) * (2 - p))
        require(abs(numerical - exact) < 2e-10, "redundant uniform inverse integral")
        cases.append({"p": p, "Jp": exact, "error": abs(numerical - exact)})
    for p in (1.2, 1.5, 1.9):
        for delta in (1e-12, 1e-5, 0.2, 3.):
            theta, kp = 1 + delta, 11.3
            r = ((p - 1) * theta * kp / delta) ** (1 / p)
            value = r * delta + theta * kp * r ** (1 - p)
            formula = p * (p - 1) ** (1 / p - 1) * (theta * kp) ** (1 / p) * delta ** (1 - 1 / p)
            require(abs(value / formula - 1) < 2e-14, "SN4 optimum constant")
    return {"Jp": cases, "SN4_threshold_cases": 12,
            "p2_endpoint": "not integrated; divergent comparison moment is excluded"}


def main():
    RESULT["checks"]["geometry"] = geometry()
    RESULT["checks"]["pure_gauge_open_link"] = open_link_control()
    RESULT["checks"]["physical_one_cycle"] = []
    max_refinement = 0.
    for beta in (1., 3., 8., 16.):
        coarse = one_cycle(beta, 96)
        fine = one_cycle(beta, 160)
        n = min(len(coarse["q"]), len(fine["q"]))
        diff = max(abs(np.array(coarse["q"][:n]) - np.array(fine["q"][:n])))
        max_refinement = max(max_refinement, float(diff))
        require(diff < 2e-10, "one-cycle quadrature refinement failed")
        RESULT["checks"]["physical_one_cycle"].extend([coarse, fine])
    RESULT["checks"]["max_spectral_refinement_change"] = max_refinement
    RESULT["checks"]["ridge"] = ridge_checks()
    RESULT["checks"]["finite_flow"] = flow_check()
    RESULT["checks"]["scalar_interpolation"] = scalar_checks()
    RESULT["status"] = "PASS"
    RESULT["finished_utc"] = datetime.now(timezone.utc).isoformat()
    RESULT["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE / "CHECK-RESULT.json").write_text(json.dumps(RESULT, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"status": "PASS", "geometry_faces": 24576,
                      "continuous_physical_transfer_cases": 8,
                      "ridge_differential_cases": 96,
                      "pure_gauge_cases": 5,
                      "max_spectral_refinement_change": max_refinement,
                      "flow": RESULT["checks"]["finite_flow"],
                      "scope": RESULT["scope"]}, indent=2))


if __name__ == "__main__":
    main()
