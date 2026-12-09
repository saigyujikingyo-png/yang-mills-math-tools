#!/usr/bin/env python3
"""ETD40 dressed-vacuum checks: exact finite identities and floating diagnostics.

Every Wilson matrix here uses the complete trivalent SU(2) path-spin basis up
to the displayed numerical cutoff. Magnetic multipliers are continuous-group
operators obtained by exact fusion, not a finite-group approximation. Floating
cutoff comparisons are NOT an interval certificate for the infinite operator.
The analytic all-tail theorems live in DV1/DV2 and inherit SC6/SK1 explicitly.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import time
from pathlib import Path

import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh, expm_multiply
from scipy.special import ive
import sympy as sp
from sympy.physics.wigner import wigner_6j

HERE = Path(__file__).resolve().parent


def rho(mu):
    return 2.0 / (mu + 2.0 + np.sqrt(mu * mu + 4.0 * mu))


def gamma(mu):
    return np.sqrt(mu * mu + 4.0 * mu) / (2.0 * mu)


def theta_gaussian(alpha):
    mus, second, overlaps = [], [], []
    for mu in (3.0, 5.0):
        p = alpha + 0.5
        alpha_next = 0.5 + p / (1.0 + mu * p)
        mus.append(math.sqrt(2 * alpha / (p * (2 + mu * p))))
        second.append(math.sqrt(alpha / alpha_next) / (1 + mu * p))
        overlaps.append(2 * math.sqrt(alpha * gamma(mu)) / (alpha + gamma(mu)))
    lam = (rho(3) * rho(5)) ** 1.5
    ray_A = np.prod(mus) ** 3 / lam
    overlap_A = np.prod(overlaps) ** 3
    ray_G = (np.prod(second) ** 3 / lam**2) / ray_A
    overlap_G = overlap_A / ray_A
    q = rho(3) ** 2
    cert = (q + (1 - q) * (1 - overlap_G)) / ray_G
    return {
        "alpha": float(alpha), "A_Rayleigh_fraction": float(ray_A),
        "A_vacuum_overlap_squared": float(overlap_A),
        "G_Rayleigh_fraction": float(ray_G),
        "G_vacuum_overlap_squared": float(overlap_G),
        "G_full_deflation_upper": float(cert),
    }


def states(cutoff):
    return [(n, m, ell) for n in range(cutoff + 1)
            for m in range(cutoff + 1)
            for ell in range(abs(n-m), min(n+m, cutoff) + 1, 2)]


def fundamental(basis, pair):
    """Half-trace multiplication, via two trivalent intertwiners / 6j^2.

    pair=(0,2): Re U; pair=(1,2): Re V; pair=(0,1): Re(U V^-1).
    Doubled path spins are (n,m,ell). Only one orientation of each undirected
    matrix edge is generated; symmetric reverse entries are then inserted.
    """
    lookup = {s: i for i, s in enumerate(basis)}
    p, q = pair
    r = 3 - p - q
    rows, cols, vals = [], [], []
    for i, state in enumerate(basis):
        a, b, c = state[p], state[q], state[r]
        for db in (1, -1):
            target = list(state)
            target[p] += 1
            target[q] += db
            j = lookup.get(tuple(target))
            if j is None:
                continue
            if db == 1:
                num = ((a+b+c)//2 + 2) * ((a+b-c)//2 + 1)
                den2 = (a+1)*(a+2)*(b+1)*(b+2)
            else:
                num = ((a-b+c)//2 + 1) * ((-a+b+c)//2)
                den2 = (a+1)*(a+2)*b*(b+1)
            value = 0.5 * num / math.sqrt(den2)
            rows.extend((i, j)); cols.extend((j, i)); vals.extend((value, value))
    return sparse.coo_matrix((vals, (rows, cols)),
                             shape=(len(basis), len(basis))).tocsr()


def check_fusion():
    count = 0
    # Exact comparison of squared half-trace matrix entries with Racah's 6j.
    for a, c, b in states(5):
        for db in (1, -1):
            ap, bp = a+1, b+db
            if bp < 0 or not abs(ap-bp) <= c <= ap+bp:
                continue
            if db == 1:
                num = ((a+b+c)//2 + 2) * ((a+b-c)//2 + 1)
                den2 = (a+1)*(a+2)*(b+1)*(b+2)
            else:
                num = ((a-b+c)//2 + 1) * ((-a+b+c)//2)
                den2 = (a+1)*(a+2)*b*(b+1)
            elementary_sq = sp.Rational(num*num, 4*den2)
            w = wigner_6j(sp.Rational(a, 2), sp.Rational(b, 2),
                          sp.Rational(c, 2), sp.Rational(bp, 2),
                          sp.Rational(ap, 2), sp.Rational(1, 2))
            racah_sq = sp.Rational((a+1)*(b+1)*(ap+1)*(bp+1), 4) * w**4
            assert sp.simplify(elementary_sq-racah_sq) == 0
            count += 1
    basis = states(8)
    mats = [fundamental(basis, p) for p in ((0, 2), (1, 2), (0, 1))]
    interior = [i for i, s in enumerate(basis) if max(s) <= 4]
    err = 0.0
    for i in range(3):
        for j in range(i):
            comm = (mats[i]@mats[j]-mats[j]@mats[i])[:, interior]
            err = max(err, float(np.max(np.abs(comm.data))) if comm.nnz else 0.0)
    assert err < 2e-15
    return {"exact_Racah_squared_entry_checks": count,
            "three_interior_multiplication_commutators_max_error": err,
            "scope": "exact finite fusion identities plus floating interior commutators"}


def theta_wilson(beta, cutoff):
    basis = states(cutoff)
    size = len(basis)
    wu, wv, wc = [fundamental(basis, p) for p in ((0, 2), (1, 2), (0, 1))]
    eye = sparse.identity(size, format="csr")
    bmag = beta * (wu+wv-2*eye)
    c = ive(np.arange(cutoff+1)+1, beta) / ive(1, beta)
    labels = np.asarray(basis, dtype=int)
    sqrt_k = np.sqrt(c[labels[:,0]]**3 * c[labels[:,1]]**3 * c[labels[:,2]])

    def apply_G(v):
        x = sqrt_k*v
        return sqrt_k*expm_multiply(bmag, x, traceA=-2*beta*size)

    op = LinearOperator((size, size), matvec=apply_G, rmatvec=apply_G,
                        dtype=np.float64)
    seed = np.zeros(size); seed[0] = 1.0
    raw_local = apply_G(seed)
    local = raw_local / np.linalg.norm(raw_local)
    val, vec = eigsh(op, k=2, which="LA", tol=2e-11, maxiter=800, v0=local)
    order = np.argsort(val)[::-1]
    val, vec = val[order], vec[:, order]
    lam, q = float(val[0]), float(val[1]/val[0])
    omega = vec[:, 0]
    output = {"beta": beta, "cutoff": cutoff, "physical_basis_dimension": size,
              "Perron_float": lam, "second_ratio_float": q, "trials": {}}
    a = float(gamma(5)); cross = float((gamma(3)-gamma(5))/2)
    dressed_action = beta*((a+0.5)*(wu+wv) + cross*wc - (2*a+1+cross)*eye)
    raw_joint = sqrt_k*expm_multiply(dressed_action, seed,
                                     traceA=-beta*(2*a+1+cross)*size)
    joint = raw_joint/np.linalg.norm(raw_joint)
    for name, trial in (("one_exact_G_step", local), ("coupled_holonomy", joint)):
        ray = float(np.dot(trial, apply_G(trial))/lam)
        overlap = float(abs(np.dot(trial, omega))**2)
        bound = (q + (1-q)*(1-overlap))/ray
        m = labels[:,1]
        charge_mean2 = float(np.dot(trial*trial, m*(m+2))/beta)
        charge_zero = float(np.sum(trial[m == 0]**2))
        # True phase and fusion channels are never collapsed in this basis.
        output["trials"][name] = {
            "G_Rayleigh_fraction_float": ray,
            "G_vacuum_overlap_squared_float": overlap,
            "full_deflation_upper_float": float(bound),
            "partial_charge_Casimir_over_beta_float": charge_mean2,
            "partial_charge_zero_weight_float": charge_zero,
        }
        assert 0.999999*overlap <= ray <= 1+1e-10
        assert bound < 0.5
    output["scope"] = "continuous SU2 fusion; finite cutoff float diagnostic, not interval spectrum"
    return output


def planar_products(L, n, steps):
    j = np.arange(1, L+1)
    one = 4*np.sin(j*np.pi/(2*(L+1)))**2
    mu = one[:, None]+one[None, :]
    eps = 2*np.arcsinh(np.sqrt(mu)/2)
    logF = 1.5*np.log(-np.expm1(-4*n*eps)).sum()
    logR = 1.5*(np.log(-np.expm1(-4*n*eps))
                - np.log(-np.expm1(-(4*n+2*steps)*eps))).sum()
    F, R = float(np.exp(logF)), float(np.exp(logR))
    q = float(np.exp(-2*steps*eps[0,0]))
    cert = (q+(1-q)*(1-F))/R if R > 0 else math.inf
    return {"L": L, "dressing_steps": n, "propagation_steps": steps,
            "cold_vacuum_fidelity_squared": F, "cold_true_Rayleigh_fraction": R,
            "cold_physical_nonvacuum_ratio": q,
            "cold_full_deflation_upper": float(cert), "log_fidelity": float(logF),
            "log_Rayleigh": float(logR)}


def planar_uniform_bound():
    kappa = math.sqrt(2)*math.asinh(math.sqrt(2))
    a = 2*kappa  # n >= (L+1)/2.
    u = math.exp(-a/math.sqrt(2))
    loss = 1.5*(u/(1-u))**2/(1-math.exp(-a*math.sqrt(2)))
    F_lower = math.exp(-loss)
    q_upper = math.exp(-kappa*math.sqrt(2))
    cert_upper = (q_upper+(1-q_upper)*(1-F_lower))/F_lower
    assert cert_upper < 0.13
    return {"kappa": kappa, "fidelity_squared_uniform_lower": F_lower,
            "physical_ratio_uniform_upper": q_upper,
            "full_deflation_uniform_upper": cert_upper,
            "scope": "analytic bound, floating evaluation only; β→∞ at each fixed L"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-wilson", action="store_true")
    parser.add_argument("--beta", nargs="*", type=float, default=[1, 4, 16])
    args = parser.parse_args()
    started = time.time()
    report = {"versions": {"python": platform.python_version(), "numpy": np.__version__,
                            "scipy": scipy.__version__, "sympy": sp.__version__},
              "fusion_checks": check_fusion(),
              "theta_limit": {"Perron": float((rho(3)*rho(5))**1.5),
                              "full_physical_ratio": float(rho(3)**2),
                              "joint_a": float(gamma(5)),
                              "joint_cross": float((gamma(3)-gamma(5))/2),
                              "local_M_trial": theta_gaussian(0.5),
                              "scalar_near_optimal_trial": theta_gaussian(math.sqrt(gamma(3)*gamma(5)))} }
    print("fusion and theta analytic identities: PASS", flush=True)
    products = []
    bound = planar_uniform_bound()
    for L in (1, 2, 4, 8, 16, 32, 64, 128):
        n = math.ceil((L+1)/2)
        for trial_steps in (1, max(1, int(math.sqrt(L))), n):
            entry = planar_products(L, trial_steps, n)
            products.append(entry)
            if trial_steps == n:
                assert entry["cold_vacuum_fidelity_squared"] >= bound["fidelity_squared_uniform_lower"] - 1e-14
                assert entry["cold_full_deflation_upper"] <= bound["full_deflation_uniform_upper"] + 1e-14
    report["planar_uniform_bound"] = bound
    report["planar_full_mode_products"] = products
    print("planar full-mode products and uniform analytic bound: PASS", flush=True)
    wilson = []
    if not args.skip_wilson:
        for beta in args.beta:
            base = math.ceil(5*math.sqrt(beta)+6)
            for cutoff in (base, base+4):
                entry = theta_wilson(beta, cutoff)
                wilson.append(entry)
                print(f"actual theta beta={beta:g} R={cutoff} dim={entry['physical_basis_dimension']} "
                      f"lambda={entry['Perron_float']:.12g} q={entry['second_ratio_float']:.9g} "
                      f"local={entry['trials']['one_exact_G_step']['G_Rayleigh_fraction_float']:.9g} "
                      f"joint={entry['trials']['coupled_holonomy']['G_Rayleigh_fraction_float']:.9g}", flush=True)
            earlier, later = wilson[-2:]
            for key in ("Perron_float", "second_ratio_float"):
                assert abs(earlier[key]-later[key]) < 2e-7, (beta, key)
    report["actual_theta_numerical_diagnostics"] = wilson
    report["seconds"] = time.time()-started
    report["status"] = "PASS"
    report["limitations"] = ["No interval eigensolver or four-dimensional Gibbs sampling.",
        "Cutoff comparison alone is not a rigorous infinite-spin error certificate.",
        "Gaussian graph limits are inherited SC6/SK1/SK2, not new spectrum claims.",
        "Connected-planar theorem uses sequential fixed-graph cold then spatial limit."]
    (HERE/"CHECKS.json").write_text(json.dumps(report, indent=2)+"\n")
    print(f"ALL CHECKS PASS; seconds={report['seconds']:.3f}", flush=True)


if __name__ == "__main__":
    main()
