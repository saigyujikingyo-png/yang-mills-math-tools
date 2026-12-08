#!/usr/bin/env python3
"""ETD33-FC: exact finite certificates and continuous diagnostics.

No Wilson Gibbs simulation, interval arithmetic, or floating-point proof is
claimed. Exact results use fractions.Fraction. Diagnostics are deterministic.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json
import math
import platform
from datetime import datetime, timezone
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy
from scipy.special import ive
from numpy.polynomial.legendre import leggauss


def op(a):
    return float(np.linalg.svd(a, compute_uv=False)[0])


def mm(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def tr(a):
    return [list(row) for row in zip(*a)]


def sub(a, b):
    return [[a[i][j] - b[i][j] for j in range(len(a[0]))]
            for i in range(len(a))]


def scale(s, a):
    return [[s*x for x in row] for row in a]


def eye(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def psd2(a):
    assert a[0][1] == a[1][0]
    det = a[0][0]*a[1][1] - a[0][1]**2
    assert a[0][0] >= 0 and a[1][1] >= 0 and det >= 0
    return {"diagonal": [str(a[0][0]), str(a[1][1])],
            "determinant": str(det)}


def exact_lifted_chain():
    p = [F(1600, 160801), F(159201, 160801)]
    v = [F(40, 401), F(399, 401)]
    alpha, delta = F(99, 100), F(40, 401)
    tau = delta / alpha
    pi_projection = [[p[j] for j in range(2)] for _ in range(2)]
    qt = [[(1-tau)*p[j] + tau*int(i == j) for j in range(2)]
          for i in range(2)]
    qs = [[(p[j] + int(i == j))/2 for j in range(2)]
          for i in range(2)]
    r = [[F(49, 100), F(0)], [F(0), F(1, 10)]]
    states = [(x, s) for x in range(2) for s in (-1, 1)]
    actual_pi = [p[x]/2 for x, _ in states]
    pt = [[qt[x][y]*(1+alpha*s*t)/2 for y,t in states]
          for x,s in states]
    ps = [[(qs[x][y]+s*t*r[x][y])/2 for y,t in states]
          for x,s in states]
    comparisons = 0
    for matrix in (pt, ps):
        for row in matrix:
            assert all(a > 0 for a in row)
            assert sum(row) == 1
            comparisons += 5
        for j in range(4):
            assert sum(actual_pi[i]*matrix[i][j] for i in range(4)) == actual_pi[j]
            comparisons += 1
            for i in range(4):
                assert actual_pi[i]*matrix[i][j] == actual_pi[j]*matrix[j][i]
                comparisons += 1
    projection = [[v[i]*v[j] for j in range(2)] for i in range(2)]
    assert mm(projection, projection) == projection
    ident = eye(2)
    t = [[alpha*(projection[i][j] + tau*(ident[i][j]-projection[i][j]))
          for j in range(2)] for i in range(2)]
    tail = mm(sub(ident, projection), t)
    assert mm(tr(tail), tail) == scale(delta**2, sub(ident, projection))
    # Verify actual half-density conjugation of both physical odd channels.
    for i in range(2):
        for j in range(2):
            assert t[i][j] == v[i]*alpha*qt[i][j]/v[j]
    lam, theta = F(99, 100), p[0]
    reserve = sub(sub(ident, mm(tr(r), r)), [[F(0), F(0)], [F(0), lam]])
    reserve_cert = psd2(reserve)
    assert delta**2 == theta and delta**2 < 1-theta
    c = 2*v[0]*v[1]
    bound2 = 1-lam+lam*c*c
    q = F(9, 40)
    assert bound2 < q*q
    st = mm(r, t)
    residual = sub(scale(q*q, ident), mm(tr(st), st))
    residual_cert = psd2(residual)
    actual_norm = op(np.array([[float(z) for z in row] for row in st]))
    return {"status": "EXACT-FINITE-CERTIFICATE",
            "entry_row_stationarity_balance_checks": comparisons,
            "pi_bad": str(theta), "delta": str(delta), "lambda": str(lam),
            "c": str(c), "analytic_squared_bound": str(bound2),
            "norm_upper_certificate": str(q),
            "reserve_psd": reserve_cert, "composition_psd": residual_cert,
            "floating_norm_diagnostic_only": actual_norm,
            "small_bad_probability_does_not_control_frame":
                {"bad_probability": str(theta), "frame_supported_on_bad_theta": "1"}}


def exact_gaussian_controls():
    cases = 0
    for t in [F(1, 100), F(1, 10), F(1, 2), F(9, 10), F(99, 100)]:
        for n in range(1, 65):
            assert n * t**n <= t/(1-t)
            # This is the squared full Hermite tail versus the Fisher bound.
            assert t**n <= t/((1-t)*n)
            cases += 1
    return {"status": "EXACT-FINITE-CERTIFICATE",
            "rational_hermite_tail_comparisons": cases,
            "analytic_scope": "Gaussian control only; no uniform rho->1 gap"}


def exact_one_sided_counterexample():
    alpha = F(4, 5)
    # Inputs are low and high odd modes; outputs low and auxiliary odd mode.
    t = [[F(0), alpha/2], [F(0), F(0)]]
    p = [[F(1), F(0)], [F(0), F(0)]]
    assert mm(mm(p, t), p) == [[F(0), F(0)], [F(0), F(0)]]
    assert mm(sub(eye(2), p), t) == [[F(0), F(0)], [F(0), F(0)]]
    assert mm(tr(t), t) == [[F(0), F(0)], [F(0), alpha**2/4]]
    return {"status": "EXACT-FINITE-CERTIFICATE",
            "strictly_positive_circle_density_alpha": str(alpha),
            "core_norm": "0", "output_tail": "0",
            "actual_odd_norm": str(alpha/2), "required_input_tail": str(alpha/2)}


def exact_sharp_projection():
    cases = 0
    for j in range(1, 9):
        parameter = F(j, 10)
        r = (1-parameter**2)/(1+parameter**2)
        b = 2*parameter/(1+parameter**2)
        assert r*r+b*b == 1
        v = [[r], [b]]
        e = mm(v, tr(v))
        for k in range(1, j+1):
            input_parameter = F(k, 20)
            q = (1-input_parameter**2)/(1+input_parameter**2)
            delta = 2*input_parameter/(1+input_parameter**2)
            assert q*q+delta*delta == 1 and delta <= b
            u = [[q], [delta]]
            c = r*q+b*delta
            eu = mm(e, u)
            assert mm(tr(eu), eu)[0][0] == c*c
            assert c <= 1
            cases += 1
    return {"status": "EXACT-FINITE-CERTIFICATE",
            "sharp_rational_projection_cases": cases,
            "scope": "FC5 concentration constant is attained in two dimensions"}


def continuous_pair_diagnostics():
    n = 128
    x = 2*np.pi*np.arange(n)/n
    xx, yy = x[:, None], x[None, :]
    rows = []
    for aa, bb, cc in [(0.4, 0.2, 0.7), (2., -1., 1.5), (7., 3., 5.)]:
        action = aa*np.cos(xx)+bb*np.cos(yy)+cc*np.cos(xx-yy)
        w = np.exp(action-np.max(action))
        joint = w/np.sum(w)
        px, py = np.sum(joint, axis=1), np.sum(joint, axis=0)
        cond = joint/px[:, None]
        score = -aa*np.sin(xx)-cc*np.sin(xx-yy)
        marginal_score = np.sum(cond*score, axis=1)
        conditional_score = score-marginal_score[:, None]
        irow = np.sum(cond*conditional_score**2, axis=1)
        ih = np.sum(cond*(score-.5*marginal_score[:, None])**2, axis=1)
        assert np.max(np.abs(ih-irow-.25*marginal_score**2)) < 2e-12
        j = np.sum(joint*irow[:, None], axis=0)/py
        r = np.sum(joint*conditional_score**2, axis=0)/py
        jh = np.sum(joint*ih[:, None], axis=0)/py
        rh = np.sum(joint*(score-.5*marginal_score[:, None])**2, axis=0)/py
        kernel = joint/np.sqrt(px[:, None]*py[None, :])
        dc = kernel*conditional_score
        dh = kernel*(score-.5*marginal_score[:, None])
        norm_c2, norm_h2 = op(dc)**2, op(dh)**2
        c_c, c_h = min(np.max(j), np.max(r)), min(np.max(jh), np.max(rh))
        assert norm_c2 <= c_c+2e-10
        assert norm_h2 <= c_h+2e-10
        assert abs(op(kernel)-1) < 2e-12
        assert np.max(np.abs(dc@np.sqrt(py))) < 2e-13
        assert np.max(np.abs(dh@np.sqrt(py)-.5*np.sqrt(px)*marginal_score)) < 2e-13
        f = (np.cos(x)+.4*np.sin(2*x))/1.4
        mean_i = float(np.sum(px*irow))
        mean_ih = float(np.sum(px*ih))
        bounded_energy = float(np.linalg.norm(dc@(np.sqrt(py)*f))**2)
        bounded_half_energy = float(np.linalg.norm(dh@(np.sqrt(py)*f))**2)
        assert bounded_energy <= mean_i+1e-12
        assert bounded_half_energy <= mean_ih+1e-12
        tails = []
        for cutoff in (1, 3, 7):
            modes = np.arange(-cutoff, cutoff+1)
            frame = np.exp(1j*x[:, None]*modes[None, :])/np.sqrt(n)
            proj = frame@frame.conj().T
            tail2 = op(kernel-proj@kernel)**2
            budget = c_h/(cutoff+1)**2
            assert tail2 <= budget+3e-10
            tails.append({"cutoff": cutoff, "squared_tail": tail2,
                          "Fisher_squared_bound": float(budget)})
        # The reverse channel uses the other actual marginal and y-score.
        yscore = -bb*np.sin(yy)+cc*np.sin(xx-yy)
        ymarginal = np.sum(joint*yscore, axis=0)/py
        yhrow = np.sum(joint*(yscore-.5*ymarginal[None, :])**2, axis=0)/py
        yj = np.sum(joint*yhrow[None, :], axis=1)/px
        yr = np.sum(joint*(yscore-.5*ymarginal[None, :])**2, axis=1)/px
        c_y = min(np.max(yj), np.max(yr))
        dyhalf = kernel.T*(yscore-.5*ymarginal[None, :]).T
        assert op(dyhalf)**2 <= c_y+2e-10
        rows.append({"parameters": [aa, bb, cc], "mean_conditional_fisher": mean_i,
                     "conditional_operator_derivative_squared": norm_c2,
                     "conditional_reverse_budget": float(c_c),
                     "half_operator_derivative_squared": norm_h2,
                     "half_reverse_budget": float(c_h),
                     "adjoint_half_budget": float(c_y),
                     "bounded_source_energy": bounded_energy,
                     "bounded_source_half_energy": bounded_half_energy,
                     "mean_half_budget": mean_ih, "tails": tails})
    return {"status": "NUMERICAL-DIAGNOSTIC", "grid": n,
            "law": "nonuniform continuous U(1) pair; deterministic quadrature",
            "cases": rows}


def rare_mode_diagnostics():
    points = 8192
    theta = 2*np.pi*np.arange(points)/points
    output = []
    for n in (3, 5, 9, 17, 33, 65):
        eta, p, delta = float(n*n), float(F(1, n**4)), float(F(1, n))
        a = float(ive(1, eta)/ive(0, eta))
        h = np.exp(eta*(np.cos(theta)-1))/ive(0, eta)
        assert abs(np.mean(h)-1) < 2e-11
        density = delta+(1-delta)*h/p
        derivative = -(1-delta)*n*eta*np.sin(theta)*h/p
        actual_i1 = p*np.mean(derivative**2/density)
        average_i = p*actual_i1
        analytic_bound = (1-delta)*a
        assert average_i <= analytic_bound+2e-10
        assert analytic_bound <= 1
        eigenvalue = (1-delta)*a
        output.append({"n": n, "rare_mass": p, "eta": eta,
                       "mean_fisher_quadrature": float(average_i),
                       "analytic_mean_fisher_upper": analytic_bound,
                       "odd_eigenvalue": eigenvalue,
                       "output_dirichlet_energy": n*n*eigenvalue**2,
                       "normalized_source_sup": math.sqrt(2/p)})
    assert output[-1]["odd_eigenvalue"] > .98
    assert output[-1]["output_dirichlet_energy"] > 4000
    return {"status": "NUMERICAL-DIAGNOSTIC", "angular_points": points,
            "cases": output}


def su2_rare_budget_diagnostics():
    # Hopf coordinates: t=|z1|^2 uniform; angle uniform; psi2 integrates out.
    z, wz = leggauss(96)
    t, wt = (z+1)/2, wz/2
    n = 5
    angle = 2*np.pi*np.arange(n*512)/(n*512)
    rr = t[:, None]**(n/2)*np.cos(n*angle)[None, :]
    grad_r2 = n*n*(t[:, None]**(n-1)-rr*rr)
    assert np.min(grad_r2) > -1e-13
    alpha, delta = .95, .02
    cases = []
    for k in (2., 8., 32., 128.):
        w = np.tanh(k*rr)
        w2 = float(wt@np.mean(w*w, axis=1))
        energy = float(wt@np.mean(k*k*(1-w*w)**2*grad_r2, axis=1))
        coefficient = (1-delta)*alpha*alpha*w2*energy/(1-alpha)
        p = min(.5, 1/coefficient)
        max_low = 0.
        for degree in range(4):
            moment = np.mean(w*np.exp(1j*degree*angle)[None, :], axis=1)
            max_low = max(max_low, float(np.max(np.abs(moment))))
        assert max_low < 2e-14
        assert p*coefficient <= 1+1e-14
        cases.append({"K": k, "w_squared_norm": w2,
                      "gradient_energy": energy, "chosen_rare_mass": p,
                      "mean_fisher_bound_diagnostic": p*coefficient,
                      "odd_eigenvalue": (1-delta)*alpha*w2,
                      "max_low_phase_moment": max_low})
    return {"status": "NUMERICAL-DIAGNOSTIC", "group": "continuous SU(2)",
            "odd_phase_frequency": n, "radial_quadrature": 96,
            "angular_points": n*512, "cases": cases}


def projection_and_completion_diagnostics():
    rng = np.random.default_rng(33082026)
    completion_cases, concentration_cases, nontrivial_completion_cases = 0, 0, 0
    min_completion_slack, max_concentration_excess = math.inf, -math.inf
    for dimension in (4, 7, 10):
        for _ in range(24):
            ux, _ = np.linalg.qr(rng.normal(size=(dimension, dimension)))
            uy, _ = np.linalg.qr(rng.normal(size=(dimension, dimension)))
            rank = dimension//2
            core = rng.normal(size=(rank, rank))
            core *= .7/op(core)
            blocks = .035*rng.normal(size=(dimension, dimension))/math.sqrt(dimension)
            blocks[:rank, :rank] = core
            a = ux@blocks@uy.T
            assert op(a) < 1
            px = ux[:, :rank]@ux[:, :rank].T
            py = uy[:, :rank]@uy[:, :rank].T
            q = op(px@a@py)
            ex = op((np.eye(dimension)-px)@a)
            ey = op(a@(np.eye(dimension)-py))
            rhs = min(1., q*q+ex*ex+ey*ey)
            slack = rhs-op(a)**2
            assert slack > -2e-12
            if rhs < 1:
                nontrivial_completion_cases += 1
            min_completion_slack = min(min_completion_slack, slack)
            completion_cases += 1
    assert nontrivial_completion_cases == completion_cases
    for _ in range(120):
        dimension, rank, bad_count = 9, 3, 2
        u, _ = np.linalg.qr(rng.normal(size=(dimension, dimension)))
        p = u[:, :rank]@u[:, :rank].T
        e = np.diag([1.]*bad_count+[0.]*(dimension-bad_count))
        theta = min(1., op(e@p)**2)
        delta = .7*math.sqrt(1-theta)
        c = math.sqrt(theta*(1-delta*delta))+math.sqrt(1-theta)*delta
        for _ in range(12):
            g = u[:, :rank]@rng.normal(size=rank)
            h = u[:, rank:]@rng.normal(size=dimension-rank)
            g, h = g/np.linalg.norm(g), h/np.linalg.norm(h)
            t = rng.random()*delta
            vector = math.sqrt(1-t*t)*g+t*h
            excess = np.linalg.norm(e@vector)-c
            assert excess <= 2e-12
            max_concentration_excess = max(max_concentration_excess, excess)
            concentration_cases += 1
    return {"status": "NUMERICAL-DIAGNOSTIC",
            "two_endpoint_completion_cases": completion_cases,
            "nontrivial_completion_bounds_below_one": nontrivial_completion_cases,
            "minimum_squared_norm_bound_slack": min_completion_slack,
            "projection_concentration_cases": concentration_cases,
            "maximum_concentration_excess": max_concentration_excess}


def main():
    result = {"packet": "ETD33-FC-ACTUAL-SOURCE-COMPLETION",
              "run_utc": datetime.now(timezone.utc).isoformat(),
              "python": platform.python_version(),
              "numpy": np.__version__, "scipy": scipy.__version__,
              "scope": "exact finite certificates plus deterministic continuous diagnostics; physical gap OPEN"}
    checks = [("lifted_chain", exact_lifted_chain),
              ("gaussian_control", exact_gaussian_controls),
              ("one_sided_counterexample", exact_one_sided_counterexample),
              ("sharp_projection", exact_sharp_projection),
              ("continuous_pair", continuous_pair_diagnostics),
              ("rare_modes", rare_mode_diagnostics),
              ("su2_rare_budget", su2_rare_budget_diagnostics),
              ("projection_completion", projection_and_completion_diagnostics)]
    for name, function in checks:
        result[name] = function()
        print(f"PASS {name}: {result[name]['status']}", flush=True)
    result["passed"] = True
    target = Path(__file__).with_name("checks.json")
    target.write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n")
    print(json.dumps({"passed": True, "output": str(target),
                      "exact_chain_norm_upper": result["lifted_chain"]["norm_upper_certificate"],
                      "continuous_pair_cases": len(result["continuous_pair"]["cases"]),
                      "rare_frequency_max": result["rare_modes"]["cases"][-1]["n"],
                      "projection_cases": result["projection_completion"]["projection_concentration_cases"]},
                     indent=2))


if __name__ == "__main__":
    main()
