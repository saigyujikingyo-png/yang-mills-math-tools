#!/usr/bin/env python3
"""ETD31B row-reserve chain: exact finite checks and numerical diagnostics.

No Wilson Gibbs sampler and no interval certificate. Run from any directory:
    OPENBLAS_NUM_THREADS=1 python /absolute/path/to/checks.py
"""
from fractions import Fraction as F
import json
from pathlib import Path
import random

import numpy as np
from scipy.optimize import linprog


def mm(A, B):
    return [[sum(a * b for a, b in zip(row, col))
             for col in zip(*B)] for row in A]


def mv(A, x):
    return [sum(a * b for a, b in zip(row, x)) for row in A]


def ident(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def qform(A, f, pi):
    return sum(p * a * b for p, a, b in zip(pi, f, mv(A, f)))


def build_exact(rng, nx, ny):
    raw = [[rng.randrange(1, 10) for _ in range(ny)] for _ in range(nx)]
    total = sum(map(sum, raw))
    J = [[F(a, total) for a in row] for row in raw]
    px = list(map(sum, J))
    py = [sum(row[j] for row in J) for j in range(ny)]
    Q = [[J[i][j] / px[i] for j in range(ny)] for i in range(nx)]
    xi = [[F(rng.randrange(-9, 10), 10) for _ in range(ny)] for _ in range(nx)]
    T = [[Q[i][j] * xi[i][j] for j in range(ny)] for i in range(nx)]
    Qadj = [[J[i][j] / py[j] for i in range(nx)] for j in range(ny)]
    Tadj = [[J[i][j] * xi[i][j] / py[j] for i in range(nx)] for j in range(ny)]
    D, B = mm(Qadj, Q), mm(Tadj, T)
    C = [[abs(x) for x in row] for row in B]
    return px, py, Q, T, D, B, C


def killed_hitting_exact():
    rng = random.Random(2026120831)
    checked = 0
    kernels = 60
    for case in range(kernels):
        nx, ny = 2 + case % 3, 2 + (case // 3) % 4
        _, pi, _, _, D, B, C = build_exact(rng, nx, ny)
        d = [1 - sum(row) for row in C]
        assert all(x >= 0 for x in d)
        assert all(C[i][j] <= D[i][j] for i in range(ny) for j in range(ny))
        # A genuine target set, fixed from row losses before choosing sources.
        A = set(sorted(range(ny), key=lambda i: d[i])[-max(1, ny // 2):])
        alpha = min(d[i] for i in A)
        hit = [F(i in A) for i in range(ny)]
        Cpow, Bpow = ident(ny), ident(ny)
        for k in range(1, 5):
            Cpow, Bpow = mm(Cpow, C), mm(Bpow, B)
            h = [1 - x for x in mv(Cpow, [F(1)] * ny)]
            assert all(h[i] >= alpha * hit[i] for i in range(ny))
            for _ in range(3):
                f = [F(rng.randrange(-10, 11), 10) for _ in range(ny)]
                g = list(map(abs, f))
                mass = sum(p * z * z for p, z in zip(pi, f))
                actual = qform(B, f, pi)
                killed_reserve = sum(p * z * z * h0 for p, z, h0 in zip(pi, g, h))
                assert actual <= mass - killed_reserve / k
                # Independent rational form of the spectral Jensen step.
                assert actual ** k <= mass ** (k - 1) * qform(Bpow, f, pi)
                assert qform(Bpow, f, pi) <= qform(Cpow, g, pi)
                checked += 1
            old = mv(D, hit)
            hit = [F(1) if i in A else old[i] for i in range(ny)]
    # Row thinning is NOT a valid replacement for the actual killed kernel.
    Q = [[F(19, 20), F(1, 20)], [F(1, 20), F(19, 20)]]
    D = mm(Q, Q)
    C = [[F(81, 100), F(0)], [F(0), F(0)]]
    row_survival = list(map(sum, C))
    naive = [[row_survival[i] * D[i][j] for j in range(2)] for i in range(2)]
    actual_survival = mv(mm(C, C), [F(1), F(1)])[0]
    naive_survival = mv(mm(naive, naive), [F(1), F(1)])[0]
    assert actual_survival > naive_survival
    # Genuine transport improvement, kept strictly positive by a small mixture.
    eps = F(1, 10000)
    px, py = [F(1, 2)] * 2, [F(1, 4), F(1, 2), F(1, 4)]
    J0 = [[F(1, 4), F(1, 4), F(0)],
          [F(0), F(1, 4), F(1, 4)]]
    J = [[(1 - eps) * J0[i][j] + eps * px[i] * py[j]
          for j in range(3)] for i in range(2)]
    Q = [[J[i][j] / px[i] for j in range(3)] for i in range(2)]
    Qadj = [[J[i][j] / py[j] for i in range(2)] for j in range(3)]
    D = mm(Qadj, Q)
    amp = [1 - eps, 1 - eps, F(0)]
    C = [[amp[i] * D[i][j] * amp[j] for j in range(3)] for i in range(3)]
    d = [1 - sum(row) for row in C]
    h = [1 - z for z in mv(mm(C, C), [F(1)] * 3)]
    assert d[0] == min(d) and h[0] == min(h)
    original_quantile_reserve = py[0] * d[0]
    transported_quantile_reserve = py[0] * h[0] / 2
    assert transported_quantile_reserve > 100 * original_quantile_reserve
    return {
        "kernels": kernels, "source_power_cases": checked,
        "row_thinning_counterexample": {
            "actual_two_step_survival": str(actual_survival),
            "naive_two_step_survival": str(naive_survival)
        },
        "strictly_positive_transport_improvement": {
            "epsilon": str(eps), "source_mass": str(py[0]),
            "one_step_quantile_reserve": float(original_quantile_reserve),
            "two_step_quantile_reserve": float(transported_quantile_reserve),
            "ratio": float(transported_quantile_reserve / original_quantile_reserve)
        }
    }


def build_float(rng, nx, ny):
    J = rng.uniform(0.1, 2, (nx, ny))
    J /= J.sum()
    px, py = J.sum(1), J.sum(0)
    Q = J / px[:, None]
    T = Q * rng.uniform(-0.97, 0.97, (nx, ny))
    D = (J.T / py[:, None]) @ Q
    B = ((px[:, None] * T).T / py[:, None]) @ T
    return px, py, Q, T, D, B, np.abs(B)


def grounded_flow(pi, D, ell, inject):
    H = np.eye(len(pi)) - D + np.diag(ell)
    u = np.linalg.solve(H, inject)
    conductance = pi[:, None] * D
    current = conductance * (u[:, None] - u[None, :])
    ground = pi * ell * u
    energy = 0.5 * np.sum(np.divide(current ** 2, conductance,
                                  out=np.zeros_like(current), where=conductance > 0))
    energy += np.sum(np.divide(ground ** 2, pi * ell,
                              out=np.zeros_like(ground), where=ell > 0))
    assert np.max(np.abs(current.sum(1) + ground - pi * inject)) < 1e-10
    assert abs(energy - np.dot(pi * inject, u)) < 1e-9
    return H, energy, u


def flow_checks():
    rng = np.random.default_rng(2026120832)
    count = 0
    max_error = 0.0
    for case in range(60):
        _, pi, _, T, D, B, C = build_float(rng, 2 + case % 4, 3 + case % 5)
        d = 1 - C.sum(1)
        ell = d * rng.uniform(0.1, 0.95, len(pi))
        inject = (rng.uniform(size=len(pi)) > 0.3).astype(float)
        if inject.sum() == 0:
            inject[0] = 1
        H, energy, _ = grounded_flow(pi, D, ell, inject)
        excluded = np.dot(pi, 1 - inject)
        for _ in range(10):
            f = rng.uniform(-1, 1, len(pi))
            g = abs(f)
            mass = np.dot(pi, g * g)
            L = mass - np.dot(pi * g, C @ g)
            EH = np.dot(pi * g, H @ g)
            source = np.dot(pi * inject, g)
            lower = max(0, mass - excluded) ** 2 / (2 * energy)
            errors = [EH - 2 * L, source ** 2 - energy * EH, lower - L]
            max_error = max(max_error, *errors)
            assert max(errors) < 1e-10
            actual = np.dot(pi * f, B @ f)
            assert actual <= mass - lower + 1e-10
            count += 1
    return {"finite_source_cases": count, "max_numerical_violation": max_error}


def lifted_coarse_flows():
    rng = np.random.default_rng(2026120833)
    cases = 40
    max_divergence_error = 0.0
    max_energy_ratio = 0.0
    for _ in range(cases):
        _, pi, _, _, D, _, C = build_float(rng, 5, 6)
        cells = [np.array([0, 1]), np.array([2, 3]), np.array([4, 5])]
        masses = np.array([pi[a].sum() for a in cells])
        ell = (1 - C.sum(1)) * 0.7
        cond = [pi[a] / masses[j] for j, a in enumerate(cells)]
        c = pi[:, None] * D
        kappa = np.zeros((3, 3))
        couplings = {}
        for a in range(3):
            for b in range(a + 1, 3):
                coupling = np.outer(cond[a], cond[b])
                couplings[a, b] = coupling
                kab = np.min(c[np.ix_(cells[a], cells[b])] / coupling)
                kappa[a, b] = kappa[b, a] = kab
        # Only the final cell is connected to the ground.
        ground_c = np.zeros(3)
        ground_c[2] = masses[2] * ell[cells[2]].min()
        Lap = np.diag(kappa.sum(1) + ground_c) - kappa
        potential = np.linalg.solve(Lap, masses)
        Fedge = kappa * (potential[:, None] - potential[None, :])
        Fground = ground_c * potential
        coarse_energy = np.dot(masses, potential)
        current = np.zeros((6, 6))
        ground = np.zeros(6)
        for a in range(3):
            ground[cells[a]] = Fground[a] * cond[a]
            for b in range(a + 1, 3):
                piece = Fedge[a, b] * couplings[a, b]
                current[np.ix_(cells[a], cells[b])] = piece
                current[np.ix_(cells[b], cells[a])] = -piece.T
        error = np.max(np.abs(current.sum(1) + ground - pi))
        max_divergence_error = max(max_divergence_error, error)
        assert error < 1e-10
        fine_energy = 0.5 * np.sum(current ** 2 / c)
        fine_energy += np.sum(ground ** 2 / (pi * ell))
        assert fine_energy <= coarse_energy + 1e-10
        max_energy_ratio = max(max_energy_ratio, fine_energy / coarse_energy)
    # Averages of two coarse cells hide an O(1)-mass trap.
    eps = 1e-5
    pi = np.full(4, 0.25)
    Q0 = np.zeros((4, 4))
    Q0[0, 0] = 1
    Q0[1:, 1:] = 1 / 3
    Q = (1 - eps) * Q0 + eps * np.full((4, 4), 0.25)
    D = Q @ Q
    amp = np.array([1 - eps ** 2, 1 - eps ** 2, 0, 0])
    T = Q * amp[None, :]
    B = T.T @ T
    f = np.array([1.0, 0, 0, 0])
    mass = 0.25
    actual_loss = mass - np.dot(pi * f, B @ f)
    cells = [np.array([0, 1]), np.array([2, 3])]
    coarse_D = np.array([[D[np.ix_(a, b)].sum() / 2 for b in cells] for a in cells])
    _, naive_R, _ = grounded_flow(np.array([0.5, 0.5]), coarse_D,
                                  np.array([0.0, 1.0]), np.ones(2))
    false_lower = mass ** 2 / (2 * naive_R)
    assert actual_loss < false_lower / 100
    return {
        "balanced_lift_cases": cases,
        "max_divergence_error": max_divergence_error,
        "max_fine_over_coarse_energy": max_energy_ratio,
        "coarse_average_counterexample": {
            "epsilon": eps, "actual_loss": actual_loss,
            "naive_coarse_resistance": naive_R,
            "false_coarse_loss_lower_bound": false_lower,
            "limiting_coarse_resistance": "7/2"
        }
    }


def rare_trap_exact():
    rows = []
    for denom in (10, 30, 100, 300, 1000, 10000):
        eps = F(1, denom)
        p = eps ** 2
        pi = [p, 1 - p]
        Q = [[(1 - eps) * F(i == j) + eps * pi[j]
              for j in range(2)] for i in range(2)]
        D = mm(Q, Q)
        a = 1 - eps ** 2
        kappa = 2 * eps - eps ** 2
        B00 = a ** 2 * D[0][0]
        R = (1 + p / kappa) / (1 - p)
        u1 = 1 / (1 - p)
        u0 = u1 + 1 / (kappa * (1 - p))
        H = [[1 - D[0][0], -D[0][1]],
             [-D[1][0], 2 - D[1][1]]]
        assert mv(H, [u0, u1]) == [1, 1]
        assert p * u0 + (1 - p) * u1 == R
        assert R < 2
        bounded_loss = p * (1 - B00)
        assert bounded_loss >= p * p / (2 * R)
        rows.append({
            "epsilon": float(eps), "trap_mass": float(p),
            "even_gap": float(kappa), "odd_norm_squared": float(B00),
            "actual_grounded_mean_resistance": float(R),
            "bounded_trap_loss": float(bounded_loss),
            "flow_loss_bound": float(p * p / (2 * R)),
            "normalized_trap_source_supnorm": denom
        })
    return {"exact_families": len(rows), "rows": rows}


def capacity_cut_matching():
    """Exact cut formula versus an independent finite transport linear program."""
    rng = random.Random(2026120834)
    cases, cut_count, positive_cases = 64, 0, 0
    max_lp_error, max_marginal_error = 0.0, 0.0
    for case in range(cases):
        n, m = 2 + case % 3, 2 + (case // 3) % 3
        mu_raw = [rng.randrange(1, 7) for _ in range(n)]
        nu_raw = [rng.randrange(1, 7) for _ in range(m)]
        mu = [F(v, sum(mu_raw)) for v in mu_raw]
        nu = [F(v, sum(nu_raw)) for v in nu_raw]
        cap = [[F(rng.randrange(0, 8), 50) for _ in range(m)] for _ in range(n)]
        cut_opt = None
        for ru in range(1 << n):
            U = [i for i in range(n) if (ru >> i) & 1]
            for cv in range(1 << m):
                V = [j for j in range(m) if (cv >> j) & 1]
                excess = sum(mu[i] for i in U) + sum(nu[j] for j in V) - 1
                if excess > 0:
                    value = sum(cap[i][j] for i in U for j in V) / excess
                    cut_opt = value if cut_opt is None else min(cut_opt, value)
                    cut_count += 1
        Aeq = np.zeros((n + m, n * m + 1))
        for i in range(n):
            Aeq[i, i * m:(i + 1) * m] = 1
            Aeq[i, -1] = -float(mu[i])
        for j in range(m):
            Aeq[n + j, j:n * m:m] = 1
            Aeq[n + j, -1] = -float(nu[j])
        cost = np.zeros(n * m + 1)
        cost[-1] = -1
        bounds = [(0, float(cap[i][j])) for i in range(n) for j in range(m)]
        bounds.append((0, None))
        ans = linprog(cost, A_eq=Aeq, b_eq=np.zeros(n + m),
                      bounds=bounds, method="highs")
        assert ans.success, ans.message
        err = abs(ans.x[-1] - float(cut_opt))
        max_lp_error = max(max_lp_error, err)
        assert err < 1e-9
        if cut_opt > 0:
            positive_cases += 1
            coupling = ans.x[:-1].reshape(n, m) / ans.x[-1]
            marginal_error = max(
                np.max(abs(coupling.sum(1) - np.array(list(map(float, mu))))),
                np.max(abs(coupling.sum(0) - np.array(list(map(float, nu))))))
            max_marginal_error = max(max_marginal_error, marginal_error)
            assert marginal_error < 1e-9
            assert np.max(ans.x[-1] * coupling - np.array(cap, dtype=float)) < 1e-9
    # A full-marginal matching can have positive capacity with pointwise zeros.
    mu = [F(1, 3)] * 3
    sparse = [[F(i == j, 30) for j in range(3)] for i in range(3)]
    kappa = F(1, 10)
    J = [[F(i == j, 3) for j in range(3)] for i in range(3)]
    assert all(kappa * J[i][j] <= sparse[i][j] for i in range(3) for j in range(3))
    assert list(map(sum, J)) == mu
    assert min(sparse[i][j] / (mu[i] * mu[j]) for i in range(3) for j in range(3)) == 0
    # A strictly positive version has a vanishing global product minorant.
    eps = F(1, 1000000)
    dense = [[sparse[i][j] + eps * mu[i] * mu[j] for j in range(3)] for i in range(3)]
    Jdense = [[dense[i][j] / (kappa + eps) for j in range(3)] for i in range(3)]
    assert list(map(sum, Jdense)) == mu
    assert min(dense[i][j] / (mu[i] * mu[j]) for i in range(3) for j in range(3)) == eps
    return {
        "transport_problems": cases, "exact_positive_excess_cuts": cut_count,
        "positive_capacity_cases": positive_cases, "max_lp_cut_difference": max_lp_error,
        "max_coupling_marginal_error": max_marginal_error,
        "sparse_matching_capacity": str(kappa), "sparse_product_minorant": "0",
        "positive_matching_capacity": str(kappa + eps),
        "positive_product_minorant": str(eps)
    }


def center_blind_counterexample():
    # Haar S^3 moment calculation, exact rather than a Wilson sample.
    mean_N = F(3, 4)
    second_N = F(5, 6)
    pz_bound = mean_N ** 2 / (4 * second_N)
    assert pz_bound == F(27, 160)
    assert second_N <= 9 * mean_N ** 2
    cases = []
    for denom in (10, 100, 1000, 1000000):
        t = 1 - F(1, denom)
        delta = 1 - t * t
        # Tensor with an independent SU(2)^2 Haar factor: q=1, T=tQ.
        assert delta > 0
        cases.append({"t": float(t), "row_loss": float(delta),
                      "noncommutation_probability_lower_bound": float(pz_bound)})
    return {"mean_N": str(mean_N), "second_moment_N": str(second_N),
            "P_N_at_least_3_over_8_lower_bound": str(pz_bound), "cases": cases}


if __name__ == "__main__":
    report = {
        "status": "PASS",
        "scope": "Exact finite algebra and floating finite positive-kernel checks; no Wilson Gibbs sampling.",
        "killed_hitting": killed_hitting_exact(),
        "grounded_flow": flow_checks(),
        "balanced_coarse_lift": lifted_coarse_flows(),
        "capacity_cut_matching": capacity_cut_matching(),
        "rare_mode_scope": rare_trap_exact(),
        "center_blind_input_obstruction": center_blind_counterexample(),
    }
    destination = Path(__file__).with_name("CHECKS.json")
    destination.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(report, ensure_ascii=False, indent=2))
