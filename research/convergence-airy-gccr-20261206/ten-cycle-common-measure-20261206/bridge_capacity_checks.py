#!/usr/bin/env python3
"""Exact finite controls for ETD BC1--BC3.  Standard library only.

No Monte Carlo, fitted kernel, continuum claim, or floating-point certificate.
All assertions use fractions; floats in the output are labelled diagnostics.
"""
from fractions import Fraction as F
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("Exact certificate requires assertions; run Python without -O.")


def matvec(A, x):
    return [sum((a*b for a, b in zip(row, x)), F(0)) for row in A]


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), F(0))


def quadratic(A, x):
    return dot(x, matvec(A, x))


def diag_minus(a, A):
    return [[(a if i == j else 0)-v for j, v in enumerate(row)]
            for i, row in enumerate(A)]


def positive_definite_ldl(A):
    """Exact LDL pivots; only called on matrices expected strictly PD."""
    n = len(A)
    L = [[F(i == j) for j in range(n)] for i in range(n)]
    d = []
    for j in range(n):
        pivot = A[j][j]-sum((L[j][k]**2*d[k] for k in range(j)), F(0))
        assert pivot > 0, (j, pivot)
        d.append(pivot)
        for i in range(j+1, n):
            L[i][j] = (A[i][j]-sum(
                (L[i][k]*L[j][k]*d[k] for k in range(j)), F(0)))/pivot
    return d


def center_lift(P, B):
    n = len(P)
    A = [[(P[i//2][j//2] + (-1)**((i % 2)+(j % 2))*B[i//2][j//2])/2
          for j in range(2*n)] for i in range(2*n)]
    assert all(v > 0 for row in A for v in row)
    positive_definite_ldl(A)
    for i in range(n):
        for j in range(n):
            assert A[2*i][2*j]+A[2*i][2*j+1] == P[i][j]
            assert A[2*i][2*j]-A[2*i][2*j+1] == B[i][j]
    return A


def tensor(A, B):
    return [[a*b for a in row_a for b in row_b] for row_a in A for row_b in B]


def conductance_certificate(pi, c, g, paths):
    """One simple path per state, ground is -1; resistance-weighted congestion."""
    loads = {}
    for x, path in enumerate(paths):
        assert path[0] == x and path[-1] == -1 and len(set(path)) == len(path)
        edges = [tuple(sorted(e)) for e in zip(path, path[1:])]
        weights = [g[e[1]] if e[0] == -1 else c[e] for e in edges]
        assert all(w > 0 for w in weights)
        R = sum((1/w for w in weights), F(0))
        for e in edges:
            loads[e] = loads.get(e, F(0))+pi[x]*R
    A = max(loads.values())
    return 1/A, A, loads


def trial_data(T, B, h, paths):
    n = len(T)
    H = dot(h, h)
    Th, Bh = matvec(T, h), matvec(B, h)
    lam = dot(h, Th)/H
    pi = [x*x/H for x in h]
    residual = max(Th[i]/(lam*h[i])-1 for i in range(n))
    assert residual >= 0
    c = {(i, j): h[i]*B[i][j]*h[j]/(lam*H)
         for i in range(n) for j in range(i+1, n)}
    g = [h[i]*(Th[i]-Bh[i])/(lam*H) for i in range(n)]
    d, A, loads = conductance_certificate(pi, c, g, paths)
    cap = 1-d+residual
    pivots = positive_definite_ldl(diag_minus(lam*cap, B))
    for f in [[F((i+1)**k) for i in range(n)] for k in range(4)]:
        E = sum((w*(f[i]-f[j])**2 for (i, j), w in c.items()), F(0))
        E += sum((g[i]*f[i]**2 for i in range(n)), F(0))
        rhs = sum((pi[i]*Th[i]/(lam*h[i])*f[i]**2 for i in range(n)), F(0))
        rhs -= quadratic(B, [h[i]*f[i] for i in range(n)])/(lam*H)
        assert E == rhs
        assert E >= d*dot(pi, [v*v for v in f])
    return {"lambda_h": lam, "d_h": d, "A_h": A,
            "epsilon_h": residual, "margin": d-residual,
            "relative_bound": cap, "exact_ldl_pivots": pivots}


def bc1():
    rows = []
    for e in [F(1, 4), F(1, 10), F(1, 100), F(1, 1000)]:
        P = [[1-e, e], [e, 1-e]]
        D = [F(1, 2), 1-e]
        B = [[D[i]*P[i][j]*D[j] for j in range(2)] for i in range(2)]
        center_lift(P, B)
        mean_kill = 1-sum((sum(row) for row in B), F(0))/2
        assert mean_kill >= F(3, 8)
        diagonal_lower = B[1][1]
        assert diagonal_lower == (1-e)**3
        assert 1-diagonal_lower <= 3*e
        # Exact energy identity under actual uniform Perron--Doob law.
        f = [F(2), F(-3)]
        kappa = [1-sum(row) for row in B]
        energy = B[0][1]*(f[0]-f[1])**2/2
        energy += sum((kappa[i]*f[i]**2/2 for i in range(2)), F(0))
        assert energy == (dot(f, f)-quadratic(B, f))/2
        rows.append({"epsilon": e, "stationary_mean_killing": mean_kill,
                     "rho_lower_bound": diagonal_lower,
                     "killed_gap_upper_bound": 1-diagonal_lower})
    return rows


def bc2():
    rows = []
    Ploc = [[F(3, 4), F(1, 4)], [F(1, 4), F(3, 4)]]
    Bloc = [[F(3, 8), F(1, 4)], [F(1, 4), F(3, 4)]]
    assert matvec(Bloc, [F(1), F(2)]) == [F(7, 8), F(7, 4)]
    for e in [F(1, 4), F(1, 10), F(1, 100), F(1, 1000)]:
        Pbas = [[1-e, e], [e, 1-e]]
        P = tensor(Pbas, Ploc)
        B = [[(1-e)*v for v in row] for row in tensor(Pbas, Bloc)]
        center_lift(P, B)
        pi = [F(1, 4)]*4
        g = [pi[i]*(1-sum(B[i])) for i in range(4)]
        c = {(i, j): pi[i]*B[i][j] for i in range(4) for j in range(i+1, 4)}
        paths = [[0, -1], [1, 0, -1], [2, -1], [3, 2, -1]]
        d, A, _ = conductance_certificate(pi, c, g, paths)
        assert A == 1/(4*c[0, 1])+1/(2*g[0])
        assert A <= F(112, 9) and d >= F(9, 112)
        rho = F(7, 8)*(1-e)
        assert matvec(B, [F(1), F(2), F(1), F(2)]) == [rho, 2*rho, rho, 2*rho]
        positive_definite_ldl(diag_minus(1-d, B))
        rows.append({"epsilon": e, "even_gap": 2*e,
                     "exact_odd_even_ratio": rho,
                     "exact_killed_gap": 1-rho,
                     "path_A": A, "certified_killed_gap": d,
                     "uniform_certified_gap": F(9, 112)})
    return rows


def bc3():
    phi = list(map(F, [1, 2, 3, 4]))
    T = [[F(i == j, 2)+phi[i]*phi[j]/60 for j in range(4)] for i in range(4)]
    assert matvec(T, phi) == phi  # true lambda_plus=1 known independently
    D = [F(1, 2), F(1, 2), F(999, 1000), F(999, 1000)]
    B = [[D[i]*T[i][j]*D[j] for j in range(4)] for i in range(4)]
    center_lift(T, B)
    paths = [[0, -1], [1, -1], [2, 1, -1], [3, 1, -1]]
    exact = trial_data(T, B, phi, paths)
    near_h = [F(1), F(2), F(3001, 1000), F(4)]
    near = trial_data(T, B, near_h, paths)
    bad_h = list(map(F, [10, 20, 1, 1]))
    bad = trial_data(T, B, bad_h, paths)
    assert exact["epsilon_h"] == 0
    assert near["margin"] > F(1, 100)
    assert bad["margin"] < 0
    witness = list(map(F, [1, 2, 9, 12]))
    rayleigh = quadratic(B, witness)/dot(witness, witness)
    # Dropping the residual gives a rigorously false relative norm bound:
    # lambda_plus(T)=1, rho(B)>=this exact rational Rayleigh quotient.
    assert rayleigh > 1-bad["d_h"]
    return {"exact_trial": exact, "near_trial": near, "bad_trial": bad,
            "omitted_residual_counterexample": {
                "witness": witness, "rayleigh_B_lower_bound": rayleigh,
                "false_unpaid_bound": 1-bad["d_h"],
                "strict_violation": rayleigh-(1-bad["d_h"])}}


def encode(x):
    if isinstance(x, F):
        return {"exact": str(x), "diagnostic_decimal": float(x)}
    if isinstance(x, dict):
        return {k: encode(v) for k, v in x.items()}
    if isinstance(x, list):
        return [encode(v) for v in x]
    return x


if __name__ == "__main__":
    result = {"status": "PASS", "arithmetic": "fractions.Fraction",
              "scope": "Exact finite transfer controls; not Wilson sampling or continuum proof",
              "BC1": bc1(), "BC2": bc2(), "BC3": bc3()}
    target = Path(__file__).with_name("bridge_capacity_checks.json")
    target.write_text(json.dumps(encode(result), indent=2)+"\n")
    print(json.dumps({"status": result["status"], "output": str(target),
                      "BC1_cases": 4, "BC2_cases": 4,
                      "BC3_trial_cases": 3,
                      "BC3_near_margin": str(result["BC3"]["near_trial"]["margin"]),
                      "residual_omission_strictly_refuted": True}, indent=2))
