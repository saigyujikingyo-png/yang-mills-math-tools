#!/usr/bin/env python3
"""Deterministic checks of EX1--EX5, with exact rational and numerical scopes.

No Wilson Gibbs sampler, interval certificate, continuum calculation, or
independent-model review is performed. The analytical proofs are in EX*.md.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
import sympy as sp


ROOT = Path(__file__).resolve().parent
Q = sp.Rational
RESULTS: dict = {
    "baseline": "fec2cdf76673dd65e90b7c738928c70026acb23c",
    "script": Path(__file__).name,
    "scope": "exact finite rational identities plus deterministic numerical diagnostics",
    "not_claimed": [
        "interacting 4D Wilson Gibbs samples",
        "interval-arithmetic certification",
        "independent model review",
        "Lean verification",
        "physical continuum mass gap",
    ],
    "versions": {
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sympy": sp.__version__,
        "mpmath": mp.__version__,
    },
    "checks": {},
}


def exact(a, b, label):
    if a != b:
        raise AssertionError(f"{label}: exact comparison failed\n{a}\n!=\n{b}")


def zero(a, label):
    if isinstance(a, sp.MatrixBase):
        exact(a, sp.zeros(*a.shape), label)
    else:
        exact(a, 0, label)


def norm_error(a, b):
    return float(np.max(np.abs(np.array(a, float) - np.array(b, float))))


def psd_exact(a, label):
    """All principal minors, sufficient and necessary for real symmetric PSD."""
    exact(a, a.T, label + " symmetry")
    for size in range(1, a.rows + 1):
        for subset in itertools.combinations(range(a.rows), size):
            det = a.extract(subset, subset).det()
            if det < 0:
                raise AssertionError(f"{label}: negative principal minor {subset}: {det}")


def kpower(a, r):
    result = sp.ones(1, 1)
    for _ in range(r):
        result = sp.kronecker_product(result, a)
    return result


def product_measure(pi, states):
    return sp.Matrix([sp.prod(pi[i] for i in x) for x in states])


def finite_transfer(pi, rho):
    n = len(pi)
    return rho * sp.eye(n) + (1 - rho) * sp.ones(n, 1) * sp.Matrix([pi])


def permutation_matrix(p):
    d = sp.zeros(len(p))
    for j, k in enumerate(p):
        d[k, j] = 1
    return d


def compose(p, q):
    return tuple(p[q[j]] for j in range(len(p)))


def inverse(p):
    return tuple(p.index(j) for j in range(len(p)))


def replicate(P, pi, r):
    """Transition matrices (not densities); source fiber uses R^r with P0."""
    n = P.rows
    states = list(itertools.product(range(n), repeat=r))
    index = {x: i for i, x in enumerate(states)}
    perms = list(itertools.permutations(range(r)))
    p0 = sp.eye(r) - sp.ones(r) / r
    reps = {s: permutation_matrix(s) * p0 for s in perms}
    even = sp.zeros(len(states))
    signed = sp.zeros(len(states) * r)
    projection = sp.zeros(len(states) * r)
    for s in perms:
        u = sp.zeros(len(states))
        for row, x in enumerate(states):
            u[row, index[tuple(x[s[j]] for j in range(r))]] = 1
        projection += sp.kronecker_product(u, reps[s]) / math.factorial(r)
        inv = inverse(s)
        for ix, x in enumerate(states):
            for iy, y in enumerate(states):
                a = sp.prod(P[x[i], y[inv[i]]] for i in range(r))
                even[ix, iy] += a / math.factorial(r)
                block = a * reps[s] / math.factorial(r)
                for i in range(r):
                    for j in range(r):
                        signed[ix * r + i, iy * r + j] += block[i, j]
    return states, product_measure(pi, states), even, signed, projection, p0, reps


def blocks(T, D, d):
    return [
        [
            T[i * d:(i + 1) * d, j * d:(j + 1) * d] / D[i, j]
            for j in range(D.cols)
        ]
        for i in range(D.rows)
    ]


def cp(D, R, X):
    d = X[0].rows
    out = []
    for i in range(D.rows):
        a = sp.zeros(d)
        for j in range(D.cols):
            a += D[i, j] * R[i][j] * X[j] * R[i][j].T
        out.append(a)
    return out


def vector_field(J, d):
    return [J[i * d:(i + 1) * d, :] for i in range(J.rows // d)]


def lifted_source(states, f, r):
    """Unnormalized lift; its Gram is (r-1) times the centered source Gram."""
    p0 = sp.eye(r) - sp.ones(r) / r
    return sp.Matrix.vstack(*[p0 * sp.Matrix([f[i] for i in x]) for x in states])


def weighted_symmetric(A, pi, fiber=1):
    weights = np.repeat(np.array(pi, float).ravel(), fiber)
    root = np.sqrt(weights)
    aa = np.array(A, float)
    return root[:, None] * aa / root[None, :]


def check_exterior():
    cases = []
    pi2 = [Q(1, 3), Q(2, 3)]
    p2 = finite_transfer(pi2, Q(2, 5))
    pi3 = [Q(1, 2), Q(1, 3), Q(1, 6)]
    group = sp.Matrix([[Q(3, 5), Q(2, 5), 0],
                       [Q(3, 5), Q(2, 5), 0], [0, 0, 1]])
    p3 = sp.eye(3) / 2 + sp.ones(3, 1) * sp.Matrix([pi3]) / 4 + group / 4
    for pi, P in [(pi2, p2), (pi3, p3)]:
        n = len(pi)
        states = list(itertools.product(range(n), repeat=2))
        index = {x: i for i, x in enumerate(states)}
        pix = product_measure(pi, states)
        w = sp.diag(*pix)
        S = sp.zeros(n * n)
        for i, (x, y) in enumerate(states):
            S[i, index[(y, x)]] = 1
        plus = (sp.eye(n * n) + S) / 2
        minus = (sp.eye(n * n) - S) / 2
        for N in (1, 2, 3):
            Pn = P ** N
            tensor = sp.kronecker_product(Pn, Pn)
            even, signed = tensor * plus, tensor * minus
            exact(even * sp.ones(n * n, 1), sp.ones(n * n, 1), "even Markov")
            exact(w * signed, signed.T * w, "signed reversible")
            exact(signed * signed,
                  sp.kronecker_product(P ** (2 * N), P ** (2 * N)) * minus,
                  "physical signed semigroup")
            zero(even * signed, "even/sign orthogonality")
            J = sp.zeros(n * n, n)
            for row, (a, b) in enumerate(states):
                J[row, a] += 1
                J[row, b] -= 1
            exact(signed * J, J * Pn, "source intertwining")
            covariance = sp.diag(*pi) - sp.Matrix(pi) * sp.Matrix([pi])
            exact(J.T * w * J, 2 * covariance, "unnormalized covariance Gram")
            eig_p = np.linalg.eigvalsh(weighted_symmetric(Pn, pi))
            eig_t = np.linalg.eigvalsh(weighted_symmetric(signed, pix))
            err = abs(float(eig_t[-1] - eig_p[-2]))
            assert err < 2e-14
            cases.append({"states": n, "N": N, "norm_error": err,
                          "centered_norm": float(eig_p[-2])})
    RESULTS["checks"]["EX1"] = {
        "exact_cases": len(cases),
        "identities": ["Markov normalization", "reversibility", "physical semigroup",
                       "even/sign orthogonality", "source intertwining", "covariance Gram"],
        "spectral_scope": "floating diagnostic of exact finite matrices",
        "cases": cases,
    }
    print("EX1: 6 exact finite exterior/source cases passed.", flush=True)


def check_standard():
    pi = [Q(1, 3), Q(2, 3)]
    P = finite_transfer(pi, Q(2, 5))
    data = replicate(P, pi, 3)
    states, pix, D, T, E, p0, reps = data
    nst, r = len(states), 3
    w = sp.diag(*pix)
    wf = sp.kronecker_product(w, sp.eye(r))
    exact(E * E, E, "invariant projector")
    exact(wf * E, E.T * wf, "weighted projector selfadjointness")
    exact(T, sp.kronecker_product(kpower(P, r), sp.eye(r)) * E, "actual kernel/projector")
    exact(D * sp.ones(nst, 1), sp.ones(nst, 1), "permanent row normalization")
    exact(wf * T, T.T * wf, "actual matrix reversibility")
    data2 = replicate(P * P, pi, r)
    exact(T * T, data2[3], "actual matrix semigroup")
    exact(D * D, data2[2], "actual permanent semigroup")
    f = sp.Matrix([1, Q(-1, 2)])
    J = lifted_source(states, f, r)
    exact(T * J, lifted_source(states, P * f, r), "standard source intertwining")
    exact((J.T * wf * J)[0], (r - 1) * (f.T * sp.diag(*pi) * f)[0],
          "standard source Gram")
    eig = np.linalg.eigvalsh(weighted_symmetric(T, pix, r))
    assert abs(eig[-1] - 0.4) < 2e-14
    alt = sp.zeros(nst)
    index = {x: i for i, x in enumerate(states)}
    for s in reps:
        u = sp.zeros(nst)
        for row, x in enumerate(states):
            u[row, index[tuple(x[s[j]] for j in range(r))]] = 1
        alt += permutation_matrix(s).det() * u / 6
    zero(alt, "third exterior space of a two-state one-copy space")
    RESULTS["checks"]["EX4"] = {
        "exact": ["invariant projector", "actual matrix kernel/projector equality",
                  "permanent normalization", "weighted selfadjointness",
                  "matrix and permanent semigroups", "source intertwining",
                  "true source Gram", "vanishing third exterior control"],
        "actual_stationary_probability": [str(v) for v in pi],
        "largest_matrix_eigenvalue_diagnostic": float(eig[-1]),
        "one_copy_centered_eigenvalue": "2/5",
        "scope": "finite positive reversible PSD transfer control, not Wilson samples",
    }
    print("EX4: exact actual standard representation and third-exterior obstruction passed.",
          flush=True)
    return data, J


def check_cp(data, J):
    states, pix, D, T, E, p0, reps = data
    r, nst = 3, len(states)
    D2, T2 = D * D, T * T
    R1, R2 = blocks(T, D, r), blocks(T2, D2, r)
    X = []
    for j in range(nst):
        v = sp.Matrix([j % 3 - 1, (j + 1) % 4 - 2, (2 * j + 1) % 5 - 2])
        X.append(p0 * (sp.eye(r) + v * v.T) * p0)
    composed = cp(D, R1, cp(D, R1, X))
    blocked = cp(D2, R2, X)
    for y in range(nst):
        defect = sp.zeros(r)
        for z in range(nst):
            for u in range(nst):
                W = R1[y][u] * R1[u][z] - R2[y][z]
                defect += D[y, u] * D[u, z] * W * X[z] * W.T
        exact(composed[y] - blocked[y], defect, "exact CP bridge variance")
        psd_exact(defect, "CP bridge variance positive")
    field = vector_field(J, r)
    cpI = cp(D, R1, [p0] * nst)
    amp = sum(pix[y] * (field[y].T * cpI[y] * field[y])[0]
              for y in range(nst))
    energy = Q(0)
    for y in range(nst):
        for z in range(nst):
            for w in range(nst):
                v = R1[y][z] * field[z] - R1[y][w] * field[w]
                energy += pix[y] * D[y, z] * D[y, w] * (v.T * v)[0] / 2
    wf = sp.kronecker_product(sp.diag(*pix), sp.eye(r))
    propagated = (J.T * T.T * wf * T * J)[0]
    original = (J.T * wf * J)[0]
    exact(propagated, amp - energy, "exact source conditional variance identity")
    assert original - amp >= 0 and energy >= 0

    # Abstract, real, noncommuting unitary edge control.
    rx = sp.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    ry = sp.Matrix([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
    rz = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    edge = [[sp.eye(3), rx, rz.T], [rx.T, sp.eye(3), ry],
            [rz, ry.T, sp.eye(3)]]
    row = sp.ones(3) / 3
    full = sp.Matrix.vstack(*[
        sp.Matrix.hstack(*[row[i, j] * edge[i][j] for j in range(3)])
        for i in range(3)])
    c1 = cp(row, edge, [sp.eye(3)] * 3)
    for x in c1:
        exact(x, sp.eye(3), "unitary stepwise lossless control")
    c2 = cp(row * row, blocks(full * full, row * row, 3), [sp.eye(3)] * 3)
    triangle_ranks = []
    for x in c2:
        loss = sp.eye(3) - x
        psd_exact(loss, "blocked unitary loss")
        # One SO(3) triangle has one holonomy axis; this must not certify all directions.
        exact(loss.rank(), 2, "one triangle retains one axis")
        triangle_ranks.append(loss.rank())
    edge4 = [[sp.eye(3), rx, ry, sp.eye(3)],
             [rx.T, sp.eye(3), sp.eye(3), sp.eye(3)],
             [ry.T, sp.eye(3), sp.eye(3), sp.eye(3)],
             [sp.eye(3), sp.eye(3), sp.eye(3), sp.eye(3)]]
    row4 = sp.ones(4) / 4
    full4 = sp.Matrix.vstack(*[
        sp.Matrix.hstack(*[row4[i, j] * edge4[i][j] for j in range(4)])
        for i in range(4)])
    for x in cp(row4, edge4, [sp.eye(3)] * 4):
        exact(x, sp.eye(3), "two-loop unitary stepwise lossless control")
    c2four = cp(row4 * row4, blocks(full4 * full4, row4 * row4, 3),
                [sp.eye(3)] * 4)
    minima = []
    for x in c2four:
        loss = sp.eye(3) - x
        psd_exact(loss, "two-loop blocked unitary loss")
        assert loss.det() > 0
        minima.append(float(np.linalg.eigvalsh(np.array(loss, float))[0]))
    RESULTS["checks"]["EX3"] = {
        "exact_bridge_rows": nst,
        "exact_conditional_variance_identity": True,
        "source_norm_squared": str(original),
        "source_propagated_norm_squared": str(propagated),
        "amplitude_loss": str(original - amp),
        "endpoint_source_variance": str(energy),
        "noncommuting_unitary_control": {
            "scope": "abstract selfadjoint signed control; positivity of B not claimed",
            "stepwise_CP_loss": "zero exactly",
            "one_triangle_loss_ranks": triangle_ranks,
            "positive_definite_control_states": 4,
            "blocked_loss_positive_definite": True,
            "smallest_loss_eigenvalue_diagnostics": minima,
        },
    }
    print("EX3: 8 exact physical-control bridge rows and complete source variance passed.",
          flush=True)


def orbit_count(perms):
    parent = list(range(3))
    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    def union(x, y):
        a, b = find(x), find(y)
        parent[a] = b
    for p in perms:
        for i in range(3):
            union(i, p[i])
    return len({find(i) for i in range(3)})


def permutation_loss(mu, reps, p0):
    R = sum((mu[s] * reps[s] for s in reps), sp.zeros(3))
    loss = p0 - R * R.T
    variance = sp.zeros(3)
    for s in reps:
        for t in reps:
            a = reps[s] - reps[t]
            variance += mu[s] * mu[t] * a * a.T / 2
    exact(loss, variance, "permutation variance identity")
    lap = sp.zeros(3)
    for i, j in itertools.combinations(range(3), 2):
        t = list(range(3))
        t[i], t[j] = t[j], t[i]
        t = tuple(t)
        weight = sum(mu[s] * mu[compose(t, s)] for s in reps)
        v = sp.zeros(3, 1)
        v[i], v[j] = 1, -1
        lap += weight * v * v.T
    psd_exact(loss - lap, "weighted transposition lower bound")
    return R, loss


def assignments(A, perms):
    return {s: sp.prod(A[i, inverse(s)[i]] for i in range(3)) for s in perms}


def check_permutations():
    perms = list(itertools.permutations(range(3)))
    p0 = sp.eye(3) - sp.ones(3) / 3
    reps = {s: permutation_matrix(s) * p0 for s in perms}
    e, c, ci = (0, 1, 2), (1, 2, 0), (2, 0, 1)
    t12, t13, t23 = (1, 0, 2), (2, 1, 0), (0, 2, 1)
    for mask in range(1, 64):
        support = [s for i, s in enumerate(perms) if (mask >> i) & 1]
        mu = {s: Q(int(s in support), len(support)) for s in perms}
        R, loss = permutation_loss(mu, reps, p0)
        subgroup_generators = [compose(support[0], inverse(s)) for s in support]
        exact(loss.rank(), 3 - orbit_count(subgroup_generators), "relative-support rank")

    rng = random.Random(20261209)
    max_error = 0.0
    basis = np.array([[1 / math.sqrt(2), 1 / math.sqrt(6)],
                      [-1 / math.sqrt(2), 1 / math.sqrt(6)],
                      [0, -2 / math.sqrt(6)]])
    for _ in range(48):
        A = sp.Matrix(3, 3, [rng.randrange(1, 18) for _ in range(9)])
        alphas = assignments(A, perms)
        total = sum(alphas.values())
        mu = {s: alphas[s] / total for s in perms}
        exact(mu[e] * mu[c] * mu[ci], mu[t12] * mu[t13] * mu[t23],
              "actual assignment product constraint")
        a, b, u, v = [mu[s] / mu[e] for s in (c, ci, t12, t13)]
        reconstructed = sp.Matrix([[1, u, v], [1, 1, b / u], [1, a / v, 1]])
        alpha_reconstructed = assignments(reconstructed, perms)
        for s in perms:
            exact(alpha_reconstructed[s], mu[s] / mu[e], "assignment reconstruction")
        R, loss = permutation_loss(mu, reps, p0)
        omega = np.exp(2j * math.pi / 3)
        z = float(mu[e]) + omega * float(mu[c]) + omega.conjugate() * float(mu[ci])
        w = (-float(mu[t12]) + np.exp(1j * math.pi / 3) * float(mu[t23])
             + np.exp(-1j * math.pi / 3) * float(mu[t13]))
        R2 = basis.T @ np.array(R, float) @ basis
        svals = np.linalg.svd(R2, compute_uv=False)
        err = max(abs(svals[0] - abs(z) - abs(w)),
                  abs(svals[1] - abs(abs(z) - abs(w))))
        max_error = max(max_error, err)
        assert err < 2e-14
    examples = []
    for rho in [Q(1, 4), Q(1, 2), Q(9, 10), Q(99, 100)]:
        d, o = 1 + 2 * rho, 1 - rho
        A = sp.Matrix([[o, d, o], [d, o, o], [o, o, d]])
        alpha = assignments(A, perms)
        Z = sum(alpha.values())
        mu = {s: alpha[s] / Z for s in perms}
        R = sum((mu[s] * reps[s] for s in perms), sp.zeros(3))
        coeff = (d ** 3 - o ** 3) / (d ** 3 + 3 * d * o ** 2 + 2 * o ** 3)
        exact(R, coeff * reps[t12], "actual trace counterexample")
        zero(sp.trace(R), "actual trace exactly zero")
        examples.append({"one_copy_eigenvalue": str(rho), "posterior_norm": str(coeff),
                         "posterior_norm_decimal": float(coeff), "trace": "0"})
    RESULTS["checks"]["EX5"] = {
        "exact_support_rank_cases": 63,
        "support_control_scope": "algebraic support limits; not all are positive Wilson posteriors",
        "exact_positive_assignment_cases": 48,
        "exact_variance_and_graph_cases": 111,
        "maximum_singular_value_formula_error": max_error,
        "actual_PSD_transfer_trace_controls": examples,
    }
    print("EX5: 63 support-rank cases, 48 genuine assignment cases, 4 PSD trace controls passed.",
          flush=True)


def check_continuous():
    mp.mp.dps = 60
    gaussian = []
    for rho in [mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(9) / 10]:
        variance = 1 - rho ** 2
        integral = mp.quad(lambda u: mp.exp(-u * u / (2 * variance)), [-mp.inf, 0, mp.inf])
        affinity = integral ** 2 / (2 * mp.pi * mp.sqrt(variance))
        error = abs(affinity - mp.sqrt(variance))
        assert error < mp.mpf("1e-45")
        gaussian.append({
            "rho": mp.nstr(rho, 8),
            "quadrature_affinity": mp.nstr(affinity, 30),
            "absolute_error": mp.nstr(error, 6),
            "dimension64_posterior_second_moment_lower_bound":
                mp.nstr(1 - variance ** 32, 30),
            "dimension64_source_amplitude_loss_upper_bound":
                mp.nstr(mp.sqrt(3) * variance ** 16, 30),
            "exact_full_physical_norm": mp.nstr(rho, 8),
        })

    # Direct finite enumeration of the two-state one-coordinate affinity.
    binary = []
    for rho in [Q(1, 4), Q(1, 2), Q(3, 4), Q(9, 10)]:
        total = sp.S(0)
        for x1, x2, y1, y2 in itertools.product([-1, 1], repeat=4):
            aa = (1 + rho * x1 * y1) * (1 + rho * x2 * y2)
            bb = (1 + rho * x1 * y2) * (1 + rho * x2 * y1)
            total += sp.sqrt(aa * bb) / 16
        exact(sp.simplify(total), 1 - rho ** 2 / 2, "binary exact association affinity")
        binary.append({"rho": str(rho), "exact_affinity": str(total)})

    def f0(h):
        return mp.mpf(1) if h == 0 else 2 * mp.besseli(1, h) / h
    rotor = []
    for beta in [mp.mpf("0.5"), 1, 2, 4, 8, 16]:
        norm = f0(beta)
        # s = cos(theta), Haar radial density (2/pi) sin(theta)^2.
        c_beta = (2 / mp.pi) * mp.quad(
            lambda theta: mp.sin(theta) ** 2
            * (f0(beta * mp.cos(theta / 2)) / norm) ** 2, [0, mp.pi / 2, mp.pi])
        assert 0 < c_beta < 1
        rho = mp.besseli(2, beta) / mp.besseli(1, beta)
        ratio = mp.e ** (-mp.mpf(3) * beta / 2)
        trace_norm = (1 - ratio ** 3) / (1 + 3 * ratio ** 2 + 2 * ratio ** 3)
        rotor.append({"beta": str(beta), "single_rotor_norm": mp.nstr(rho, 30),
                      "one_coordinate_affinity": mp.nstr(c_beta, 30),
                      "dimension64_posterior_second_moment_lower_bound":
                          mp.nstr(1 - c_beta ** 64, 30),
                      "equilateral_triple_zero_trace_posterior_norm":
                          mp.nstr(trace_norm, 30)})
    RESULTS["checks"]["EX2_CONTINUOUS"] = {
        "scope": "deterministic numerical diagnostics; no interval enclosure",
        "precision_decimal_digits": mp.mp.dps,
        "gaussian_integrals": gaussian,
        "binary_exact_affinities": binary,
        "continuous_SU2_Haar_controls": rotor,
    }
    print("EX2: 4 Gaussian quadratures, 4 exact binary affinities, 6 continuous SU2 controls passed.",
          flush=True)


def main():
    start = time.perf_counter()
    check_exterior()
    data, J = check_standard()
    check_cp(data, J)
    check_permutations()
    check_continuous()
    RESULTS["elapsed_seconds"] = time.perf_counter() - start
    RESULTS["status"] = "PASS"
    (ROOT / "CHECKS.json").write_text(
        json.dumps(RESULTS, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"PASS: all checks completed in {RESULTS['elapsed_seconds']:.3f}s.", flush=True)


if __name__ == "__main__":
    main()
