#!/usr/bin/env python3
"""Targeted finite diagnostics for ETD31B relative transport/capacity.

No Wilson Gibbs production sampler is used. Fraction/integer enumerations,
floating quaternion identities, finite geometry, and continuous one-spin Haar
quadrature are labelled separately. Run with OPENBLAS_NUM_THREADS=1.
"""
from __future__ import annotations

import itertools
import json
import math
import platform
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import ive


SEED = 31080627
rng = np.random.default_rng(SEED)
counts: Counter[str] = Counter()
errors: dict[str, float] = {}
records: dict[str, object] = {}


def close(label: str, actual, expected, tol: float = 2e-11) -> None:
    err = float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))
    errors[label] = max(errors.get(label, 0.0), err)
    assert err <= tol, (label, err, tol, actual, expected)


def leq(label: str, actual: float, bound: float, tol: float = 2e-11) -> None:
    violation = max(0.0, float(actual - bound))
    errors[label] = max(errors.get(label, 0.0), violation)
    assert violation <= tol, (label, actual, bound, tol)


def unit(dim: int = 4) -> np.ndarray:
    v = rng.normal(size=dim)
    return v / np.linalg.norm(v)


def qm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.r_[a[0] * b[0] - a[1:] @ b[1:],
                 a[0] * b[1:] + b[0] * a[1:] + np.cross(a[1:], b[1:])]


def qc(a: np.ndarray) -> np.ndarray:
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def left(a: np.ndarray) -> np.ndarray:
    return np.column_stack([qm(a, e) for e in np.eye(4)])


def right(a: np.ndarray) -> np.ndarray:
    return np.column_stack([qm(e, a) for e in np.eye(4)])


def adj(a: np.ndarray) -> np.ndarray:
    return left(a) @ right(qc(a))


def exp_axis(epsilon: float, axis: int) -> np.ndarray:
    a = np.zeros(4)
    a[0] = math.cos(epsilon)
    a[1 + axis] = math.sin(epsilon)
    return a


def diamond_checks() -> None:
    cases = []
    for n in range(1, 5):
        states = list(itertools.product((-1, 1), repeat=1 + 2 * n))

        def z(v):
            offset = 1 if v[0] == 1 else 2
            return sum(v[offset::2])

        for t in (2, 3):
            weights = {v: t ** (n + z(v)) for v in states}
            Z = sum(weights.values())
            assert sum(w for v, w in weights.items() if v[0] == 1) * 2 == Z
            means = []
            for mask in itertools.product((False, True), repeat=2 * n):
                numerator = 0
                for v, weight in weights.items():
                    fv = (-v[0],) + tuple(-x if flip else x
                                          for x, flip in zip(v[1:], mask))
                    numerator += weight * (z(v) - z(fv))
                mean_H_over_J = Fraction(numerator, Z)
                assert mean_H_over_J == Fraction(n * (t * t - 1), t * t + 1)
                # S/J = 2z; KL = 2J E[H/J] and J=log(t)/2.
                means.append(float(mean_H_over_J) * math.log(t))
                counts["exact_diamond_cut_expectations"] += 1
            for v in states:
                fv = (-v[0],) + tuple(x for j in range(n)
                                      for x in (v[2 + 2*j], v[1 + 2*j]))
                ffv = (-fv[0],) + tuple(x for j in range(n)
                                        for x in (fv[2 + 2*j], fv[1 + 2*j]))
                assert ffv == v and z(fv) == z(v) and weights[fv] == weights[v]
                counts["exact_diamond_branch_states"] += 1
            cases.append({"diamonds": n, "exp_2J": t,
                          "cut_KL": means[0], "branch_swap_KL": 0,
                          "upper_bias": 0})
    records["diamond_controls"] = cases


def entropy_chain_checks() -> None:
    for n in (2, 3, 7):
        for _ in range(12):
            p = rng.gamma(0.6, size=(2, n)) + 1e-8
            p /= p.sum()
            masses = p.sum(axis=1)
            cond = p / masses[:, None]
            perm = rng.permutation(n)
            q = np.empty_like(p)
            q[0] = p[1, perm]
            q[1, perm] = p[0]
            actual = np.sum(p * np.log(p / q))
            binary = (masses[0] - masses[1]) * math.log(masses[0] / masses[1])
            shape = (masses[0] * np.sum(cond[0] * np.log(cond[0] / cond[1, perm]))
                     + masses[1] * np.sum(cond[1, perm] * np.log(cond[1, perm] / cond[0])))
            close("KL_parity_chain", actual, binary + shape)
            resampled = masses[::-1, None] * cond
            close("KL_optimal_fiber_redraw", np.sum(p * np.log(p / resampled)), binary)
            counts["positive_finite_KL_laws"] += 1


def quaternion_checks() -> None:
    for idx in range(1000):
        A, C, vi, vj = unit(), unit(), unit(), unit()
        ni, nj = unit(3), unit(3)
        Ji, Jj = left(np.r_[0.0, ni]), left(np.r_[0.0, nj])
        O = left(A) @ right(qc(C))
        if idx >= 800:
            vi = O @ vj + 10.0 ** rng.uniform(-7, -1) * unit()
            vi /= np.linalg.norm(vi)
        ai, aj = rng.uniform(0, math.pi, size=2)
        Gi = math.cos(ai) * np.eye(4) + math.sin(ai) * Ji
        Gj = math.cos(aj) * np.eye(4) + math.sin(aj) * Jj
        W = vi @ O @ vj
        relative = W - (Ji @ vi) @ O @ (Jj @ vj)
        direct = W - 0.5 * ((Gi @ vi) @ O @ (Gj @ vj)
                            + (Gi.T @ vi) @ O @ (Gj.T @ vj))
        formula = (1 - math.cos(ai - aj)) * W + math.sin(ai) * math.sin(aj) * relative
        close("soft_twist_even_identity", direct, formula)
        kappa = float(np.sum((ni - adj(A)[1:, 1:] @ nj) ** 2))
        rhs = math.sqrt(max(0.0, 2 * kappa * (1 - W)))
        leq("connection_energy_envelope", abs(relative - kappa / 2), rhs)
        counts["continuous_SO4_edge_checks"] += 1
    J = left(np.array([0., 1., 0., 0.]))
    R = adj(np.array([0., 0., 1., 0.]))
    close("global_R_reverses_axis", R @ J @ R.T, -J)
    for w in (2, 3, 7, 19):
        for t in range(w + 1):
            angle = math.pi * t / w
            F = (math.cos(angle) * np.eye(4) + math.sin(angle) * J) @ R
            close("smooth_map_involution", F @ F, np.eye(4))
            x, y = unit(), unit()
            close("same_layer_transverse_invariance", (F @ x) @ (F @ y), x @ y)
            counts["smooth_involution_layer_checks"] += 1
    for _ in range(80):
        O = right(unit())
        x, y = unit(), unit()
        close("parallel_axis_current_zero", x @ O @ y - (J @ x) @ O @ (J @ y), 0)
        counts["parallel_axis_controls"] += 1


def A_pattern(x0: int, epsilon: float) -> np.ndarray:
    return (np.array([1., 0., 0., 0.]) if x0 % 4 in (0, 2)
            else exp_axis(epsilon, 0 if x0 % 4 == 1 else 1))


def connection_data(N0: int, N1: int, epsilon: float):
    vertices = list(itertools.product(range(N0), range(N1)))
    index = {v: i for i, v in enumerate(vertices)}

    def neighbor(v, axis, sign=1):
        q = list(v)
        q[axis] = (q[axis] + sign) % (N0, N1)[axis]
        return tuple(q)

    edgeR = {(v, axis): (np.eye(3) if axis == 0 else adj(A_pattern(v[0], epsilon))[1:, 1:])
             for v in vertices for axis in (0, 1)}
    return vertices, index, neighbor, edgeR


def connection_checks() -> None:
    spectra = []
    for N0, N1 in ((4, 4), (8, 4), (12, 6)):
        for epsilon in (0.05, 0.2, 0.6):
            vertices, index, neighbor, edgeR = connection_data(N0, N1, epsilon)
            incidence = Counter()
            lap = np.zeros((3 * len(vertices), 3 * len(vertices)))
            max_length = 0
            for v in vertices:
                for anchor in (0, 2):
                    target = 4 * (v[0] // 4) + anchor
                    h = target - v[0]
                    steps = [(0, 1 if h > 0 else -1)] * abs(h)
                    steps += [(0, 1), (1, 1), (0, -1), (1, -1)]
                    steps += [(0, -1 if h > 0 else 1)] * abs(h)
                    cur, holonomy = v, np.eye(3)
                    for axis, sign in steps:
                        nxt = neighbor(cur, axis, sign)
                        edge = (cur, axis) if sign == 1 else (nxt, axis)
                        holonomy = holonomy @ (edgeR[edge] if sign == 1 else edgeR[edge].T)
                        incidence[edge] += 1
                        cur = nxt
                    assert cur == v
                    close("two_anchor_holonomies", holonomy,
                          adj(exp_axis(epsilon, anchor // 2))[1:, 1:])
                    max_length = max(max_length, len(steps))
                    counts["exact_based_loop_paths"] += 1
                for axis in (0, 1):
                    j = neighbor(v, axis)
                    si, sj = slice(3*index[v], 3*index[v]+3), slice(3*index[j], 3*index[j]+3)
                    R = edgeR[v, axis]
                    lap[si, si] += np.eye(3)
                    lap[sj, sj] += np.eye(3)
                    lap[si, sj] -= R
                    lap[sj, si] -= R.T
            assert max_length <= 10 and max(incidence.values()) <= 16
            lam = math.sin(epsilon) ** 2 / 40
            smallest = float(np.linalg.eigvalsh(lap)[0])
            leq("connection_spectral_lower_bound", lam, smallest)
            for _ in range(3):
                b = rng.normal(size=(len(vertices), 3))
                direct = sum(np.sum((b[index[v]] - edgeR[v, axis] @ b[index[neighbor(v, axis)]]) ** 2)
                             for v in vertices for axis in (0, 1))
                close("connection_quadratic_form", direct, b.ravel() @ lap @ b.ravel())
                leq("connection_direct_coercivity", lam * np.sum(b*b), direct)
                counts["covariant_energy_fields"] += 1
            spectra.append({"N0": N0, "N1": N1, "epsilon": epsilon,
                            "max_loop_length": max_length,
                            "max_unoriented_edge_uses": max(incidence.values()),
                            "proven_lambda": lam, "numerical_lambda_min": smallest})
            counts["connection_spectra"] += 1
    records["connection_spectra"] = spectra


def original_wilson_geometry_checks() -> None:
    Ns = (4, 4, 4, 4)

    def shifted(x, direction):
        y = list(x)
        y[direction] = (y[direction] + 1) % Ns[direction]
        return tuple(y)

    for epsilon in (0.05, 0.3):
        def U(x, direction):
            return A_pattern(x[0], epsilon) if direction == 1 else np.array([1., 0., 0., 0.])

        for x in itertools.product(*(range(N) for N in Ns)):
            for mu, nu in itertools.combinations(range(4), 2):
                P = qm(qm(qm(U(x, mu), U(shifted(x, mu), nu)),
                          qc(U(shifted(x, nu), mu))), qc(U(x, nu)))
                target = 1 - math.cos(epsilon) if (mu, nu) == (0, 1) else 0
                close("actual_4D_plaquette_deficit", 1 - P[0], target)
                counts["original_4D_plaquette_checks"] += 1
        A, B = exp_axis(epsilon, 0), exp_axis(epsilon, 1)
        commutator = qm(qm(qm(A, B), qc(A)), qc(B))
        close("weak_noncommuting_anchor_deficit", 1-commutator[0], 2*math.sin(epsilon)**4)
        counts["weak_noncommuting_anchor_checks"] += 1


def wall_checks() -> None:
    for _ in range(1500):
        u, v = unit(), unit()
        lam = 10 ** rng.uniform(-7, 2)
        X = np.sum((v-u)**2) / 2
        Y = lam * (np.sum(u[1:]**2) + np.sum(v[1:]**2)) / 4
        lhs = abs(v[0] - u[0])
        first = X + (np.linalg.norm(u[1:]) + np.linalg.norm(v[1:])) * np.linalg.norm(v-u) / 2
        second = X + 2 * math.sqrt(X * Y / lam)
        third = (1 + 1 / math.sqrt(lam)) * (X + Y)
        leq("wall_local_first_step", lhs, first)
        leq("wall_local_second_step", first, second)
        leq("wall_local_AMGM_step", second, third)
        counts["nonlinear_quaternion_edge_checks"] += 1
    for epsilon in (0.04, 0.25, 0.65):
        vertices, index, neighbor, edgeR = connection_data(4, 4, epsilon)
        M, lam = len(vertices), math.sin(epsilon)**2 / 40
        for w in (2, 5, 13):
            for mode in ("random", "uniform_i", "local_i_rotation"):
                field = np.zeros((w+1, M, 4))
                field[0, :, 0] = 1
                field[-1, :, 0] = -1
                if mode == "random":
                    z = rng.normal(size=(w-1, M, 4))
                    field[1:-1] = z / np.linalg.norm(z, axis=2, keepdims=True)
                    theta = None
                else:
                    L = w if mode == "uniform_i" else max(1, w // 2)
                    theta = np.minimum(np.arange(w+1), L) * math.pi / L
                    field[:, :, 0] = np.cos(theta)[:, None]
                    field[:, :, 1] = np.sin(theta)[:, None]
                longitudinal = float(np.sum(1 - np.sum(field[:-1] * field[1:], axis=2)))
                transverse = 0.0
                for t in range(1, w):
                    for v in vertices:
                        for axis in (0, 1):
                            u0, u1 = field[t, index[v]], field[t, index[neighbor(v, axis)]]
                            transverse += 1 - u0[0]*u1[0] - u0[1:] @ edgeR[v, axis] @ u1[1:]
                total = longitudinal + transverse
                leq("full_wall_classical_lower", 2*M*math.sqrt(lam)/(1+math.sqrt(lam)), total)
                leq("full_wall_longitudinal_lower", 2*M/w, total)
                if theta is not None:
                    formula = M * (np.sum(1-np.cos(np.diff(theta)))
                                   + math.sin(epsilon)**2 / 2 * np.sum(np.sin(theta[1:-1])**2))
                    close("explicit_uniform_path_action", total, formula)
                    counts["explicit_upper_path_checks"] += 1
                counts["full_nonlinear_wall_fields"] += 1


def continuous_haar_and_scales() -> None:
    # This two-bond, one-continuous-spin benchmark tests the Haar integral and
    # entropy formula. It is not an interacting 4D Wilson production sample.
    benchmark = []
    for beta in (0.5, 2.0, 8.0, 32.0):
        density = lambda t: 2 / math.pi * math.sqrt(max(0.0, 1-t*t))
        plus, _ = quad(lambda t: math.exp(2*beta*(t-1))*density(t), -1, 1,
                       epsabs=2e-13, epsrel=2e-13, limit=200)
        moment, _ = quad(lambda t: t*math.exp(2*beta*(t-1))*density(t), -1, 1,
                         epsabs=2e-13, epsrel=2e-13, limit=200)
        f0_scaled = ive(1, 2*beta)/beta
        A = ive(2, 2*beta)/ive(1, 2*beta)
        close("continuous_Haar_F0", plus, f0_scaled)
        mean_W = 2*moment/(plus+math.exp(-2*beta))
        expected = 2*f0_scaled*A/(f0_scaled+math.exp(-2*beta))
        close("continuous_Haar_thermal_energy", mean_W, expected)
        benchmark.append({"beta": beta, "mean_two_bond_W": mean_W,
                          "involution_KL": beta*mean_W})
        counts["continuous_Haar_quadratures"] += 2
    records["one_spin_Haar_controls"] = benchmark
    for beta in np.geomspace(1, 1e5, 32):
        radius = beta**-0.5
        theta = 2*math.asin(radius/2)
        cap = (theta - math.sin(theta)*math.cos(theta))/math.pi
        leq("S3_Haar_cap_bound", radius**3/(6*math.pi), cap, tol=2e-15)
        counts["Haar_cap_values"] += 1
    scale_rows = []
    for beta in (16, 24, 32, 40):
        # beta = log(M)/log(2): both transverse volume and width now grow.
        M = 2**beta
        w = math.ceil(beta*math.log(M))
        n, E = M*(w-1), M*(3*w-2)
        A = math.log(2)+n*math.log(6*math.pi)+1.5*n*math.log(beta)+2*E
        cost = beta*M*w*(1-math.cos(math.pi/w))
        epsilon = beta**-0.5
        lam = math.sin(epsilon)**2/40
        barrier = 2*beta*M*math.sqrt(lam)/(1+math.sqrt(lam))
        L = min(w, math.ceil(math.pi/abs(math.sin(epsilon))))
        upper = beta*M*(math.pi**2/(2*L)+math.sin(epsilon)**2*L/2)
        assert barrier <= upper
        scale_rows.append({"beta": beta, "M": M, "w": w,
                           "specified_coherent_involution_KL_lower": max(0, cost*(1-A/(beta*M*w))),
                           "specified_coherent_involution_KL_upper": cost,
                           "weak_curvature_classical_action_lower": barrier,
                           "weak_curvature_classical_action_upper": upper,
                           "no_free_energy_or_typical_exterior_claim": True})
        counts["analytic_moving_scale_rows"] += 1
    records["moving_scale_bounds"] = scale_rows


def main() -> None:
    diamond_checks()
    entropy_chain_checks()
    quaternion_checks()
    connection_checks()
    original_wilson_geometry_checks()
    wall_checks()
    continuous_haar_and_scales()
    print(json.dumps({
        "status": "PASS",
        "seed": SEED,
        "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "scipy": scipy.__version__, "platform": platform.platform()},
        "counts": dict(sorted(counts.items())),
        "max_abs_errors_or_positive_violations": dict(sorted(errors.items())),
        "records": records,
        "scope": ["finite exact rational/integer diamond controls",
                  "continuous quaternion algebra and deterministic geometry",
                  "ordinary floating spectra, not interval certificates",
                  "one-spin continuous Haar quadrature, not Wilson Gibbs sampling",
                  "no typical-exterior, free-energy or physical mass-gap conclusion"]
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
