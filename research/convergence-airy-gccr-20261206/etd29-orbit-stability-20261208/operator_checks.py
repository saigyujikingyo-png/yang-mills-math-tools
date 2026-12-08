#!/usr/bin/env python3
"""Finite weighted-operator diagnostics for ETD29.

These are synthetic finite positive joint laws and explicit adversarial controls.
They are not Wilson Gibbs samples, interval certificates, or a mass-gap proof.
All comparisons keep the same actual finite even joint law / Markov path.
Only JSON is written to stdout; this script creates no files.
"""

from __future__ import annotations

import json
import platform
import sys

import numpy as np


SEED = 29081223
TOL = 2e-11
RNG = np.random.default_rng(SEED)
ERRORS: dict[str, float] = {}
RATIOS: dict[str, float] = {}
COUNTS: dict[str, int] = {}


def count(name: str, amount: int = 1) -> None:
    COUNTS[name] = COUNTS.get(name, 0) + amount


def close(name: str, actual, expected, scale: float = 1.0) -> None:
    error = float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))
    ERRORS[name] = max(ERRORS.get(name, 0.0), error)
    assert error <= TOL * max(1.0, scale), (name, error, scale)


def upper(name: str, actual: float, bound: float, scale: float = 1.0) -> None:
    excess = float(actual - bound)
    ERRORS[name + "_positive_excess"] = max(ERRORS.get(name + "_positive_excess", 0.0), excess)
    assert excess <= TOL * max(1.0, scale), (name, actual, bound)


def ratio(name: str, value: float) -> None:
    RATIOS[name] = max(RATIOS.get(name, 0.0), float(value))


def norm(matrix: np.ndarray) -> float:
    return float(np.linalg.svd(matrix, compute_uv=False)[0])


def delta(eta: float) -> float:
    assert 0 <= eta < 1
    return 2 * eta / (1 + np.sqrt(1 - eta * eta))


def positive_joint(nx: int, ny: int) -> np.ndarray:
    raw = np.exp(RNG.normal(0, 1.3, (nx, ny))) + 1e-4
    return raw / raw.sum()


def operators(p: np.ndarray, xi: np.ndarray) -> dict:
    assert p.shape == xi.shape and np.all(p > 0)
    close("joint_normalization", p.sum(), 1.0)
    upper("parity_amplitude", float(np.abs(xi).max()), 1.0)
    px, py = p.sum(axis=1), p.sum(axis=0)
    sx, sy = np.sqrt(px), np.sqrt(py)
    q = p / (px[:, None] * py[None, :])
    weighted_q = p / (sx[:, None] * sy[None, :])
    weighted_t = weighted_q * xi
    d_matrix = weighted_q.T @ weighted_q
    b_matrix = weighted_t.T @ weighted_t
    d_kernel = (q.T * px) @ q
    b_kernel = ((q * xi).T * px) @ (q * xi)
    close("D_kernel_weight_conversion", d_matrix, d_kernel * sy[:, None] * sy[None, :])
    close("B_kernel_weight_conversion", b_matrix, b_kernel * sy[:, None] * sy[None, :])
    close("even_actual_input_marginal", weighted_q @ sy, sx)
    close("even_actual_output_marginal", weighted_q.T @ sx, sy)
    close("D_Markov_rows", d_kernel @ py, np.ones_like(py))
    upper("B_PSD", -float(np.linalg.eigvalsh(b_matrix)[0]), 0.0)
    upper("D_PSD", -float(np.linalg.eigvalsh(d_matrix)[0]), 0.0)
    upper("T_contraction", norm(weighted_t), 1.0)
    upper("Gram_pointwise_domination", float(np.max(np.abs(b_kernel) - d_kernel)), 0.0)

    # This is the ACTUAL probability law of a pair of conditionally iid outputs.
    d_law = d_kernel * py[:, None] * py[None, :]
    close("D_pair_law_normalization", d_law.sum(), 1.0)
    weights = px[:, None, None] * q[:, :, None] * q[:, None, :]
    posterior = weights / d_kernel[None, :, :]
    close("posterior_normalization", posterior.sum(axis=0), np.ones_like(d_kernel))
    routes = xi[:, :, None] * xi[:, None, :]
    post_signed = (posterior * routes).sum(axis=0)
    post_abs = (posterior * np.abs(routes)).sum(axis=0)
    close("posterior_signed_Gram", post_signed, b_kernel / d_kernel)
    z = np.divide(post_signed, post_abs, out=np.zeros_like(post_signed), where=post_abs > 0)
    upper("posterior_phase_amplitude", float(np.abs(z).max()), 1.0)

    delta_fr = 1 - float(np.sum(np.abs(b_kernel) * py[:, None] * py[None, :]))
    delta_amp = float(np.sum(d_law * (1 - post_abs)))
    delta_phase = float(np.sum(d_law * post_abs * (1 - np.abs(z))))
    close("frustration_amp_plus_phase", delta_fr, delta_amp + delta_phase)
    conditional = p / px[:, None]
    conditional_abs_mean = np.sum(conditional * np.abs(xi), axis=1)
    conditional_second = np.sum(conditional * xi * xi, axis=1)
    overlap = float(np.sum(p * (1 - xi * xi)))
    conditional_abs_variance = float(np.sum(px * (conditional_second - conditional_abs_mean**2)))
    close("amplitude_conditional_mean_identity", delta_amp, 1 - np.sum(px * conditional_abs_mean**2))
    close("amplitude_overlap_variance_identity", delta_amp, overlap + conditional_abs_variance)
    upper("overlap_lower_bound", overlap, delta_amp)
    upper("nonnegative_phase_loss", -delta_phase, 0.0)
    positive_route = (posterior * np.maximum(routes, 0)).sum(axis=0)
    negative_route = (posterior * np.maximum(-routes, 0)).sum(axis=0)
    close("positive_phase_formula", delta_phase,
          2 * np.sum(d_law * np.minimum(positive_route, negative_route)))
    p_fr = 0.5 * float(np.sum(d_law * (1 - post_signed**2)))
    upper("pfr_lower_frustration", p_fr, delta_fr)
    upper("pfr_upper_frustration", delta_fr, 2 * p_fr)

    centered_d = d_matrix - sy[:, None] * sy[None, :]
    centered_radius = max(0.0, float(np.linalg.eigvalsh(centered_d)[-1]))
    upper("centered_even_radius", centered_radius, 1.0)
    gamma = max(0.0, 1 - centered_radius)
    norm_squared = norm(weighted_t)**2
    loss_bound = gamma * delta_fr / (2 + delta_fr)
    upper("new_gamma_delta_norm_bound", norm_squared, 1 - loss_bound)

    # Independent four-edge integral, with all actual marginal weights retained.
    four_weights = (
        px[:, None, None, None] * px[None, :, None, None]
        * py[None, None, :, None] * py[None, None, None, :]
        * q[:, None, :, None] * q[:, None, None, :]
        * q[None, :, :, None] * q[None, :, None, :]
    )
    four_parities = (
        xi[:, None, :, None] * xi[:, None, None, :]
        * xi[None, :, :, None] * xi[None, :, None, :]
    )
    l4 = float(np.trace(d_matrix @ d_matrix))
    b_trace_square = float(np.trace(b_matrix @ b_matrix))
    close("even_four_cycle_integral", four_weights.sum(), l4)
    close("signed_four_cycle_integral", np.sum(four_weights * four_parities), b_trace_square)
    count("weighted_joint_operator_evaluations")
    return {
        "px": px, "py": py, "Q": weighted_q, "T": weighted_t,
        "D": d_matrix, "B": b_matrix, "D_kernel": d_kernel, "B_kernel": b_kernel,
        "delta_fr": delta_fr, "delta_amp": delta_amp, "delta_phase": delta_phase,
        "overlap": overlap, "p_fr": p_fr, "gamma": gamma,
        "norm_squared": norm_squared, "certified_norm_loss": loss_bound,
        "L4": l4, "trace_B_square": b_trace_square,
    }


def compare_reference(p: np.ndarray, d: np.ndarray, rho: np.ndarray, eta: float) -> None:
    upper("reference_rho_envelope", float(np.abs(rho).max()), eta)
    xi = (d + rho) / (1 + d * rho)
    actual, relative = operators(p, xi), operators(p, d)
    bound = delta(eta)
    gram_difference = np.abs(actual["B_kernel"] - relative["B_kernel"])
    upper("dimension_free_Gram_kernel", float(np.max(gram_difference - bound * actual["D_kernel"])), 0.0)
    op_difference = norm(actual["T"] - relative["T"])
    upper("dimension_free_single_operator", op_difference, bound)
    gram_op_difference = norm(actual["B"] - relative["B"])
    upper("dimension_free_Gram_operator", gram_op_difference, bound)
    frustration_difference = abs(actual["delta_fr"] - relative["delta_fr"])
    upper("dimension_free_frustration", frustration_difference, bound)
    trace_difference = abs(actual["trace_B_square"] - relative["trace_B_square"])
    upper("dimension_free_four_cycle_trace", trace_difference, bound * actual["L4"])
    if bound > 0:
        ratio("Gram_kernel_over_Delta_D", float(np.max(gram_difference / (bound * actual["D_kernel"]))))
        ratio("single_operator_over_Delta", op_difference / bound)
        ratio("Gram_operator_over_Delta", gram_op_difference / bound)
        ratio("frustration_difference_over_Delta", frustration_difference / bound)
        ratio("four_cycle_trace_difference_over_Delta_L4", trace_difference / (bound * actual["L4"]))
    count("reference_comparisons")


def random_joint_checks() -> None:
    dimensions = ((1, 1), (1, 4), (4, 1), (2, 3), (3, 2), (4, 4), (5, 3), (3, 6))
    etas = (0.0, 0.01, 0.2, 0.65, 0.9)
    for nx, ny in dimensions:
        for case in range(12):
            p = positive_joint(nx, ny)
            d = np.tanh(RNG.normal(0, 1.7, (nx, ny)))
            eta = etas[case % len(etas)]
            rho = eta * RNG.uniform(-1, 1, (nx, ny))
            compare_reference(p, d, rho, eta)
            count("random_nonuniform_joint_cases")
    # Sharp one-edge norm comparison and nearly sharp off-diagonal Gram comparison.
    for eta in (0.05, 0.7):
        half_shift = np.tanh(np.arctanh(eta) / 2)
        compare_reference(np.ones((1, 1)), np.array([[-half_shift]]), np.array([[eta]]), eta)
        compare_reference(np.array([[0.13, 0.87]]),
                          np.array([[-half_shift, 1 - 1e-10]]), np.array([[eta, 0.0]]), eta)
        count("sharp_reference_control_pairs")


def nonstationary_path_checks() -> dict:
    per_length = {}
    for length in range(1, 11):
        for case in range(6):
            sizes = RNG.integers(2, 7, size=length + 1)
            pi = RNG.dirichlet(np.full(int(sizes[0]), 0.7))
            q_product = np.eye(int(sizes[0]))
            xi_product = q_product.copy()
            d_product = q_product.copy()
            eta = (0.02, 0.2, 0.6, 0.9)[case % 4]
            connectors = 0
            for step in range(length):
                transition = np.exp(RNG.normal(0, 1.0, (int(sizes[step]), int(sizes[step + 1])))) + 1e-4
                transition /= transition.sum(axis=1, keepdims=True)
                next_pi = pi @ transition
                q_weighted = np.sqrt(pi)[:, None] * transition / np.sqrt(next_pi)[None, :]
                close("path_actual_forward_marginal", q_weighted @ np.sqrt(next_pi), np.sqrt(pi))
                close("path_actual_backward_marginal", q_weighted.T @ np.sqrt(pi), np.sqrt(next_pi))
                d = np.tanh(RNG.normal(0, 1.4, transition.shape))
                if step % 3 == 1:
                    rho = np.zeros_like(d)
                    connectors += 1
                else:
                    rho = eta * RNG.uniform(-1, 1, transition.shape)
                xi = (d + rho) / (1 + d * rho)
                q_product = q_product @ q_weighted
                xi_product = xi_product @ (q_weighted * xi)
                d_product = d_product @ (q_weighted * d)
                pi = next_pi
            bound = delta(eta)
            difference = xi_product - d_product
            upper("path_positive_kernel_domination", float(np.max(np.abs(difference) - bound * q_product)), 0.0)
            op_difference = norm(difference)
            upper("dimension_free_path_operator", op_difference, bound)
            ratio("path_operator_over_Delta", op_difference / bound)
            ratio("path_entry_over_Delta_Qpath", float(np.max(np.abs(difference) / (bound * q_product))))
            upper("even_path_contraction", norm(q_product), 1.0)
            count("nonstationary_positive_paths")
            count("path_unchanged_connector_edges", connectors)
        per_length[str(length)] = 6

        # Positive, nonuniform, changing marginals, one near-sharp changed edge
        # and length-1 unchanged nearly deterministic-parity connectors.
        marginals = [RNG.dirichlet(np.arange(1, (i % 4) + 3, dtype=float)) for i in range(length + 1)]
        eta = 0.65
        critical = np.tanh(np.arctanh(eta) / 2)
        xi_product = np.eye(len(marginals[0]))
        d_product = xi_product.copy()
        for step in range(length):
            q_weighted = np.sqrt(marginals[step])[:, None] * np.sqrt(marginals[step + 1])[None, :]
            if step == 0:
                d_value = -critical
                xi_value = (d_value + eta) / (1 + d_value * eta)
            else:
                d_value = xi_value = 1 - 1e-8
            xi_product = xi_product @ (q_weighted * xi_value)
            d_product = d_product @ (q_weighted * d_value)
        actual = norm(xi_product - d_product)
        expected = delta(eta) * (1 - 1e-8)**(length - 1)
        close("near_sharp_nonstationary_path", actual, expected)
        upper("near_sharp_path_bound", actual, delta(eta))
        ratio("near_sharp_path_over_Delta", actual / delta(eta))
        count("near_sharp_nonstationary_paths")
    return per_length


def adversarial_controls() -> dict:
    hadamard = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                         [1, 1, -1, -1], [1, -1, -1, 1]], dtype=float)
    pure_phase = []
    for amplitude in (1.0, 1 - 1e-6):
        out = operators(np.full((4, 4), 1 / 16), amplitude * hadamard)
        close("pure_phase_norm", out["norm_squared"], amplitude**2 / 4)
        close("pure_phase_amplitude_loss", out["delta_amp"], 1 - amplitude**2)
        close("pure_phase_signed_loss", out["delta_phase"], 3 * amplitude**2 / 4)
        pure_phase.append({key: out[key] for key in ("delta_amp", "delta_phase", "delta_fr", "gamma", "norm_squared")})
        count("pure_sign_cancellation_controls")
    pure_amplitude = []
    for amplitude in (0.2, 0.8):
        out = operators(positive_joint(3, 5), np.full((3, 5), amplitude))
        close("pure_amplitude_norm", out["norm_squared"], amplitude**2)
        close("pure_amplitude_loss", out["delta_amp"], 1 - amplitude**2)
        close("pure_amplitude_no_phase_loss", out["delta_phase"], 0.0)
        pure_amplitude.append({key: out[key] for key in ("delta_amp", "delta_phase", "delta_fr", "gamma", "norm_squared")})
        count("pure_amplitude_controls")

    pi = np.array([0.01] + [0.99 / 4] * 4)
    transition = np.zeros((5, 5))
    transition[0, 0] = 1
    transition[1:, 1:] = 1 / 4
    unmixed = pi[:, None] * transition
    sign = np.ones((5, 5))
    sign[1:, 1:] = hadamard
    rare = []
    for epsilon in (1e-2, 1e-4, 1e-6, 1e-8):
        p = (1 - epsilon) * unmixed + epsilon * pi[:, None] * pi[None, :]
        out = operators(p, (1 - 1e-10) * sign)
        close("rare_trap_even_gap", out["gamma"], 2 * epsilon - epsilon**2)
        upper("rare_trap_large_mean_frustration", 0.7, out["delta_fr"])
        upper("rare_trap_near_unit_norm", 1 - 3 * epsilon - 3e-10, out["norm_squared"])
        naive_excess = out["norm_squared"] - (1 - out["delta_fr"] / (2 + out["delta_fr"]))
        assert naive_excess > 0.2, ("gamma omission must be detected", epsilon, naive_excess)
        rare.append({"epsilon": epsilon, **{key: out[key] for key in (
            "delta_fr", "gamma", "norm_squared", "certified_norm_loss")},
            "false_gamma_one_bound_excess": naive_excess})
        count("rare_trap_controls")
    return {"pure_sign_cancellation": pure_phase, "pure_amplitude": pure_amplitude,
            "rare_traps": rare, "counterexample_to_omitting_gamma_confirmed": True}


def weak_source_checks() -> dict:
    """Check the late bounded-source theorem on paid good-set and trap inputs."""
    def check_vectors(out: dict, scale: float, omega: float, samples: int) -> None:
        py, t, dm = out["py"], out["T"], out["D"]
        sy = np.sqrt(py)
        delta_fr = max(0.0, out["delta_fr"])
        coefficient = delta_fr / (scale * (2 + delta_fr))
        for j in range(samples):
            if j == 0:
                f = np.ones_like(py)
            elif j == 1:
                f = np.zeros_like(py)
            elif j == 2:
                f = np.eye(len(py))[int(np.argmin(py))]
            else:
                f = RNG.uniform(-1, 1, len(py))
            g = np.abs(f)
            m2 = float(np.dot(py, g * g))
            variance = m2 - float(np.dot(py, g))**2
            weighted_g = sy * g
            energy = m2 - float(weighted_g @ dm @ weighted_g)
            upper("paid_bounded_WPI_input", variance, scale * energy + omega)
            actual = float(np.linalg.norm(t @ (sy * f))**2)
            upper("new_bounded_source_step", actual, (1 - coefficient) * m2 + omega / scale)
            # Averaging with plain contraction keeps the old remainder and
            # improves the old delta/(8s) contraction coefficient pointwise.
            upper("same_remainder_bounded_step", actual,
                  (1 - coefficient / 2) * m2 + omega / (2 * scale))
            upper("same_remainder_improves_old_coefficient",
                  delta_fr / (8 * scale), coefficient / 2)
            count("bounded_source_vectors")

    for index in range(24):
        nx, ny = 3 + index % 3, 3 + index % 4
        p = positive_joint(nx, ny)
        out = operators(p, np.tanh(RNG.normal(0, 1.4, p.shape)))
        keep = np.ones(ny, dtype=bool)
        keep[int(np.argmin(out["py"]))] = False
        mass = float(out["py"][keep].sum())
        minorant = float(out["D_kernel"][np.ix_(keep, keep)].min())
        # D>=minorant on GxG implies Var g <= E_D/[minorant*pi(G)] + pi(Gc).
        scale = max(1.0, 1 / (minorant * mass))
        check_vectors(out, scale, 1 - mass, 16)
        count("actual_good_set_WPI_models")

    hadamard = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                        [1, 1, -1, -1], [1, -1, -1, 1]], dtype=float)
    pi = np.array([0.01] + [0.99 / 4] * 4)
    q0 = np.zeros((5, 5))
    q0[0, 0] = 1
    q0[1:, 1:] = 1 / 4
    signs = np.ones((5, 5))
    signs[1:, 1:] = hadamard
    rows = []
    for epsilon in (1e-2, 1e-4, 1e-6, 1e-8):
        transition = (1 - epsilon) * q0 + epsilon * np.broadcast_to(pi, (5, 5))
        out = operators(pi[:, None] * transition, (1 - 1e-10) * signs)
        scale, omega = (1 - epsilon)**-2, float(pi[0])
        check_vectors(out, scale, omega, 32)
        zeta = omega / out["delta_fr"]
        assert 0 < zeta < 1 / 3
        coefficient = out["delta_fr"] / (scale * (2 + out["delta_fr"]))
        vector = np.sqrt(pi)
        for steps in range(1, 101):
            vector = out["T"] @ vector
            actual = float(vector @ vector)
            bound = 3 * zeta + (1 - 3 * zeta) * (1 - coefficient)**steps
            upper("bounded_source_affine_path", actual, bound)
            count("bounded_source_path_steps")
        # A unit-variance rare indicator leaves the bounded input class and
        # must violate any claim that this were an all-L2 spectral inequality.
        invalid = np.zeros(5)
        invalid[0] = 1
        invalid_output = float(np.linalg.norm(out["T"] @ invalid)**2)
        false_bound = 1 - coefficient + omega / scale
        assert invalid_output > false_bound + 0.1
        rows.append({"epsilon": epsilon, "s": scale, "omega": omega,
                     "zeta": zeta, "steps": 100, "actual_marker_L2": float(np.sqrt(actual)),
                     "new_marker_L2_bound": float(np.sqrt(bound)),
                     "global_odd_norm_squared": out["norm_squared"],
                     "invalid_unbounded_source_excess": invalid_output - false_bound})
        count("bounded_source_rare_trap_models")
    return {"rare_trap_paths": rows,
            "unbounded_source_misuse_rejected": True,
            "scope": "Finite actual matrix laws with proved good-set or block WPI inputs; no Wilson WPI estimate."}


def main() -> None:
    random_joint_checks()
    path_lengths = nonstationary_path_checks()
    controls = adversarial_controls()
    weak_controls = weak_source_checks()
    report = {
        "status": "PASS",
        "scope": "Synthetic finite positive joint laws and nonstationary Markov paths; no Wilson Gibbs sampling or continuum certification.",
        "seed": SEED,
        "environment": {"python": sys.version.split()[0], "implementation": platform.python_implementation(),
                        "numpy": np.__version__, "machine": platform.machine(), "dtype": "float64",
                        "absolute_tolerance": TOL},
        "counts": COUNTS,
        "random_path_cases_by_length": path_lengths,
        "maximum_absolute_errors_and_positive_bound_excesses": ERRORS,
        "maximum_observed_comparison_ratios": RATIOS,
        "adversarial_controls": controls,
        "bounded_source_weak_controls": weak_controls,
        "limitations": [
            "Floating finite diagnostics, not interval or formal certificates.",
            "All reference comparisons preserve the same finite even kernels and actual marginals.",
            "No estimate of physical-scale even gaps, trace reserves, actual source-weighted occupation, or a Yang-Mills mass gap.",
        ],
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
