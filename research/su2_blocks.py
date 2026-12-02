"""Conditional plaquette means on a two-link block of 4D Wilson SU(2)."""

from functools import lru_cache

import numpy as np
from scipy.special import ive, logsumexp


@lru_cache(maxsize=12)
def sphere_rule(order):
    """Gauss–Chebyshev rule for one coordinate of a Haar unit quaternion."""
    if order < 2:
        raise ValueError("Quadrature order must be at least two.")
    angles = np.pi * np.arange(1, order + 1) / (order + 1)
    nodes = np.cos(angles)
    weights = 2 * np.sin(angles) ** 2 / (order + 1)
    nodes.setflags(write=False)
    weights.setflags(write=False)
    return nodes, weights


def mean_length(kappa):
    """I_2(kappa)/I_1(kappa), with its continuous value at zero."""
    kappa = np.asarray(kappa, dtype=float)
    if np.any(~np.isfinite(kappa)) or np.any(kappa < 0):
        raise ValueError("The concentration must be finite and nonnegative.")
    value = np.divide(ive(2, kappa), ive(1, kappa),
                      out=np.zeros_like(kappa), where=kappa > 1e-5)
    return np.where(kappa <= 1e-5, kappa * (0.25 - kappa**2 / 96), value)


def _log_sphere_partition(kappa):
    safe = np.maximum(kappa, 1e-5)
    regular = safe + np.log(2 * ive(1, safe) / safe)
    return np.where(kappa < 1e-5, np.log1p(kappa**2 / 8), regular)


def _log_sinhc(z):
    safe = np.maximum(z, 1e-4)
    regular = safe + np.log(-np.expm1(-2 * safe)) - np.log(2 * safe)
    return np.where(z < 1e-4, np.log1p(z**2 / 6), regular)


def _weighted_mean(log_weights, values):
    weights = np.exp(log_weights - np.max(log_weights))
    return np.sum(weights * values) / np.sum(weights)


def plaquette(beta, a_parallel, a_perpendicular, b_length, order=128):
    """Mean of x·y with exterior sums a,b; units use beta Tr(U_p)/2.

    a_parallel is the signed component of a along b. At b=0 the choice
    of axis has no effect. Both exterior sums have length at most five.
    """
    parameters = (beta, a_parallel, a_perpendicular, b_length)
    if not all(np.isfinite(parameters)) or min(beta, a_perpendicular, b_length) < 0:
        raise ValueError("Expected finite parameters and nonnegative lengths and beta.")
    if np.hypot(a_parallel, a_perpendicular) > 5 + 1e-12 or b_length > 5:
        raise ValueError("An exterior sum consists of five unit staples.")
    t, weights = sphere_rule(order)
    # This form avoids cancellation near b=1, t=-1.
    radius = np.sqrt((b_length - 1) ** 2 + 2 * b_length * (1 + t))
    kappa = beta * radius
    transverse = beta * a_perpendicular * np.sqrt(1 - t**2)
    log_weights = (np.log(weights) + beta * a_parallel * t
                   + _log_sinhc(transverse) + _log_sphere_partition(kappa))
    projection = (1 + b_length * t) / radius
    return float(_weighted_mean(log_weights, mean_length(kappa) * projection))


def collinear_crosscheck(beta, a_signed, b_signed, order=96):
    """Independent double quadrature, integrating the S² relative angle first."""
    t, weights = sphere_rule(order)
    x, y = t[:, None], t[None, :]
    transverse = np.sqrt((1 - x*x) * (1 - y*y))
    z = beta * transverse
    safe = np.maximum(z, 1e-3)
    coth_minus_inverse = np.where(z < 1e-3, z / 3 - z**3 / 45,
                                  1 / np.tanh(safe) - 1 / safe)
    log_weights = (np.log(weights[:, None]) + np.log(weights[None, :])
                   + beta * (a_signed * x + b_signed * y + x * y) + _log_sinhc(z))
    return float(_weighted_mean(log_weights, x * y + transverse * coth_minus_inverse))


def loop_radial(beta, fields, order=128):
    """Mean trace of the product, with signed central fields on successive links.

    Compose central link distributions by positive angular quadrature, then
    apply the shared plaquette Boltzmann weight. The intermediate scalar is
    the real part of the partial quaternion product.
    """
    fields = tuple(fields)
    if not fields or any(not np.isfinite(f) or abs(f) > 5 for f in fields):
        raise ValueError("Provide signed finite exterior fields in [-5,5].")
    if not np.isfinite(beta) or beta < 0:
        raise ValueError("beta must be finite and nonnegative.")
    t, w = sphere_rule(order)
    weights = np.log(w)
    log_law = weights + beta * fields[0] * t
    st = t[:, None] * t[None, :]
    radius = np.sqrt(1 - t**2)
    perpendicular = radius[:, None] * radius[None, :]
    kernels = {}
    for field in fields[1:]:
        if field not in kernels:
            k = beta * field
            kernels[field] = weights[None, :] + k * st + _log_sinhc(abs(k) * perpendicular)
        log_law = logsumexp(log_law[:, None] + kernels[field], axis=0)
        log_law -= np.max(log_law)
    return float(_weighted_mean(log_law + beta*t, t))


def bad_cell_log_bound(beta, deficit):
    """Log of the elementary chessboard upper bound per occupied bad cell.

    Uses the Haar small-ball lower bound 8 eps³/(3 pi³). The choice of eps
    minimizes the resulting exponent when it lies in (0, pi/2].
    """
    if not np.isfinite(beta) or beta <= 0 or not 0 < deficit <= 2:
        raise ValueError("Expected beta>0 and a plaquette deficit in (0,2].")
    epsilon = min(np.pi / 2, 1 / np.sqrt(8 * beta))
    log_volume_lower = np.log(8 / (3 * np.pi**3)) + 3 * np.log(epsilon)
    return min(0.0, -beta * deficit / 4 + 48 * beta * epsilon**2 - 4 * log_volume_lower)
