"""三态正链的钉端相关、有限热迹和热圆中点。运行 python3 scalar/bridge_phase_transfer.py。"""

from itertools import product
from math import acosh, exp, expm1, log1p

import numpy as np


BASIS = np.column_stack((
    np.array([1, 1, 1]) / np.sqrt(3),
    np.array([1, -1, 0]) / np.sqrt(2),
    np.array([1, 1, -2]) / np.sqrt(6),
))


def transfer(time, delta):
    return (BASIS * np.exp(-time * np.array([0., 1., 1. + delta]))) @ BASIS.T


def tensor_power(matrix, number):
    result = np.ones((1, 1))
    for _ in range(number):
        result = np.kron(result, matrix)
    return result


def max_pinned_hgr(delta):
    kernel = transfer(5, delta)
    correlations = []
    for left, right in product(range(3), repeat=2):
        joint = kernel[left, :, None] * kernel * kernel[None, :, right]
        marginals = joint.sum(axis=1)[:, None] * joint.sum(axis=0)[None, :]
        singular_values = np.linalg.svd(joint / np.sqrt(marginals), compute_uv=False)
        correlations.append(singular_values[1])
    return max(correlations)


def finite_path_check(copies, delta, period, distance, band):
    """完整有限构型矩阵实现式 (3)，直接积分两条带与两条空弧。"""
    power_basis = tensor_power(BASIS, copies)
    occupation = np.array([state.count(1) for state in product(range(3), repeat=copies)])
    normalizer = (power_basis * np.sqrt((copies + 1) / (1 + occupation))) @ power_basis.T
    flip = np.outer(BASIS[:, 1], BASIS[:, 2]) + np.outer(BASIS[:, 2], BASIS[:, 1])
    signal = np.zeros_like(power_basis)
    for i in range(copies):
        signal += np.kron(np.kron(np.eye(3**i), flip), np.eye(3**(copies - i - 1)))
    insertion = np.kron(normalizer, signal / np.sqrt(copies))

    def step(time):
        return tensor_power(transfer(time, delta), 2 * copies)

    full = step(band)
    assert full.min() > 0
    half = step(band / 2)
    local = (half @ insertion @ half) / full
    weighted = full * local
    numerator = np.trace(weighted @ step(distance - band)
                         @ weighted @ step(period - distance - band))
    measured = numerator / np.trace(step(period))
    p = exp(-period) / (1 + exp(-period) + exp(-(1 + delta) * period))
    predicted = -expm1((copies + 1) * log1p(-p)) * (
        exp(-delta * distance) + exp(-delta * (period - distance))
    )
    np.testing.assert_allclose(measured, predicted, rtol=2e-12, atol=1e-14)
    return measured


def midpoint(period, h=1.0):
    energies = np.exp2(-np.arange(1, 100))
    return 2 * np.sum(energies * np.expm1(-h * energies)**2
                      * np.exp(-(period / 2 - h) * energies))


if __name__ == "__main__":
    epsilon = 2 * exp(-5)
    bound = 4 * epsilon / (1 - epsilon)**2
    assert bound < 1 / 8
    print(f"uniform HGR bound {bound:.8f}, gap bound {acosh(4)/5:.8f}")
    for delta in (1/2, 1/8, 1/128):
        maximum = max_pinned_hgr(delta)
        assert maximum <= bound
        print(f"delta={delta:.7f}, max pinned HGR={maximum:.8f}")
    for copies in (1, 2):
        value = finite_path_check(copies, 1/2, 4, 1.5, .25)
        print(f"K={copies}, directly summed covariance={value:.12f}")
    for period in (32, 64, 128, 256):
        print(f"P={period}, P^3 D={period**3 * midpoint(period):.6f}")
