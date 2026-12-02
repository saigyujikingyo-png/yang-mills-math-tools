"""Check a temporal Wilson block with nonzero magnetic action and count its dependencies."""

from collections import Counter
from itertools import combinations, product
from math import acosh, cosh, exp, sinh, tanh

import numpy as np
from scipy.special import ive


def kernel_error_envelope(r):
    return r * (4 - 3 * r + r * r) / (1 - r) ** 3


def finite_couplings(beta, coupling):
    b = round(4 * beta)
    fundamental = ive(2, beta) / ive(1, beta)
    epsilon = kernel_error_envelope(fundamental**b)
    # At group identity all terms are positive. Bound the discarded tail by Turán.
    partial = sum((j + 1) ** 2 * (ive(j + 1, beta) / ive(1, beta)) ** b for j in range(1, 25))
    tail = sum((j + 1)**2 * (fundamental**b)**j for j in range(25, 90))
    assert partial <= epsilon + 1e-13 and tail < 1e-12
    delta = b * coupling / beta
    theta = 18 * epsilon + 180 * tanh(delta)
    print(f"beta_t={beta:5d} b={b:4d}  identity excess {partial:.9f}  envelope {epsilon:.9f}  row {theta:.9f}  gap*tau >= {acosh(1 / (2*theta)) / (b/beta):.8f}")
    assert theta < 0.5


def finite_group_gauge_check():
    """Compare direct Haar sum to an independently factorized magnetic two-step bridge."""
    signs = np.array(list(product((-1, 1), repeat=4)), dtype=int)
    incidence = signs * np.roll(signs, -1, axis=1)
    beta = 1.3
    maximum_error = 0
    for x, y, magnetic in product(signs[:5], signs[8:13], (0.0, .27, .83)):
        initial = exp(magnetic * np.prod(x))
        direct = 0.0
        coarse = 0.0
        for z in signs:
            low_sum = np.exp(beta * (incidence @ (x * z))).mean()
            high_sum = np.exp(beta * (incidence @ (z * y))).mean()
            direct += initial * exp(magnetic * np.prod(z)) * low_sum * high_sum / len(signs)
        direct /= cosh(beta)**8
        for h in incidence:
            upper = h * y
            densities = 1 + tanh(beta)**2 * x * upper
            bridge_means = np.tanh(beta * (x + upper))
            magnetic_mean = cosh(magnetic) + sinh(magnetic) * np.prod(bridge_means)
            coarse += initial * np.prod(densities) * magnetic_mean / len(incidence)
        maximum_error = max(maximum_error, abs(direct - coarse))
        assert abs(direct - coarse) < 2e-13 * max(1, direct)
    print(f"75 complete open-square Z2 integrals, maximal discrepancy {maximum_error:.2e}")


def check_support(size, blocks):
    spatial = list(product(*(range(length) for length in size)))
    counts = {"electric": Counter(), "magnetic": Counter()}

    def shift(v, i):
        result = list(v)
        result[i] = (v[i] + 1) % size[i]
        return tuple(result)

    def record(kind, sites):
        assert len(sites) == len(set(sites))
        for site in sites:
            counts[kind][site] += len(sites) - 1

    for k, v in product(range(blocks), spatial):
        next_k = (k + 1) % blocks
        for i in range(3):
            record("electric", [("x", k, v, i), ("x", next_k, v, i), ("h", k, v), ("h", k, shift(v, i))])
        for i, j in combinations(range(3), 2):
            edges = [(v, i), (shift(v, i), j), (shift(v, j), i), (v, j)]
            corners = [v, shift(v, i), shift(v, j), shift(shift(v, i), j)]
            support = [(tag, time, *edge) for tag, time in (("x", k), ("x", next_k), ("u", k)) for edge in edges]
            record("magnetic", support + [("h", k, w) for w in corners])
    expectations = {"electric": {"x": 6, "h": 18, "u": 0}, "magnetic": {"x": 120, "h": 180, "u": 60}}
    for kind, table in counts.items():
        for tag, expected in expectations[kind].items():
            assert {value for key, value in table.items() if key[0] == tag} == ({expected} if expected else set())
    print(f"coarse factor incidence counts verified on {size} x {blocks}")


if __name__ == "__main__":
    finite_group_gauge_check()
    check_support((3, 4, 3), 5)
    scaled_magnetic = 1 / 4000  # lambda * tau
    for beta_t in (4, 16, 64, 256, 1024):
        finite_couplings(beta_t, scaled_magnetic)
    epsilon = kernel_error_envelope(exp(-6))
    theta = 18 * epsilon + 180 * tanh(4 * scaled_magnetic)
    print(f"temporal continuum  epsilon <= {epsilon:.9f}  theta <= {theta:.9f}  gap*tau >= {acosh(1 / (2*theta)) / 4:.9f}")
