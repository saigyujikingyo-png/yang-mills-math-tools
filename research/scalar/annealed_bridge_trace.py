"""Check the trace, gauge-sheet truncation budget, and endpoint averaging estimates."""

from fractions import Fraction
from itertools import product
from math import ceil, factorial, log, log1p, pi, sin

import numpy as np
from scipy.special import gammaincc
from scipy.stats import poisson


def endpoint_trace(kernel, x, y):
    joint = kernel[x, :, None] * kernel * kernel[:, y][None, :]
    joint /= joint.sum()
    left, right = joint.sum(1), joint.sum(0)
    standardized = joint / np.sqrt(left[:, None] * right)
    s = np.linalg.svd(standardized, compute_uv=False)
    transition = (joint / left[:, None]) @ (joint.T / right[:, None])
    for k in (1, 2, 3):
        density = np.linalg.matrix_power(transition, k) / left[None, :]
        residual = np.sum(left[:, None] * left[None, :] * (density - 1)**2)
        assert abs(residual - np.sum(s[1:]**(4*k))) < 1e-14
    return s[1:]


def verify_trace():
    angles = np.array([.04, 1.26, 2.77, 4.19, 5.16])
    magnetic = np.array([.24, -.05, -.41, .19, -.08])
    kernel = np.exp(1.7 * np.cos(angles[:, None] - angles) + magnetic[:, None] + magnetic)
    spectrum = np.array([endpoint_trace(kernel, x, y) for x, y in product(range(len(kernel)), repeat=2)])
    worst = spectrum.max()
    for m in (2, 4, 16, 32, 128):
        root = (np.sum(spectrum**(2*m), axis=1).mean())**(1/(2*m))
        assert root >= worst * len(spectrum)**(-1/(2*m)) - 1e-14
        assert root <= worst * spectrum.shape[1]**(1/(2*m)) + 1e-14
        print(f"five-state  m={m:3d}  averaged trace root {root:.7f}  worst pinned {worst:.7f}")
    one = spectrum[3]
    m, copies = 2, 4
    tensor = np.r_[1.0, one]
    singular = tensor
    for _ in range(copies - 1):
        singular = np.kron(singular, tensor)
    assert abs(np.sum(singular[1:]**(2*m)) - np.expm1(copies * log1p(np.sum(one**(2*m))))) < 2e-14


def log_haar_ball(r):
    if r < 0.005:
        return log(2 / (3*pi)) + 3*log(r) + log1p(-r*r/5 + 2*r**4/105)
    return log((r - sin(2*r)/2) / pi)


def check_wilson_cut():
    rng = np.random.default_rng(163784)
    states = rng.normal(size=(48, 4))
    states /= np.linalg.norm(states, axis=1)[:, None]
    scalar_part = np.clip(states @ states.T, -1, 1)
    external = np.exp(rng.normal(size=(2, len(states))))
    for beta, degree in ((0.25, 1), (0.75, 2), (2.299188, 6), (10., 24)):
        exact = np.exp(beta * scalar_part)
        full = exact * external[0][:, None] * external[1]
        # exp(-beta) times the partial exponential sum, evaluated in a stable form
        cut = exact * gammaincc(degree + 1, beta * (1 + scalar_part))
        weighted = cut * external[0][:, None] * external[1]
        h = poisson.sf(degree, 2*beta)
        dimension = (degree+1)*(degree+2)*(2*degree+3)//6
        assert np.all(cut >= (1-h)*exact - 1e-12) and np.all(cut <= exact + 1e-12)
        singular = np.linalg.svd(cut, compute_uv=False)
        assert sum(singular > 1e-11*singular[0]) <= dimension
        denominator = np.sqrt(full.sum(1)[:, None] * full.sum(0)[None, :])
        assert np.linalg.norm(weighted / denominator, 2) <= 1 + 1e-13
        assert np.sum((full / denominator)**2) <= dimension / (1 - h)**2
        cut_normalizer = np.sqrt(weighted.sum(1)[:, None] * weighted.sum(0)[None, :])
        exact_rho = np.linalg.svd(full / denominator, compute_uv=False)[1]
        cut_rho = np.linalg.svd(weighted / cut_normalizer, compute_uv=False)[1]
        assert abs(exact_rho - cut_rho) <= h + 1e-13

    edges, beta, zeta = 648, 2.299188, .02
    r = log1p(zeta)/(4*edges*beta)
    min_order = 2 * ceil(-edges*log_haar_ball(r)/(2*log1p(.05)))
    print(f"SU2 endpoint example  r={r:.8g}  log v={log_haar_ball(r):.7f}  even m for 1.05 factor: {min_order}")
    degree = ceil(4 * beta)
    dim = (degree+1)*(degree+2)*(2*degree+3)//6
    log_budget = edges * (log(dim) - 2*log1p(-poisson.sf(degree, 2*beta)))
    print(f"M={edges} log Hilbert-Schmidt norm squared bound = {log_budget:.5f}")
    for beta_exact, cutoff in ((Fraction("2.299188"), 16), (Fraction(10), 41)):
        mean = 2 * beta_exact
        exp_lower = sum(mean**j / factorial(j) for j in range(129))
        tail_upper = mean**(cutoff+1) / (factorial(cutoff+1) * (1-mean/(cutoff+2)) * exp_lower)
        assert edges * tail_upper < Fraction(1, 100)
        print(f"M={edges}  beta={float(beta_exact)}  L={cutoff}  rational truncation-error upper {float(edges*tail_upper):.8f}")


if __name__ == "__main__":
    verify_trace()
    check_wilson_cut()
