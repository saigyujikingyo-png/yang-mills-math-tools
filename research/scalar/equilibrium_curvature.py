"""Fourier comparison for the short-distance Wilson scalar in four dimensions."""

import argparse
from functools import lru_cache
from math import pi
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from scalar.shell_variance import full_covariance


@lru_cache(maxsize=None)
def covariance_classes(n, order=58):
    """The 5 absolute cross covariances for 12 spatial faces at either site."""
    cutoff = min(pi * n, 96.)
    nodes, weights = roots_legendre(order)
    angles = (nodes + 1) * (cutoff/(2*n))
    weights *= cutoff / (2*pi*n)
    lam = 4*np.sin(angles/2)**2
    x, y, z = lam[:, None, None], lam[None, :, None], lam[None, None, :]
    energy = 2*np.arcsinh(np.sqrt(x + y + z) / 2)
    measure = weights[:, None, None] * weights[None, :, None] * weights[None, None, :]
    measure *= np.exp(-n*energy) / (2*np.sinh(energy))
    cos_x, cos_y = np.cos(angles)[:, None, None], np.cos(angles)[None, :, None]
    same, crossed = (x + y) * measure, (y*z/4) * measure
    return np.array([same.sum(), (same*cos_x).sum(), (same*cos_x*cos_y).sum(),
                     crossed.sum(), (crossed*cos_x).sum()])


def clover_covariance(n, dimension=3, u=1.):
    c = covariance_classes(n)
    normalization = 1 + u/2
    # log1p and expm1 retain the correlations when the disconnected term is O(1).
    log_ratio = -dimension/2 * np.log1p(-(u*c/normalization)**2)
    values = np.expm1(log_ratio) / normalization**dimension
    return float(np.array([1, 2, 1, 4, 4]) @ values / 12)


def second_difference(n):
    return clover_covariance(n) - 2*clover_covariance(n+1) + clover_covariance(n+2)


def figures(lags, scaled, masses, diff_masses):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scalar.open_gram_figure import style

    style()
    fig, panels = plt.subplots(1, 2, figsize=(9.4, 3.75), layout="constrained")
    ax, energies = panels
    ax.axhline(1, color="#45596c", ls="--", lw=1.1)
    ax.plot(lags, scaled, "o-", color="#176f76", markersize=3)
    ax.set(xscale="log", xlabel="时间距离（细格步数）",
           ylabel=r"$n^8 C(n)$ 除以解析极限", title="四维格点 Maxwell 曲率的立方标量")
    for ys, base, color, label in [(masses, 8, "#176f76", "原标量"),
                                   (diff_masses, 10, "#ae622e", "二阶时间差")]:
        energies.plot(lags, ys, "o-", label=label, color=color, markersize=3)
        energies.axhline(base, color=color, ls="--", lw=1.1, alpha=.7)
    energies.set(xscale="log", xlabel="时间距离（细格步数）",
                 ylabel="格步距离乘一步有效能量", title="时间差将衰减幂从 8 改为 10")
    energies.legend(frameon=False)
    for panel in panels:
        panel.grid(axis="y", alpha=.18)
    fig.savefig(Path(__file__).with_name("equilibrium-curvature.png"), dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true")
    options = parser.parse_args()
    for n in (1, 3, 8):
        np.testing.assert_allclose(covariance_classes(n)[0], full_covariance(n),
                                   rtol=2e-8, atol=1e-12)
    for n in (4, 24, 100):
        np.testing.assert_allclose(covariance_classes(n), covariance_classes(n, 82),
                                   rtol=5e-7, atol=2e-15)
    lags = np.array([2, 3, 4, 6, 8, 12, 18, 24, 36, 48, 72, 100, 160, 240])
    coefficient = 3 / (6*pi**4 * 1.5**5)
    scaled, masses, diff_masses = [], [], []
    for lag in lags:
        n = int(lag)
        scaled.append(n**8 * clover_covariance(n) / coefficient)
        masses.append(-n*np.log(clover_covariance(n+1)/clover_covariance(n)))
        diff_masses.append(-n*np.log(second_difference(n+1)/second_difference(n)))
    print("n       n^4 single-plane covariance        n^8 C / limit     n m0      n m2")
    for i in (0, 4, 7, 11, len(lags)-1):
        n = int(lags[i])
        print(f"{n:3d}           {n**4 * covariance_classes(n)[0]:.9f}              "
              f"{scaled[i]:.6f}    {masses[i]:.4f}   {diff_masses[i]:.4f}")
    np.testing.assert_allclose(scaled[-1], 1., atol=.001)
    if options.figure:
        figures(lags, scaled, masses, diff_masses)
