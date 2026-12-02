"""Radial projection of the four-dimensional Maxwell energy-momentum density."""

from fractions import Fraction
from math import factorial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn

from scalar.open_gram_figure import style


def radius_density(q):
    return (7 / 16) * q**2 * (15 - 30 * q**2 + 23 * q**4)


def cumulative(q):
    return (35 * q**3 - 42 * q**5 + 23 * q**7) / 16


def check_transform():
    """Invert the joint law on the time axis and away from it."""
    assert cumulative(Fraction(1, 2)) == Fraction(415, 2048)
    assert cumulative(1) == 1
    for t, r in [(1, 0), (1.4, 0.35), (1.1, 1.1), (1.5, 2.3)]:
        def angular(energy):
            return quad(lambda q: radius_density(q) * spherical_jn(0, energy * r * q),
                        0, 1, epsabs=1e-12)[0]

        integral = quad(lambda e: np.exp(-t * e) * e**7 / factorial(7) * angular(e),
                        0, 65 / t, epsabs=1e-11)[0]
        expected = ((t**2 + r**2)**2 + 2 * (t**2 - r**2)**2) / (3 * (t**2 + r**2)**6)
        np.testing.assert_allclose(integral, expected, atol=5e-13)


def draw():
    style()
    fig, (cone, angles) = plt.subplots(1, 2, figsize=(10.1, 4), layout="constrained")
    grid = np.linspace(0, 13, 340)
    p, e = np.meshgrid(grid, grid)
    density = np.exp(-e) * p**2 * (15 * e**4 - 30 * e**2 * p**2 + 23 * p**4)
    density = np.ma.masked_where(p > e, density)
    colored = cone.pcolormesh(p, e, density / density.max(), shading="auto",
                              cmap="viridis", rasterized=True)
    cone.plot(grid, grid, color="#344458", linewidth=1)
    cone.text(8.1, 6.2, r"$|\mathbf{P}|=E$", rotation=41, color="#344458", fontsize=10)
    cone.set(xlim=(0, 13), ylim=(0, 13), xlabel=r"放大后的空间动量模 $|\mathbf{P}|$",
             ylabel=r"放大后的能量 $E$", title="四维能量动量谱的径向投影")
    bar = fig.colorbar(colored, ax=cone, shrink=0.86, pad=0.03, ticks=[0, 0.5, 1])
    bar.set_label(r"$e^{-E}$ 加权后的相对密度")
    q = np.linspace(0, 1, 501)
    angles.plot(q, radius_density(q), color="#176f76", linewidth=2)
    inside = q <= 0.5
    angles.fill_between(q[inside], radius_density(q[inside]), color="#75b9b4", alpha=0.8)
    angles.axvline(0.5, color="#577679", linestyle="--", linewidth=1)
    angles.text(0.245, 1.76, "阴影占 20.26%", ha="center", fontsize=11, color="#20595c")
    angles.set(xlim=(0, 1), ylim=(0, 3.7), xlabel=r"动量模与能量之比 $|\mathbf{P}|/E$",
               ylabel="条件概率密度", title="任一正能带内的动量分布")
    angles.grid(axis="y", alpha=0.18)
    fig.savefig(Path(__file__).with_name("equilibrium-momentum.png"), dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    check_transform()
    draw()
    print("Fourier–Laplace inversion passed. The inner half of the cone carries 415/2048.")
