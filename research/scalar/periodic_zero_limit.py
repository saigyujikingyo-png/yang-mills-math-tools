"""Check the one-site asymptotics inputs and plot the exact angular potential."""

from itertools import combinations
from math import sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from scipy.special import ai_zeros, ive
import sympy as sp

from scalar.open_gram_figure import style


def check_gram_potential():
    """Use the full 3 by 3 matrix, including non-diagonal Gram entries."""
    x = sp.Matrix(3, 3, sp.symbols("x:9", real=True))
    gram = x * x.T
    potential = 2 * sum(x.row(i).cross(x.row(j)).norm() ** 2
                        for i, j in combinations(range(3), 2))
    assert sp.expand(potential - gram.trace() ** 2 + (gram ** 2).trace()) == 0


def check_wilson_frequencies():
    for beta in (32, 128, 512, 2048, 8192):
        degrees = np.arange(1, int(9 * sqrt(beta)) + 1)
        multiplier = ive(degrees + 1, beta) / ive(1, beta)
        scale = np.minimum(degrees * (degrees + 2) / beta, 1.)
        ratios = (1. - multiplier) / scale
        assert np.all((ratios > .30) & (ratios < 1.01))
        print(f"beta {beta:4d}, tested {degrees[-1]:3d} Wilson multipliers, "
              f"minimum scaled defect {min(ratios):.6f}")


def energy_bounds():
    airy1, airy2 = -ai_zeros(2)[0]
    roots = np.sort(np.roots([-96., 3416., -37216., 124281.]))
    scale = 2 ** (-1 / 3)
    angular_cost = 1.5 * 12 ** (1 / 3)
    ground = (3 * scale * airy1, roots[0])
    first = (scale * (2 * airy1 + airy2), roots[1])
    assert scale * (airy1 + 2 * angular_cost) > first[0]
    assert .38649 < first[0] - ground[1] < first[1] - ground[0] < 5.28017
    print(f"Airy and Ritz limits on the gap: "
          f"{first[0] - ground[1]:.9f} to {first[1] - ground[0]:.9f}")
    return ground, first


def make_figure(ground, first):
    style()
    fig, (shape, energies) = plt.subplots(1, 2, figsize=(9.6, 3.65),
                                         gridspec_kw={"width_ratios": [1.3, 1.]},
                                         layout="constrained")
    intervals = 90
    barycentric = np.array([(i, j, intervals - i - j)
                            for i in range(intervals + 1)
                            for j in range(intervals + 1 - i)]) / intervals
    p1, p2, p3 = barycentric.T
    xy = mtri.Triangulation(p2 + .5 * p3, sqrt(3) / 2 * p3)
    values = 1 - (p1 ** 2 + p2 ** 2 + p3 ** 2)
    shading = shape.tripcolor(xy, values, shading="gouraud", cmap="viridis",
                              vmin=0., vmax=2/3)
    shape.plot([0, .5, 1, 0], [0, sqrt(3)/2, 0, 0], color="#30383c", lw=.7)
    shape.text(.5, -.035, "两个独立方向", ha="center", va="top", fontsize=9)
    shape.text(.5, sqrt(3)/2+.025, "秩一 · 全部共线", ha="center", fontsize=9)
    shape.scatter(.5, sqrt(3)/6, color="white", edgecolor="#292f34", s=25, zorder=3)
    shape.annotate("三个方向等强", (.5, sqrt(3)/6), xytext=(.99, .59),
                   arrowprops={"arrowstyle": "-", "color": "#30383c"},
                   bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9},
                   fontsize=9, ha="center")
    shape.set_title("九个分量的势能形状", pad=8)
    shape.set(aspect="equal", xlim=(-.055, 1.1), ylim=(-.07, .98))
    shape.axis("off")
    colorbar = fig.colorbar(shading, ax=shape, shrink=.72, pad=.015,
                           ticks=[0., 1/3, 2/3])
    colorbar.set_ticklabels(["0", "1/3", "2/3"])
    colorbar.set_label(r"$V\,/\,r^4$")

    palette = ("#145f6a", "#b86b30")
    for i, (lo, hi) in enumerate((ground, first)):
        energies.plot([lo, hi], [i, i], color=palette[i], lw=4, solid_capstyle="butt")
        energies.plot([lo, hi], [i, i], "|", color=palette[i], markersize=14, mew=1.5)
        for bound in (lo, hi):
            energies.text(bound, i+.13, f"{bound:.3f}", ha="center",
                          color=palette[i], fontsize=9)
    energies.axvspan(ground[1], first[0], color="#d6e4dc", alpha=.75)
    energies.set(xlim=(5.05, 11.35), ylim=(-.55, 1.55), yticks=[0, 1],
                 yticklabels=["基态", "首个激发"], xlabel="九维极限算子的能量",
                 title="同一标量扇区的解析上下界")
    energies.grid(axis="x", alpha=.16)
    energies.set_axisbelow(True)
    energies.spines["left"].set_visible(False)
    energies.tick_params(axis="y", length=0)
    fig.savefig(Path(__file__).with_name("periodic-zero-shape.png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    check_gram_potential()
    check_wilson_frequencies()
    make_figure(*energy_bounds())
