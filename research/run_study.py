"""Generate the SU(2) boundary-response figure and numerical table."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from su2_blocks import loop_radial, mean_length, plaquette


def make_figure(target, reference_beta):
    plt.rcParams.update({
        "font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "bold",
        "axes.unicode_minus": False, "figure.facecolor": "white",
    })
    fig = plt.figure(figsize=(13.3, 7.1), layout="constrained")
    panels = fig.add_gridspec(2, 2, width_ratios=(1.12, 1))
    geometry = fig.add_subplot(panels[:, 0])
    response = fig.add_subplot(panels[0, 1])
    strip = fig.add_subplot(panels[1, 1])
    fig.suptitle("四维 SU(2) 格点上的局部边界响应", fontsize=19, fontweight="bold")

    along = np.linspace(-5, 5, 151)
    across = np.linspace(0, 5, 76)
    field = np.full((len(across), len(along)), np.nan)
    for j, perp in enumerate(across):
        for i, parallel in enumerate(along):
            if np.hypot(parallel, perp) <= 5:
                field[j, i] = plaquette(reference_beta, parallel, perp, 5)
    levels = np.linspace(-1, 1, 31)
    surface = geometry.contourf(along, across, field, levels, cmap="RdBu_r")
    geometry.contour(along, across, field, [0], colors="#384551", linewidths=1.0)
    theta = np.linspace(0, np.pi, 301)
    geometry.plot(5*np.cos(theta), 5*np.sin(theta), color="#6f7882", lw=0.8)
    geometry.scatter([-2, 0, 3, 5], [0]*4, marker="o",
                     c=["#972d39"]*2 + ["#087f73"]*2, edgecolors="white",
                     s=58, zorder=4, linewidths=1)
    for position in (-2, 0, 3, 5):
        geometry.text(position, -0.15, str(position), ha="center", va="top", fontsize=9)
    geometry.set(xlim=(-5.35, 5.35), ylim=(-0.52, 5.3), aspect="equal",
                 xlabel="左侧外场沿右侧方向的分量", ylabel="左侧外场的垂直分量",
                 title=f"两条边共享的小方格  ·  β = {reference_beta:g}，右侧外场长度为 5")
    geometry.set_xticks([-5, -3, -1, 1, 3, 5])
    cb = fig.colorbar(surface, ax=geometry, location="bottom", shrink=.82, pad=.075,
                      ticks=[-1, -.5, 0, .5, 1], aspect=34)
    cb.set_label("归一化 Wilson 小方格迹的条件期望")

    betas = np.geomspace(.2, 128, 150)
    for a, other, color, label in (
            (0, -2, "#972d39", "部分抵消的外场（0 与 −2）"),
            (5, 3, "#087f73", "同向的外场（5 与 3）")):
        differences = [plaquette(b, a, 0, 5) - plaquette(b, other, 0, 5) for b in betas]
        response.plot(betas, differences, color=color, label=label + "，两边", lw=2)
        loop_betas = np.geomspace(.2, 128, 58)
        loop_differences = [loop_radial(b, (a, 5, 5, 5)) - loop_radial(b, (other, 5, 5, 5))
                            for b in loop_betas]
        response.plot(loop_betas, loop_differences, color=color, label=label + "，四边",
                      ls="--", lw=1.7)
        delta = plaquette(reference_beta, a, 0, 5) - plaquette(reference_beta, other, 0, 5)
        response.scatter([reference_beta], [delta], s=31, zorder=4, color=color)
    response.axvline(reference_beta, ls=":", lw=1, color="#68747a", zorder=0)
    response.set(xscale="log", ylim=(-.08, 2.08), xlabel="Wilson 逆耦合 β",
                 ylabel="条件期望之差", title="翻转同一条外部边的影响")
    response.legend(loc="upper left", frameon=False, fontsize=7)
    response.grid(axis="y", lw=.6, alpha=.25)

    distances = np.arange(1, 41)
    for b, color in ((2.6, "#d27631"), (8, "#397b99"), (32, "#59396e")):
        strip.plot(distances, mean_length(b)**distances, color=color, lw=2, label=f"β = {b:g}")
    strip.set(xlim=(1, 40), ylim=(-.03, 1.03), xlabel="距改变的端点的步数 j",
              ylabel="响应 / 2", title="固定侧边的细条带  ·  横向小方格的精确响应")
    strip.grid(axis="y", lw=.6, alpha=.25)
    strip.legend(frameon=False, fontsize=8)
    fig.savefig(target, dpi=175, bbox_inches="tight")
    plt.close(fig)


def write_table(path, reference_beta):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["beta", "P_a0_b5", "P_a-2_b5", "P_a5_b5", "P_a3_b5",
                         "delta_cancelling", "delta_aligned", "strip_length_lattice_units",
                         "full_loop_delta_cancelling", "full_loop_delta_aligned"])
        for beta in sorted({0.5, 1, 2, 2.6, 4, 8, 16, 32, 64, 128, reference_beta}):
            means = [plaquette(beta, a, 0, 5) for a in (0, -2, 5, 3)]
            full = [loop_radial(beta, (a, 5, 5, 5)) for a in (0, -2, 5, 3)]
            values = means + [means[0] - means[1], means[2] - means[3],
                              -1 / np.log(mean_length(beta)), full[0] - full[1], full[2] - full[3]]
            writer.writerow([beta, *[f"{v:.12g}" for v in values]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beta", type=float, default=2.6,
                        help="Coupling for the boundary geometry slice.")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    if not 0.2 <= args.beta <= 128:
        parser.error("Choose a figure coupling from 0.2 through 128.")
    args.out.mkdir(parents=True, exist_ok=True)
    make_figure(args.out / "boundary-response.png", args.beta)
    write_table(args.out / "response.csv", args.beta)
