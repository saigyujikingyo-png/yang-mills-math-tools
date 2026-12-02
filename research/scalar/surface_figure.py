"""Spatial plaquette patches and the exact finite-volume vacuum-overlap estimate."""

from itertools import product
from math import log10
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from scalar.plaquette_surface import overlap_at_eight
from scalar.strong_layers import ANCHOR_PARITIES, SHIFTS, vacuum_overlap_bound


def patch_polygons(shift, side=2):
    faces = []
    for point in product(range(side + 1), repeat=3):
        for axes, target in ANCHOR_PARITIES.items():
            i, j = axes
            if max(point[i], point[j]) >= side:
                continue
            if tuple((point[d] - shift[d]) % 2 for d in axes) != target:
                continue
            origin = np.array(point)
            ei, ej = np.eye(3, dtype=int)[[i, j]]
            faces.append([origin, origin + ei, origin + ei + ej, origin + ej])
    return faces


def spatial_panel(fig, slot, layers, title, colors):
    ax = fig.add_subplot(slot, projection="3d")
    for layer in layers:
        polygons = patch_polygons(SHIFTS[layer])
        ax.add_collection3d(Poly3DCollection(polygons, facecolors=colors[layer],
                                              edgecolors="#25434b", linewidths=1.0,
                                              alpha=0.76, zsort="average"))
    ax.view_init(elev=24, azim=-55)
    ax.set(xlim=(0, 2), ylim=(0, 2), zlim=(0, 2), box_aspect=(1, 1, 1))
    ax.set_axis_off()
    ax.set_title(title, loc="left", fontsize=13, pad=1)
    return ax


def main():
    plt.rcParams.update({"font.family": ["Noto Sans CJK JP", "DejaVu Sans"], "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(11.7, 4.4), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=(1, 1, 1.16))
    colors = ("#3a8695", "#dc885a")
    left = spatial_panel(fig, grid[0], [0], "每条边属于一个方环", colors)
    middle = spatial_panel(fig, grid[1], [0, 1], "每条边连接两张面", colors)
    left.text2D(0.5, 0.01, "单组可独立求解的强磁面", transform=left.transAxes, ha="center")
    middle.legend(handles=[Patch(facecolor=colors[i], label=s) for i, s in
                           enumerate(("第一组", "第二组"))], loc="lower center",
                  frameon=False, ncol=2, bbox_to_anchor=(.5, -.03))

    ax = fig.add_subplot(grid[2])
    lengths = (4, 6, 8, 10)
    coarse = [-log10(vacuum_overlap_bound(8, s)) for s in lengths]
    exact = [-log10(float(overlap_at_eight(s))) for s in lengths]
    ax.plot(lengths, coarse, "o--", color="#6d7782", label="只保留一组平行方环")
    ax.plot(lengths, exact, "o-", color="#186778", label="整个闭曲面的角色积分")
    ax.set(xlabel=r"周期盒边长 $L$（空间格数）", ylabel=r"重叠上界的 $-\log_{10}$",
           xticks=lengths, ylim=(0, 79))
    ax.set_title("两个真空的重叠", loc="left", fontsize=13, pad=10)
    ax.grid(axis="y", alpha=.19)
    ax.set_axisbelow(True)
    ax.annotate("亏格 129", xy=(8, exact[2]), xytext=(6.3, 45),
                arrowprops={"arrowstyle": "->", "color": "#304b50"}, color="#304b50")
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    fig.suptitle(r"两组 Wilson 磁面拼成闭曲面　·　$\tau|\Gamma|=8$",
                 fontsize=16, x=.01, ha="left")
    fig.savefig(Path(__file__).with_name("plaquette-surface.png"), dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
