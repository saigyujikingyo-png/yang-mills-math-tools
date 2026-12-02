"""Rebuild the comparison figure from raw stage outputs and exact sums."""

import csv
from fractions import Fraction as Q
from math import log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from columns.hamiltonian import temporal_witness
from scalar.electric import fourth, ratios


ROOT = Path(__file__).resolve().parents[1]
TEAL = "#007a78"
OCHRE = "#ad4d1a"
INK = "#213445"


def slab_panel(ax):
    for subdir, replicated in (("", False), ("replication", True)):
        with (ROOT / "slabs" / subdir / "responses.csv").open() as stream:
            rows = [row for row in csv.DictReader(stream) if row["field"] == "scalar"]
        for beta in sorted({float(row["beta"]) for row in rows}):
            subset = [row for row in rows if float(row["beta"]) == beta]
            offset = 0.0 if replicated else (-0.25 if beta == 2.6 else 0.25)
            values = 1e3 * np.array([[float(row[key]) for row in subset]
                                     for key in ("difference", "ci95_lo", "ci95_hi")])
            x = [int(row["T"]) + offset for row in subset]
            label = r"$\beta=2.6$ 独立复测" if replicated else rf"$\beta={beta:g}$ 首批"
            ax.errorbar(x, values[0], yerr=[values[0] - values[1], values[2] - values[0]],
                        fmt="D" if replicated else ("o" if beta == 2.6 else "s"),
                        color=INK if replicated else (TEAL if beta == 2.6 else OCHRE),
                        elinewidth=1.6, ms=6, capsize=4, label=label)
    ax.axhline(0, color="#75828c", ls="--", lw=1)
    ax.set(xlabel=r"时间厚度 $T$（格点步数）", ylabel=r"中心标量均值之差 $\times 10^3$",
           xlim=(5.1, 10.9), xticks=[6,10], ylim=(-0.65, 2.15))
    ax.legend(frameon=False, loc="upper center", fontsize=9)


def time_panel(ax):
    n = [8, 16, 32, 64, 128, 256]
    rate = [float(temporal_witness(Q(1, i), 1, Q(1, 1000))[1]) for i in n]
    ax.plot(n, rate, "o-", color=TEAL, label="有限时间格距的下界", lw=2, ms=5)
    ax.axhline(3 / (4 * log(32)), color=OCHRE, ls="--", label=r"极限 $3/(4\log 32)$")
    ax.set_xscale("log", base=2)
    ax.set(xticks=n, xticklabels=[str(i) for i in n], ylim=(0.185, 0.221),
           xlabel=r"每单位时间的格点步数 $1/\epsilon$",
           ylabel=r"能量下界 $\kappa/\epsilon$")
    ax.legend(frameon=False, loc="lower right", fontsize=9)


def insertion_panel(fig, ax):
    beta, d = 2.6, 8
    A, B = ratios(beta)
    times = np.arange(-2, d + 3)
    image = np.empty((len(times), len(times)))
    for i, s in enumerate(times):
        for j, t in enumerate(times):
            same, neighbours = fourth(A, B, d, int(s), int(t))
            image[i, j] = 4 * (same + 12 * neighbours) / A**(4 * d)
    lim = np.max(np.abs(image))
    cm = ax.imshow(image, origin="lower", extent=(times[0]-0.5, times[-1]+0.5,
                   times[0]-0.5, times[-1]+0.5), cmap="RdBu_r", vmin=-lim, vmax=lim,
                   interpolation="nearest", aspect="auto")
    ax.set(xlabel=r"第一次作用插入时刻 $t$", ylabel=r"第二次作用插入时刻 $s$",
           xticks=[-2,0,2,4,6,8,10], yticks=[-2,0,2,4,6,8,10])
    bar = fig.colorbar(cm, ax=ax, fraction=.043, pad=.03)
    bar.set_label("归一化有符号权重", fontsize=9)


def scalar_panel(ax):
    beta = np.geomspace(0.25, 12, 220)
    A, B = np.array([ratios(float(z)) for z in beta]).T
    h, x, y, a = (B/A)**4, A**2, A**2*B, A**4
    def g(z):
        return z / (1-z)
    common = -.25 + .5*g(h)
    fixed = common + 1.5*g(x) + 4.5*g(y) - 7*g(a)
    projected = common + 3*g(x) + 9*g(y) - 13*g(a)
    ax.plot(beta, projected, color=TEAL, lw=2.5, label=r"零动量立方标量 $S_O$")
    ax.plot(beta, fixed, color=OCHRE, lw=2.2, label=r"固定小方格 $S_p$")
    ax.axhline(0, color="#75828c", ls="--", lw=1)
    ax.set(xlabel=r"时间小方格系数 $\beta_t$（在 $\beta_s=0$ 求导）",
           ylabel=r"二阶对数关联的长时间斜率 $S$", xlim=(0,12.3), ylim=(-.36,2.12))
    ax.legend(frameon=False, loc="upper left", fontsize=9)


def main():
    plt.rcParams.update({"font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
                         "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#92a0a9", "axes.unicode_minus": False})
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.2))
    fig.subplots_adjust(left=.092, right=.965, bottom=.09, top=.83, wspace=.28, hspace=.52)
    fig.suptitle("四维格点上的边界响应、标量传播与时间连续极限", x=.06, y=.972,
                 ha="left", fontsize=22, fontweight="bold")
    fig.text(.06,.916,"纯 SU(2) Wilson 理论   ·   空间截面为三维周期格点",
             color="#526570", fontsize=12)
    titles = ["完整动态层中的中心响应", "固定空间格距的能隙下界",
              "两个磁小方格插入怎样相消", "空间求和改变了二阶传播系数"]
    subtitles = [r"$L=4$，边界绕圈角为 2，误差棒为逐组 95% 区间",
                 r"$\tau=1$，$\sigma=0.001$，时间格距逐次减半",
                 r"探针在时刻 0 与 8，$\beta_t=2.6$，颜色保留每个插入对的符号",
                 r"在每个有限距离求导后，取无限时间窗与长距离极限"]
    for ax, title, subtitle in zip(axes.flat, titles, subtitles):
        ax.set_title(title, loc="left", fontsize=15, fontweight="bold", pad=30)
        ax.text(0,1.035,subtitle,ha="left",transform=ax.transAxes,fontsize=9.1,color="#536570")
    for ax in (axes[0,0],axes[0,1],axes[1,1]):
        ax.grid(True, axis="y", color="#e3e8eb", lw=.8)
        ax.set_axisbelow(True)
    slab_panel(axes[0,0])
    time_panel(axes[0,1])
    insertion_panel(fig,axes[1,0])
    scalar_panel(axes[1,1])
    fig.savefig(ROOT/"research-stages.png", dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
