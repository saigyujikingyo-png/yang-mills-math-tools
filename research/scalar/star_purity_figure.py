"""Plot the weak-coupling star projections and a separate thermal calibration."""

from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.star_exterior_transfer import relative_star, tau_integral
from scalar.thermal_phase_multiplicity import elementary, probabilities


def modes(diagonal, opposite, transverse):
    return np.array([diagonal + opposite + 2 * transverse,
                     diagonal + opposite - 2 * transverse, diagonal - opposite])


def draw():
    plt.rcParams.update({"font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
                         "font.size": 10, "axes.unicode_minus": False,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.6, 4.3), layout="constrained")
    tau = tau_integral()
    total = modes(.5, (4*tau-1)/6, (1-tau)/6)
    one = total - modes(1/6, 1/6, 1/6)
    full = total - modes(*[float(x) for x in relative_star()])
    colors = ["#395568", "#328476", "#C26938"]
    locations = np.arange(3)
    for shift, values, label, color in zip(
            [-.24, 0., .24], [total, one, full], ["全场", "积分中心边后", "积分 67 边后"],
            colors, strict=True):
        left.bar(locations + shift, values, width=.22, color=color, label=label, zorder=3)
    left.set_xticks(locations, ["四面同向", "两对反向", "对内反向\n（两个模式）"])
    left.set_title("四维 Wilson 格 · 局部弱耦合极限", loc="left", fontweight="bold")
    left.set_ylabel("各模式的单色曲率协方差本征值")
    left.set_ylim(0, .94)
    left.legend(ncol=3, loc="upper left", frameon=False, fontsize=9,
                handlelength=1, columnspacing=.9)

    times = np.geomspace(8., 144., 110)
    lower_one, lower_two = [], []
    for period in times:
        levels = [i*np.exp(-.28*period)+(j+k)*.43 for i, j, k in product((0, 1), repeat=3)]
        p = probabilities(np.sort(levels), period)
        u, e2, e3 = p@p, elementary(p, 2), elementary(p, 3)
        lower = 0.
        if u > .5:
            lower = np.log((1+np.sqrt(2*u-1))**2 / (2*(1-u))) / period
        lower_one.append(lower)
        tail = 3*e3/e2
        lower_two.append(max(0., np.log(max(e2-tail, np.finfo(float).tiny) / tail) / period))
    right.axhline(.43, color=colors[0], ls="--", label="极限中其余激发的阈值 0.43")
    right.plot(times, lower_two, color=colors[1], lw=2.6, label="容许两个低能级的迹下界")
    right.plot(times, lower_one, color=colors[2], lw=2.6, label="只保留一个真空的迹下界")
    right.set_title("近简并正转移 · 可解谱校准", loc="left", fontweight="bold")
    right.set_xlabel("时间周期（模型单位）")
    right.set_ylabel("从周期迹推出的能量下界")
    right.set_xlim(times[0], times[-1])
    right.set_ylim(-.018, .50)
    right.legend(loc="center right", frameon=False, fontsize=9)
    for ax in (left, right):
        ax.grid(axis="y", color="#dfe5e8", zorder=0)
    fig.savefig(Path(__file__).with_name("star-purity.png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
