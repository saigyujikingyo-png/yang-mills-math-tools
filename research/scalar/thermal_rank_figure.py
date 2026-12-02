"""Thermal entropy threshold for the selected phase and a free relativistic calibration."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .thermal_translate_rank import bulk_log_z


def draw():
    plt.rcParams.update({"font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
                         "font.size": 10, "axes.unicode_minus": False,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.4, 4.1), layout="constrained")
    blue, teal, orange = "#3A596E", "#267D74", "#AD6337"
    b = np.linspace(0, 5.0, 160)
    for count, color in [(1, "#A9BCC0"), (2, "#789AA0"), (4, blue), (8, teal)]:
        bound = 3-2*b/count
        positive = bound >= 0
        left.plot(b[positive], bound[positive], color=color, lw=2,
                  label=rf"$k={count}$")
    left.axhline(3, color=orange, lw=2.5, label=r"$k\to\infty$")
    left.set(xlim=(-.035, 5.03), ylim=(-.04, 3.38),
             xticks=[0, 1, 2, 3, 4, 5], yticks=[0, 1, 2, 3],
             xlabel=r"短圆熵的对数增长系数 $b$", ylabel=r"无量纲质量阈值 $C\ell\,\Delta$")
    left.legend(frameon=False, fontsize=9, loc="lower right", ncols=2)
    left.set_title("原连续相 · 独立摆放探针数与质量下界", loc="left", fontweight="bold")

    log_sizes = np.linspace(4, 30, 160)
    for alpha, color in [(2.4, orange), (3, blue), (3.6, teal)]:
        values = []
        for log_size in log_sizes:
            size = np.expm1(log_size)
            t = alpha*log_size
            values.append((2*bulk_log_z(size,t)-bulk_log_z(size,2*t))/log_size)
        right.semilogy(log_sizes, values, lw=2.2, color=color, label=rf"$C\ell m={alpha:g}$")
    right.set(xlim=(4, 30), ylim=(1e-14, 1e4),
              yticks=[1e-12, 1e-8, 1e-4, 1, 1e4],
              xlabel=r"空间边长的对数 $\log L$",
              ylabel=r"二阶热熵 $(-\log u)/\log L$")
    right.legend(frameon=False, fontsize=9, loc="lower left")
    right.set_title("自由有质量标量 · 热压校准", loc="left", fontweight="bold")
    for axis in (left, right):
        axis.grid(axis="y", color="#DEE5E6", lw=.8)
        axis.set_axisbelow(True)
    fig.savefig(Path(__file__).with_name("thermal-rank.png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
