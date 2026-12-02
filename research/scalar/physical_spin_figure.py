"""Electric representation weights on one plaquette and rigorous 4D cutoff bounds."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.physical_spin_cutoff import exponent, magnetic_loop, single_link_law


def draw():
    plt.rcParams.update({
        "font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
        "font.size": 10,
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.4, 4.1), layout="constrained")
    colors = ["#536672", "#27887F", "#A86F2B", "#7D5082"]
    left.axhline(.5, ls=":", lw=1, color="#9CA7AA", zorder=0)
    for (beta, labels), color in zip(
            [(8, 30), (32, 52), (128, 80), (512, 150)], colors, strict=True):
        law = single_link_law(magnetic_loop(beta, labels), period=4)
        survival = np.cumsum(law[::-1])[::-1]
        left.step(np.arange(labels), survival, where="post", color=color,
                  lw=2, label=rf"$\beta={beta}$")
    left.set(xlim=(0, 55), ylim=(-.025, 1.04),
             xlabel=r"单边最高权阈值 $J$（自旋为 $j/2$）",
             ylabel=r"热态权重 $\Pr(j\geq J)$")
    left.set_title("单个空间磁面 · 四个时间步", loc="left", fontweight="bold")
    left.legend(frameon=False, fontsize=9)

    beta, volume, period = 2.299188, 6**3, 8
    cutoffs = np.arange(18, 49)
    decay = np.array([exponent(beta, cutoff) for cutoff in cutoffs])
    op_bound = np.minimum(1, 4*np.sqrt(3*volume)*np.exp(-decay/2))
    trace_bound = np.minimum(1, 12*period*volume*np.exp(-decay))
    right.semilogy(cutoffs, op_bound, color=colors[0], lw=2.3, label="一步转移的相对算子误差")
    right.semilogy(cutoffs, trace_bound, color=colors[1], lw=2.3, label="八步热迹的相对损失")
    right.axvline(40, color="#9CA7AA", ls=":", lw=1)
    for bound, color, label in [(op_bound, colors[0], r"$4.85\times10^{-8}$"),
                                 (trace_bound, colors[1], r"$4.70\times10^{-15}$")]:
        value = bound[cutoffs == 40][0]
        right.plot(40, value, "o", color=color, ms=5)
        right.annotate(label, (40, value), xytext=(5, 6),
                       textcoords="offset points", color=color, fontsize=9)
    right.set(xlim=(18, 48.8), ylim=(1e-22, 2),
              xlabel=r"在每条空间边保留最高权 $j<J$", ylabel="解析误差上界")
    right.set_yticks([1, 1e-5, 1e-10, 1e-15, 1e-20])
    right.set_title(r"四维 Wilson 格 · $6^3\times8$,  $\beta=2.299188$",
                    loc="left", fontweight="bold")
    right.legend(frameon=False, loc="lower left", fontsize=9)
    for axis in (left, right):
        axis.grid(axis="y", color="#E1E6E7", zorder=0)
        axis.set_axisbelow(True)
    fig.savefig(Path(__file__).with_name("spin-cutoff.png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
