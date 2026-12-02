"""Spatial comparison modes, temporal iteration and the price of taking a trace."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.su2_bridge_seed import check_slab


def main():
    plt.rcParams.update({"font.family": ["Noto Sans CJK JP", "DejaVu Sans"], "font.size": 10.5,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
    colors = ["#245b88", "#b8542a", "#187b6e"]
    ax = axes[0]
    for b, color in zip((1, 2), colors):
        modes = check_slab((3, 3, 3), b, 0.2, 0.2)
        ax.plot(np.arange(1, len(modes)+1), modes, color=color, lw=2,
                drawstyle="steps-post", label=f"厚度 {b} 格")
        ax.scatter([1], [modes[0]], color=color, s=27)
    ax.set(title="高斯比较中的 81 个空间方向", xlabel="空间模式，按典型相关降序", ylabel="两张中间切片的典型相关")
    ax.set_ylim(0, .32)
    ax.legend(frameon=False)

    ax = axes[1]
    steps = np.arange(1, 9)
    for seed, label, color in zip((.49, 13/44, 856/27329),
                                  ("假设初值 0.49", "全格各向同性 β = 0.2", "全格异向缩放的严格界"), colors):
        bound = 0.5 / np.cosh(steps * np.arccosh(0.5/seed))
        ax.semilogy(steps, bound, marker="o", ms=3, lw=2, color=color, label=label)
    ax.set(title="同一时间块重复拼接", xlabel="厚度相对初始块的倍数", ylabel="最坏钉端最大相关的上界", xticks=[1, 2, 4, 6, 8])
    ax.legend(frameon=False, loc="lower left", fontsize=9)

    ax = axes[2]
    orders = np.arange(2, 66, 2)
    rho = .35
    for count, color in zip((1, 12, 648), colors):
        trace = np.expm1(count*np.log1p(rho**(2*orders)))
        ax.plot(orders, trace**(1/(2*orders)), lw=2.2, color=color, label=f"{count} 个自由度")
    ax.axhline(.5, ls=":", lw=1.3, c="#454d51")
    ax.text(43, .59, "拼接阈值 1/2", color="#454d51", fontsize=9)
    ax.set_yscale("log")
    ax.set(title="独立二态系统的全谱迹检验", xlabel="条件平均的谱矩阶数", ylabel="中心化迹的 2m 次方根")
    ax.legend(frameon=False, fontsize=9)
    for axis in axes:
        axis.grid(axis="y", lw=.6, alpha=.22)
    fig.subplots_adjust(left=.065, right=.986, bottom=.18, top=.9, wspace=.36)
    fig.savefig(Path(__file__).with_name("bridge-scales.png"), dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
