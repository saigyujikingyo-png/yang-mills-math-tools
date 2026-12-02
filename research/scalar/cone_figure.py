"""Plot a section of the energy–momentum cone and two exact spectral examples."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np


def log_difference(n, mass):
    # C(n) = exp(-m*n) * (1+n)^(-3), a positive Laplace transform.
    log_c = -mass * n - 3 * np.log1p(n)
    log_ratio = -mass - 3 * np.log1p(1 / (1 + n))
    return log_c + np.log(-np.expm1(log_ratio))


def main():
    families = [f.name for f in font_manager.fontManager.ttflist if "Noto Sans CJK" in f.name]
    if families:
        plt.rcParams["font.family"] = families[0]
    fig, (cone, long_time) = plt.subplots(1, 2, figsize=(10.3, 4.05), layout="constrained")
    blue, orange, grey = "#23617b", "#a64623", "#61727d"
    p = np.linspace(-11, 11, 1201)
    ceiling = 10.0
    cone.fill_between(p, np.minimum(np.abs(p), ceiling), ceiling, color="#ebeff0")
    for k, color in ((-8, orange), (0, blue), (8, orange)):
        in_band = (abs(p - k) <= 3) & (abs(p) <= ceiling)
        cone.fill_between(p, abs(p), ceiling, where=in_band, color=color, alpha=0.46)
    cone.plot(p, abs(p), c=grey, lw=1)
    cone.axhline(5, color=orange, lw=1.2, ls="--")
    cone.axhline(1.5, color=blue, lw=1.2, ls=":")
    cone.text(-4.3, 5.15, r"$E_*=5$", color=orange, fontsize=10)
    cone.text(0.0, 1.1, r"$m=1.5$", color=blue, fontsize=9, ha="center")
    cone.set(xlim=(-11, 11), ylim=(0, ceiling), xlabel=r"空间动量分量 $p_1$",
             ylabel=r"能量 $E$", title="四维能量动量谱的一个截面")
    cone.set_xticks([-8, -5, -3, 0, 3, 5, 8])
    cone.text(0, 9.0, "原频带", ha="center", color="#163c50")
    cone.text(7.3, 9.0, "取样副本", ha="center", color="#662c18")

    n = 2.0 ** np.arange(0, 10)
    for mass, color, marker, name in ((0.0, orange, "o", "无隙，阈值 0"),
                                       (0.5, blue, "s", "有隙，阈值 0.5")):
        estimate = (log_difference(n, mass) - log_difference(2 * n, mass)) / n
        long_time.plot(n, estimate, c=color, marker=marker, label=name, ms=4)
        long_time.axhline(mass, color=color, ls=":", lw=1)
    long_time.set(xscale="log", xticks=[1, 4, 16, 64, 256], xticklabels=[1, 4, 16, 64, 256],
                  ylim=(-0.06, 2.0), xlabel=r"物理时间步数 $n$（步长取 1）",
                  ylabel=r"$-\log(D_{2n}/D_n)\,/\,n$", title="倍时检验对两种正谱的读数")
    long_time.legend(frameon=False)
    long_time.grid(axis="y", alpha=0.24)
    fig.savefig(Path(__file__).with_name("cone-sampling.png"), dpi=185)


if __name__ == "__main__":
    main()
