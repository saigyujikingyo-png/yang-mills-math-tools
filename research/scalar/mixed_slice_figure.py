"""Plot the measured center interval and its independently fitted Wilson witnesses."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t as student


def main():
    base = Path(__file__).parent
    data = [json.loads((base/"mixed_slice_smearing_data"/f"summary{n}.json").read_text())
            for n in (3, 6)]
    families = {font.name for font in font_manager.fontManager.ttflist}
    cjk = "Noto Sans CJK SC" if "Noto Sans CJK SC" in families else "Noto Sans CJK JP"
    plt.rcParams.update({"font.family": [cjk, "DejaVu Sans"], "font.size": 11,
                         "axes.unicode_minus": False})
    fig, (time, measurement) = plt.subplots(1, 2, figsize=(11.3, 4.55),
                                           gridspec_kw={"width_ratios": [1.10, 1]})
    fig.subplots_adjust(left=.082, right=.97, top=.78, bottom=.26, wspace=.30)
    blue, orange, dark = "#23667f", "#b4502d", "#273945"

    for y, n in ((1., 3), (0., 6)):
        points = np.linspace(0, .75, n+1)
        time.hlines(y, 0, .75, color="#b8c7ce", lw=2, zorder=1)
        time.hlines(y, .25, .50, color=blue, lw=3, zorder=2)
        time.scatter(points, np.zeros_like(points)+y, s=34, facecolor="white",
                     edgecolors=dark, linewidth=1.1, zorder=3)
        time.scatter([.25, .50], [y, y], s=57, color=blue, zorder=4)
    time.axvline(.375, ymin=.15, ymax=.93, ls="--", color=orange, lw=1.1)
    time.text(.375, 1.36, "半圆中心", ha="center", color=orange, fontsize=10)
    time.text(.25, -.32, "左读数", ha="center", color=blue, fontsize=10)
    time.text(.50, -.32, "右读数", ha="center", color=blue, fontsize=10)
    time.set(ylim=(-.52, 1.59), xlim=(-.028, .778), yticks=[0, 1],
             yticklabels=[r"细 $6^4$", r"粗 $3^4$"],
             xticks=[0, .25, .375, .50, .75], xticklabels=["0", "1/4", "3/8", "1/2", "3/4"],
             xlabel=r"欧氏时间 $\tau T_c$")
    time.tick_params(axis="y", length=0, pad=4)
    time.spines[["left", "top", "right"]].set_visible(False)
    time.set_title("读同一时间圆上相对的两张空间切片", loc="left", fontsize=13)

    for row, info in zip((1, 0), data):
        for key, offset, marker, color in (("raw", -.13, "o", blue), ("ape", .13, "D", orange)):
            reading = info["features"][key]["B"]
            value = reading["value"]
            radius = student.ppf(.975, info["df"])*reading["se"]
            assert 0 < value-radius, "Use a linear axis if the interval reaches zero."
            measurement.errorbar(value, row+offset, xerr=radius, fmt=marker,
                                 color=color, mfc=color if key == "ape" else "white",
                                 ms=6.7, mew=1.3, capsize=3, elinewidth=1.4)
    measurement.set(xscale="log", xlim=(.0001, .024), ylim=(-.52, 1.57),
                    yticks=[0, 1], yticklabels=[r"细 $6^4$", r"粗 $3^4$"],
                    xlabel=r"由读数给出的绝对损失下界 $B$（对数轴）")
    measurement.tick_params(axis="y", length=0)
    measurement.grid(axis="x", color="#e0e6e9", linewidth=.7)
    measurement.spines[["top", "right", "left"]].set_visible(False)
    measurement.set_title("同一批场上比较两种方环", loc="left", fontsize=13)
    handles = [plt.Line2D([], [], marker=marker, ls="", color=color, markeredgewidth=1.3,
                         markerfacecolor=face, label=label)
               for marker, color, face, label in
               (("o", blue, "white", "原始方环"), ("D", orange, orange, "空间平滑方环"))]
    measurement.legend(handles=handles, loc="upper left", bbox_to_anchor=(0., 1.00),
                       ncol=2, frameon=False, handletextpad=.2, columnspacing=.95,
                       borderaxespad=0, fontsize=10)
    fig.suptitle("格距减半后，能从同一段物理时间读出多少方差损失？",
                 x=.06, y=.96, ha="left", fontsize=17, color=dark)
    fig.text(.06, .064, r"方环边长 $1/(4T_c)$，读数至中心的距离 $1/(8T_c)$。误差线为各下界函数的逐点约 95% 统计区间。",
             color="#455760", fontsize=10)
    fig.savefig(base/"wilson-interior-witness.png", dpi=175, facecolor="white",
                bbox_inches="tight", pad_inches=.20)
    plt.close(fig)


if __name__ == "__main__":
    main()
