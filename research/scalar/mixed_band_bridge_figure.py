"""Plot the measured Wilson bridge costs and the interval for full conditional integration."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import t


ROOT = Path(__file__).resolve().parent


def results():
    bridge = json.loads((ROOT / "mixed_band_bridge_relax_data/summary.json").read_text())
    center = json.loads((ROOT / "mixed_band_smooth_data/summary.json").read_text())["full"]["raw"]["1"]
    norm = json.loads((ROOT / "mixed_band_checkerboard_data/norm/summary.json").read_text())["norm2"]
    rows = bridge["full"]["lags"]
    archived, square, gain = center["D"], center["hh"], rows["8"]["gain"]
    critical = t.ppf(1 - .05 / 4, bridge["df"])
    denominator_upper = archived["value"] + critical * archived["se"]
    lower = max(0., norm["value"] - critical * norm["se"])**2 / (
        (square["value"] + critical * square["se"]) * denominator_upper)
    upper = 1 - max(0., gain["value"] - critical * gain["se"]) / denominator_upper
    with_eight = 1 - gain["value"] / archived["value"]
    return rows, lower, upper, with_eight


def main():
    rows, lower, upper, with_eight = results()
    families = {font.name for font in font_manager.fontManager.ttflist}
    cjk = "Noto Sans CJK SC" if "Noto Sans CJK SC" in families else "Noto Sans CJK JP"
    plt.rcParams.update({"font.family": [cjk, "DejaVu Sans"], "font.size": 11, "axes.unicode_minus": False})
    fig, (gain_plot, remaining) = plt.subplots(1, 2, figsize=(11.7, 4.6),
                                              gridspec_kw={"width_ratios": [1.05, 1]})
    fig.subplots_adjust(left=.071, right=.97, top=.76, bottom=.25, wspace=.38)
    blue, dark, muted = "#17647d", "#253b47", "#536870"
    counts = [1, 2, 4, 8]
    positions = [0] + counts
    gains = [0.] + [100 * rows[str(m)]["fraction"] for m in counts]
    errors = [0.] + [100 * rows[str(m)]["fraction_se"] for m in counts]
    gain_plot.errorbar(positions, gains, yerr=errors, color=blue, marker="o",
                       linewidth=1.7, markersize=5.3, capsize=4)
    for count, value in zip(counts, gains[1:]):
        gain_plot.text(count, value + .20, f"{value:.2f}", ha="center", fontsize=9.5, color=dark)
    gain_plot.set(xticks=positions,
                  xlabel=r"全带条件更新次数 $m$", ylim=(-.11, 4.72),
                  ylabel="原分母中已消去的份额（%）")
    gain_plot.set_title("增加内部更新次数", loc="left", fontsize=13)
    gain_plot.grid(axis="y", color="#dfe7e8", lw=.65)

    remaining.set_title("整带完全积分后所余分母", loc="left", fontsize=13)
    remaining.hlines(0, 100 * lower, 100 * upper, color=blue, linewidth=5)
    remaining.plot([100 * lower, 100 * upper], [0, 0], "|", color=dark, markersize=15)
    remaining.scatter([100, 100 * with_eight], [2, 1], color=[muted, blue], s=30)
    for x, y, label in [(100, 2, "100%"), (100 * with_eight, 1, f"{100 * with_eight:.2f}%"),
                        (100 * lower, 0, f"{100 * lower:.2f}%"), (100 * upper, 0, f"{100 * upper:.2f}%")]:
        remaining.text(x, y + .16, label, ha="center", color=dark, fontsize=9)
    remaining.set(xlim=(68, 104), ylim=(-.42, 2.58), yticks=[2, 1, 0],
                  yticklabels=["原始中心力", "八次更新", "完全积分"],
                  xticks=[70, 80, 90, 100], xlabel="独立基线原分母的百分比")
    remaining.grid(axis="x", color="#dfe7e8", lw=.65)
    for axis in (gain_plot, remaining):
        axis.spines[["top", "right"]].set_visible(False)
        axis.set_axisbelow(True)
    fig.suptitle(r"四维 $SU(2)$ 时间带中，同一中心方环的可改进范围",
                 x=.058, y=.96, ha="left", color=dark, fontsize=17)
    fig.text(.058, .046,
             r"$6^4$，$\beta=2.510363$，带半宽两格。左图采用同批分母，误差线为一个标准误。"
             "右图用独立原分母校准，线段为完全积分的联合 95% 工作范围。",
             color=muted, fontsize=9.4)
    fig.savefig(ROOT / "wilson-band-denominator.png", dpi=170, bbox_inches="tight", pad_inches=.18)
    plt.close(fig)
    print(f"Joint 95% working endpoints for the optimized fraction: {lower:.8f}, {upper:.8f}")


if __name__ == "__main__":
    main()
