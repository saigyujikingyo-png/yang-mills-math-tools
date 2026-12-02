"""Matched SU(2) Wilson observations, including the signed statistical intervals."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt


def plot_refinement():
    base = Path(__file__).parent
    data_dir = base/"mixed_wilson_measure_data"
    families = {font.name for font in font_manager.fontManager.ttflist}
    cjk = "Noto Sans CJK SC" if "Noto Sans CJK SC" in families else "Noto Sans CJK JP"
    plt.rcParams.update({"font.family":[cjk,"DejaVu Sans"],
                         "font.size":11, "axes.unicode_minus":False})
    fig, (ratio, mixed) = plt.subplots(1, 2, figsize=(10.1,4.65))
    fig.subplots_adjust(left=.07,right=.98,top=.81,bottom=.22,wspace=.26)

    def point(ax, x, result, index, color, marker):
        value = result["values"][index]
        low, high = result["t95"][index]
        ax.errorbar(x,value,yerr=[[value-low],[high-value]],fmt=marker,
                    ms=7.5,elinewidth=1.5,capsize=4,markeredgewidth=1.3,
                    color=color,markerfacecolor="white" if marker=="s" else color,
                    zorder=3)

    handles = []
    for label, prefix, layers, color, offset in [
        (r"粗格 $3^3$", "calibrated-t", (2,3), "#ae4b2f", -.014),
        (r"细格 $6^3$", "refine-t", (4,6), "#156386", .014)
    ]:
        for time, layer in zip((.5,.75),layers):
            result = json.loads((data_dir/f"{prefix}{layer}.json").read_text())["result"]
            point(ratio,time+offset-.0037,result,2,color,"o")
            point(ratio,time+offset+.0037,result,3,color,"s")
            point(mixed,time+offset,result,4,color,"D")
        handles.append(plt.Line2D([],[],marker="D",ls="",color=color,label=label))
    handles.extend([plt.Line2D([],[],marker="o",ls="",color="#485761",label="单轴移位"),
                    plt.Line2D([],[],marker="s",ls="",color="#485761",
                               markerfacecolor="white",label="两轴同时移位")])
    for ax in (ratio,mixed):
        ax.set(xlim=(.42,.83),xticks=[.5,.75],xticklabels=["1/2","3/4"],
               xlabel=r"时间周期 $\tau T_c$")
        ax.tick_params(axis="x",length=0,pad=6)
        ax.grid(axis="y",lw=.7,color="#e2e7e9")
        ax.spines[["top","right"]].set_visible(False)
    ratio.axhline(1,lw=.8,color="#687985",zorder=0)
    mixed.axhline(0,lw=.8,color="#687985",zorder=0)
    ratio.set_ylim(min(0,ratio.get_ylim()[0]),ratio.get_ylim()[1])
    mixed.set_ylim(min(-.045,mixed.get_ylim()[0]),max(.77,mixed.get_ylim()[1]))
    ratio.set_title("两种移位配分与普通配分之比",loc="left",fontsize=13)
    mixed.set_title(r"混合亏量 $D_s=1-2R_{10}+R_{11}$",loc="left",fontsize=13)
    fig.suptitle(r"同一物理盒的四维 $SU(2)$ Wilson 测量",x=.07,ha="left",
                 fontsize=17,fontweight="medium",y=.965)
    fig.text(.98,.934,"误差线为逐点 95% 工作区间",ha="right",fontsize=9.5,color="#495661")
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.011),ncol=4,
               frameon=False,handletextpad=.45,columnspacing=2.2)
    output=base/"wilson-matched-refinement.png"
    fig.savefig(output,dpi=175,facecolor="white",bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    plot_refinement()
