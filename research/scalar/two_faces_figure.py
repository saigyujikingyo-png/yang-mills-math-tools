"""Draw the two-square graph and certified neutral/charged energy costs."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

from scalar.two_faces import enclosure, open_line_bounds, single_enclosure


def main():
    _, levels, joined = enclosure()
    _, _, disjoint = single_enclosure()
    charged, overlap = open_line_bounds(levels[0][:2], 1)
    ink, teal, ochre = "#213445", "#007a78", "#ad4d1a"
    plt.rcParams.update({"font.family":["Noto Sans CJK JP","DejaVu Sans"], "font.size":11,
                         "text.color":ink, "axes.labelcolor":ink, "xtick.color":ink,
                         "ytick.color":ink, "axes.unicode_minus":False})
    fig = plt.figure(figsize=(12.2,5.5))
    gs = fig.add_gridspec(2,2,width_ratios=(.92,1.18),left=.045,right=.97,
                          top=.76,bottom=.16,wspace=.44,hspace=1.12)
    graph = fig.add_subplot(gs[:,0])
    low = fig.add_subplot(gs[0,1])
    high = fig.add_subplot(gs[1,1])
    fig.suptitle("两块共用一条边后，哪些状态能传过边界？",x=.045,y=.97,
                 ha="left",fontsize=21,fontweight="bold",color=ink)
    fig.text(.045,.86,r"开放双方格   ·   连续时间   ·   $\lambda=\sigma\tau=1$",
             fontsize=12,color="#586b77")
    for path,color in [([(1,0),(0,0),(0,1),(1,1)],teal),
                       ([(1,0),(2,0),(2,1),(1,1)],teal),
                       ([(1,0),(1,1)],ochre)]:
        graph.add_collection(LineCollection(list(zip(path, path[1:])), colors=color, linewidths=3))
    for i in (0,1,2):
        for j in (0,1):
            graph.plot(i,j,"o",color=ochre if i==1 else ink,ms=8 if i==1 else 4.5)
    graph.text(.48,.5,"左面",ha="center",va="center",color=teal)
    graph.text(1.52,.5,"右面",ha="center",va="center",color=teal)
    graph.text(1,1.18,"基本色指标",ha="center",color=ochre)
    graph.text(1,-.16,"基本色指标",ha="center",va="top",color=ochre)
    graph.text(1,-.55,"插入共享边的平行移动子后",ha="center",fontsize=10,color="#586b77")
    graph.text(1,-.79,f"最低通量态的谱权至少为 {float(overlap):.3%}",
               ha="center",fontsize=12,fontweight="bold",color=ink)
    graph.set(xlim=(-.2,2.2),ylim=(-.97,1.53),aspect="equal")
    graph.axis("off")
    def interval(ax,bounds,y,color):
        a,b = map(float,bounds)
        ax.plot((a,b),(y,y),color=color,lw=5,solid_capstyle="butt")
        ax.vlines((a,b),y-.09,y+.09,color=color,lw=1.7)
    low.set_title("边界带基本通量的最低激发能",loc="left",fontsize=14,fontweight="bold",pad=9)
    interval(low,charged,0,ochre)
    low.text(sum(map(float,charged))/2,.13,"[1.082970, 1.500000]",ha="center",color=ochre)
    low.set(xlim=(.98,1.61),ylim=(-.23,.42),yticks=[],xlabel=r"能量差（单位 $1/\tau$）")
    high.set_title("中性、两面交换为偶的第一激发能",loc="left",fontsize=14,fontweight="bold",pad=9)
    interval(high,joined,0,teal)
    interval(high,disjoint,1,ink)
    high.set(xlim=(6.042,6.063),xticks=[6.045,6.05,6.055,6.06],
             ylim=(-.5,1.6),yticks=[0,1],yticklabels=["共边","分离"],xlabel=r"能量差（单位 $1/\tau$）")
    for ax in (low,high):
        ax.grid(axis="x",color="#e3e8eb")
        ax.set_axisbelow(True)
        for pos in ("top","left","right"):
            ax.spines[pos].set_visible(False)
        ax.spines["bottom"].set_color("#94a0a6")
        ax.tick_params(axis="y",length=0)
    fig.savefig(Path(__file__).resolve().parent/"block-spectrum.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
