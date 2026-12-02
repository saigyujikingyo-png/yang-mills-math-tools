"""Plot the wall geometry, retained-link density and measured momentum contributions."""

import csv
from itertools import product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np

from scalar.wall_sample import ROOT


def main():
    families=[f.name for f in font_manager.fontManager.ttflist if "Noto Sans CJK" in f.name]
    if families:
        plt.rcParams["font.family"]=families[0]
    fig=plt.figure(figsize=(12,3.8),layout="constrained")
    cube=fig.add_subplot(131,projection="3d")
    r=4
    groups=[[],[]]
    for p in product(range(r+1),repeat=3):
        for axis in range(3):
            if p[axis]==r:
                continue
            q=list(p)
            q[axis]+=1
            kept=any(p[i] in (0,r) and q[i] in (0,r) for i in range(3))
            groups[int(kept)].append([p,q])
    for lines,color,alpha,width in zip(groups,("#a33e1c","#194f6c"),(.28,.83),(.8,1.2)):
        cube.add_collection3d(Line3DCollection(lines,colors=color,alpha=alpha,linewidths=width))
    cube.set(xlim=(0,r),ylim=(0,r),zlim=(0,r),title="空间切片上的一个盒")
    cube.set_box_aspect((1,1,1))
    cube.set_axis_off()
    cube.view_init(elev=22,azim=-36)
    cube.text2D(.08,.01,"蓝色边保留，内部空间边和时间边一起积分",transform=cube.transAxes,fontsize=9)

    density=fig.add_subplot(132)
    sizes=np.arange(2,65)
    fraction=(3*(2/sizes-1/sizes**2)+1-(1-1/sizes)**3)/4
    density.plot(sizes,fraction,c="#194f6c",lw=2)
    density.scatter([4],[fraction[2]],s=36,color="#a33e1c",zorder=3)
    density.set(xscale="log",xlabel="每个盒的空间边长 R（格）",ylabel="保留的四维链接比例",
                title="随盒宽增长的精确计数",ylim=(0,.85))
    density.set_xticks([2,4,8,16,32,64],["2","4","8","16","32","64"])
    density.grid(axis="y",alpha=.25)

    ax=fig.add_subplot(133)
    with (ROOT/"summary.csv").open() as f:
        data=[row for row in csv.DictReader(f) if row["lag"]=="0"]
    x=np.array([int(row["nt"])//2 for row in data])
    y=np.array([float(row["share"]) for row in data])
    err=[[v-float(row["share_lo"]) for v,row in zip(y,data)],
         [float(row["share_hi"])-v for v,row in zip(y,data)]]
    ax.errorbar(x,y,yerr=err,fmt="o",color="#194f6c",ms=6,capsize=5,label="Wilson 格点，95% 区间")
    ax.plot(x,1-1/x,"--",c="#a33e1c",label="零耦合 Haar 基准")
    ax.set(xticks=x,xlabel="墙面间距 R（格）",ylabel="首个时间差分中的额外动量份额",
           title="实际墙面小方格的谱组成",ylim=(0,.85))
    ax.grid(axis="y",alpha=.25)
    ax.legend(fontsize=8,loc="lower right")
    fig.savefig(Path(__file__).with_name("wall-results.png"),dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
