"""Compare direct and conditional scalar measurements on the same periodic Wilson box."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.periodic_sample import interval, ratio_interval


def main():
    plt.rcParams.update({"font.family":["Noto Sans CJK JP","DejaVu Sans"],"font.size":11,
                         "axes.spines.top":False,"axes.spines.right":False})
    root=Path(__file__).resolve().parent/"periodic"
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.8,4.5),layout="constrained")
    colors=("#738494","#2D6B97","#B75727")
    for idx,(path,label) in enumerate([(root,"直接初测"),(root/"replication","直接长链"),
                                       (root/"conditional","分层条件平均")]):
        by_rep=defaultdict(list)
        with (path/"chains.csv").open() as f:
            for r in csv.DictReader(f):
                if int(r["L"])==6:
                    by_rep[int(r["rep"])].append([float(r[f"d{n}ss"]) for n in range(1,5)])
        chains=np.array([np.mean(batch,axis=0) for batch in by_rep.values()]).T
        def draw(panel,positions,intervals):
            vals,lo,hi=np.array(intervals).T
            panel.errorbar(np.asarray(positions)+.14*(idx-1),vals,yerr=[vals-lo,hi-vals],
                           fmt=("o","s","D")[idx],ms=5,capsize=4,lw=1.4,color=colors[idx],label=label)
        draw(ax,[1,2],[ratio_interval(chains[n-1],chains[n]) for n in (1,2)])
        draw(bx,[2,3,4],[interval(216e6*chains[n-1]) for n in (2,3,4)])
    for panel in (ax,bx):
        panel.axhline(0,color="#596974",lw=.8)
        panel.grid(axis="y",color="#A0ACB2",alpha=.25)
        panel.set_axisbelow(True)
        panel.set_xlabel("起始时间间隔  $n$（格点单位）")
    ax.axhline(.5,ls="--",lw=.9,color="#747A80")
    ax.set(xticks=[1,2],xlim=(.64,2.36),ylabel=r"$D_{n+1}/D_n$")
    bx.set(xticks=[2,3,4],xlim=(1.6,4.4),ylabel=r"$10^{6} L^3 D_n$")
    ax.legend(frameon=False,loc="lower left",fontsize=9)
    ax.set_title("两轮空间平滑标量的时间差分比值",loc="left",color="#163A5F")
    bx.set_title("同一标量在较远时间的差分信号",loc="left",color="#163A5F")
    fig.suptitle(r"$6^3 \times 16$ 周期格，$\beta=2.6$，独立链的 95% 抽样区间",fontsize=13)
    fig.savefig(root/"differences.png",dpi=150,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
