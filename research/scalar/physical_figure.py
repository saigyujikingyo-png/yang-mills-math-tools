"""Fixed-length Wilson measurements and exact schemes for detecting a small spectral tail."""

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.ward_blocks import trace_example, trace_example_partial, wilson_free_energy


def main():
    root=Path(__file__).resolve().parent
    plt.rcParams.update({"font.family":["Noto Sans CJK JP","DejaVu Sans"],"font.size":10,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig,axes=plt.subplots(2,2,figsize=(11,7.6),layout="constrained")
    blue,teal,orange="#214e78","#187a71","#b54d26"
    ax,bx,cx,dx=axes.flat
    with (root/"matched"/"ratios.csv").open() as stream:
        rows={r["dataset"]:r for r in csv.DictReader(stream) if r["pair"]=="ww" and r["n"]=="1"}
    for j,key in enumerate(("nt4.csv","nt6.csv","nt8.csv","replication/nt4.csv")):
        row=rows[key]
        v,lo,hi=[float(row[s]) for s in ("ratio","ratio_lo","ratio_hi")]
        ax.errorbar(j,v,yerr=[[v-lo],[hi-v]],fmt="D" if j==3 else "o",
                    capsize=4,ms=5,color=teal if j==3 else blue)
    ax.axhline(14/31,ls="--",color=orange,label=r"周期阈值 $14/31$")
    ax.axhline(0,color="#89969e",lw=.8)
    ax.set(xticks=range(4),xticklabels=["2","3","4","2（复测）"],xlabel=r"每块时间格数 $b$",
           ylabel=r"$D_2^{WW}/D_1^{WW}$",ylim=(-.28,.55))
    ax.legend(frameon=False,loc="lower right")
    ax.set_title("固定物理厚度的 Wilson 方环 · 95% 区间",loc="left")
    # A common spectral normalization drops out. The gapped example has a tiny light pole.
    tgrid=np.geomspace(.7,70,160)
    gapless=np.array([trace_example(t,1.)[1]/trace_example(t,1.)[0] for t in tgrid])
    s=np.array([.25,4.])
    omega=np.sqrt(1+s)
    weights=np.array([1e-6,1.])/(2*omega)
    tilted=weights[None,:]*np.exp(-tgrid[:,None]*(omega-min(omega)))
    massive=(tilted/s).sum(axis=1)/tilted.sum(axis=1)
    bx.loglog(tgrid,gapless,color=orange,label=r"连续无隙谱 $d\rho=s^2 ds$")
    bx.loglog(tgrid,massive,color=teal,label=r"两个极点 $s=1/4,4$")
    bx.axhline(4,color=teal,lw=.8,alpha=.5,ls=":")
    bx.set(xlabel=r"欧氏时间 $t$，取 $k=1$",ylabel=r"$-3 C_{00,\Theta}/(k^2 C_{\Theta\Theta})$")
    bx.set_title("同一时刻用混合张量关联放大低质量谱",loc="left")
    bx.legend(frameon=False,fontsize=9)
    jgrid=np.unique(np.geomspace(1,280,100).astype(int))
    for d,col,label in [(0.,teal,r"光锥 $\delta=0$"),(.25,orange,r"试探 $\delta=1/4$")]:
        values=[trace_example_partial(1.,1.,.5,d,int(j)) for j in jgrid]
        cx.loglog(jgrid,values,color=col,label=label)
    cx.set(xlabel=r"已加入的物理块数 $J$",ylabel="正权部分和",
           title="无隙对照在长时间才显出阈值差异")
    cx.title.set_horizontalalignment("left")
    cx.title.set_x(0.)
    cx.legend(frameon=False)
    K=2*math.pi/3
    jgrid=np.arange(1,33)
    for b,col in [(2,orange),(3,blue),(4,teal)]:
        ka=wilson_free_energy(K,1/b)
        dx.semilogy(jgrid,np.exp(jgrid*(K-ka)),color=col,label=f"b = {b}")
    dx.set(xlabel=r"传播的物理块数 $J$",ylabel=r"指数因子 $\exp[J\ell(k-\kappa_a)]$")
    dx.set_title("自由 Wilson 色散引入的累积偏差",loc="left")
    dx.legend(frameon=False,loc="upper left")
    for panel in axes.flat:
        panel.grid(axis="y",alpha=.18)
        panel.set_axisbelow(True)
    fig.savefig(root/"physical-results.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
