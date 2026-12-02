"""Reproduce the deterministic comparison of interface bounds and magnetic-scalar modes."""

from fractions import Fraction as Q
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar import box_modes, flat_interface, interface


def main():
    plt.rcParams.update({"font.family":["Noto Sans CJK JP","DejaVu Sans"],"font.size":10,
                         "axes.spines.right":False,"axes.spines.top":False,
                         "axes.unicode_minus":False,"mathtext.fontset":"dejavusans"})
    fig, panels = plt.subplots(2,2,figsize=(11.6,8.3),layout="constrained")
    fig.set_constrained_layout_pads(w_pad=.17,h_pad=.13,wspace=.10,hspace=.12)
    navy, blue, orange, green = "#163A5F", "#176E9B", "#B65724", "#187566"
    for ax in panels.flat:
        ax.grid(axis="y",alpha=.22,lw=.65)
        ax.set_axisbelow(True)
    def title(ax,text):
        ax.set_title(text,loc="left",fontsize=13,fontweight="bold",color=navy,pad=9)

    ax = panels[0,0]
    values = [Q(1,n) for n in (200,100,50,32,25)]
    factors = [float(interface.time_contraction(b,b)[0]) for b in values]
    ax.semilogy([float(b) for b in values],factors,marker="o",color=blue,linestyle="none")
    for b,y in zip(values[-2:],factors[-2:]):
        ax.annotate(f"{y:.5g}",(float(b),y),xytext=(-6,7),textcoords="offset points",
                    ha="right",fontsize=9,color=navy)
    ax.set_xticks(list(map(float,values)),[f"1/{b.denominator}" for b in values])
    ax.set_ylim(3e-10,.6)
    ax.set(xlabel=r"四维各向同性 Wilson 系数  $\beta$",ylabel=r"单个时间步衰减因子 $\rho$ 的上界")
    title(ax,"A　完整格点的强耦合证书")

    ax = panels[0,1]
    _, upper = flat_interface.green_enclosure()
    beta = np.linspace(1.1,20,190)
    bounds = [flat_interface.twist_witness(Q(str(b)),upper) for b in beta]
    for j,color,label in [(1,blue,"中心扭转，原始核"),(3,orange,"非中心扭转，中心偶核")]:
        y = np.array([float(row[j]) for row in bounds])
        y[y<=1e-5] = np.nan
        ax.semilogy(beta,y,color=color,lw=2,label=label)
    pts = [8,12]
    ax.scatter(pts,[float(flat_interface.twist_witness(b,upper)[3]) for b in pts],color=orange,s=22)
    ax.set(xlabel=r"时间 Wilson 系数  $\beta_t$",ylabel="相距半个空间环面的混合响应下界",
           ylim=(1e-5,1.4),xlim=(1,20))
    ax.legend(loc="lower right",fontsize=9,frameon=False)
    title(ax,"B　平坦边界的空间扭转响应")

    ax = panels[1,0]
    n = np.array([1,2,3,4,6,8,12,16,24,32,48,64])
    gap, weight = np.array([box_modes.lowest_shell(x) for x in n]).T
    ax.loglog(n,gap,color=blue,lw=1.8,marker="o",ms=3.3,label=r"能量 $g_N$（以 $\sqrt{\lambda}$ 计）")
    ax.loglog(n,weight,color=orange,lw=1.8,marker="s",ms=3.3,label=r"最低能级群的标量谱权 $w_N$")
    ax.set_xticks([1,2,4,8,16,32,64],["1","2","4","8","16","32","64"])
    ax.set(xlabel=r"开放立方盒每个方向的胞元数  $N$",ylabel="固定盒先取弱耦合极限")
    ax.legend(frameon=False,fontsize=9,loc="lower left")
    title(ax,"C　增大盒子，最慢标量态的权重下降")

    ax = panels[1,1]
    t = np.geomspace(.18,32,80)
    for n,color in [(2,orange),(8,green),(32,blue)]:
        f,w = box_modes.box_spectrum(n)
        slope = [box_modes.correlation_and_slope(u,f,w)[1] for u in t]
        ax.loglog(t,slope,color=color,lw=1.7,label=f"$N={n}$")
    f,w = box_modes.continuum_quadrature()
    integrated = [box_modes.correlation_and_slope(u,f,w)[1] for u in t]
    ax.loglog(t,integrated,color=navy,lw=2.6,label="无限盒")
    large = t[t>=2.2]
    ax.loglog(large,5/large,color="#747A80",ls="--",lw=1.2,label=r"$5/u$")
    ax.set(xlabel=r"弱耦合缩放时间  $u=\sqrt{\lambda}\,t$",ylabel=r"有效衰减率  $-\partial_u\log R_N(u)$",
           ylim=(.12,10))
    ax.legend(frameon=False,fontsize=9,ncol=2,loc="lower left")
    title(ax,"D　同一标量在不同盒宽下的传播")
    fig.savefig(Path(__file__).with_name("interface-results.png"),dpi=155,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
