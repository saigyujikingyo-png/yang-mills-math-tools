"""Show the spatial momenta carrying the four-translation signal in the massive free scalar."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.ticker import NullLocator
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import trapezoid
from scalar.mixed_volume_filter_free import box,corner_average


def main():
    families={f.name for f in font_manager.fontManager.ttflist}
    cjk="Noto Sans CJK SC" if "Noto Sans CJK SC" in families else "Noto Sans CJK JP"
    plt.rcParams.update({"font.family":[cjk,"DejaVu Sans"],"font.size":11,"axes.unicode_minus":False})
    fig,(shell,share)=plt.subplots(1,2,figsize=(11.3,4.8))
    fig.subplots_adjust(left=.075,right=.97,top=.76,bottom=.24,wspace=.27)
    dark,blue,orange,grey="#253b47","#17647d","#a54a25","#586a73"
    m,m0,t=.6,1.2,.6
    x=np.linspace(0,2.5,650)
    p=m*x;om=np.hypot(p,m)
    nu=np.asarray([corner_average(y) for y in p])*(-np.expm1(-2*t*om))
    for P,color in [(24,"#a1bfcc"),(96,"#49839a"),(192,"#154e69")]:
        b=.375*P
        a=2*np.exp(-b*p*p/(om+m))/(-np.expm1(-2*b*om))
        density=p*p*nu*a*a
        # Normalize on the full positive radial range, including the visible curve's light tail.
        wide=np.linspace(0,7.,2000);qw=m*wide;e=np.hypot(qw,m)
        total=trapezoid(qw**2*np.asarray([corner_average(y) for y in qw])*(-np.expm1(-2*t*e))
                        *(2*np.exp(-b*qw**2/(e+m))/(-np.expm1(-2*b*e)))**2,wide)
        shell.plot(x,density/total,color=color,linewidth=2.2,label=rf"$P={P}$")
    shell.set(xlabel=r"动量大小 $|p|/m$",ylabel="归一化的径向信号密度",xlim=(0,2.5),ylim=(0,None))
    shell.set_title("长时间传播把信号集中到较小的动量",loc="left",fontsize=13)
    shell.legend(frameon=False,loc="upper right",fontsize=10)
    periods=np.array([24,48,96,192])
    frac=np.asarray([box(P,.375*P,m,m0) for P in periods])
    for ix,color,marker,title in [(1,blue,"o","随时间调宽"),(0,orange,"s","固定物理宽度"),(2,grey,"^","四个最低模式")]:
        share.plot(periods,frac[:,ix],color=color,marker=marker,linewidth=1.9,
                   markersize=5.8,mfc="white" if ix!=1 else color,label=title)
    share.set(xscale="log",yscale="log",xticks=periods,xticklabels=list(map(str,periods)),
              xlabel=r"物理盒长 $P$",ylabel="单探针捕获的方差损失份额",ylim=(3e-5,1.28),
              yticks=[1e-4,1e-3,1e-2,.1,1],yticklabels=["0.01%","0.1%","1%","10%","100%"])
    share.xaxis.set_minor_locator(NullLocator())
    share.set_title("同一自由场上，三种空间探针的效率",loc="left",fontsize=13)
    share.legend(frameon=False,loc="lower left",fontsize=9.5)
    for ax in (shell,share):
        ax.spines[["top","right"]].set_visible(False);ax.grid(axis="y",color="#dde6e9",lw=.6)
    fig.suptitle("有质量自由标量的四平移信号",x=.059,y=.955,ha="left",fontsize=18,color=dark)
    fig.text(.059,.055,r"$m=0.6,\ m_0=1.2,\ b=0.375P,\ s=1,\ t=0.6$。左图为连续动量径向积分，右图求和有限三维动量格上的首项。",
             fontsize=10,color=grey)
    fig.savefig(Path(__file__).with_name("free-volume-momentum.png"),dpi=166,bbox_inches="tight",pad_inches=.17)
    plt.close(fig)


if __name__=="__main__":
    main()
