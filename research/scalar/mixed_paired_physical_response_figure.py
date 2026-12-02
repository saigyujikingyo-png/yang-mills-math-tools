"""Physical-scale reflection estimates and the independent transverse-mode benchmark."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.mixed_paired_kernel_response import gaussian_terms

HERE=Path(__file__).resolve().parent


def figure():
    fine=json.loads((HERE/"mixed_paired_refined_reflection_data/analysis.json").read_text())
    confirm=json.loads((HERE/"mixed_paired_refined_reflection_data/confirmation.json").read_text())["full"]
    coarse=json.loads((HERE/"mixed_paired_cover_probe_data/results.json").read_text())["all"]
    plt.rcParams.update({"font.family":["Noto Sans CJK JP","DejaVu Sans"],"font.size":10,"axes.unicode_minus":False,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig,axes=plt.subplots(1,3,figsize=(13,4.5),gridspec_kw={"width_ratios":[1.1,1,1.24]})
    fig.subplots_adjust(left=.07,right=.99,top=.79,bottom=.22,wspace=.38)
    colors=["#24626b","#bd6438","#8c4e78"]
    for ax,channel,label in zip(axes[:2],("block","wall"),("匹配空间块","整片零动量")):
        cr=coarse["local_cov8" if channel=="block" else "wall_cov8"]
        fr=fine["full"][channel+"_cov16"]
        vr=confirm[channel+"_cov16"]
        for i,(n,point,lo,hi) in enumerate(((6,cr["estimate"],cr["low"],cr["high"]),
                                          (12,fr["value"],*fr["working95"]),(12,vr["value"],*vr["working95"]))):
            values=np.array([point,lo,hi])*n**8
            ax.errorbar(i,values[0],yerr=[[values[0]-values[1]],[values[2]-values[0]]],
                        color=colors[i],fmt="o",capsize=6,linewidth=1.9,markersize=7)
        ax.axhline(0,color="#69737c",lw=.9)
        ax.set_xlim(-.4,2.4)
        ax.set_xticks([0,1,2],["粗格\n"+r"$12^3\times6$","细格\n"+r"$24^3\times12$","独立复测\n"+r"$24^3\times12$"])
        ax.set_ylabel(r"$m^8\,\mathrm{Cov}(F,\theta F)$")
        ax.set_title(label,loc="left",fontsize=13)
        ax.grid(axis="y",alpha=.22)
    grid=np.arange(-24,25)
    shell2=(grid[:,None,None]**2+grid[None,:,None]**2+grid[None,None,:]**2).ravel()
    counts=np.bincount(shell2)
    ss=np.flatnonzero(counts)[1:];q=np.sqrt(ss)
    v,_=gaussian_terms(np.pi*q/6)
    share=np.cumsum(counts[ss]*v);share/=share[-1]
    ax=axes[2]
    ax.step(np.r_[0,q],np.r_[0,share],where="post",color="#345984",linewidth=2.2)
    ax.scatter(q[q<=6],share[q<=6],color="#345984",s=9)
    for cutoff in (.5,.9,.99):
        i=np.searchsorted(share,cutoff)
        ax.plot([0,q[i]],[cutoff,cutoff],ls=":",color="#a4a9b0",lw=.9)
    ax.set_xlim(0,10);ax.set_ylim(0,1.04)
    ax.set_yticks([0,.25,.5,.75,1],["0","25%","50%","75%","100%"])
    ax.set_xlabel(r"保留的空间整数动量 $|\mathbf{j}|\leq q$")
    ax.set_ylabel("累计占四片响应方差的比例")
    ax.set_title("可解的四维高斯横向场",loc="left",fontsize=13)
    fig.text(.07,.93,"固定物理盒上的 Wilson 标量反射关联",fontsize=16,fontweight="bold",color="#182635")
    fig.text(.07,.04,"误差线为逐项约 95% 工作区间。右图按动量分解独立高斯模型的核导数，保留三色的全部横向偏振。",fontsize=9,color="#46525d")
    fig.savefig(HERE/"mixed_paired_physical_response.png",dpi=160,bbox_inches="tight",facecolor="white")
    plt.close(fig)


if __name__=="__main__":figure()
