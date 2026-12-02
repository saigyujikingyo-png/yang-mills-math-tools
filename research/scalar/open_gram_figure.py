"""Matched Wilson measurements and a mode projection of the weak-coupling cube."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LogNorm
import numpy as np

from scalar.open_gram_sample import ROOT


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def style():
    families=[f.name for f in font_manager.fontManager.ttflist if "Noto Sans CJK" in f.name]
    if families:
        plt.rcParams["font.family"]=families[0]
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titlelocation":"left","font.size":10,"axes.titleweight":"bold"})


def measured():
    fig,axes=plt.subplots(1,3,figsize=(12,3.5),layout="constrained")
    colors=("#09727b","#c26523")
    for k,(folder,label) in enumerate(((ROOT,"首批"),(ROOT/"replication","独立复测"))):
        rows=[row for row in table(folder/"contraction.csv") if int(row["buffer"])==1]
        axes[0].scatter([int(row["nt"])+(k-.5)*.17 for row in rows],
                        [float(row["pencil_max"]) for row in rows],label=label,
                        color=colors[k],marker=("o","s")[k],s=55)
    axes[0].set(xticks=[4,6,8],ylim=(0,.12),xlabel="标定格距的 $N_t$",ylabel="三探针最大广义本征值",
                title="同一物理距离上的投影传播")
    axes[0].legend(frameon=False)
    scores=table(ROOT/"score-check"/"marginal-witness.csv")
    axes[1].axvline(1.,color="#595754",lw=1,ls="--")
    for i,row in enumerate(scores):
        est=float(row["norm_witness"])
        lo,hi=float(row["norm_witness_lo"]),float(row["norm_witness_hi"])
        axes[1].errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="o",color=colors[0],capsize=4,
                         label="下界量的联合区间" if i==0 else None)
        axes[1].scatter(float(row["norm_from_inputs_lower"]),i-.16,marker=">",color=colors[1],
                        label="七项输入的单侧下界" if i==0 else None)
    axes[1].set(xlim=(.82,1.68),ylim=(-.55,1.6),yticks=[0,1],yticklabels=["线性函数","指数函数"],
                xlabel="完整算子范数的可观测下界",title=r"固定缓冲的 $6^3$ 格")
    axes[1].legend(frameon=False,fontsize=8,loc="upper left")
    rows=[r for r in table(ROOT/"marginals"/"projection.csv") if int(r["nt"])==4]
    for i,(key,label) in enumerate((("transmitted","总传播"),("captured","中点三方向内"),
                                    ("unobserved","中点三方向外"))):
        val=np.array([float(row[key]) for row in rows])
        err=np.array([float(row[key+"_width"]) for row in rows])
        axes[2].errorbar(np.arange(len(rows))+(i-1)*.11,val,yerr=err,
                         color=("#343a40",*colors)[i],fmt=("o","s","^")[i],label=label,capsize=3)
    axes[2].set(xticks=np.arange(len(rows)),xticklabels=[r["lag"] for r in rows],
                xlim=(-.36,1.36),xlabel=r"左右切片相距多少个 $\ell$",ylabel="归一化平方范数",
                title="使用实际边缘的中点测量")
    axes[2].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.grid(axis="y",alpha=.16)
        ax.set_axisbelow(True)
    fig.savefig(ROOT/"results.png",dpi=160)
    plt.close(fig)


def cube_modes(size):
    k=np.arange(size+1)
    h=4*np.sin(np.pi*k/(2*(size+1)))**2
    c=h[:,None,None]+h[None,:,None]+h[None,None,:]
    pos=(k>0).astype(int)
    multiplicity=np.maximum(0,pos[:,None,None]+pos[None,:,None]+pos[None,None,:]-1)
    energy=4*np.arcsinh(np.sqrt(c)/2)
    weights=multiplicity*1.5*c/(4+c)*(-np.expm1(-energy))
    return energy,weights


def doubling(t,energy,weights):
    mask=weights>0
    e=energy[mask]
    e=e-e.min()
    p=weights[mask]
    z=np.exp(-t*e)
    return p.sum()*np.dot(p,z*z)/np.dot(p,z)**2


def spectrum():
    size=20
    energy,weights=cube_modes(size)
    fig=plt.figure(figsize=(12,3.25),layout="constrained")
    grid=fig.add_gridspec(1,4,width_ratios=[1,1,1,1.40])
    maps=[]
    for i,t in enumerate((0,2,9)):
        ax=fig.add_subplot(grid[0,i])
        measure=weights*np.exp(-t*energy)
        projected=measure.sum(axis=2).T/measure.sum()
        m=ax.imshow(np.ma.masked_less(projected,1e-8),origin="lower",cmap="magma",
                    norm=LogNorm(1e-8,1),extent=(-.5,size+.5,-.5,size+.5),interpolation="nearest")
        ax.set(xlabel="$k_x$ 模式编号",ylabel="$k_y$ 模式编号" if not i else "",
               title=f"传播 {t} 步",xticks=[0,10,20],yticks=[0,10,20])
        maps.append(ax)
    fig.colorbar(m,ax=maps,location="bottom",shrink=.76,pad=.03,
                 label="对第三动量、横向极化和颜色求和后的谱权份额")
    ax=fig.add_subplot(grid[0,3])
    for R,color in zip((8,16,32),("#ad5019","#0d747b","#4c4895")):
        e,p=cube_modes(R)
        ts=np.unique(np.rint(np.geomspace(1,160,80)).astype(int))
        ax.loglog(ts,[doubling(t,e,p) for t in ts],label=f"$R={R}$",color=color)
    ax.set(title="立方开盒的有限体积饱和",xlabel="传播步数 $n$",ylabel="倍增比 $J_n$，步长为 1")
    ax.grid(alpha=.18,which="major")
    ax.legend(frameon=False)
    fig.savefig(Path(__file__).with_name("cube-mode-weights.png"),dpi=160)
    plt.close(fig)


if __name__=="__main__":
    style()
    measured()
    spectrum()
