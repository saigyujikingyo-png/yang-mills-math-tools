"""Compare independently observed Wilson purities and the sector-resolved lower endpoints."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t as student


ROOT=Path(__file__).parent


def read(folder,filename):
    return json.loads((ROOT/folder/filename).read_text())


def make():
    base="mixed_paired_center_sewn_data"
    sewn=[read(base,f"l{l}.json") for l in (3,6)]
    plain=[read("mixed_paired_matched_data",f"l{l}.json") for l in (3,6)]
    replicated=read("mixed_paired_center_temper_data","replication.json")["geometries"]
    fresh=[replicated[str(l)] for l in (3,6)]
    plt.rcParams.update({"font.family":"Noto Sans CJK JP","font.size":10,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.unicode_minus":False})
    fig,(left,right)=plt.subplots(1,2,figsize=(10.4,4.4),layout="constrained")
    colors=("#575866","#035e72","#c45e2c")
    positions=np.arange(2)
    data=[[(d["log_ratio"],d["se_working"]) for d in plain],
          [(d["log_ratio"],d["se_working"]) for d in sewn],
          [(d["log_neutral_purity"],d["log_neutral_purity_se"]) for d in fresh]]
    quantile=student.isf(.025,15)
    for i,(series,label,marker) in enumerate(zip(data,("普通热圆","中性 · 双圆缝合","中性 · 单圆复测"),("s","o","D"))):
        logs,errors=np.asarray(series).T
        points=np.exp(logs)
        bars=np.array([points-np.exp(logs-quantile*errors),np.exp(logs+quantile*errors)-points])
        left.errorbar(positions+(i-1)*.14,points,yerr=bars,fmt=marker,ms=6,capsize=4,label=label,color=colors[i])
    left.axhline(.5,color="#7f8488",lw=1,ls="--")
    left.set(xlim=(-.48,1.48),ylim=(0,None),xticks=positions,xticklabels=("粗格 3³","细格 6³"),
             ylabel="热纯度（点估与逐项 95% 工作区间）",title="同一物理体积的普通与中性热纯度")
    left.legend(loc="lower center",frameon=False,ncol=1,fontsize=8)
    for i,(old,new) in enumerate(zip(sewn,fresh)):
        previous=old["joint"]
        current=new["families"]["primary_14"]
        gap=current.get("neutral_energy_over_Tc_lower")
        short=new["short_period"]
        inv=new["inverse_a_Tc"]
        first=[previous["neutral_energy_over_Tc_lower"]]+[previous["flux"][str(h)]["energy_over_Tc_lower"] for h in (1,2,3)]
        second=[gap]+list(-inv/short*np.log(current["charge_n_step_ratio_upper"])) if gap is not None else [np.nan]*4
        for j,(values,method) in enumerate(((first,"双圆"),(second,"单圆"))):
            x=np.arange(4)+(i-.5)*.33+(j-.5)*.13
            right.scatter(x,values,s=42,marker=("o","D")[j],linewidth=1.5,
                          facecolors=colors[j+1] if i==0 else "white",edgecolors=colors[j+1],
                          label=("粗格 " if i==0 else "细格 ")+method)
    right.set(xlim=(-.5,3.5),ylim=(0,None),xticks=np.arange(4),
              xticklabels=("中性","单向通量","双向通量","三向通量"),
              ylabel=r"扇区相对真空的能量下界 / $T_c$",title="两个独立实验的全扇区工作下界")
    right.legend(loc="best",ncol=2,frameon=False,fontsize=8)
    for ax in (left,right):
        ax.grid(axis="y",alpha=.22)
        ax.set_axisbelow(True)
    fig.savefig(ROOT/"mixed_paired_center_results.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    make()
