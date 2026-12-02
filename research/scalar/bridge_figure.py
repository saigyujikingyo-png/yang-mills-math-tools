"""Wilson bridge measurements and Hilbert-space overlap thresholds."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from scalar.bridge_analysis import ROOT


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def main():
    rows=read(ROOT/"replication"/"ratios.csv")
    projected=read(ROOT/"filter"/"projection.csv")
    fig,(left,right)=plt.subplots(1,2,figsize=(10,4.35),layout="constrained")
    colors={4:"#145478",6:"#ad4c22",8:"#34724a"}
    for width,marker,dx in ((1,"o",-.08),(2,"s",.08)):
        for label,shift,alpha in ((1,-.12,.6),(8,.12,1.)):
            data=[r for r in rows if r["probe"]=="W" and int(r["inner"])==label
                  and int(r["half_width"])==width*int(r["b"])]
            x=np.array([int(r["nt"]) for r in data])
            y=np.array([float(r["ratio"]) for r in data])
            error=np.array([[v-float(r["lo"]) for v,r in zip(y,data)],
                            [float(r["hi"])-v for v,r in zip(y,data)]])
            color="#155b77" if label==8 else "#947044"
            left.errorbar(x+shift+dx,y,yerr=error,fmt=marker,ms=6,color=color,
                          markerfacecolor=(color if width==1 else "white"),
                          capsize=3,alpha=alpha)
    left.set(xticks=[4,6,8],xlim=(3.5,8.5),ylim=(.38,1.01),xlabel=r"Scale setting $N_t$",
             ylabel=r"Clone variance $B_m(W)/S(W)$",title="Full Wilson square on a time slice")
    left.legend(handles=[
        Line2D([],[],color="#947044",lw=2,label="1 sweep"),
        Line2D([],[],color="#155b77",lw=2,label="8 sweeps"),
        Line2D([],[],color="0.3",marker="o",ls="",label=r"$d=\ell$"),
        Line2D([],[],color="0.3",marker="s",mfc="white",ls="",label=r"$d=2\ell$")],
        fontsize=8,ncol=2,loc="lower left")
    left.grid(axis="y",alpha=.2)
    k,r=np.meshgrid(np.linspace(.73,1,240),np.linspace(0,1,250))
    z=np.maximum(0,np.sqrt(r*k)-np.sqrt((1-r)*(1-k)))**2
    bg=right.contourf(k,r,z,levels=np.linspace(0,1,11),cmap="Greys",alpha=.37)
    right.plot(k[0],1-k[0],color="#363636",linestyle="--",lw=1)
    for row in projected:
        if int(row["width"])!=1:
            continue
        nt,offset=int(row["nt"]),int(row["k"])
        right.scatter(float(row["kappa_lower"]),float(row["overlap_squared_lower"]),
                      color=colors[nt],s=55,marker=("o","^")[offset],edgecolor="white",linewidth=.6)
    right.set(xlim=(.73,1),ylim=(-.02,1),xlabel=r"Lower bound on $B_m(g)/S(g)$",
              ylabel=r"Lower bound on squared overlap $r^2$",
              title=r"Time-filtered square at $d=\ell$")
    right.legend(handles=[Line2D([],[],ls="",marker="o",color=colors[n],label=str(n)) for n in (4,6,8)]
                 +[Line2D([],[],ls="",marker="o",color=".25",label=r"$k=0$"),
                   Line2D([],[],ls="",marker="^",color=".25",label=r"$k=1$")],
                 ncol=3,fontsize=8,loc="upper left")
    fig.colorbar(bg,ax=right,shrink=.8,label="Filtered lower bound")
    fig.savefig(Path(__file__).with_name("bridge-results.png"),dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
