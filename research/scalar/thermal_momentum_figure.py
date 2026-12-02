"""The half-period parity cube and the mixed response in a massive scalar control."""

from itertools import product
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np

from .thermal_momentum_transport import scalar_deficits


def draw():
    fig, (geometry, decay) = plt.subplots(1,2,figsize=(10.5,4.55),
                                         gridspec_kw={"width_ratios":[.94,1.14]})
    blue, orange, green = "#185279", "#a94d22", "#42775c"
    bits = np.array(list(product((0,1),repeat=3)))
    basis = np.array([[1.,-.16],[.44,.43],[0.,.94]])
    xy = bits @ basis
    for i, label in enumerate(bits):
        for j in range(i+1,8):
            distance = np.count_nonzero(label != bits[j])
            if distance == 1:
                geometry.plot(*xy[[i,j]].T,color="#afb7bc",lw=1.4,zorder=1)
            if distance == 3:
                geometry.plot(*xy[[i,j]].T,color=orange,lw=1.1,ls=(0,(3,3)),
                              alpha=.75,zorder=0)
        occupied = label.sum() < 2
        geometry.scatter(*xy[i],s=90 if occupied else 55,
                         facecolors=blue if occupied else "white",
                         edgecolors=blue if occupied else "#687883",zorder=4)
        offset = np.array([-.09 if label[0]==0 else .09,
                           .10 if label[2] else -.10])
        geometry.text(*(xy[i]+offset),"".join(map(str,label)),ha="center",va="center",
                      fontsize=9,color="#27323c")
    geometry.legend(handles=[
        Line2D([],[],marker="o",ls="",color=blue,label="Thermal support in the three-axis example"),
        Line2D([],[],ls=(0,(3,3)),color=orange,label="Momentum transfer odd on all three axes")
    ],loc="lower center",bbox_to_anchor=(.5,-.08),fontsize=8,frameon=False)
    geometry.set(xlim=(-.32,1.72),ylim=(-.53,1.57),aspect="equal")
    geometry.axis("off")
    geometry.set_title("Half-period momentum parities",loc="left",fontsize=12)

    size = np.arange(16,113,4)
    data = np.array([scalar_deficits(n) for n in size])
    for k, label, color, line in [
        (2,"Single shift, with three hidden axes",orange,"-"),
        (1,"Mixed shift, with three hidden axes",blue,"-"),
        (0,"Mixed shift, visible scalar only",green,"--"),
    ]:
        decay.plot(size,data[:,k],line,lw=2.2,color=color,label=label)
    decay.set_yscale("log")
    decay.set_xlabel("Physical box length P  (shift s = 1)")
    decay.set_ylabel("Thermal response")
    decay.set_title("Free scalar control, mass m = 0.4",loc="left",fontsize=12)
    decay.spines[["right","top"]].set_visible(False)
    decay.grid(True,axis="y",which="major",linewidth=.6,color="#d7dcde")
    decay.legend(loc="lower left",fontsize=8,frameon=False)
    fig.tight_layout()
    out = Path(__file__).with_name("thermal-momentum-response.png")
    fig.savefig(out,dpi=175,facecolor="white",bbox_inches="tight")
    plt.close(fig)


def measured_momenta():
    """Reconstruct the two-coordinate marginal on the actual 3^3 Wilson box."""
    sample_dir = Path(__file__).with_name("mixed_wilson_measure_data")
    fig, axes = plt.subplots(1,2,figsize=(9.2,4.2),layout="constrained")
    norm = LogNorm(vmin=.003,vmax=1.)
    for n, ax in zip((2,3),axes):
        result = json.loads((sample_dir/f"t{n}.json").read_text())["result"]
        axial, mixed = np.asarray(result["values"])[[2,4]]
        covariance = np.asarray(result["covariance"])[np.ix_([2,4],[2,4])]
        marginal, pair = (1-axial)*2/3, 4*mixed/9
        prob = [1-2*marginal+pair,(marginal-pair)/2,pair/4]
        gradients = np.array([[4/3,4/9],[-1/3,-2/9],[0,1/9]])
        errors = np.sqrt(np.einsum("ij,jk,ik->i",gradients,covariance,gradients))
        indices = np.array([-1,0,1])
        classes = (indices[:,None]!=0).astype(int)+(indices[None,:]!=0).astype(int)
        grid = np.asarray(prob)[classes]
        np.testing.assert_allclose(grid.sum(),1.,atol=2e-15)
        artist = ax.imshow(grid,norm=norm,cmap="viridis",origin="lower")
        for row, col in np.ndindex(grid.shape):
            k = classes[row,col]
            rgb = artist.cmap(norm(grid[row,col]))[:3]
            lightness = np.dot(rgb,[.299,.587,.114])
            ink = "#182029" if lightness>.56 else "#ffffff"
            ax.text(col,row+.09,f"{100*prob[k]:.2f}%",ha="center",va="center",
                    color=ink,fontsize=13,fontweight="medium")
            ax.text(col,row-.14,f"± {100*errors[k]:.2f} pp",ha="center",va="center",
                    color=ink,fontsize=9)
        ax.set(xticks=[0,1,2],yticks=[0,1,2],xticklabels=indices,yticklabels=indices,
               xlabel=r"$k_1$  (momentum in units of $2\pi/(3a)$)",ylabel=r"$k_2$")
        ax.set_title(f"Temporal extent  N = {n}",fontsize=13)
    bar = fig.colorbar(artist,ax=axes,shrink=.82,pad=.025,ticks=[.005,.01,.03,.1,.3,1.])
    bar.formatter = PercentFormatter(1.,decimals=1)
    bar.update_ticks()
    bar.set_label("Thermal probability")
    fig.suptitle(r"$SU(2)$ Wilson on $3^3$ sites, $\beta=2.30$"
                 "  ·  Two components of total momentum",fontsize=14)
    fig.savefig(Path(__file__).with_name("wilson-momentum-marginal.png"),
                dpi=180,bbox_inches="tight",facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw()
    measured_momenta()
