"""Plot the measured moment region and the scalar spectra on the same three Wilson spaces."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from scalar.mixed_paired_half_box import coldest_lower_purity


HERE=Path(__file__).parent


def main():
    heat=json.loads((HERE/"mixed_paired_half_box_data/analysis.json").read_text())
    rank=json.loads((HERE/"mixed_paired_rank_data/analysis.json").read_text())
    fig,(left,right)=plt.subplots(1,2,figsize=(10.1,4.35),gridspec_kw={"width_ratios":[1,1.08]})
    fig.subplots_adjust(left=.077,right=.98,bottom=.22,top=.85,wspace=.36)
    p=np.linspace(.0001,1,1100)
    q=[coldest_lower_purity(v) for v in p]
    left.fill_between(p,0,q,color="#ebedef")
    left.plot(p,q,color="#526772",lw=1.4,label="Minimum allowed by one spectrum")
    a,b=[heat["two_times_four_tails"]["raw_intervals"][k] for k in ("3","6")]
    x,y=[heat["neutral_moments"][k]["neutral_p_raw"] for k in ("3","6")]
    left.add_patch(Rectangle((a[0],b[0]),a[1]-a[0],b[1]-b[0],facecolor="#087c83",alpha=.17,
                             edgecolor="none"))
    left.plot([a[0],a[1],a[1],a[0],a[0]],[b[0],b[0],b[1],b[1],b[0]],c="#117d81",lw=1.35)
    left.scatter([x],[y],s=30,c="#075c65",zorder=4,label="Measured neutral moments")
    left.axhline(1,color="#777",ls=":",lw=.9)
    left.set(xlim=(0,1.02),ylim=(0,max(1.04,b[1]*1.02)),xlabel=r"Neutral purity at $tT_c=0.75$",
             ylabel=r"Neutral purity at $tT_c=1.50$")
    left.set_title("Two time circles on the larger box",loc="left",fontsize=12)
    left.legend(frameon=False,loc="lower right",fontsize=7.5)
    labels=["Coarse, $PT_c=0.75$","Fine, $PT_c=0.75$","Coarse, $PT_c=1.50$"]
    positions=[2,1,0]
    for y,box in zip(positions,("coarse_small","fine_small","coarse_large")):
        entry=rank[box]["main"]
        lo=entry["heat"]["neutral_energy_lower"]
        hi=entry["first_scalar_upper"][0]
        right.plot([lo,hi],[y,y],c="#086b77",lw=2)
        right.plot([lo,hi],[y,y],"|",c="#086b77",ms=13,mew=1.8)
        right.text((lo+hi)/2,y+.13,f"{lo:.2f} – {hi:.2f}",ha="center",fontsize=9)
    right.set(ylabel="",xlabel=r"Lowest non-vacuum scalar energy $E_1/T_c$",
              yticks=positions,yticklabels=labels,ylim=(-.45,2.5),xlim=(0,7.2))
    right.tick_params(axis="y",labelsize=8,length=0)
    right.grid(axis="x",color="#e2e4e3",lw=.65)
    right.set_title("Vacuum spectral bounds",loc="left",fontsize=12)
    for ax in (left,right):
        ax.spines[["top","right"]].set_visible(False)
    fig.text(.077,.045,"Left: 4 one-sided thermal-moment limits.    Right: 117 one-sided inputs across three boxes.   "
             "Both are working Monte Carlo intervals.",fontsize=8,color="#464a50")
    fig.savefig(HERE/"mixed_paired_half_box_data/spectra.png",dpi=170,facecolor="white")


if __name__=="__main__":main()
