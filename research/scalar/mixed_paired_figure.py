"""Plot finite Wilson lower bounds and the high-dimensional free-field check."""
import json
from math import floor, log1p
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scalar.mixed_paired_log_blocks import log_excitations_upper, log_one_particle_upper


HERE = Path(__file__).parent


def main():
    inputs = json.loads((HERE/"mixed_paired_purity_data"/"summary.json").read_text())
    bridge = json.loads((HERE/"mixed_paired_mirror_wilson_data"/"summary.json").read_text())
    measured = bridge["combined"]["lower_certificates"]["12"]
    plt.rcParams.update({"font.family":"Noto Sans CJK JP","font.size":10,
                         "axes.spines.right":False,"axes.spines.top":False})
    fig, (cuts, scaling) = plt.subplots(1,2,figsize=(10.9,4.35),layout="constrained")
    j = np.arange(151)
    lower = (1-inputs["first_deficit_upper"]*inputs["one_step_multiplier"]**j)/2
    cuts.plot(j,100*lower,color="#25676a",lw=2.3,label="四步与八步圆给出的共同下界")
    cuts.scatter([0,1],100*np.array([measured["first"],measured["second"]]),s=43,
                 marker="D",color="#bd5432",zorder=5,label="八步圆条件桥的单步下界")
    cuts.axhline(50,color="#6f7377",lw=1,ls="--")
    cuts.set_xscale("symlog",linthresh=2)
    cuts.set_xticks([0,1,2,5,10,30,100],labels=["0","1","2","5","10","30","100"])
    cuts.set(xlim=(-.25,150),ylim=(35,52),xlabel="此前已经合并的完整时间步数",
             ylabel="两条活跃短臂的异号率下界（%）",title="四维 Wilson，空间 2³")
    cuts.legend(frameon=False,loc="lower right",fontsize=8.3)
    periods = np.geomspace(100,1e12,140)
    rules = (("t = 1.5 log L",lambda l:1.5*l,"#967233"),
             ("t = 2 log L",lambda l:2*l,"#695590"),
             ("t = (log L)²",lambda l:l*l,"#25676a"))
    for label, width, color in rules:
        rates=[]
        for p in periods:
            t = p/floor(p/width(log1p(p)))
            total = log_excitations_upper(p,1.,2*t)
            sector = log_one_particle_upper((1.,1.,p),1.,2*t)+np.logaddexp(0.,total)
            rates.append(max(0.,-min(total,sector)/(2*t)))
        scaling.plot(periods,rates,color=color,lw=2,label=label)
    scaling.axhline(1,color="#6f7377",lw=1,ls="--",label="真实质量 1")
    scaling.set_xscale("log")
    scaling.set(xlabel="空间物理边长 P（质量单位）",ylabel="逐块取模后，物理衰减率的下界",
                ylim=(.60,1.03),title="四维自由标量，m = s = 1，L = 1 + P")
    scaling.legend(frameon=False,fontsize=8.5,ncol=2,loc="lower left")
    for ax in (cuts,scaling):
        ax.grid(axis="y",color="#dce0e0",lw=.65)
        ax.set_axisbelow(True)
    fig.savefig(HERE/"mixed_paired_bounds.png",dpi=180,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
