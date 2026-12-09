#!/usr/bin/env python3
"""Scientific figure from proved formulas and the frozen actual character diagnostic."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
data=json.loads((HERE/"boundary_prepare/results.json").read_text())
cell=next(row for row in data["finite_continuous_group_diagnostics"] if row["beta"]==16)
losses={row["order"]:row["one_minus_Rayleigh"] for row in cell["trials"]}
L=np.array([4,8,16,32,64,128,192,256,384,512,768,1024])
omega=2*np.arcsinh(np.sqrt(8)*np.sin(np.pi/(2*(L+1)))/2)
bad=np.minimum(1,np.minimum(np.sqrt(5040)/L,6*np.sqrt(10)*np.exp(-L**2/8192)))
good=1-bad
signed=1-np.exp(-4*omega)
M=np.geomspace(10,1e7,400)
ray={k:np.exp(M*np.log1p(-v)) for k,v in losses.items()}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,"svg.hashsalt":"etd43-fixed"})
fig,ax=plt.subplots(1,2,figsize=(12.6,4.8))
ax[0].plot(L,good,"o-",color="#11646b",lw=2,label="Proved lower bound: good-frame source mass")
ax[0].plot(L,signed,"s-",color="#c05a32",lw=2,label="Exact cold-limit total signed loss, N=1")
ax[0].set_xscale("log",base=2);ax[0].set_ylim(-.025,1.06);ax[0].set_xlabel("Planar side L (all L² original faces retained)")
ax[0].set_ylabel("Source-weighted quantity")
ax[0].set_title("A  All-face geometry can be good while a source is slow",loc="left",fontsize=11,pad=12)
ax[0].grid(alpha=.18);ax[0].legend(loc="center left",fontsize=8.5,frameon=False)
ax[0].text(.02,-.27,"Ordered cold limit of the actual planar Wilson model.\nNo claim for the prescribed 4D logarithmic refinement.",transform=ax[0].transAxes,fontsize=8.6,color="#444")
for k,color,label in [(0,"#c05a32","Leading heat trial"),(1,"#11646b","Explicit quartic correction")]:
 ax[1].plot(M,ray[k],color=color,lw=2,label=label)
ax[1].set_xscale("log");ax[1].set_ylim(-.025,1.06);ax[1].set_xlabel("Number M of original filled cactus cells")
ax[1].set_ylabel("True-normalized trial Rayleigh fraction")
ax[1].set_title("B  A local correction postpones cumulative trial loss",loc="left",fontsize=11,pad=12)
ax[1].grid(alpha=.18);ax[1].legend(loc="lower left",fontsize=9,frameon=False)
ax[1].text(.02,-.27,"β=16 continuous-character diagnostic; exact cactus product.\nCurves are numerical diagnostics, not interval spectra.",transform=ax[1].transAxes,fontsize=8.6,color="#444")
fig.subplots_adjust(left=.065,right=.985,top=.87,bottom=.27,wspace=.24)
fig.suptitle("ETD43  Positive bridges still require genuine infrared source loss",y=.99,fontsize=14,fontweight="bold")
out=HERE/"figures";out.mkdir(exist_ok=True)
fig.savefig(out/"signed-loss-and-preparation.svg",metadata={"Date":None})
fig.savefig(out/"signed-loss-and-preparation.png",dpi=170,metadata={"Software":"ETD43 formula plot"})
(out/"figure-data.json").write_text(json.dumps({"left":{"L":L.tolist(),"good_frame_mass_lower":good.tolist(),"signed_loss":signed.tolist(),"source":"SL3 Eq(2), SL2 Eq(4), N=1"},"right":{"beta":16,"one_cell_Rayleigh_losses":losses,"M":M.tolist(),"Rayleigh":{str(k):v.tolist() for k,v in ray.items()},"source":"frozen boundary_prepare/results.json; exact cactus product"}},indent=2)+"\n")
print("Wrote scientific SVG/PNG and formula-data JSON; no additional research event.")

