"""Plot the six-bit symmetry response, combining only cubic rotations for display."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

from mixed_paired_endpoint_symmetries import OUT, make_orbits


def main():
    tags=["hot6","cold6","cold12"]
    panels=[]
    for tag in tags:
        result=json.loads((OUT/f"{tag}_results.json").read_text())["main"]
        z=np.zeros((4,4))
        count=np.zeros((4,4));count[0,0]=1
        for key,group in make_orbits().items():
            i,j,_=key
            z[i,j]+=len(group)*result[f"visible_{key}"]["value"]
            count[i,j]+=len(group)
        z/=count
        assert abs(1-(z*count).sum()/64-result["joint"]["value"])<1e-12
        panels.append(z)
    extent=max(.005,float(np.max(np.abs(panels))))
    norm=TwoSlopeNorm(vmin=-extent,vcenter=0,vmax=extent)
    fig,axes=plt.subplots(1,3,figsize=(11.2,4.8),layout="constrained")
    titles=[r"$m=6,\ \ell T_c=0.75$",r"$m=6,\ \ell T_c=1.5$",r"$m=12,\ \ell T_c=1.5$"]
    for ax,z,title in zip(axes,panels,titles):
        im=ax.imshow(z,cmap="RdBu_r",norm=norm,origin="lower",interpolation="nearest")
        ax.set(xticks=range(4),yticks=range(4),title=title,xlabel="Center directions flipped")
        for i in range(4):
            for j in range(4):
                pos=norm(z[i,j])
                label=f"{z[i,j]:.3f}" if abs(z[i,j])>=.0005 else "0.000"
                ax.text(j,i,label,ha="center",va="center",fontsize=9.5,
                        color="white" if pos<.17 or pos>.81 else "#202020")
    axes[0].set_ylabel("Directions shifted by half a period")
    fig.colorbar(im,ax=axes,shrink=.72,label=r"Measured lower witness for $1-A_g^2$")
    fig.suptitle("Which changes to the second time slice remain detectable?",fontsize=15)
    fig.savefig(Path(__file__).with_name("mixed_paired_endpoint_symmetries.png"),dpi=170)
    plt.close(fig)


if __name__=="__main__":main()
