"""A physical spatial slice and its loop graph for the certified L=12 seam."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection


def bonds(ax,nx,ny,style):
    groups={}
    for x in range(nx):
        for y in range(ny):
            for dx,dy in ((1,0),(0,1)):
                color,width=style(x,y,dx,dy)
                segs=groups.setdefault((width,color),[])
                if x+dx<nx and y+dy<ny:
                    segs.append(((x,y),(x+dx,y+dy)))
                else:
                    segs.append(((x,y),(x+.46*dx,y+.46*dy)))
                    a,b=(x+dx)%nx,(y+dy)%ny
                    segs.append(((a-.46*dx,b-.46*dy),(a,b)))
    for (w,c),segments in sorted(groups.items()):
        ax.add_collection(LineCollection(segments,colors=c,linewidths=w,capstyle="round"))


def main():
    L=12
    def physical(x,y,dx,dy):
        first=(x+y)//2
        second=((x+dx)%L+(y+dy)%L)//2
        same=first%2==second%2
        if not same: return "#cbd4d8",.68
        return ("#b34526",3.4) if (x+y)%L in (4,5) else ("#397680",1.8)
    fig,(a,b)=plt.subplots(1,2,figsize=(9.3,5.9),gridspec_kw={"width_ratios":[1.6,1]},layout="constrained")
    bonds(a,L,L,physical)
    bonds(b,L//2,L,lambda *args:("#9babb0",1.2))
    for x in range(L):
        for y in range(L):
            a.plot(x,y,"o",ms=2.2,color="#314b52")
    for z in range(L):
        for j in range(L//2):
            b.plot(j,z,"o",ms=7 if (j,z)==(2,0) else 3.8,
                   color="#b34526" if (j,z)==(2,0) else "#397680")
    a.set(xlim=(-.6,L-.4),ylim=(-.6,L-.4),aspect="equal",xlabel=r"$x$",ylabel=r"$y$",
          title="Spatial slice at $z=0$",xticks=[0,3,6,9,11],yticks=[0,3,6,9,11])
    b.set(xlim=(-.6,L//2-.4),ylim=(-.6,L-.4),aspect="equal",xlabel="Diagonal pair",ylabel=r"$z$",
          title="One vertex per winding loop",xticks=range(6),yticks=[0,3,6,9,11])
    for ax in (a,b):
        for spine in ax.spines.values():spine.set_visible(False)
        ax.tick_params(length=0,labelcolor="#45565c")
    fig.suptitle("A Wilson seam with 72 disjoint loops of length 24",fontsize=15)
    fig.savefig(Path(__file__).with_name("mixed_paired_winding_seam.png"),dpi=170)
    plt.close(fig)


if __name__=="__main__":main()
