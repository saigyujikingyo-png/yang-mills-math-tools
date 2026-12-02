"""Plot a projection of SU(2) orbit features and the four-arc strong-coupling coefficient."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .shift_block_transfer import haar_volume_loss, odd_plaquette_features


def draw():
    plt.rcParams.update({"font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
                         "font.size": 10, "axes.unicode_minus": False,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (left,right) = plt.subplots(1,2,figsize=(10.1,4.15),layout="constrained")
    rng = np.random.default_rng(157041)
    ends = odd_plaquette_features(rng,6,2)
    overlap = np.vstack([odd_plaquette_features(rng,6,40) @ ends.T/18 for _ in range(38)])
    same = overlap[:,0]*overlap[:,1] >= 0
    for mask,color,label in [(same,"#186B73","中点贡献为正"),(~same,"#B25836","中点贡献为负")]:
        left.scatter(overlap[mask,0],overlap[mask,1],s=7,color=color,alpha=.5,
                     linewidths=0,label=label)
    left.axhline(0,color="#777777",lw=.7)
    left.axvline(0,color="#777777",lw=.7)
    left.set(xlabel=r"中点与首端的重叠 $G(x,y)/\sqrt{d}$",
             ylabel=r"中点与末端的重叠 $G(y,z)/\sqrt{d}$",xlim=(-3.8,3.8),ylim=(-3.8,3.8))
    left.legend(frameon=False,loc="upper right",fontsize=9)
    left.set_title("固定两端，改变 324 维回路向量",loc="left",fontweight="bold")

    sizes = np.array([6,8,10,12])
    dims = 3*sizes**3//2
    results = np.array([haar_volume_loss(int(size),batches=120,group_size=14) for size in sizes])
    abscissa = np.linspace(0,2750,200)
    right.plot(abscissa,4*abscissa/np.pi**2,lw=2.1,color="#186B73",
               label=r"大空间渐近线 $4d/\pi^2$")
    right.errorbar(dims,dims*results[:,0],yerr=dims*results[:,1],fmt="o",
                   color="#A14D30",ms=5.5,capsize=4,label="Haar 积分 ±1 标准误")
    right.set(xlim=(0,2750),ylim=(0,1150),xlabel=r"奇平移基本面数 $d=3V_s/2$",
              ylabel="四段取绝对值的上界 / 真实奇动量概率")
    right.set_title("四个时间段的强耦合首项",loc="left",fontweight="bold")
    right.legend(frameon=False,loc="upper left",fontsize=9)
    right.grid(axis="y",color="#DBE3E3",lw=.55)
    fig.savefig(Path(__file__).with_name("shift-block-signs.png"),dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    draw()
