"""Plot the reduced boost geometry and limiting time-translation bounds."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigvalsh

from scalar.trace_spatial_contraction import kernel


def main():
    plt.rcParams.update({"font.family": "Noto Sans CJK JP", "font.size": 11})
    fig, (cone, gram) = plt.subplots(1, 2, figsize=(10.7, 4.4), constrained_layout=True)
    t = np.linspace(0, 4, 801)
    y0 = np.sqrt(np.maximum(t*t-1, 0))
    cone.fill_between(t, y0, t, color="#acd8d0")
    cone.plot(t, t, color="#246658", lw=1.4)
    cone.plot(t[t>=1], y0[t>=1], color="#14588b", lw=1.7)
    for x in np.arange(.25, 4.01, .25):
        cone.vlines(x, np.sqrt(max(0, x*x-1)), x, color="#246658", lw=.6, alpha=.65)
    cone.set(xlim=(0, 4), ylim=(0, 4), xlabel=r"欧氏时距  $t/\tau$",
             ylabel=r"积分中的空间半径  $y/\tau$", title="四维正积分的径向截面")
    cone.annotate(r"$0<t^2-y^2\leq\tau^2$", xy=(1.1, .85), xytext=(1.62, .45),
                  arrowprops={"arrowstyle":"->","color":"#246658"}, color="#246658")
    cone.annotate(r"$y=t$", xy=(3.05,3.05), xytext=(2.12,3.52),
                  arrowprops={"arrowstyle":"->","color":"#246658"}, color="#246658")
    cone.set_aspect("equal")
    ps = np.linspace(0, 2.6, 160)
    for r, color in ((1,"#9b9f9b"),(2,"#7b687f"),(3,"#14775f"),(4,"#b64b23")):
        values = []
        for p in ps:
            def d(k):
                return kernel(k,p)-2*kernel(k+1,p)+kernel(k+2,p)
            near = np.array([[d(1+i+j) for j in range(r)] for i in range(r)])
            far = np.array([[d(2+i+j) for j in range(r)] for i in range(r)])
            values.append(eigvalsh(far,near)[-1])
        gram.plot(ps, values, lw=2.1, label=f"{r} 个平移", color=color)
        gram.scatter(0, values[0], color=color, s=23, clip_on=False, zorder=4)
    gram.axhline(.5, color="#555555", linestyle="--", lw=1)
    gram.text(2.56,.512,"一半",ha="right",va="bottom",color="#555555")
    gram.set(xlim=(0,2.6),ylim=(0,.59),xlabel=r"缩放空间动量  $h|\mathbf{k}|$",
             ylabel="远端与近端平方范数之比",title="真实应力迹的短距极限")
    gram.grid(axis="y",alpha=.18)
    gram.legend(frameon=False,loc="upper right",bbox_to_anchor=(1,.80),ncol=2,fontsize=9.5)
    for ax in (cone, gram):
        ax.spines[["right","top"]].set_visible(False)
    fig.savefig(Path(__file__).with_name("casimir-spatial-contraction.png"),dpi=175)


if __name__ == "__main__":
    main()
