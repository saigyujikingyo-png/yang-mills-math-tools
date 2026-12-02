"""Check the nodal flux of a Wilson electric step for a traced SU(2) loop."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.special import ive, roots_legendre


@lru_cache(maxsize=None)
def rule(order):
    return roots_legendre(order)


def sphere_heat(s, radius, harmonic=0):
    """Gaussian convolved with Haar, times I_2/I_1 for the first harmonic."""
    argument = radius/s
    return (2*ive(1+harmonic, argument)/argument
            * np.exp(-0.5*(radius-1)**2/s)/(2*np.pi*s)**2)


def radial_moments(s, t, order, cutoff):
    delta = np.sqrt(s*(t-s)/t)
    left, right = -min(cutoff, 1/delta), cutoff
    nodes, weights = rule(order)
    radius = 1+delta*((right-left)*nodes+right+left)/2
    measure = (delta*(right-left)*weights/2 * (2*np.pi**2*radius**3)
               * sphere_heat(t-s, radius)/sphere_heat(t, 1))
    tilted = measure*sphere_heat(s, radius, harmonic=1)
    return (measure@sphere_heat(s, radius), tilted.sum(), tilted@(1/radius**2))


def integrate(beta, n_time, n_radius, cutoff):
    t = 1/beta
    nodes, weights = rule(n_time)
    moments = np.array([radial_moments(t*(v+1)/2, t, n_radius, cutoff) for v in nodes])
    norm, unweighted, inverse_radius = moments.T
    fundamental = ive(2, beta)/ive(1, beta)
    rows = []
    for length in (1, 4, 6):
        # Dividing height density 2/pi by E|Tr U/2| gives 3/2.
        rate = 1.5*length*unweighted**(length-1)*inverse_radius
        integrated = t*(weights@rate)/2
        rows.append(dict(links=length, exact=1-fundamental**length, flux=integrated))
    return dict(beta=beta, lambda_fundamental=fundamental,
                max_radial_mass_error=np.max(np.abs(norm-1)), loops=rows)


def plot_profile(target):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from scipy.integrate import cumulative_trapezoid

    face = Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
    if face.exists():
        font_manager.fontManager.addfont(face)
        plt.rcParams["font.family"] = [font_manager.FontProperties(fname=face).get_name(), "DejaVu Sans"]
    fig, axes = plt.subplots(1,2,figsize=(9.4,3.8), layout="constrained")
    times = (np.arange(180)+.5)/180
    distance = np.linspace(-3.8,3.8,210)
    for beta, color in ((2.510363,"#0d6e70"),(8,"#9d442f"),(32,"#534eb3")):
        t = 1/beta
        moments = np.array([radial_moments(v*t,t,96,12) for v in times])
        loss = 1-(ive(2,beta)/ive(1,beta))**4
        rate = t*6*moments[:,1]**3*moments[:,2]/loss
        cumulative = np.cumsum(rate)/len(times)
        axes[1].plot(np.r_[0,times+.5/len(times)],np.r_[0,cumulative],color=color,lw=2.4,
                     label=rf"$\beta={beta:g}$")
        if beta != 2.510363:
            continue
        s = times*t
        delta = np.sqrt(s*(t-s)/t)
        radii = 1+distance[:,None]*delta
        grid = np.maximum(radii,1e-10)
        density = (t*6*moments[:,1]**3/loss * 2*np.pi**2*delta*grid
                   * sphere_heat(s,grid,1)*sphere_heat(t-s,grid)/sphere_heat(t,1))
        density[radii<=0] = 0
        # Integrating the plotted (truncated) section should recover nearly all flux.
        section_mass = cumulative_trapezoid(density,x=distance,axis=0)[-1].mean()
        assert .99 < section_mass < 1.001
        axes[0].pcolormesh(times,distance,density,shading="nearest",cmap="cividis")
    axes[0].set(title="零面上单条活动链接的贡献",xlabel="时间步内的位置  s/t",
                ylabel="径向偏移（高斯桥标准差）",xlim=(0,1))
    axes[0].text(.035,.94,"亮色表示贡献集中",transform=axes[0].transAxes,color="white",
                 fontsize=9,va="top")
    axes[1].set(title="一个四链接回路的累积损失",xlabel="时间步内的位置  s/t",
                ylabel="占该步总损失的比例",xlim=(0,1),ylim=(0,1.025))
    axes[1].grid(alpha=.2)
    axes[1].legend(frameon=False,loc="lower right")
    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.savefig(target,dpi=170,facecolor="white")
    plt.close(fig)


def main(output, figure):
    betas = (1, 2.299188, 2.510363, 8, 32, 128)
    first = [integrate(x, 48, 80, 11) for x in betas]
    fine = [integrate(x, 96, 144, 14) for x in betas]
    residual = max(abs(q["flux"]-q["exact"]) for b in fine for q in b["loops"])
    agreement = max(abs(p["flux"]-q["flux"]) for a,b in zip(first,fine)
                    for p,q in zip(a["loops"],b["loops"]))
    if max(residual, agreement, *(b["max_radial_mass_error"] for b in fine)) > 5e-8:
        raise ArithmeticError(f"heat kernel flux residual {residual:g}, refinement {agreement:g}")
    results = dict(quadrature="Legendre; 48x80, cutoff 11 vs 96x144, cutoff 14 bridge deviations",
                   max_flux_error=residual, max_refinement_change=agreement, results=fine)
    if output:
        output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    if figure:
        plot_profile(figure)
    for b in fine:
        print(f"beta={b['beta']:9.6f} plaquette loss={b['loops'][1]['flux']:.10f}")
    print(f"maximum absolute error {residual:.3g}; refinement {agreement:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    main(args.output,args.figure)
