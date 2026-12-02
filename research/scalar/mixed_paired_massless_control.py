"""Evaluate the Wilson finite-box test on Gaussian fields with known infrared spectra."""
import json
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np

from scalar.mixed_paired_expansion import bounds as order_six_bounds
from scalar.mixed_paired_scales import bound as order_three_bounds


def thermal_inputs(q, half_angle):
    log_purity = np.sum(np.log1p(-q) - np.log1p(q))
    log_ratio = -.5 * np.sum(np.log1p(4*q*np.sin(half_angle)**2/(1-q)**2))
    defect = float(-np.expm1(log_ratio))
    purity = float(np.exp(log_purity))
    return defect, purity, defect/purity


def lattice(side, inverse_a_tc, shift):
    labels = np.array(list(product(range(side), repeat=3)))[1:]
    half_momenta = pi*labels/side
    spatial_term = np.sum(np.sin(half_momenta)**2, axis=1)
    energy = 2*np.arcsinh(np.sqrt(spatial_term))
    n = side
    phases = 2*half_momenta[:, 0]*shift
    defect, purity, v = thermal_inputs(np.exp(-n*energy), phases/2)

    # Independent direct Gaussian determinant on each complete spacetime torus.
    def log_determinant(period, seam):
        angles = (2*pi*np.arange(period)[None, :] + seam[:, None])/(2*period)
        return np.log(4*(np.sin(angles)**2 + spatial_term[:, None])).sum()
    straight = log_determinant(n, np.zeros_like(phases))
    shifted = log_determinant(n, phases)
    doubled = log_determinant(2*n, np.zeros_like(phases))
    assert abs(log(1-defect) + .5*(shifted-straight)) < 2e-11
    assert abs(log(purity) + .5*doubled-straight) < 2e-11

    if side//shift == 3:
        test = order_three_bounds(side, inverse_a_tc, n, shift, 2*shift, v/12, 27/8)
        lower = test["all_mismatch_lower"]
        energy_floor = test["energy_over_Tc_lower"]
    else:
        assert side == 6 and shift == 1 and inverse_a_tc == 4
        test = order_six_bounds(1-defect, purity)
        lower = test["primary"]["all_layers_mismatch_lower"]
        energy_floor = test["energy_over_Tc_lower"]
    return dict(side=side, inverse_a_tc=inverse_a_tc, shift=shift, axis_ratio=1-defect,
                purity=purity, V=v, all_layers_mismatch_lower=lower,
                mixed_energy_over_Tc_lower=energy_floor)


def continuum_checks():
    half_width = 64
    indices = np.arange(-half_width, half_width+1, dtype=float)
    squares = indices**2
    norm2 = squares[:, None, None] + squares[None, :, None] + squares[None, None, :]
    alpha, shift, mass = .5, 1., 1.
    first_label = indices[:, None, None]
    q0 = np.exp(-2*pi*alpha*np.sqrt(norm2))
    q0[half_width, half_width, half_width] = 0.
    _, purity0, _ = thermal_inputs(q0, 0.)
    limit0 = float(2*pi**2*shift**2/purity0*np.sum(first_label**2*q0/(1-q0)**2))
    limit_m = shift**2*mass/(2*alpha)*(mass/(2*pi*alpha))**1.5
    rows = []
    for period in (16., 32., 64., 128., 256., 512.):
        half_angle = pi*shift*first_label/period
        _, _, v0 = thermal_inputs(q0, half_angle)
        energy = np.sqrt(mass**2 + (2*pi/period)**2*norm2)
        _, _, vm = thermal_inputs(np.exp(-alpha*period*energy), half_angle)
        rows.append(dict(period=period, massless_rescaled=period**2*v0,
                         massive_rescaled=exp(alpha*period*mass)*vm/sqrt(period)))
    assert abs(rows[-1]["massless_rescaled"]/limit0-1) < 6e-5
    assert abs(rows[-1]["massive_rescaled"]/limit_m-1) < .02
    return dict(alpha=alpha, shift=shift, mass=mass, cutoff=half_width, massless_limit=limit0,
                massive_limit=limit_m, comparison=rows)


def plot_scaling(result):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows=result["comparison"]
    periods=np.array([r["period"] for r in rows])
    alpha, mass=result["alpha"],result["mass"]
    log_v0=np.log([r["massless_rescaled"] for r in rows])-2*np.log(periods)
    log_vm=np.log([r["massive_rescaled"] for r in rows])+.5*np.log(periods)-mass*alpha*periods
    plt.rcParams.update({"font.family":"Noto Sans CJK JP","font.size":10,
                         "axes.spines.right":False,"axes.spines.top":False})
    fig,(rates,cost)=plt.subplots(1,2,figsize=(10.4,4.2),layout="constrained")
    for v,label,color,marker in ((log_v0,"无质量","#24666a","o"),(log_vm,"质量 m = 1","#ae4930","D")):
        rates.plot(periods,-v/(alpha*periods),color=color,marker=marker,label=label,lw=2)
        cost.plot(periods[:-1],np.exp(v[1:]-2*v[:-1]),color=color,marker=marker,label=label,lw=2)
    rates.axhline(1,color="#858585",ls="--",lw=1,zorder=0)
    rates.set(xlabel="空间边长 P（移距 s = 1）",ylabel=r"$-\log(V)/(P/2)$",ylim=(0,1.14),
              title="固定移距，半长热圆的物理衰减率")
    cost.set(xlabel="扩盒前的空间边长 P",ylabel=r"$V(2P)/V(P)^2$",yscale="log",
             title="空间边长加倍的代价")
    for ax,last in ((rates,len(periods)),(cost,len(periods)-1)):
        ax.set_xscale("log",base=2)
        ax.set_xticks(periods[:last],labels=[str(int(p)) for p in periods[:last]])
        ax.grid(axis="y",color="#dee2e2",lw=.65)
        ax.set_axisbelow(True)
        ax.legend(frameon=False,fontsize=9)
    fig.savefig(Path(__file__).with_suffix(".png"),dpi=160,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    out = dict(finite=[lattice(3,4,1), lattice(6,8,2), lattice(6,4,1)],
               continuum=continuum_checks())
    data = json.dumps(out, indent=2, allow_nan=False)+"\n"
    Path(__file__).with_suffix(".json").write_text(data)
    plot_scaling(out["continuum"])
    print(data)
