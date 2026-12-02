"""Conditions on shell marginals, a rational Gaussian moment bound, and a figure."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

from radial_shell_threshold import log_rho_squared, sphere_cost


def certified_order(radius):
    # M=2, h=1. A rational Taylor lower sum for exp(4) exceeds 54.
    assert sum(Fraction(4**j, math.factorial(j)) for j in range(12)) > 54
    x = Fraction(radius, radius + 1)**2
    sum_q_upper = x*(1+x)/(1-x)**3
    beta = Fraction(1, 54)
    for k in range(1, 10000):
        log_trace_upper = beta**(k-1)*sum_q_upper/(1-beta**k)
        target = Fraction(1, 16)**k
        if log_trace_upper < target/(1+target):
            return {"radius": radius, "k": k, "target_HGR": "1/4",
                    "ratio_of_log_trace_bound_to_threshold": float(log_trace_upper*(1+target)/target)}
    raise ValueError("increase moment-order search limit")


def rare_flag(eps):
    pi = np.array([1-eps, eps])
    rho = 1-eps
    conditional = rho*np.eye(2) + (1-rho)*pi[None, :]
    joint = pi[:, None] * conditional
    whitened = joint / np.sqrt(pi[:, None]*pi[None, :])
    sv = np.linalg.svd(whitened, compute_uv=False)
    swap = np.einsum("a,b,ab->", pi, pi, (np.sqrt(conditional) @ np.sqrt(conditional).T)**2)
    assert math.isclose(sv[1], rho)
    return {"eps":eps, "HGR":float(sv[1]), "swapped_affinity":float(swap)}


def normalized_trace_check():
    # Non-Gaussian joint law, unequal marginals, no physical time symmetry.
    p = np.array([[2.,3.,1.], [5.,1.,2.], [1.,4.,3.]])
    p /= p.sum()
    a, b = p.sum(axis=1), p.sum(axis=0)
    s = p / np.sqrt(a[:,None]*b[None,:])
    singular = np.linalg.svd(s, compute_uv=False)
    refresh = (p/a[:,None]) @ (p/b[None,:]).T
    # Four refreshes: direct L2 centered density of a two-round cycle.
    centered = np.linalg.matrix_power(refresh, 2)/a[None,:]-1
    integral = np.sum(a[:,None]*a[None,:]*centered**2)
    exact = np.sum(singular[1:]**8)
    assert abs(integral-exact) < 2e-16
    return {"fourth_trace_excess":float(exact), "centered_square_integral":float(integral)}


def figure(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    for candidate in ("Noto Sans CJK SC", "Noto Sans CJK JP", "WenQuanYi Zen Hei"):
        if any(f.name == candidate for f in font_manager.fontManager.ttflist):
            plt.rcParams["font.sans-serif"] = [candidate, "DejaVu Sans"]
            break
    plt.rcParams.update({"font.size":11, "axes.spines.top":False, "axes.spines.right":False,
                         "axes.unicode_minus":False, "figure.facecolor":"white"})
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.3), layout="constrained")
    radii = np.geomspace(1, 15, 100)
    full, maximal = [], []
    for r in radii:
        last = math.ceil(16*r)
        lo, hi = sphere_cost(2, r, 1, last)
        assert abs(math.exp(-lo)-math.exp(-hi)) < 1.e-7
        full.append(math.exp(-lo))
        maximal.append(math.exp(float(log_rho_squared(1, 2, r, 1))/2))
    ax = axes[0]
    ax.plot(radii, full, color="#235887", lw=2.4, label="整面交换亲和度")
    ax.plot(radii, maximal, color="#A24725", lw=2.4, label="全部壳函数的最大相关")
    ax.axhline(math.exp(-2), color="#A24725", lw=.8, ls=":")
    ax.set(xlabel="内半径  r", ylabel="亲和度或相关系数", ylim=(-.025,1),
           title="固定物理厚度     M = 2，h = 1")
    ax.legend(frameon=False)
    ax = axes[1]
    shifts = np.linspace(-1.5, 1.5, 70)
    for r, color in [(16,"#a0aec0"), (40,"#537b91"), (100,"#214b68")]:
        ell = math.log(r)
        center = 1.5*ell - .75*math.log(ell)
        vals = []
        for shift in shifts:
            # The most demanding case is a thin shell at small r.
            last = max(50, math.ceil(14*r/(center+shift)))
            lo, hi = sphere_cost(1, r, center+shift, last)
            assert abs(math.exp(-lo)-math.exp(-hi)) < 2.e-5
            vals.append(math.exp(-lo))
        ax.plot(shifts, vals, color=color, lw=1.8, label=f"r = {r}")
    constant = math.sqrt(math.pi)/8*(2/3)**1.5
    ax.plot(shifts, np.exp(-constant*np.exp(-2*shifts)), color="#a24725", ls="--",
            lw=2.2, label="大半径极限")
    ax.set(xlabel="相对临界厚度的偏移  h − h*(r)", ylabel="整面交换亲和度",
           title="对数厚度的临界窗     M = 1，$r_0$ = 1", ylim=(-.015,1.025))
    ax.legend(frameon=False, loc="lower right")
    for ax in axes:
        ax.grid(axis="y", alpha=.17)
    fig.savefig(path, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    if args.figure:
        figure(args.figure)
    print(json.dumps({"rational_orders":[certified_order(r) for r in (8,64,256,10**3,10**6)],
                      "rare_flags":[rare_flag(eps) for eps in (.1, .01, .001)],
                      "cyclic_trace":normalized_trace_check()}, indent=2))
