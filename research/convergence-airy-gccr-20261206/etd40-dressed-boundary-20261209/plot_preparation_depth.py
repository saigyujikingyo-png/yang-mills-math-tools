#!/usr/bin/env python3
"""Plot already executed full-mode cold-limit results; no new ETD event."""
import json
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "dressed_vacuum/CHECKS.json").read_text())
rows = data["planar_full_mode_products"]
sizes = sorted({r["L"] for r in rows})
labels = ["1 actual preparation step", "floor(sqrt(L)) steps", "ceil((L+1)/2) steps"]
colors = ["#b44536", "#b58b20", "#086b8b"]
strategies = [lambda L: 1, lambda L: max(1, int(math.sqrt(L))), lambda L: math.ceil((L+1)/2)]

fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)
for label, color, choose in zip(labels, colors, strategies):
    picked = [next(r for r in rows if r["L"] == L and r["dressing_steps"] == choose(L)) for L in sizes]
    axes[0].plot(sizes, [r["log_Rayleigh"] / math.log(10) for r in picked],
                 color=color, marker="o", linewidth=2, label=label)
axes[0].set_xscale("log", base=2)
axes[0].set_xticks(sizes, [str(L) for L in sizes])
axes[0].set_xlabel("L: original square faces per side")
axes[0].set_ylabel("log10 of actual Rayleigh / Perron")
axes[0].set_title("Local preparation loses the true denominator")
axes[0].legend(loc="lower left", frameon=False, fontsize=9)

full = [next(r for r in rows if r["L"] == L and r["dressing_steps"] == math.ceil((L+1)/2)) for L in sizes]
axes[1].plot(sizes, [r["cold_full_deflation_upper"] for r in full], color=colors[2],
             marker="o", linewidth=2, label="Full deflation upper bound, n=N")
axes[1].plot(sizes, [r["cold_physical_nonvacuum_ratio"] for r in full], color="#30363b",
             marker="s", linewidth=1.6, label="True complete physical ratio")
axes[1].axhline(.13, color="#507557", linestyle="--", linewidth=1.4,
               label="Proved uniform cold-first bound: 0.13")
axes[1].set_xscale("log", base=2)
axes[1].set_xticks(sizes, [str(L) for L in sizes])
axes[1].set_ylim(0, .15)
axes[1].set_xlabel("L: original square faces per side")
axes[1].set_ylabel("Perron-relative physical ratio")
axes[1].set_title("Diameter-depth preparation has a paid reserve")
axes[1].legend(loc="center right", frameon=False, fontsize=8.7)
for ax in axes:
    ax.grid(alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Connected SU(2) Wilson disk | beta -> infinity at fixed L, then grow L\n"
             "Propagation N=ceil((L+1)/2); sequential-limit diagnostics, not joint 4D refinement",
             fontsize=12)
fig.savefig(ROOT / "preparation-depth.png", dpi=180)
fig.savefig(ROOT / "preparation-depth.svg")
svg = ROOT / "preparation-depth.svg"
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
print("Saved preparation-depth.png and preparation-depth.svg from frozen DV results.")
