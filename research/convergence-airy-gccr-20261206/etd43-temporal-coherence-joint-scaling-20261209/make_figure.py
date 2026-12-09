"""Plot frozen TT2 data; no additional mathematical check or sampling."""
import csv
import json
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "temporal_trial/results.json").read_text())
rows = data["connected_modes"]["mixed_complete_mode_cases"]
geometry = {r["L"]: r for r in data["connected_modes"]["geometry"]}
sizes = sorted({r["L"] for r in rows if r["L"] >= 4})
out = ROOT / "figures"
out.mkdir(exist_ok=True)
table = []
for size in sizes:
    sample = max(abs(r["relative_difference"]) for r in rows
                 if r["L"] == size and r["u"] == 1 and r["s"] == 1)
    z = 2 * math.pi * (math.sqrt(2) + 1) / (size + 1) ** 3
    g = geometry[size]
    table.append({
        "L": size,
        "sampled_location_max_relative_probe_difference": sample,
        "proved_all_location_bound_float": 2 * z + 2.5 * z * z,
        "N": g["N"],
        "complete_cold_nonvacuum_ratio": g["actual_cold_physical_ratio"],
        "wrong_direction_deflation_ratio": g["wrong_direction_deflation"],
    })
with (out / "tt2_cold_controls.csv").open("w", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=list(table[0]))
    writer.writeheader()
    writer.writerows(table)

plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 180})
fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.7), layout="constrained")
xs = [r["L"] for r in table]
axes[0].loglog(xs, [r["proved_all_location_bound_float"] for r in table],
              "o--", color="#526b7a", label="Bound for every location")
axes[0].loglog(xs, [r["sampled_location_max_relative_probe_difference"] for r in table],
              "o-", color="#007f86", label="Maximum over checked locations")
axes[0].set(title="Local mixed probes become insensitive",
            xlabel="Planar side L", ylabel="Relative expectation difference")
axes[0].legend(loc="lower left", fontsize=8)
axes[1].loglog(xs, [r["wrong_direction_deflation_ratio"] for r in table],
              "s-", color="#c45333", label="Deflation using the excited state")
axes[1].loglog(xs, [r["complete_cold_nonvacuum_ratio"] for r in table],
              "o-", color="#007f86", label="Complete nonvacuum ratio")
axes[1].axhline(1, color="#343434", linestyle=":", label="Acceptance threshold")
axes[1].set(title="The full time response still distinguishes",
            xlabel="Planar side L", ylabel="Normalized operator ratio")
axes[1].legend(loc="center left", fontsize=8)
for ax in axes:
    ax.grid(True, which="major", alpha=0.2)
    ax.set_xticks(xs, [str(x) for x in xs])
fig.suptitle("TT2: actual planar Wilson cold-limit controls", fontsize=14)
fig.supxlabel(
    "First beta -> infinity at each fixed L; then increase L. "
    "u = s = 1; N = ceil((L+1)/2).\n"
    "Floating evaluation of proved formulas; not simultaneous 4D refinement.",
    fontsize=9)
fig.savefig(out / "tt2_cold_controls.png")
fig.savefig(out / "tt2_cold_controls.pdf", metadata={"CreationDate": None})
plt.close(fig)
print("Created TT2 figure, PDF and CSV from frozen JSON.")
