"""Localize the fifth thermal contrast in the original shear transition measure."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .ir_fifth_chains import DATA, collect, generate, interval
from .ir_fifth_transfer import MAGNETIC_LIMIT, bounds
from .ir_two_link_window import moment_twins


DESIGN = DATA / "fifth-window-design.json"
ARCHIVE = DATA / "fifth-window.npz"


def groups(design):
    return {"window": ("window", dict(design, time_period=design["geometry"][-1]))}


def fifth_kernel(x):
    if not 0 <= x <= 1:
        raise ValueError("transition ratio must belong to [0,1]")
    return (x**4 + x**6) / (1 + x**10)


def report(path):
    design = json.loads(DESIGN.read_text())
    cutoff, cap = F(design["ratio_cutoff"]), F(design["tail_cap"])
    q = fifth_kernel(cutoff)
    candidates = []
    for spectrum in moment_twins()["thermal_measures"]:
        atoms = list(map(F, spectrum["atoms"]))
        weights = list(map(F, spectrum["weights"]))
        w5, w6 = map(F, spectrum["W_over_W1"][4:6])
        mass = sum(w for x, w in zip(atoms, weights, strict=True) if x >= cutoff)
        assert sum(w*fifth_kernel(x) for x,w in zip(atoms,weights,strict=True)) == w5
        assert sum(w*x**4*(1-x)**2/(1+x**10) for x,w in zip(atoms,weights,strict=True)) == w5-w6
        candidates.append({"L_over_W1": spectrum["L_over_W1"], "window_mass": str(mass),
                           "passes_window_cap": mass <= cap, "fifth": str(w5), "midpoint": str(w6)})
    assert [row["passes_window_cap"] for row in candidates] == [True, False]
    minus, plus = candidates
    share = (F(plus["midpoint"])-F(minus["midpoint"]))/(F(plus["fifth"])-F(minus["fifth"]))
    analytic = F(bounds(MAGNETIC_LIMIT)["W5_over_W1_upper"]) / q
    assert analytic < cap
    with np.load(path, allow_pickle=False) as archive:
        frames = archive["window"]
        if frames.shape != (design["chains"], design["frames_per_chain"], 12) or not np.isfinite(frames).all():
            raise ValueError("incomplete window observations")
        means = frames.mean(axis=1)
    contrast = means[:,10] - float(q*cap)*means[:,0]
    result = interval(contrast)
    return {"cutoff":str(cutoff),"slow_window_cap":str(cap),"kernel_at_cutoff":str(q),
            "candidates":candidates,"midpoint_share_of_fifth_difference":str(share),
            "anisotropic_rigorous_window_mass_upper":str(analytic),
            "data_sha256":sha256(path.read_bytes()).hexdigest(),"holdout_chains":len(contrast),
            "primary_working":result,"upper_below_zero":bool(result["interval"][1]<0),
            "cold_hot_descriptive":[float(contrast[::2].mean()),float(contrast[1::2].mean())]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path)
    tasks = parser.add_mutually_exclusive_group()
    tasks.add_argument("--pack-from", type=Path)
    tasks.add_argument("--replay-to", type=Path)
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    directory=args.pack_from or args.replay_to
    path=args.archive or (directory / ARCHIVE.name if directory else ARCHIVE)
    if directory:
        run=groups(json.loads(DESIGN.read_text()))
        if args.replay_to:
            generate(directory,args.workers,run)
        collect(directory,path,run)
    print(json.dumps(report(path),indent=2))
