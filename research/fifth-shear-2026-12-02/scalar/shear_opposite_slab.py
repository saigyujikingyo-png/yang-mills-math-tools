"""Replay the opposite-corner spatial split and pair it with the published temporal split."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .ir_fifth_chains import ARCHIVE, DATA as DESIGNS
from .shear_cross_fifth_circle import matrix
from .shear_displaced_scores import DATA, ZERO, column, load
from .wilson_shear_force_range import face_edges


LAGS = (0, 1, 4, 5, 6)
Z = (2, 2, 2)
SOURCE = Path(__file__).with_suffix(".cpp")
SAVED = SOURCE.with_suffix(".json")


def check_geometry():
    periods = (12,4,4,4)
    sites = tuple(product(*(range(n) for n in periods)))
    faces = {site:[face_edges(site, i, j, 1, periods) for i, j in combinations(range(4), 2)]
             for site in sites}
    support = {}
    for t, x, y, z in sites:
        base = (t,x,y,z)
        next_time = ((t+1)%12,x,y,z)
        support[base] = set.union(*(faces[base]+faces[next_time][3:]))
        assert len(support[base]) == 22
    for axis,cut in product((1,2,3),(0,1)):
        def owner(edge):
            site,direction = edge
            position = (site[axis]-cut)%4
            if position%2 == 0 and direction != axis:
                return -1
            return position//2
        for local in faces.values():
            for face in local:
                assert len({owner(edge) for edge in face}-{-1}) <= 1
        for site in sites:
            if (site[axis]-cut)%2 == 0:
                continue
            half = (site[axis]-cut)%4//2
            assert {owner(edge) for edge in support[site]}-{-1} == {half}
            t,x,y,z = site
            for lag in LAGS:
                opposite = ((t+lag)%12,(x+2)%4,(y+2)%4,(z+2)%4)
                assert {owner(edge) for edge in support[opposite]}-{-1} == {1-half}


def replay(output, workers, frames, inner):
    design = json.loads((DESIGNS/"fifth-confirmation-design.json").read_text())
    if not 1 <= frames <= design["frames_per_chain"] or inner <= 0 or workers <= 0:
        raise ValueError("invalid replay dimensions")
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        calibration = archive["confirm"][:, :frames, :6]
    with TemporaryDirectory() as temporary:
        exe = Path(temporary)/"spatial_slab"
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", SOURCE, "-o", exe], check=True)
        def measure(chain):
            parameters = (chain, frames, design["warmup_sweeps"], design["outer_stride"],
                          design["seed_base"], inner)
            raw = subprocess.run([exe, *map(str, parameters)], check=True, stdout=subprocess.PIPE)
            rows = np.frombuffer(raw.stdout, dtype=np.float64).reshape(frames, 16)
            err = abs(rows[:, :6]-calibration[chain]).max()
            if err > 1.e-11:
                raise ArithmeticError(f"chain {chain}: frozen observation differs by {err}")
            return {"chain":chain, "max_frame_error":float(err),
                    "raw":rows[:, 6:11].mean(axis=0).tolist(),
                    "spatial":rows[:, 11:].mean(axis=0).tolist()}
        with ThreadPoolExecutor(workers) as pool:
            records = list(pool.map(measure, range(design["chains"])))
    result = {"design":"fifth-confirmation-design.json", "frames":frames, "inner":inner,
              "lags":LAGS, "z":Z, "records":records}
    output.write_text(json.dumps(result, indent=2)+"\n")


def study(path):
    record = json.loads(path.read_text())
    t, frames = load(DATA/"cross5-test.json")
    c6, extra_frames = load(DATA/"cross6-test.json")
    if (frames != extra_frames or frames != record["frames"] or tuple(record["lags"]) != LAGS
            or tuple(record["z"]) != Z):
        raise ValueError("source schedules differ")
    old_g, gram, _, _ = matrix(DATA, "test")
    records = record["records"]
    assert [r["chain"] for r in records] == list(range(len(old_g)))
    raw = np.array([r["raw"] for r in records])
    spatial = np.array([r["spatial"] for r in records])
    equal_difference = float(abs(raw[:, 0]-column(t[0], Z)).max())
    assert equal_difference < 1.e-12
    same = np.column_stack((column(t[5], ZERO), column(c6[6], ZERO)))
    new_g = 2*(same-spatial[:, [1, 0]])
    # Use both published rulers, and keep their measured cost unchanged.
    frozen = json.loads((DATA/"crossed-circle-results.json").read_text())
    pair = np.array(frozen["training_rulers_over_1e7"])/1.e7
    mirror = np.array([frozen["single_ruler_over_1e7"]/1.e7, 0.])
    crit = student.ppf(1-.05/16, len(new_g)-1)
    def stats(arr):
        mean = float(np.mean(arr))
        se = float(np.std(arr, ddof=1)/np.sqrt(len(arr)))
        return {"mean":mean,"se":se,"working":[mean-crit*se, mean+crit*se]}
    def score(ruler):
        return new_g@ruler-.5*np.einsum("i,cij,j->c",ruler,gram,ruler)
    entries = {name:stats(arr) for name, arr in zip(
        ("g1","g2","G11","G12","G22"),
        (new_g[:,0],new_g[:,1],gram[:,0,0],gram[:,0,1],gram[:,1,1]), strict=True)}
    a, d = (entries[k]["working"][0] for k in ("G11", "G22"))
    corners = [(d*x*x-2*c*x*y+a*y*y)/(2*(a*d-c*c))
               for x in entries["g1"]["working"] for y in entries["g2"]["working"]
               for c in entries["G12"]["working"]]
    assert a > 0 and all(a*d-c*c > 0 for c in entries["G12"]["working"])
    lo, hi = entries["g2"]["working"]
    smallest_abs = max(0., lo, -hi)
    optimum_lower = smallest_abs**2/(2*entries["G22"]["working"][1])
    changes = [{"mean":float(v.mean()), "se":float(v.std(ddof=1)/np.sqrt(len(v)))}
               for v in (new_g-old_g).T]
    return {"frames":frames, "chains":len(records), "spatial_inner":record["inner"],
            "max_frame_error":max(r["max_frame_error"] for r in records),
            "same_raw_C0z_error":equal_difference, "entries":entries,
            "old_to_new_se":(old_g.std(axis=0,ddof=1)/new_g.std(axis=0,ddof=1)).tolist(),
            "descriptive_paired_changes":changes,
            "mirror":stats(score(mirror)), "pair":stats(score(pair)),
            "best_working":[optimum_lower,max(corners)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--frames", type=int, default=96)
    parser.add_argument("--inner", type=int, default=128)
    parser.add_argument("--input", type=Path, default=SAVED)
    args = parser.parse_args()
    check_geometry()
    if args.replay:
        replay(args.replay, args.workers, args.frames, args.inner)
    else:
        print(json.dumps(study(args.input), indent=2))
