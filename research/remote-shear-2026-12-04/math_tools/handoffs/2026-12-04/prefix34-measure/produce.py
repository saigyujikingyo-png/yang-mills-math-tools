"""Generate the prescribed Wilson frames in a new directory; never overwrite a run."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time

import numpy as np

HERE = Path(__file__).resolve().parent
DAY = HERE.parents[1] / "2026-12-03"
ROOT = DAY.parents[2]
DESIGN = json.loads((HERE / "design.json").read_text())
PINS = {
    HERE / "design.json": "8c994acdfa6b1cce91a99c6313ba16bc2438d4e07019b31ba448a8facb5ef336",
    DAY / "arm-plaquette/arms.cpp": "401f0321682f733f7214ad7782620b04b80a036c171bdc2dc1491b8a27e4b18e",
    DAY / "z2-color-paths/observe.cpp": "330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d",
    DAY / "cut-balance/star.hpp": "7542747f6e53e939f3ab0d69f87d4c1f3ca5ecbcb8cb97401cee5f58a98b5018",
    DAY / "corner-team/seed32-evidence.cpp": "5112f2345a952617737ac46bbc4e712cb39696115effb2b035e58d690556ebe9",
    ROOT / "scalar/mixed_paired_free_arc_boundary.cpp": "b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    ROOT / "slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
    DAY / "slow-source/magnetic.npz": "8f6b079f2dfe04d494743143e235bbd07ae47d3697b6332197de1d9e31eeb763",
}
COLUMNS = ["W", "C", "D", "H1", "C_raw", "D_raw", "g_Ke_g", "mean_g",
           "mean_four", "mean_Ke", "W_thin_sample", "H1_thin_sample",
           "H2", "H4", "Htube", "H2_branch_diagonal", "H4_branch_diagonal",
           "Htube_branch_diagonal"]


def check_inputs():
    for path, expected in PINS.items():
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"changed input {path}")


def build(folder, observer=HERE / "observe.cpp"):
    check_inputs()
    def prefix(path):
        body, sep, _ = path.read_bytes().partition(b"int main(int argc,char** argv)")
        if not sep:
            raise ValueError(f"missing expected main: {path}")
        return body
    (folder / "z2-frozen-engine.hpp").write_bytes(prefix(DAY / "z2-color-paths/observe.cpp"))
    words = prefix(DAY / "corner-team/seed32-evidence.cpp")
    (folder / "magnetic-words.hpp").write_bytes(words.split(b'#include "z2-frozen-engine.hpp"', 1)[1])
    exe = folder / observer.stem
    cmd = ["g++", "-O3", "-std=c++17", "-ffp-contract=off", "-fno-tree-vectorize",
           "-I", str(folder), "-I", str(DAY / "z2-color-paths"), "-I", str(DAY / "cut-balance"),
           "-I", str(DAY / "arm-plaquette"), str(observer), "-o", str(exe)]
    subprocess.run(cmd, check=True)
    subprocess.run([str(exe), "--check"], check=True)
    return exe


def run(folder, jobs):
    exe = build(folder)
    sides, nc, nf = DESIGN["sides"], DESIGN["chains"], DESIGN["frames"]
    started = time.monotonic()
    keys = [(True, side, chain) for chain in range(2) for side in reversed(sides)]
    keys += [(False, side, chain) for chain in range(nc) for side in reversed(sides)]
    historical = np.load(DAY / "slow-source/magnetic.npz", allow_pickle=False)["obs"]

    def sample(key):
        old, side, chain = key
        frames = 2 if old else nf
        label = "anchor" if old else "fresh"
        path = folder / f"{label}-{side}-{chain}.bin"
        seed = DESIGN["historical_outer_seed_base" if old else "fresh_outer_seed_base"]
        args = [side, chain, frames, DESIGN["warmup_sweeps"], DESIGN["stride_sweeps"],
                seed, DESIGN["branch_seed_base"], int(old)]
        with path.open("xb") as out:
            subprocess.run([str(exe), *map(str, args)], stdout=out, check=True)
        array = np.fromfile(path, dtype="<f8").reshape(frames, 4 if old else len(COLUMNS))
        if not np.isfinite(array).all():
            raise ValueError(f"nonfinite observation in {path}")
        if old:
            delta = np.max(np.abs(array-historical[sides.index(side), chain, :2]))
            if delta > 1e-13:
                raise ValueError(f"{path.name} failed historical frame match: {delta}")
        print(label, side, chain, "elapsed_seconds", round(time.monotonic()-started, 1), flush=True)
        return array
    with ThreadPoolExecutor(jobs) as pool:
        rows = dict(zip(keys, pool.map(sample, keys)))
    fresh = np.array([[rows[False, s, c] for c in range(nc)] for s in sides])
    anchors = np.array([[rows[True, s, c] for c in range(2)] for s in sides])
    dest = folder / "frames.npz"
    np.savez_compressed(dest, fresh=fresh, anchors=anchors, columns=COLUMNS)
    print(dest.name, sha256(dest.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("need at least one worker")
    args.scratch.mkdir(exist_ok=False)
    run(args.scratch.resolve(), args.jobs)
