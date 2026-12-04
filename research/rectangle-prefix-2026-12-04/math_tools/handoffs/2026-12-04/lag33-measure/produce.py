"""Reproduce the independent pilot into a fresh directory, using bounded parallelism."""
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
    DAY/"z2-color-paths/observe.cpp": "330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d",
    DAY/"corner-team/seed32-evidence.cpp": "5112f2345a952617737ac46bbc4e712cb39696115effb2b035e58d690556ebe9",
    ROOT/"scalar/mixed_paired_free_arc_boundary.cpp": "b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    ROOT/"slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
}


def build(scratch):
    for path, digest in PINS.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"pinned source changed: {path}")
    paths = [(DAY/"z2-color-paths/observe.cpp", "z2-frozen-engine.hpp"),
             (DAY/"corner-team/seed32-evidence.cpp", "frozen-words.hpp")]
    for path, name in paths:
        prefix, match, _ = path.read_bytes().partition(b"int main(int argc,char** argv)")
        if not match:
            raise ValueError(f"main not found: {path}")
        (scratch/name).write_bytes(prefix)
    binary = scratch/"bridge"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(scratch), "-I", str(DAY/"z2-color-paths"), str(HERE/"bridge.cpp"),
                    "-o", str(binary)], check=True)
    return binary


def pilot(scratch, jobs):
    exe = build(scratch)
    keys = [(s, c) for c in range(DESIGN["chains"]) for s in reversed(DESIGN["sides"])]
    clock = time.monotonic()
    def run(key):
        side, chain = key
        csv = scratch/f"side{side}-chain{chain}.csv"
        with csv.open("xb") as handle:
            args = [side, chain, DESIGN["frames"], DESIGN["warmup_sweeps"], DESIGN["stride_sweeps"],
                    DESIGN["outer_seed_base"], DESIGN["inner_seed_base"]]
            subprocess.run([str(exe), *map(str, args)], stdout=handle, check=True)
        data = np.loadtxt(csv, delimiter=",", ndmin=2)
        assert data.shape == (DESIGN["frames"], 86) and np.isfinite(data).all()
        assert np.all(data[:, 0] == chain) and np.array_equal(data[:, 1], np.arange(len(data)))
        print(side, chain, "elapsed_seconds", round(time.monotonic()-clock, 1), flush=True)
        return data[:, 2:].reshape(-1, 4, 7, 3)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        columns = dict(zip(keys, pool.map(run, keys)))
    frames = np.array([[columns[(s, c)] for c in range(DESIGN["chains"])] for s in DESIGN["sides"]])
    np.savez_compressed(scratch/"pilot.npz", frames=frames)
    print("pilot.npz sha256", sha256((scratch/"pilot.npz").read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scratch", type=Path)
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args()
    if args.jobs < 1:
        p.error("need at least one worker")
    args.scratch.mkdir(exist_ok=False)
    pilot(args.scratch.resolve(), args.jobs)
