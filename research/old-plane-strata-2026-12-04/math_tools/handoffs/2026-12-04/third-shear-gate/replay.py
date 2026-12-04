"""Replay the old-wall costs on the original confirmation fields in a fresh directory."""
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
ENGINE = DAY.parent / "2026-12-03/z2-color-paths"
ROOT = HERE.parents[3]
PREVIOUS = DAY / "physical37-measure"
PINS = {
    ENGINE / "observe.cpp": "330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d",
    ROOT / "scalar/mixed_paired_free_arc_boundary.cpp": "b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    ROOT / "slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
    DAY / "joint-rectangle/observer.cpp": "9a919b7162ffbed64ea0a51c6341585090f1a2324432eaaed955353a0d7e32c3",
    PREVIOUS / "branch.cpp": "ccaac1678c75cbb4f94a95addc35e2a755af4db560b057ab084cd9861896f970",
    PREVIOUS / "magnetic.cpp": "3a183fec56d0b79ffd22eb14a5d9755ba4625e501ce0a489a675b8f75ccd5d4d",
}


def build(work, side):
    work.mkdir()
    head, sep, _ = (ENGINE / "observe.cpp").read_text().partition("int main(int argc,char** argv)")
    if not sep:
        raise ValueError("missing upstream engine entry")
    (work / "z2-frozen-engine.hpp").write_text("#pragma once\n" + head)
    branch = (PREVIOUS / "branch.cpp").read_text()
    (work / "branch.cpp").write_text(branch.replace("constexpr int l=4,", f"constexpr int l={side},"))
    mag, sep, _ = (PREVIOUS / "magnetic.cpp").read_text().partition("Output measure(")
    if not sep:
        raise ValueError("missing upstream three-word reader")
    (work / "magnetic-lib.hpp").write_text(mag + "}\n")
    exe = work / "cost"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(work), "-I", str(PREVIOUS), "-I", str(ENGINE),
                    str(HERE / "cost.cpp"), "-o", str(exe)], check=True)
    return exe


def replay(work, jobs, save, subset):
    for path, pin in PINS.items():
        if sha256(path.read_bytes()).hexdigest() != pin:
            raise ValueError(f"changed Wilson input {path}")
    work.mkdir(parents=True, exist_ok=False)
    exes = {s: build(work / str(s), s) for s in (4, 6)}
    selected = (0, 23) if subset else range(24)
    keys = [(s, i) for i in selected for s in (6, 4)]

    def run(key):
        side, chain = key
        raw = subprocess.check_output([str(exes[side]), str(chain), "24"])
        rows = np.frombuffer(raw, dtype="<f8").reshape(24, 27)
        if not np.isfinite(rows).all() or not np.all(rows[:, 24] == 128):
            raise ValueError((key, "invalid frame"))
        (work / f"{side}-{chain:02}.bin").write_bytes(raw)
        return rows

    with ThreadPoolExecutor(jobs) as pool:
        batches = dict(zip(keys, pool.map(run, keys)))
    frames = np.array([[batches[s, i] for i in selected] for s in (4, 6)])
    if save is not None:
        if subset:
            raise ValueError("the archive requires all 48 chains")
        with save.open("xb") as out:
            np.savez_compressed(out, frames=frames)
    else:
        with np.load(HERE / "costs.npz", allow_pickle=False) as archive:
            np.testing.assert_array_equal(frames, archive["frames"][:, list(selected)])
    print(frames.shape, sha256(frames.tobytes()).hexdigest())


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("fresh", type=Path)
    args.add_argument("--jobs", type=int, default=4)
    args.add_argument("--save", type=Path)
    args.add_argument("--subset", action="store_true")
    a = args.parse_args()
    replay(a.fresh.resolve(), a.jobs, a.save, a.subset)
