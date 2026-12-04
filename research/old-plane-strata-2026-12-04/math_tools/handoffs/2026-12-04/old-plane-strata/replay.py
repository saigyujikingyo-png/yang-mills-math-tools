"""Replay the two fixed cohorts or check individual chains from each start."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
UP = HERE.parent / "third-shear-gate/replay.py"


def build(work, side):
    spec = importlib.util.spec_from_file_location("fixed_branch", UP)
    previous = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(previous)
    for p, pin in previous.PINS.items():
        if sha256(p.read_bytes()).hexdigest() != pin:
            raise ValueError(f"changed Wilson source {p}")
    previous.build(work, side)
    target = work / "strata"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(work), "-I", str(previous.PREVIOUS), "-I", str(previous.ENGINE),
                    str(HERE / "sample.cpp"), "-o", str(target)], check=True)
    fixture = np.fromstring(subprocess.check_output([str(target), "--fixture"]).decode(), sep=" ")
    with np.load(HERE.parent / "innovation36-measure/frames.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(fixture[:2], data["frames"][int(side==6), 0, 0, 23:25])
    assert fixture[2] < 3e-13 and abs(fixture[3]) <= 1
    return target


def replay(work, jobs, save, subset):
    work.mkdir(parents=True, exist_ok=False)
    exe = {s:build(work / str(s), s) for s in (4,6)}
    ids = (0,23) if subset else range(24)
    keys = [(s,i) for i in ids for s in (6,4)]
    def one(key):
        s,i = key
        data = subprocess.check_output([str(exe[s]),str(i),"24"])
        row = np.frombuffer(data, dtype="<f8").reshape(24,16,30)
        if not np.isfinite(row).all():
            raise ValueError(f"nonfinite cut in {key}")
        (work / f"{s}-{i:02}.bin").write_bytes(data)
        return row
    with ThreadPoolExecutor(jobs) as pool:
        runs = dict(zip(keys, pool.map(one, keys)))
    frames = np.array([[runs[s,i] for i in ids] for s in (4,6)])
    if save:
        if subset:
            raise ValueError("only a complete cohort may be archived")
        with save.open("xb") as f:
            np.savez_compressed(f, cuts=frames)
    else:
        with np.load(HERE/"raw.npz", allow_pickle=False) as saved:
            np.testing.assert_array_equal(frames,saved["cuts"][:,list(ids)])
    print(frames.shape, sha256(frames.tobytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_dir",type=Path)
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--save",type=Path)
    p.add_argument("--subset",action="store_true")
    a=p.parse_args()
    replay(a.new_dir.resolve(),a.jobs,a.save,a.subset)
