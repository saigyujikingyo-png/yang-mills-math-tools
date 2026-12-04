"""Rebuild the pinned periodic Wilson code, verify the fixture, and replay the new cohort."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
PIN = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
DESIGN_PINS = {"": "379b2a3e9ba2fd6f96d9410344613ab7f117984b0a49d43d2d3ee9bb6c3e82fd",
               "confirm-": "315e2e776aba58d9ade2655af9d62a1b47114e32efb263f727af30ac69dd16a0"}


def build(work):
    engine = HERE / "wilson-inputs.zip"
    assert sha256(engine.read_bytes()).hexdigest() == PIN
    with ZipFile(engine) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            destination = work / name
            destination.parent.mkdir(exist_ok=True, parents=True)
            destination.write_bytes(z.read(name))
    exe = work / "measure"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(work), str(HERE / "observe.cpp"), "-o", str(exe)], check=True)
    subprocess.run([str(exe), "--geometry"], check=True)
    return exe


def run_chain(exe, chain, frames, warmup, stride, draws, outer, inner):
    args = [chain, frames, warmup, stride, draws, outer, inner]
    raw = subprocess.check_output([str(exe), *map(str, args)])
    row = np.frombuffer(raw, dtype="<f8").reshape(frames, 100)
    assert np.isfinite(row).all()
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="a fresh scratch directory")
    p.add_argument("--mode", choices=("sample", "full", "produce"), default="sample")
    p.add_argument("--jobs", type=int, choices=range(1, 25), default=8)
    p.add_argument("--confirm", action="store_true", help="use the independent targeted cube cohort")
    a = p.parse_args()
    prefix = "confirm-" if a.confirm else ""
    contract = (HERE / (prefix + "design.json")).read_bytes()
    assert sha256(contract).hexdigest() == DESIGN_PINS[prefix]
    cfg = json.loads(contract)["sampling"]
    work = a.directory.resolve()
    work.mkdir(parents=True, exist_ok=False)
    exe = build(work)
    fixture = run_chain(exe, 0, 1, 320, 5, 1, 681924130527841, 917)[0]
    np.testing.assert_array_equal(fixture[62:64], [3497659017, 847717426])
    np.testing.assert_allclose(fixture[96:99], [.07858314777656128, .0037130524447151203,
                                                -.008424313312230522], atol=4e-13, rtol=0)
    print("Geometry, fixed wall and historical signed father-field fixture passed", flush=True)
    count = cfg["chains"]
    chains = (0, count-1) if a.mode == "sample" else range(count)
    if a.mode != "produce":
        with np.load(HERE / (prefix + "frames.npz"), allow_pickle=False) as z:
            reference = z["frames"]
    def job(chain):
        data = run_chain(exe, chain, cfg["frames"], cfg["warmup"], cfg["stride"],
                         cfg["inner_readings"], cfg["outer_seed"], cfg["inner_seed"])
        if a.mode != "produce" and data.tobytes() != reference[chain].tobytes():
            raise ValueError(f"field replay mismatch on chain {chain}")
        np.save(work / f"chain-{chain:02d}.npy", data, allow_pickle=False)
        return chain, data
    saved = {}
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        running = [pool.submit(job, chain) for chain in chains]
        for i, task in enumerate(as_completed(running), start=1):
            chain, data = task.result()
            saved[chain] = data
            if i % 4 == 0 or i == len(running):
                print(f"{i}/{len(running)} complete outer chains", flush=True)
    arr = np.stack([saved[c] for c in chains])
    if a.mode == "produce":
        np.savez_compressed(work / (prefix + "frames.npz"), frames=arr)
    print("binary64 frame hash", sha256(arr.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
