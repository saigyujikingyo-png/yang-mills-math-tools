"""Rebuild the pinned isotropic Wilson sampler and reproduce a frozen cohort."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time
from zipfile import ZipFile

import numpy as np


HERE = Path(__file__).resolve().parent
PIN = "d7114178fc87acdc5d7ab77f30d14273a86f0bdba91b2c52f6054c00ddc11b92"
WIDTH3_PIN = "1c4e2354d5285ef8d7797bbfe7d67df60a093bc18fc988385420895f142c2dee"
ENGINE_PIN = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"


def build(work):
    source = HERE / "wilson-inputs.zip"
    assert sha256(source.read_bytes()).hexdigest() == ENGINE_PIN
    with ZipFile(source) as bundle:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            target = work / name
            target.parent.mkdir(exist_ok=True, parents=True)
            target.write_bytes(bundle.read(name))
    exe = work / "strip"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(work), str(HERE / "observe.cpp"), "-o", str(exe)], check=True)
    subprocess.run([str(exe), "--geometry"], check=True)
    return exe


def run(exe, chain, frames, warm, stride, burn, draws, outer, branch, width3=False):
    args = map(str, [chain, frames, warm, stride, burn, draws, outer, branch])
    data = subprocess.check_output([str(exe), *args, *(["--width-three"] if width3 else [])])
    rows = np.frombuffer(data, dtype="<f8").reshape(frames, 54)
    assert np.isfinite(rows).all()
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, help="fresh scratch directory")
    ap.add_argument("--mode", choices=["produce", "sample", "full"], default="sample")
    ap.add_argument("--jobs", choices=range(1, 25), type=int, default=10)
    ap.add_argument("--width-three",action="store_true", help="the separate targeted half-width-3 cohort")
    args = ap.parse_args()
    stamp = time.monotonic()
    prefix = "width3-" if args.width_three else ""
    design = (HERE / (prefix+"design.json")).read_bytes()
    assert sha256(design).hexdigest() == (WIDTH3_PIN if args.width_three else PIN)
    cfg = json.loads(design)["sampling"]
    work = args.directory.resolve()
    work.mkdir(exist_ok=False, parents=True)
    exe = build(work)
    fixture = run(exe, 0, 1, 320, 5, 0, 2, 681924130527841, 917)
    np.testing.assert_array_equal(fixture[0, :2], [3497659017, 847717426])
    print("Independent gauge, slab, translation and archived father fixture passed",
          round(time.monotonic()-stamp, 1), flush=True)
    chains = (0, cfg["chains"]-1) if args.mode == "sample" else range(cfg["chains"])
    if args.mode != "produce":
        with np.load(HERE / (prefix+"frames.npz"), allow_pickle=False) as archive:
            original = archive["frames"]
    def job(ch):
        rows = run(exe, ch, cfg["frames"], cfg["warmup"], cfg["stride"], cfg["fork_burn"],
                   cfg["fork_readings"], cfg["outer_seed"], cfg["fork_seed"], args.width_three)
        if args.mode != "produce":
            np.testing.assert_array_equal(rows, original[ch])
        np.save(work / f"chain-{ch:02d}.npy", rows, allow_pickle=False)
        return ch, rows
    saved = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(job, ch) for ch in chains]
        for done in as_completed(tasks):
            ch, rows = done.result()
            saved[ch] = rows
            if len(saved) % 4 == 0 or len(saved) == len(tasks):
                print(f"{len(saved)}/{len(tasks)} independent chains; {time.monotonic()-stamp:.1f}s", flush=True)
    cohort = np.stack([saved[ch] for ch in chains])
    if args.mode == "produce":
        np.savez_compressed(work / (prefix+"frames.npz"), frames=cohort)
    print("binary64 array SHA256", sha256(cohort.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
