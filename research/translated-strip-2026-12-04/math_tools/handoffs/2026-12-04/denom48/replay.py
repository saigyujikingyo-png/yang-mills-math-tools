"""Rebuild the pinned Wilson simulator and replay all preregistered independent chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
CONTRACT = (HERE / "design.json").read_bytes()
assert sha256(CONTRACT).hexdigest() == "dfad661d90a0c473120a53043c87d86c65a829a60faae08cbb1d9c05e669b549"
CFG = json.loads(CONTRACT)


def build(work):
    archive = HERE / "wilson-inputs.zip"
    assert sha256(archive.read_bytes()).hexdigest() == "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
    with ZipFile(archive) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            target = work / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(z.read(name))
    exe = work / "measure"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-march=x86-64-v3",
                    "-I", str(work), str(HERE / "observe.cpp"), "-o", str(exe)], check=True)
    subprocess.run([str(exe), "--fixture"], check=True)
    return exe


def run(exe, ch):
    c = CFG
    cmd = [ch, c["frames"], c["warmup_full_sweeps"], c["stride"], c["epochs"], c["middle_draws"],
           c["outer_seed"], c["inner_seed"]]
    raw = np.frombuffer(subprocess.check_output([str(exe), *map(str, cmd)]), dtype="<f8")
    rows = raw.reshape(c["frames"], 2+48*45)
    return rows[:, :2].astype("<u4"), rows[:, 2:].reshape(-1, 48, 3, 5, 3)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=12, choices=range(1, 33))
    p.add_argument("--produce", action="store_true", help="create a new frames.npz without overwriting")
    p.add_argument("--fixture", action="store_true", help="only compile and run deterministic fixtures")
    p.add_argument("--chain", type=int, choices=range(32), help="verify only one stored chain")
    args = p.parse_args()
    if args.produce and args.chain is not None:
        p.error("producing requires every chain")
    if args.produce and (HERE / "frames.npz").exists():
        p.error("frames.npz already exists")
    with tempfile.TemporaryDirectory(prefix="denom48-") as temp:
        exe = build(Path(temp))
        print("Original four-edge, layout, gauge and nested-slab fixtures passed.", flush=True)
        if args.fixture:
            return
        chains = [args.chain] if args.chain is not None else range(CFG["chains"])
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            tasks = {pool.submit(run, exe, ch): ch for ch in chains}
            result = {}
            for i, task in enumerate(as_completed(tasks), 1):
                ch = tasks[task]
                result[ch] = task.result()
                print(f"Completed {i}/{len(chains)} full chains", flush=True)
        if args.produce:
            ids, arms = (np.stack([result[ch][j] for ch in chains]) for j in range(2))
            with (HERE / "frames.npz").open("xb") as out:
                np.savez_compressed(out, ids=ids, arms=arms)
        else:
            with np.load(HERE / "frames.npz", allow_pickle=False) as ref:
                for ch in chains:
                    for j, key in enumerate(("ids", "arms")):
                        np.testing.assert_array_equal(result[ch][j], ref[key][ch])
            print("Replayed source vectors and parent-field IDs agree bitwise.")


if __name__ == "__main__":
    main()
