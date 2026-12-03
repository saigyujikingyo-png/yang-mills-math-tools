"""Run independent prescribed Wilson chains and collect intact frames. Requires numpy."""
import argparse
import concurrent.futures
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("split", choices=["train", "held", "confirm", "wall"])
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    exe = a.exe.resolve()
    is_confirm = a.split == "confirm"
    is_wall = a.split == "wall"
    source_bytes = (HERE / "observe.cpp").read_bytes()
    if is_confirm or is_wall:
        source_bytes += (HERE / (a.split+".cpp")).read_bytes()
    source_digest = hashlib.sha256(source_bytes).hexdigest()
    build_digest = hashlib.sha256((HERE/("wall_build.py" if is_wall else "build.py")).read_bytes()).hexdigest()
    design = HERE / (a.split+"-design.json" if is_confirm or is_wall else "design.json")
    design_digest = hashlib.sha256(design.read_bytes()).hexdigest()
    ids = {"train":range(4),"held":range(4,20),"confirm":range(32),"wall":range(48)}[a.split]
    nframe, ncol = {"train":(32,197),"held":(32,197),"confirm":(96,61),"wall":(96,46)}[a.split]
    jobs = [(side, i) for i in ids for side in (6, 4)]

    def one(job):
        side, i = job
        dest = a.cache / f"{source_digest[:12]}-{build_digest[:12]}-{side}-{i}.csv"
        if not dest.exists():
            with tempfile.NamedTemporaryFile(dir=a.cache, delete=False) as f:
                tmp = Path(f.name)
                try:
                    subprocess.run([str(exe), str(side), str(i)], stdout=f, check=True)
                except BaseException:
                    tmp.unlink(missing_ok=True)
                    raise
            os.replace(tmp, dest)
        data = np.loadtxt(dest, delimiter=",")
        if data.shape != (nframe, ncol+2) or not np.isfinite(data).all():
            raise ValueError(f"bad chain {job} shape {data.shape}")
        if not np.all(data[:, 0] == i) or not np.array_equal(data[:, 1], np.arange(nframe)):
            raise ValueError(f"bad chain index {job}")
        print(f"completed side {side} chain {i}", flush=True)
        return (side, i), data[:, 2:]

    with concurrent.futures.ThreadPoolExecutor(a.workers) as pool:
        all_chains = dict(pool.map(one, jobs))
    frames = np.stack([[all_chains[side, i] for i in ids] for side in (4, 6)])
    dest = a.output or HERE / (a.split + ".npz")
    np.savez_compressed(dest, frames=frames, ids=ids, source=source_digest, design=design_digest,
                        build=build_digest)
    print(f"{frames.shape} {hashlib.sha256(dest.read_bytes()).hexdigest()}", flush=True)


if __name__ == "__main__":
    main()
