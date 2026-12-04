"""Repeat the pinned Wilson streams with one additional spatial displacement."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def generate(source, output, jobs):
    day = source.resolve() / "math_tools/handoffs/2026-12-04"
    original = day / "cone-shear"
    design = json.loads((original / "design.json").read_text())
    spec = importlib.util.spec_from_file_location("wilson_builder", day / "prefix34-measure/produce.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    code = (original / "observe.cpp").read_text()
    replacements = [
        ('"../prefix34-measure/observe.cpp"', json.dumps(str(day / "prefix34-measure/observe.cpp")), 1),
        ("std::array<double,20>", "std::array<double,30>", 2),
        ("shift:{0,1}", "shift:{0,1,2}", 1),
        ("col=(n-2)*2+shift", "col=(n-2)*3+shift", 1),
        ("out[col+10]", "out[col+15]", 1),
    ]
    for old, new, count in replacements:
        if code.count(old) != count:
            raise ValueError(f"observer differs at {old}")
        code = code.replace(old, new)
    before = original / "frames.npz"
    if sha256(before.read_bytes()).hexdigest() != "0cecdee6cfaca7a6164969b924beab3ff48414a763501365d3b3c1f26f7a4faf":
        raise ValueError("incorrect parent fields")
    with np.load(before, allow_pickle=False) as archive:
        previous = {key: archive[key] for key in archive.files}
    boxes = sorted(design["boxes"], reverse=True)
    tasks = [(l, n, d, c) for l, n, d, _ in boxes for c in range(design["chains"])]
    with tempfile.TemporaryDirectory(prefix="wilson-spatial-stencil-") as scratch:
        build = Path(scratch)
        observer = build / "spatial_stencil.cpp"
        observer.write_text(code)
        exe = builder.build(build, observer)

        def sample(task):
            l, n, d, c = task
            args = [l, n, d, c, design["frames"], design["warm"], design["stride"], design["seed"]]
            data = subprocess.check_output([str(exe), *map(str, args)])
            frame = np.frombuffer(data, dtype="<f8").reshape(design["frames"], 2, 5, 3)
            if not np.isfinite(frame).all() or frame[..., :2].tobytes() != previous[str(l)][c].tobytes():
                raise ValueError(f"same-stream check failed on {task}")
            return frame[..., 2].copy()

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            result = dict(zip(tasks, pool.map(sample, tasks)))
    arrays = {str(l): np.stack([result[l, n, d, c] for c in range(design["chains"])])
              for l, n, d, _ in design["boxes"]}
    with output.open("xb") as handle:
        np.savez_compressed(handle, **arrays)
    print("reproduced 20480 same-frame values and measured 10240 at the new displacement", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="extracted upstream release")
    p.add_argument("output", type=Path, help="new destination NPZ")
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    if args.jobs < 1:
        p.error("jobs must be positive")
    generate(args.source, args.output, args.jobs)
