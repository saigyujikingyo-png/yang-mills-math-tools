"""Replay the frozen heat-bath sample. Disk outputs require an explicit fresh directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
DESIGN_SHA = "f724ad550d04d09c8b3f86ac09c8d44d3474c99e353785607b24cd68b7222491"
ENGINE_SHA = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"


def run(mode, directory, jobs, site=False):
    raw = (HERE / "design.json").read_bytes()
    assert sha256(raw).hexdigest() == DESIGN_SHA
    design = json.loads(raw)
    if site:
        supplementary = (HERE/"site-design.json").read_bytes()
        assert sha256(supplementary).hexdigest() == "c449303d73858b307b35dfc5c85ae1ef2a29e7249ffebcc41dab35339f408856"
    source = "site.cpp" if site else "observe.cpp"
    filename = "site-frames.npz" if site else "frames.npz"
    width = 29 if site else 53
    engine = HERE.parent / "strip45/wilson-inputs.zip"
    assert sha256(engine.read_bytes()).hexdigest() == ENGINE_SHA
    with ZipFile(engine) as z:
        for name in ("field.hpp", "slabs/heatbath.cpp", "scalar/mixed_paired_free_arc_boundary.cpp"):
            p = directory / name
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(z.read(name))
    exe = directory / "observe"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(directory), str(HERE/source), "-o", str(exe)], check=True)
    subprocess.run([str(exe), "--fixture"], check=True)
    print("Gauge, axis, pin and translation checks passed", flush=True)
    if mode == "fixture":
        return
    ids = [0, 15] if mode == "sample" else list(range(16))
    def chain(side, index):
        cfg = design["cohorts"][str(side)]
        data = subprocess.check_output([str(exe), str(side), str(index), str(cfg["warm"]),
                                        str(cfg["stride"]), str(cfg["frames"])])
        rows = np.frombuffer(data, dtype="<f8").reshape(cfg["frames"], width)
        assert np.isfinite(rows).all()
        return side, index, rows
    samples = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pending = [pool.submit(chain, side, i) for i in ids for side in (6, 4)]
        for work in as_completed(pending):
            side, index, rows = work.result()
            samples[side, index] = rows
            if len(samples) % 4 == 0:
                print("replayed", len(samples), "/", len(pending), "chains", flush=True)
    blocks = {f"L{side}":np.stack([samples[side,i] for i in ids]) for side in (4,6)}
    if mode == "generate":
        np.savez_compressed(directory/filename, **blocks)
    else:
        with np.load(HERE/filename, allow_pickle=False) as saved:
            for name, arr in blocks.items():
                np.testing.assert_array_equal(arr, saved[name][ids])
        print("Original parent fingerprints and all signed rows agree", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("generate", "sample", "all", "fixture"))
    parser.add_argument("--jobs", type=int, choices=range(1,17), default=4)
    parser.add_argument("--site", action="store_true", help="independent same-site validation")
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    if opt.out:
        opt.out.mkdir(parents=True, exist_ok=False)
        run(opt.mode, opt.out.resolve(), opt.jobs, opt.site)
    elif opt.mode == "generate":
        parser.error("generate needs a fresh --out directory")
    else:
        with TemporaryDirectory() as tmp:
            run(opt.mode, Path(tmp), opt.jobs, opt.site)
