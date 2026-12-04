"""Rebuild each original holdout field and the four old-preserving local kernels."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
DAY = HERE.parent
OLD = DAY / "third-shear-gate/replay.py"
HIST = DAY / "physical39-measure/frames.npz"
COST = DAY / "third-shear-gate/costs.npz"
TRAIN = DAY / "paired-prefix/source.npz"
PINS = {
    OLD: "6755bd2075eb4f9fa06df54496143b0b3ddeb0136152467043e51a31873e8f92",
    HIST: "137b2bf888473fbf24d605bd0b5e671d320b6d29c0ae2063f4d285360237dd37",
    COST: "5e7cac8ac696b5304ef1464d6be610788c46dce6c79649e04cee3b90186989ad",
    TRAIN: "3d2c80f3ac0e01dd3d50a6e854ce020b9b3ff28e31d48c11982b7f2a70dc4a2c",
    DAY / "paired-prefix/field.hpp": "d78b287b282382c3c8a8519c5291fb8df9138205faecaa98935d95f7de102cb9",
    HERE / "design.json": "7a8be00ffd0eb626439a9d880bcc049cec164aa3e0cdefae9ab1e177eb4a4038",
}


def pin(paths):
    for path, digest in paths.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"input digest changed at {path}")


def build(directory, side, upstream):
    directory.mkdir()
    original = upstream.PREVIOUS
    head, marker, _ = (upstream.ENGINE / "observe.cpp").read_text().partition("int main(int argc,char** argv)")
    if not marker:
        raise ValueError("upstream engine main boundary changed")
    (directory / "z2-frozen-engine.hpp").write_text("#pragma once\n" + head)
    branch = (original / "branch.cpp").read_text()
    if branch.count("constexpr int l=4,") != 1:
        raise ValueError("upstream side parameter changed")
    (directory / "branch.cpp").write_text(branch.replace("constexpr int l=4,", f"constexpr int l={side},"))
    head, marker, _ = (original / "magnetic.cpp").read_text().partition("Output measure(")
    if not marker:
        raise ValueError("upstream three-word reader changed")
    (directory / "magnetic-lib.hpp").write_text(head + "}\n")
    exe = directory / "observe"
    subprocess.run(["g++", "-O3", "-std=c++17", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(directory), "-I", str(original), "-I", str(upstream.ENGINE),
                    str(HERE / "observe.cpp"), "-o", str(exe)], check=True)
    return exe


def calibrate(frames, previous, costs, side):
    np.testing.assert_array_equal(frames[..., -2:], previous[..., 58:60])
    np.testing.assert_array_equal(frames[..., -2:], costs[..., 25:27])
    old_bm = previous[..., 46:55].reshape(*previous.shape[:-1], 3, 3)[..., [1, 0]]
    measured = frames[..., 34:40].reshape(*frames.shape[:-1], 3, 2)
    np.testing.assert_allclose(measured, old_bm / np.sqrt(side), atol=3e-12, rtol=0)
    cut = frames[..., 40:-2].reshape(*frames.shape[:-1], 4, 28)
    raw = cut[..., 4:6]
    arms = cut[..., 8:16].reshape(*cut.shape[:-1], 4, 2)
    far = (cut[..., 2] + cut[..., 3]) / 2
    assert np.all(np.abs(far) <= 1) and np.all((frames[..., 31] >= 0) & (frames[..., 31] <= 1))
    distinct = np.zeros((*arms.shape[:-2], 2, 2))
    for a in range(4):
        for b in range(4):
            if a != b:
                distinct += arms[..., a, :, None] * arms[..., b, None, :] / 12
    for k,(a,b) in enumerate([(0,0), (0,1), (1,1)]):
        np.testing.assert_allclose((raw[..., a] * raw[..., b]).mean(-1),
                                   costs[..., 21+k], atol=2e-13, rtol=0)
        np.testing.assert_allclose(distinct[..., a, b].mean(-1),
                                   costs[..., 3+k], atol=2e-13, rtol=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="new scratch directory")
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--save", type=Path, help="new archive path; otherwise compare archived fields")
    parser.add_argument("--fixture", action="store_true", help="rebuild one real frame in each box")
    args = parser.parse_args()
    if args.jobs < 1 or (args.save and args.fixture):
        parser.error("invalid worker count or incomplete archive")
    pin(PINS)
    spec = spec_from_file_location("round39cost", OLD)
    original = module_from_spec(spec)
    spec.loader.exec_module(original)
    pin(original.PINS)
    work = args.work.resolve()
    work.mkdir(exist_ok=False)
    exes = {s: build(work / str(s), s, original) for s in (4, 6)}
    with np.load(HIST, allow_pickle=False) as saved:
        previous = saved["frames"]
    with np.load(COST, allow_pickle=False) as saved:
        costs = saved["frames"]
    count = 1 if args.fixture else 24
    tasks = [(s, i) for i in range(count) for s in (6, 4)]

    def run(side, chain):
        data = subprocess.check_output([str(exes[side]), str(chain), str(count)])
        frames = np.frombuffer(data, dtype="<f8").reshape(count, 154)
        if not np.isfinite(frames).all():
            raise ValueError("nonfinite frame")
        index = (side - 4) // 2
        calibrate(frames, previous[index, chain, :count], costs[index, chain, :count], side)
        (work / f"{side}-{chain:02d}.bin").write_bytes(data)
        return frames

    with ThreadPoolExecutor(args.jobs) as pool:
        pending = {pool.submit(run, *key): key for key in tasks}
        by_key = {}
        for done in as_completed(pending):
            by_key[pending[done]] = done.result()
            if len(by_key) % 8 == 0:
                print(f"{len(by_key)}/{len(tasks)} chains reproduced and calibrated", flush=True)
    frames = np.array([[by_key[s,i] for i in range(count)] for s in (4,6)])
    if args.save:
        with args.save.open("xb") as f:
            np.savez_compressed(f, frames=frames)
    elif not args.fixture:
        with np.load(HERE / "frames.npz", allow_pickle=False) as saved:
            np.testing.assert_array_equal(frames, saved["frames"])
    print(frames.shape, sha256(frames.tobytes()).hexdigest())


if __name__ == "__main__":
    main()
