"""Regenerate the original-field third row and the new two-arm products."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RECT = ROOT / "joint-rectangle/observer.cpp"
RECT_HASH = "9a919b7162ffbed64ea0a51c6341585090f1a2324432eaaed955353a0d7e32c3"


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError("historical observer layout changed")
    return text.replace(old, new)


def build(directory):
    spec = importlib.util.spec_from_file_location("source_builder", ROOT / "rest-pair/replay.py")
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    dependencies = {
        RECT: RECT_HASH,
        ROOT/"rest-pair/replay.py": "8132744e27a130404dd124c623758f3bbdd5a35553ecd2b538a3c03d1fc6c8b0",
        ROOT/"rest-pair/mirror.cpp": "ca5835e74ab9545d1ccc0777b672dc3f594563d03936b00a271dc2502d0a1b94",
        ROOT/"paired-prefix/field.hpp": "d78b287b282382c3c8a8519c5291fb8df9138205faecaa98935d95f7de102cb9",
        **original.SOURCES,
    }
    for path, digest in dependencies.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"pinned input changed {path}")
    for path, name in [(original.DAY / "z2-color-paths/observe.cpp", "z2-frozen-engine.hpp"),
                       (original.DAY / "corner-team/seed32-evidence.cpp", "frozen-words.hpp")]:
        head, found, _ = path.read_bytes().partition(b"int main(int argc,char** argv)")
        if not found:
            raise ValueError(f"missing boundary {path}")
        (directory / name).write_bytes(b"#pragma once\n" + head)
    content = replace_once(RECT.read_text(), "std::array<Three,5>", "std::array<Three,7>")
    point = "z[4][r]+=sign*dot(b,c);"
    content = replace_once(content, point, point + """
                    const int normal=3-a-k, pol=(normal+1)%3;
                    const double orientation=(vertical==pol)?1.:-1.;
                    z[5][pol]+=orientation*dot(lo.detour[e],hi.detour[g2]);
                    z[6][pol]+=orientation*dot(b,c);""")
    (directory / "transverse-observer.hpp").write_text(content)
    exe = directory / "three"
    subprocess.run(["g++", "-O3", "-std=c++17", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(directory), "-I", str(original.DAY / "z2-color-paths"),
                    str(HERE / "observe.cpp"), "-o", str(exe)], check=True)
    return exe


def sample(exe, task):
    side, chain, anchor = task
    n = 1 if anchor else 24
    payload = subprocess.check_output([str(exe), str(side), str(chain), str(n),
                                       "anchor" if anchor else "fresh"])
    rows = np.frombuffer(payload, dtype="<f8").reshape(n, 60)
    if not np.isfinite(rows).all():
        raise ValueError("nonfinite record")
    (exe.parent / f"{side}-{chain:02}-{'anchor' if anchor else 'new'}.bin").write_bytes(payload)
    return rows


def anchors(exe):
    held = np.array([sample(exe, (side, 0, True))[0] for side in (4, 6)])
    with np.load(ROOT / "innovation36-measure/frames.npz", allow_pickle=False) as source:
        previous = source["frames"][:, 0, 0]
    np.testing.assert_array_equal(held[:, 58:], previous[:, 23:25])
    np.testing.assert_allclose(held[:, 46:55], previous[:, 14:23], atol=3e-13, rtol=0)
    # Round 36 writes [M,B,P] in the same cyclic convention at all three tested lags.
    return held


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--fixture-only", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("use at least one worker")
    directory = args.directory.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    exe = build(directory)
    held = anchors(exe)
    print("six signed moments and the three zero-lag moment anchors agree per box", flush=True)
    if args.fixture_only:
        return
    tasks = [(side, chain, False) for chain in range(24) for side in (6, 4)]
    with ThreadPoolExecutor(args.jobs) as pool:
        result = dict(zip(tasks, pool.map(lambda task: sample(exe, task), tasks)))
    rows = np.array([[result[side, i, False] for i in range(24)] for side in (4, 6)])
    if args.save:
        with args.save.open("xb") as handle:
            np.savez_compressed(handle, frames=rows, anchors=held)
    else:
        with np.load(HERE / "frames.npz", allow_pickle=False) as saved:
            np.testing.assert_array_equal(held, saved["anchors"])
            np.testing.assert_array_equal(rows, saved["frames"])
    print(rows.shape, sha256(rows.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
