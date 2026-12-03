"""Build the frozen original-field observer and reproduce the simultaneous outer-chain batch."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
GEOMETRY = HERE.parent / "z2-color-paths" / "observe.cpp"
TABLE = HERE / "link-mean-table.txt"
DESIGN = "b0a2885b148b7ac09837ba2e55e8d9c36692f537ccb5134c2dd2dc1ac2268abb"
ENGINE = [GEOMETRY, HERE.parents[3] / "scalar/mixed_paired_free_arc_boundary.cpp",
          HERE.parents[3] / "slabs/heatbath.cpp"]
FLAGS = ["-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize"]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def build(directory, source):
    assert digest(HERE / "design.json") == DESIGN
    assert digest(GEOMETRY) == "330443030199b98f18b442ba232c813dc5c49ff298db9a6b1c2d99da351bd87d"
    prefix, marker, _ = GEOMETRY.read_text().partition("int main(int argc,char** argv)")
    assert marker
    (directory / "frozen-geometry.hpp").write_text(prefix)
    executable = directory / source.stem
    subprocess.run(["g++", *FLAGS, "-I", str(directory), "-I", str(HERE),
                    str(source), "-o", str(executable)], check=True)
    return executable


def chain(executable, side, index):
    raw = subprocess.check_output([str(executable), str(side), str(index), str(TABLE)])
    rows = np.loadtxt(BytesIO(raw), delimiter=",")
    assert rows.shape == (64, 10) and np.isfinite(rows).all()
    assert (rows[:, 0] == index).all() and np.array_equal(rows[:, 1], np.arange(64))
    return rows[:, 2:]


def provenance():
    return {p.name if p != GEOMETRY else "base_geometry": digest(p)
            for p in [*ENGINE, HERE / "observe.cpp", HERE / "design.json", TABLE]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["generate", "cold", "fixture"])
    parser.add_argument("--archive", type=Path, default=HERE / "chains.npz")
    parser.add_argument("--jobs", type=int, default=10)
    args = parser.parse_args()
    with TemporaryDirectory() as td:
        directory = Path(td)
        if args.mode == "fixture":
            binary = build(directory, HERE / "fixture.cpp")
            subprocess.run([str(binary), str(TABLE)], check=True)
            return
        binary = build(directory, HERE / "observe.cpp")
        if args.mode == "cold":
            with np.load(args.archive, allow_pickle=False) as archive:
                for key, val in provenance().items():
                    assert str(archive[key]) == val
                for box, side, index in [(0, 4, 0), (1, 6, 47)]:
                    result = chain(binary, side, index)
                    assert np.array_equal(result, archive["frames"][box, index])
            print("Cold replay matched all 1,024 stored floating-point values on two chains.")
            return
        jobs = [(side, index) for index in range(48) for side in (4, 6)]
        frames = np.empty((2, 48, 64, 8))
        with ThreadPoolExecutor(max_workers=args.jobs) as workers:
            for (side, index), result in zip(jobs, workers.map(lambda job: chain(binary, *job), jobs)):
                frames[(4, 6).index(side), index] = result
        np.savez_compressed(args.archive, frames=frames, **provenance())
        print(args.archive, digest(args.archive), flush=True)


if __name__ == "__main__":
    main()
