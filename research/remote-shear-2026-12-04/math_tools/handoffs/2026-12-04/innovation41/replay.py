"""Rebuild the ordinary Wilson fields and compare the resulting per-frame bytes."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE / "design.json").read_text())
PINS = {
    "scalar/mixed_paired_free_arc_boundary.cpp": "b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    "slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
    "rectangle.cpp": "9a919b7162ffbed64ea0a51c6341585090f1a2324432eaaed955353a0d7e32c3",
    "field.hpp": "d78b287b282382c3c8a8519c5291fb8df9138205faecaa98935d95f7de102cb9",
}


def build(work):
    with ZipFile(HERE / "wilson-inputs.zip") as inputs:
        for name, pin in PINS.items():
            data = inputs.read(name)
            if sha256(data).hexdigest() != pin:
                raise ValueError(f"changed input {name}")
            if name == "rectangle.cpp":
                start = data.index(b"namespace rect {")
                end = data.index(b"template<int period=nt>")
                (work / "tile.hpp").write_bytes(data[start:end] + b"}\n")
            else:
                out = work / name
                out.parent.mkdir(exist_ok=True, parents=True)
                out.write_bytes(data)
    exe = work / "wind"
    options = ["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize", "-I", str(work)]
    subprocess.run([*options, str(HERE / "observe.cpp"), "-o", str(exe)], check=True)
    proof = work / "holonomy"
    subprocess.run([*options, str(HERE / "field_check.cpp"), "-o", str(proof)], check=True)
    subprocess.run([str(proof)], check=True)
    return exe


def sample(exe, side, chain, fixture=False):
    frames = 1 if fixture else CFG["frames"]
    mode = "fixture" if fixture else "new"
    raw = subprocess.check_output([str(exe), str(side), str(chain), str(frames), mode])
    rows = np.frombuffer(raw, dtype="<f8").reshape(frames, 54)
    if not np.isfinite(rows).all() or not np.all(rows[:, 51] == side):
        raise ArithmeticError(f"invalid row in {side}/{chain}")
    return raw, rows


def check_anchors(exe):
    fixture = json.loads((HERE / "fixtures.json").read_text())
    for side in CFG["side"]:
        _, rows = sample(exe, side, 0, fixture=True)
        ref = fixture["rows"][str(side)]
        np.testing.assert_array_equal(rows[0, 52:54], ref["field_id"])
        np.testing.assert_allclose(rows[0, 39:51].reshape(3, 4)[:, :2], ref["bare_M_B_plane"],
                                   atol=4.e-13, rtol=0)
    print("two cold-start field fingerprints, six bare signed plane moments per box verified", flush=True)


def run(args):
    work = args.directory.resolve()
    work.mkdir(parents=True, exist_ok=False)
    exe = build(work)
    check_anchors(exe)
    if args.fixture_only:
        return
    jobs = [(side, i) for i in range(CFG["chains"]) for side in CFG["side"]]
    arrays = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending = {pool.submit(sample, exe, side, chain): (side, chain) for side, chain in jobs}
        for future in as_completed(pending):
            side, chain = pending[future]
            raw, rows = future.result()
            (work / f"L{side}-{chain:02}.bin").write_bytes(raw)
            arrays[side, chain] = rows
    result = np.array([[arrays[side, i] for i in range(CFG["chains"])] for side in CFG["side"]])
    hashes = [sha256(x.tobytes()).hexdigest() for x in result]
    if args.save:
        with args.save.open("xb") as out:
            np.savez_compressed(out, frames=result)
    else:
        with np.load(HERE / "frames.npz", allow_pickle=False) as archive:
            np.testing.assert_array_equal(result, archive["frames"])
    print(result.shape, hashes, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="new scratch directory")
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--fixture-only", action="store_true")
    p.add_argument("--save", type=Path, help="write a new archive instead of verifying it")
    run(p.parse_args())
