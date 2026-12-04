"""Recompute the paired-prefix acceptance rule, controls and optional original chains."""
import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import analysis
import anchor
import bounds
import exact
import mix
import rank

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
FRAME_PINS = (
    "fbe403a6bc151da43109d192bdf3035ea892e8175f60e4cd6d60f47f6c3f4a1c",
    "0e5990e123db4805e1ec3d2e9ab5a8cf4bc977a48b6a0d9895ba48043539668a",
)
DESIGN_PIN = "f6e97c8737a11e737e5b030d27756a1194f738bc480507b1a763fcd6db99584f"


def results():
    return dict(
        test=analysis.report(), affine=mix.report(), rank=rank.report(), rational=bounds.report(),
        exact=dict(circle=exact.circle(), layout=exact.layout(), branches=exact.crossed_branches(),
                   affine=exact.affine()),
    )


def compare(got, previous, path=""):
    if isinstance(previous, dict):
        assert got.keys() == previous.keys(), path
        for k, v in previous.items():
            compare(got[k], v, path + "/" + k)
    elif isinstance(previous, list):
        assert len(got) == len(previous), path
        for i, (u, v) in enumerate(zip(got, previous)):
            compare(u, v, path + "/" + str(i))
    elif isinstance(previous, float):
        assert math.isclose(float(got), previous, rel_tol=2e-8, abs_tol=2e-18), (path, got, previous)
    else:
        assert got == previous, (path, got, previous)


def lean():
    code = (HERE/"PairedPrefix.lean").read_text()
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert len(names) == 12
    audit = code + "".join("\n#print axioms PairedPrefix." + name for name in names)
    msg = subprocess.check_output(["lean", "-DwarningAsError=true", "--stdin"],
                                  cwd=HERE, text=True, input=audit)
    assert "sorryAx" not in msg
    return len(names)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    parser.add_argument("--anchor", action="store_true")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--spot", action="store_true")
    modes.add_argument("--replay", action="store_true")
    parser.add_argument("--jobs", type=int, default=4)
    opts = parser.parse_args()
    assert opts.jobs >= 1
    pins = json.loads((HERE/"inputs.json").read_text())
    for path, digest in pins.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest() == digest, path
    assert sha256((HERE/"DESIGN.md").read_bytes()).hexdigest() == DESIGN_PIN
    for name, arr, pin in zip(("source", "cost"), analysis.data(), FRAME_PINS):
        assert sha256(arr.tobytes()).hexdigest() == pin, name
    with np.load(HERE.parent/"rest-pair/joint.npz", allow_pickle=False) as original:
        train = original["frames"]
        assert train.shape == (2, 24, 32, 69)
        raw = train.mean(axis=(1, 2))[:, 45:66].reshape(2, 7, 3)
        np.testing.assert_array_equal(np.around(raw[:, 2, 0]/raw[:, 1, 0], 6), [.053988, .047070])
    r = results()
    compare(r, json.loads((HERE/"report.json").read_text()))
    for box in r["test"]["boxes"].values():
        for row in box["primary"].values():
            assert row["margin"][0] < 0 < row["margin"][1] and row["angle_lower"] == 0
        assert box["primary"]["R_minus_17M_over_16"]["endpoints"]["C"][0] > 0
        assert box["first_column"]["angle_lower"] > .07
    assert all(x["best"]["relative_lower"] == 0 for x in r["affine"])
    assert all(x["whole_space_relative"] > 0 for x in r["rank"])
    stats = dict(inputs=len(pins), chains=64, frames=2048, primary_contains_zero=4,
                 exact_circle=r["exact"]["circle"]["checks"], loops=r["exact"]["layout"]["total"],
                 physical_wilson=False, lean=lean() if opts.lean else 0)
    if opts.anchor:
        stats["previous_anchor"] = anchor.run()
    if opts.spot or opts.replay:
        for mode in ("source", "cost"):
            cmd = [sys.executable, "-B", str(HERE/"replay.py"), mode, "--jobs", str(opts.jobs)]
            if opts.spot:
                cmd.append("--spot")
            stats[mode + "_seeds"] = subprocess.check_output(cmd, text=True).strip()
    print(json.dumps(stats, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
