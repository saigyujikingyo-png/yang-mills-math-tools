"""Reproduce the published statistics, exact controls and optional Wilson chains."""
import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import analysis
import exact
import layout
import pivot
import prefix
import replay
import spectra
import verify
import witness

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
MODES = [
    ("frames.npz", False, False, False),
    ("joint.npz", True, False, False),
    ("final.npz", False, True, False),
    ("prefix.npz", False, False, True),
]
FRAME_PINS = [
    "8dcb35df69b2f919f991db220273c3aeb72b7661f6f9098966ead8298422825a",
    "d3067a9140fc52a4658323cc5a20d901834889a1fcf10374e59dba1021d01142",
    "4d37f31aa83b119c8b48d0dbbb27a1a55749d2a07bfc52c71ddd76410b40f669",
    "430e33db4b40b8b23ae071bb558ebd1dd440dd995f3b92911d752591b03b5366",
]


def results():
    data = analysis.datasets()
    return dict(
        original=analysis.report(), prefix=prefix.report(), pivot=pivot.report(),
        matrix_source=verify.check(), centered_thermal_checks=verify.thermal(),
        finite_circle=exact.finite_circle(), series_bounds=exact.series_bounds(),
        cubic_test=str(exact.unbiased()), reflection=layout.check(),
        prior_models=spectra.report(data["primary"]),
        validation_models=spectra.report(data["validation"]),
        refitted_models=spectra.report(data["validation"], "refitted.json"),
        frozen_linear_map=witness.run(),
    )


def compare(got, expected, path=""):
    if isinstance(expected, dict):
        assert got.keys() == expected.keys(), path
        for k in expected:
            compare(got[k], expected[k], path + "/" + k)
    elif isinstance(expected, (list, tuple)):
        assert len(got) == len(expected), path
        for i, (a, b) in enumerate(zip(got, expected)):
            compare(a, b, path + "/" + str(i))
    elif isinstance(expected, float):
        assert math.isclose(float(got), expected, rel_tol=2e-8, abs_tol=2e-18), (path, got, expected)
    else:
        assert got == expected, (path, got, expected)


def check_lean():
    src = (HERE/"RestPair.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(names) == 14
    audit = src + "".join("\n#print axioms RestPair." + name for name in names)
    cmd = ["lean", "-DwarningAsError=true", "--stdin"]
    msg = subprocess.check_output(cmd, cwd=HERE, input=audit, text=True)
    assert "sorryAx" not in msg
    return len(names)


def check_seeds(full, jobs):
    n = 0
    with TemporaryDirectory(prefix="rest-pair-replay-") as tmp:
        for name, hybrid, validation, old_side in MODES:
            work = Path(tmp)/Path(name).stem
            if full:
                replay.run(work, jobs, None, hybrid, validation, old_side)
                continue
            work.mkdir()
            exe = replay.build(work, hybrid or validation, old_side)
            with np.load(HERE/name, allow_pickle=False) as data:
                a = data["frames"]
                for box, side in enumerate((4, 6)):
                    command = [str(exe), str(side), "0", "1"]
                    if validation:
                        command.append("validation")
                    row = np.frombuffer(subprocess.check_output(command), dtype="<f8")
                    np.testing.assert_array_equal(row, a[box, 0, 0])
                    n += 1
    return "all four archives" if full else n


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lean", action="store_true")
    p.add_argument("--spot", action="store_true")
    p.add_argument("--replay", action="store_true")
    p.add_argument("--jobs", type=int, default=4)
    flags = p.parse_args()
    assert flags.jobs >= 1
    pins = json.loads((HERE/"inputs.json").read_text())
    for path, digest in pins.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest() == digest, path
    for (name, *_), pin in zip(MODES, FRAME_PINS):
        with np.load(HERE/name, allow_pickle=False) as src:
            assert sha256(src["frames"].tobytes()).hexdigest() == pin
    r = results()
    compare(r, json.loads((HERE/"report.json").read_text()))
    val = r["original"]["validation"]
    assert all(x["det_interval"][0] < 0 < x["det_interval"][1] for x in val)
    assert all(x["homogeneous_gate"][0] < 0 < x["homogeneous_gate"][1] for x in r["prefix"])
    stats = dict(inputs=len(pins), chains=176, frames=6656, prefix_reused=4608,
                 archives=4, exact_circle=144, physical_period_pairs=r["centered_thermal_checks"],
                 reflection_paths=r["reflection"]["reflected_paths"], physical_wilson=False,
                 lower=r["matrix_source"], lean=check_lean() if flags.lean else 0)
    if flags.spot or flags.replay:
        stats["seed_checks"] = check_seeds(flags.replay, flags.jobs)
    print(json.dumps(stats, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
