"""Replay the original-Wilson, finite-state and conditional-projection checks."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import subprocess

import blind
import circle
import cube
import links
import measure
import old_field

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def calculate():
    dataset = measure.cube_rows()
    return dict(blind=blind.check(dataset["rows"]), geometry=cube.grids(), links=links.check(), constants=cube.moments(),
                spectral_tests=cube.filters(), old_projection=old_field.check(),
                circles=circle.checks(), cube_data=dataset, mode_data=measure.mode_rows())


def match(values, saved):
    if isinstance(values, dict):
        assert values.keys() == saved.keys()
        for k, v in values.items():
            match(v, saved[k])
    elif isinstance(values, list):
        assert len(values) == len(saved)
        for a, b in zip(values, saved):
            match(a, b)
    elif isinstance(values, float):
        assert isclose(values, saved, rel_tol=5e-12, abs_tol=5e-19), (values, saved)
    else:
        assert values == saved, (values, saved)


def proof():
    source = (HERE / "CubeColour.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == 12
    audit = source + "\n" + "".join(f"#print axioms CubeColour.{name}\n" for name in names)
    log = subprocess.run(["lean", "-DwarningAsError=true", "--stdin"], cwd=ROOT/"math_tools/lean",
                         input=audit, text=True, capture_output=True)
    if log.returncode or "sorryAx" in log.stdout or "sorryAx" in log.stderr:
        raise RuntimeError(log.stdout + log.stderr)
    print(f"{len(names)} Lean scalar lemmas")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="compare all computed rows to the saved report")
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    out = calculate()
    if args.full:
        match(out, json.loads((HERE/"report.json").read_text()))
    if args.lean:
        proof()
    print("single-cube fraction", out["constants"]["eta"], "old-field control", out["old_projection"])
    print("site-pair checks", out["links"], "filtered measures", out["spectral_tests"])
    print("six-grid spatial shares", out["cube_data"]["spatial_share"])
    print("weak response", out["cube_data"]["rows"]["Rstar"])
    print("separate mode cohort", out["mode_data"]["chains"], "chains,", out["mode_data"]["frames"], "frames")
    print("thermal and vacuum contrast", out["circles"]["thermal_mask"][-1])


if __name__ == "__main__":
    main()
